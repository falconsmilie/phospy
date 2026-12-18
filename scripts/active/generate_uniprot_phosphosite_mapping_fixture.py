#!/usr/bin/env python3
"""Generate the frozen UniProtKB phosphosite mapping fixture.

Reads the committed reference subset and the case definitions below, and writes
MaxQuant-layout input tables, the expected results and the family manifest
under ``tests/fixtures/uniprot_phosphosite_mapping``.

Reference expectations (accession class, residue, window, projection and
annotation status) are computed here from the pinned sequences. Workflow
expectations restate the importer and builder behaviour documented in
``benchmarks/uniprot_phosphosite_mapping/mapping-benchmark.md``.
The script never imports or runs PhosPy and never contacts the network.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT_DIR = ROOT / "tests" / "fixtures" / "uniprot_phosphosite_mapping"
DEFAULT_TIMESTAMP = "2026-12-08T00:00:00Z"
GENERATOR_LABEL = "scripts/active/generate_uniprot_phosphosite_mapping_fixture.py"
FIXTURE_FAMILY = "uniprot_phosphosite_mapping"
BYTE_POLICY = "utf-8 LF with final newline"
EXPECTED_SCHEMA_VERSION = "uniprot-phosphosite-mapping-expected-v1"

REFERENCE_DIRNAME = "reference"
REFERENCE_FILES: tuple[str, ...] = (
    "reference_manifest.json",
    "selection.json",
    "sequences.fasta",
    "accessions.tsv",
    "phospho_annotations.tsv",
    "isoform_projection.tsv",
)
MAIN_TABLE_PATH = "inputs/phospho_sty_sites.txt"
EXPECTED_RESULTS_PATH = "expected/expected_results.json"
PROVENANCE_PATH = "PROVENANCE.md"
MAIN_TABLE_ID = "main"

WINDOW_FLANK = 15
WINDOW_PAD = "_"
LOCALISATION_THRESHOLD = 0.75
PEPTIDE_FLANK = 6

INTENSITY_COLUMNS: tuple[str, ...] = (
    "Intensity A1.1",
    "Intensity A1.2",
    "Intensity B1.1",
    "Intensity B1.2",
    "Intensity C1.1",
    "Intensity C1.2",
    "Intensity D1.1",
    "Intensity D1.2",
)
# The order these columns have in a genuine MaxQuant "Phospho (STY)Sites.txt".
TABLE_COLUMNS: tuple[str, ...] = (
    "Proteins",
    "Positions within proteins",
    "Leading proteins",
    "Protein",
    "Gene names",
    "Localization prob",
    "Amino acid",
    "Sequence window",
    "Phospho (STY) Probabilities",
    *INTENSITY_COLUMNS,
    "Reverse",
    "Potential contaminant",
    "id",
    "Position",
)
UTF8_BOM = b"\xef\xbb\xbf"

BUILDER_WINDOW_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWYX_-")
ISOFORM_STYLE_ID = re.compile(r"^(?P<base>[A-Z0-9]+)-(?P<number>[0-9]+)$")
STRICT_SITE_TOKEN = re.compile(r"^[STY][1-9][0-9]*$")

EVALUABLE_CLASSES = ("canonical", "isoform", "displayed_isoform")
UNRESOLVED_CLASS_REASONS: Mapping[str, str] = {
    "secondary": "secondary_accession",
    "secondary_isoform": "secondary_isoform",
    "missing_isoform": "missing_isoform_sequence",
    "undeclared_isoform": "undeclared_isoform",
    "not_in_reference": "accession_not_in_reference",
}
AMBIGUOUS_CLASS_REASONS: Mapping[str, str] = {
    "ambiguous_secondary": "ambiguous_secondary_accession",
    "ambiguous_secondary_isoform": "ambiguous_secondary_isoform",
}

VOCABULARY: Mapping[str, Any] = {
    "accession_class": {
        "canonical": "primary accession; evaluated on the canonical sequence",
        "isoform": "isoform ID with its own sequence record",
        "displayed_isoform": (
            "isoform ID declared Displayed; evaluated on the canonical sequence"
        ),
        "missing_isoform": "declared isoform ID without a sequence in the release",
        "undeclared_isoform": (
            "isoform-style ID whose base is a canonical accession but which the "
            "entry does not declare"
        ),
        "secondary": "secondary accession of exactly one entry",
        "ambiguous_secondary": "secondary accession of more than one entry",
        "not_in_reference": "accession absent from the organism reference",
    },
    "mapping_outcome": {
        "sequence_agreement": (
            "the accession resolves to one pinned sequence, the position lies in "
            "it and the residue there equals the reported residue"
        ),
        "sequence_disagreement": (
            "the accession resolves to one pinned sequence but the position is "
            "out of bounds or the residue differs; mapping_reason says which"
        ),
        "ambiguous": (
            "the carried accession is ambiguous or the row offers more than one "
            "sequence window; unevaluable and never counted as disagreement"
        ),
        "unresolved": (
            "no pinned sequence can be used for the carried accession; "
            "unevaluable and never counted as disagreement"
        ),
        "not_evaluated": "reverse or contaminant row; outside the comparison",
    },
    "window_outcome": {
        "window_agreement": "the single supplied window equals the reference window",
        "window_disagreement": (
            "the single supplied window differs from the reference window"
        ),
        "not_comparable": (
            "no sequence agreement, no supplied window, or several windows; "
            "outside the window-agreement denominator"
        ),
    },
    "annotation_outcome": {
        "qualifying_annotation": (
            "sequence-consistent site with a qualifying annotation; counts in "
            "the coverage numerator and denominator"
        ),
        "no_qualifying_annotation": (
            "sequence-consistent, comparable site without a qualifying "
            "annotation; phosphorylation status unknown in the reference; counts "
            "in the coverage denominator only"
        ),
        "not_comparable": (
            "the site cannot be compared with the annotation set; outside the "
            "coverage denominator"
        ),
    },
    "sequence_consistent": (
        "mapping_outcome is sequence_agreement and window_outcome is not "
        "window_disagreement"
    ),
    "annotation_basis": {
        "canonical": "annotation in canonical coordinates of the evaluated sequence",
        "isoform": "annotation given in the isoform's own coordinates",
        "projected_canonical": (
            "canonical annotation reached through a shared segment of "
            "isoform_projection.tsv"
        ),
    },
    "benchmark_exclusion": {
        "blank_gene_name": (
            "excluded before import: a blank gene name on a row that is neither "
            "reverse nor contaminant aborts the import"
        ),
        "multiple_sequence_windows": (
            "excluded before build: several windows in one cell fail the build"
        ),
        "localisation_below_threshold": (
            "excluded before build: localisation below 0.75 fails the build"
        ),
    },
    "importer_outcome": {
        "retained": "the row becomes one importer candidate",
        "removed_reverse_prefix": "removed by the reverse policy from the carried accession alone",
        "removed_contaminant_prefix": "removed by the contaminant policy from the carried accession alone",
        "removed_reverse": "removed by the importer's reverse policy",
        "removed_contaminant": "removed by the importer's contaminant policy",
        "not_passed": "the benchmark excluded the row before import",
    },
    "builder_outcome": {
        "built": "the row is present in the analysis-ready dataset",
        "build_fails": "the build raises and no dataset is returned",
        "not_passed": "the row never reaches the builder",
    },
    "fasta_stage_status": (
        "per-row status of PhosPy's FASTA site-sequence stage, in the order "
        "PhosPy applies them: accession_not_found, site_out_of_bounds, "
        "residue_mismatch, insufficient_flanking_sequence for missing windows, then resolved or "
        "existing_sequence_conflict when the supplied window differs"
    ),
}

WORKFLOW_CONFIGURATION: Mapping[str, Any] = {
    "source": (
        "benchmarks/uniprot_phosphosite_mapping/mapping-benchmark.md, section 3"
    ),
    "phospy_version_audited": "1.8.1",
    "table_reading": (
        "every column as text, no missing-value inference, UTF-8 with a byte-order mark"
    ),
    "importer": "import_maxquant_site_table with explicit column and intensity mappings",
    "input_layout": "site_table",
    "import_routes": {
        "importer": "phospy.api.import_maxquant_site_table",
        "import_result": "phospy.api.PhosphositeImportResult (public)",
        "builder": "phospy.api.AnalysisReadyDatasetBuilder (public)",
        "fasta_stage_configuration": (
            "phospy.api.advanced.DatasetSiteSequenceResolutionConfig "
            "(supported advanced)"
        ),
    },
    "column_mapping": {
        "protein_accession": "Protein",
        "site_position": "Position",
        "amino_acid": "Amino acid",
        "row_id": "id",
        "gene_symbol": "Gene names",
        "localisation_confidence": "Localization prob",
        "site_sequence": "Sequence window",
        "potential_contaminant": "Potential contaminant",
        "reverse": "Reverse",
        "intensity_columns": list(INTENSITY_COLUMNS),
    },
    "contaminant_policy": "remove",
    "reverse_policy": "remove",
    "localisation_confidence_scale": "probability",
    "builder": "AnalysisReadyDatasetBuilder, site-level lane, organism human",
    "localisation": {"mode": "require_threshold", "min_confidence": 0.75},
    "site_matrix": "as_input",
    "fasta_stage": {
        "fasta": "reference/sequences.fasta",
        "mode": "validate_existing_and_fill_missing",
        "flank_size": WINDOW_FLANK,
    },
    "benchmark_owned_exclusions": [
        "before import: blank gene name on a row that is neither reverse nor "
        "contaminant",
        "before build: candidate whose window contains ';'",
        "before build: candidate with localisation below 0.75",
    ],
    "isolated_tables": (
        "each isolated table is run on its own, without benchmark exclusions, "
        "because one rejected row fails a whole import or build"
    ),
}


@dataclass(frozen=True)
class Site:
    """A position on a pinned sequence."""

    sequence_id: str
    position: int


@dataclass(frozen=True)
class DatasetCrossCheck:
    """A window MaxQuant reported for the same site in PXD063667."""

    row_id: str
    sequence_window: str


@dataclass(frozen=True)
class CaseDefinition:
    """What a fixture row reports, and the outcome the author intends."""

    case_id: str
    title: str
    covers: tuple[str, ...]
    protein: str
    amino_acid: str
    position: int
    localization_prob: str
    intended_mapping: tuple[str, str | None]
    windows: tuple[Site | str, ...] = ()
    group: tuple[tuple[str, int], ...] | None = None
    leading_proteins: str | None = None
    gene_names: str = ""
    reverse: bool = False
    contaminant: bool = False
    peptide_site: Site | None = None
    peptide_literal: str | None = None
    decoy_of: str | None = None
    table_id: str = MAIN_TABLE_ID
    rationale: str = ""
    cross_check: DatasetCrossCheck | None = None
    zero_intensity_columns: tuple[int, ...] = ()


@dataclass(frozen=True)
class IsolatedTable:
    table_id: str
    relative_path: str
    purpose: str
    without_fasta: tuple[str, str | None]
    with_fasta: tuple[str, str | None]


ISOLATED_TABLES: tuple[IsolatedTable, ...] = (
    IsolatedTable(
        table_id="isolated-residue-error-unpadded-window",
        relative_path="inputs/isolated/residue_error_unpadded_window.txt",
        purpose=(
            "A wrong residue with an unpadded window whose centre shows the true "
            "residue. PhosPy rejects it at the window-centre check."
        ),
        without_fasta=("build_fails", "window_centre_residue_mismatch"),
        with_fasta=("build_fails", "window_centre_residue_mismatch"),
    ),
    IsolatedTable(
        table_id="isolated-interior-site-without-window",
        relative_path="inputs/isolated/interior_site_without_window.txt",
        purpose=(
            "A valid interior site with a blank window. With the reference FASTA "
            "PhosPy derives the window; without it the build fails."
        ),
        without_fasta=("build_fails", "missing_site_sequence"),
        with_fasta=("built", None),
    ),
    IsolatedTable(
        table_id="isolated-terminal-site-without-window",
        relative_path="inputs/isolated/terminal_site_without_window.txt",
        purpose=(
            "A valid site within 15 residues of the C-terminus with a blank "
            "window. PhosPy cannot derive a terminal window, so the build fails "
            "with and without the FASTA."
        ),
        without_fasta=("build_fails", "missing_site_sequence"),
        with_fasta=("build_fails", "site_sequence_unresolved"),
    ),
    IsolatedTable(
        table_id="isolated-duplicate-site",
        relative_path="inputs/isolated/duplicate_site.txt",
        purpose=(
            "Two rows with the same accession and site. Under the as_input "
            "site-matrix policy the build fails on the duplicate site key."
        ),
        without_fasta=("build_fails", "duplicate_site_key"),
        with_fasta=("build_fails", "duplicate_site_key"),
    ),
)

AGREEMENT = ("sequence_agreement", None)

CASES: tuple[CaseDefinition, ...] = (
    CaseDefinition(
        case_id="canonical-phosphoserine",
        title="Canonical phosphoserine with a qualifying annotation",
        covers=("canonical", "phosphoserine", "qualifying_annotation"),
        protein="Q00341",
        amino_acid="S",
        position=31,
        localization_prob="0.976553",
        intended_mapping=AGREEMENT,
        windows=(Site("Q00341", 31),),
        gene_names="HDLBP",
        cross_check=DatasetCrossCheck("0", "RSGLVPQQIKVATLNSEEESDPPTYKDAFPP"),
        zero_intensity_columns=(0, 1),
    ),
    CaseDefinition(
        case_id="canonical-phosphothreonine",
        title="Canonical phosphothreonine with a qualifying annotation",
        covers=("canonical", "phosphothreonine", "qualifying_annotation"),
        protein="P28482",
        amino_acid="T",
        position=185,
        localization_prob="0.999917",
        intended_mapping=AGREEMENT,
        windows=(Site("P28482", 185),),
        gene_names="MAPK1",
        cross_check=DatasetCrossCheck("7262", "LARVADPDHDHTGFLTEYVATRWYRAPEIML"),
    ),
    CaseDefinition(
        case_id="canonical-phosphotyrosine",
        title="Canonical phosphotyrosine with experimental evidence",
        covers=("canonical", "phosphotyrosine", "qualifying_annotation"),
        protein="P28482",
        amino_acid="Y",
        position=187,
        localization_prob="0.994811",
        intended_mapping=AGREEMENT,
        windows=(Site("P28482", 187),),
        gene_names="MAPK1",
        cross_check=DatasetCrossCheck("7781", "RVADPDHDHTGFLTEYVATRWYRAPEIMLNS"),
    ),
    CaseDefinition(
        case_id="n-terminal-site-without-annotation",
        title="N-terminal site on an entry with no phospho annotation",
        covers=("canonical", "n_terminal", "no_qualifying_annotation"),
        protein="P30566",
        amino_acid="S",
        position=9,
        localization_prob="0.998274",
        intended_mapping=AGREEMENT,
        windows=(Site("P30566", 9),),
        gene_names="ADSL",
        rationale=(
            "Sequence-consistent and comparable, but the release has no phospho "
            "annotation on this entry. Status unknown, coverage denominator only."
        ),
        cross_check=DatasetCrossCheck("98", "_______MAAGGDHGSPDSYRSPLASRYASP"),
        zero_intensity_columns=(0,),
    ),
    CaseDefinition(
        case_id="n-terminal-isoform-site-annotated-in-isoform-coordinates",
        title="N-terminal isoform site annotated in isoform coordinates",
        covers=("isoform", "n_terminal", "qualifying_annotation"),
        protein="Q16851-2",
        amino_acid="S",
        position=2,
        localization_prob="0.999991",
        intended_mapping=AGREEMENT,
        windows=(Site("Q16851-2", 2),),
        gene_names="UGP2",
        rationale=(
            "Position 2 of isoform 2 is position 13 of the canonical sequence. "
            "The release annotates the site in both coordinate systems."
        ),
        cross_check=DatasetCrossCheck("66", "______________MSQDGASQFQEVIRQEL"),
    ),
    CaseDefinition(
        case_id="c-terminal-phosphotyrosine",
        title="C-terminal phosphotyrosine with a qualifying annotation",
        covers=("canonical", "c_terminal", "phosphotyrosine"),
        protein="P20963",
        amino_acid="Y",
        position=153,
        localization_prob="1",
        intended_mapping=AGREEMENT,
        windows=(Site("P20963", 153),),
        gene_names="CD247",
    ),
    CaseDefinition(
        case_id="c-terminal-last-residue-without-annotation",
        title="Last residue of a protein, no annotation",
        covers=("canonical", "c_terminal", "no_qualifying_annotation"),
        protein="P28482",
        amino_acid="S",
        position=360,
        localization_prob="0.953",
        intended_mapping=AGREEMENT,
        windows=(Site("P28482", 360),),
        gene_names="MAPK1",
    ),
    CaseDefinition(
        case_id="isoform-coordinate-differs-from-canonical",
        title="Isoform site whose canonical coordinate differs by 30",
        covers=("isoform", "isoform_coordinates_differ", "projection"),
        protein="P46379-3",
        amino_acid="S",
        position=994,
        localization_prob="0.981554",
        intended_mapping=AGREEMENT,
        windows=(Site("P46379-3", 994),),
        gene_names="BAG6",
        rationale=(
            "No annotation exists in isoform coordinates. The VAR_SEQ projection "
            "maps position 994 to canonical position 964, which carries a "
            "qualifying annotation."
        ),
        cross_check=DatasetCrossCheck("2", "PLPEEPMEVQGAERASPEPQRENASPAPGTT"),
    ),
    CaseDefinition(
        case_id="isoform-specific-sequence",
        title="Isoform site in sequence the canonical form lacks",
        covers=("isoform", "annotation_not_comparable"),
        protein="Q00341-2",
        amino_acid="S",
        position=21,
        localization_prob="0.99",
        intended_mapping=AGREEMENT,
        windows=(Site("Q00341-2", 21),),
        gene_names="HDLBP",
        rationale=(
            "The residue lies in the N-terminal extension of isoform 2. There is "
            "no projection and no annotation in isoform coordinates, so the site "
            "is sequence-consistent but not comparable with the annotation set."
        ),
    ),
    CaseDefinition(
        case_id="isoform-site-projected-without-annotation",
        title="Isoform site projected to an unannotated canonical position",
        covers=("isoform", "isoform_coordinates_differ", "no_qualifying_annotation"),
        protein="P20963-3",
        amino_acid="S",
        position=123,
        localization_prob="0.97",
        intended_mapping=AGREEMENT,
        windows=(Site("P20963-3", 123),),
        gene_names="CD247",
    ),
    CaseDefinition(
        case_id="displayed-isoform-id",
        title="Displayed isoform ID evaluated on the canonical sequence",
        covers=("displayed_isoform", "phosphotyrosine", "qualifying_annotation"),
        protein="P20963-1",
        amino_acid="Y",
        position=111,
        localization_prob="1",
        intended_mapping=AGREEMENT,
        windows=(Site("P20963", 111),),
        gene_names="CD247",
        rationale=(
            "The entry declares P20963-1 as the displayed isoform, which is the "
            "evidence for using the canonical sequence. The reference FASTA has "
            "no record under this ID, so PhosPy cannot validate the row."
        ),
    ),
    CaseDefinition(
        case_id="non-qualifying-annotation-only",
        title="Site whose only annotation is by sequence similarity",
        covers=("canonical", "no_qualifying_annotation"),
        protein="Q00341",
        amino_acid="S",
        position=35,
        localization_prob="0.9",
        intended_mapping=AGREEMENT,
        windows=(Site("Q00341", 35),),
        gene_names="HDLBP",
    ),
    CaseDefinition(
        case_id="shared-group-same-position",
        title="Protein group whose members share one position",
        covers=("canonical", "shared_group", "qualifying_annotation"),
        protein="P28482",
        amino_acid="S",
        position=29,
        localization_prob="0.875",
        intended_mapping=AGREEMENT,
        windows=(Site("P28482", 29),),
        group=(("P28482", 29), ("P28482-2", 29)),
        gene_names="MAPK1",
    ),
    CaseDefinition(
        case_id="shared-group-different-positions",
        title="Protein group whose members have different positions",
        covers=("canonical", "shared_group", "phosphotyrosine"),
        protein="P20963",
        amino_acid="Y",
        position=142,
        localization_prob="0.999",
        intended_mapping=AGREEMENT,
        windows=(Site("P20963", 142),),
        group=(("P20963", 142), ("P20963-3", 141)),
        gene_names="CD247",
        rationale=(
            "The identity evaluated is the carried accession and its position. "
            "The other member's position is scoped to its own sequence."
        ),
    ),
    CaseDefinition(
        case_id="multiple-windows-carried-accession-first",
        title="Two sequence windows, the carried accession's listed first",
        covers=("shared_group", "ambiguous_mapping", "multiple_windows"),
        protein="Q00341",
        amino_acid="S",
        position=11,
        localization_prob="0.99",
        intended_mapping=("ambiguous", "multiple_sequence_windows"),
        windows=(Site("Q00341", 11), Site("Q00341-2", 47)),
        group=(("Q00341", 11), ("Q00341-2", 47)),
        gene_names="HDLBP",
    ),
    CaseDefinition(
        case_id="multiple-windows-carried-accession-second",
        title="Two sequence windows, the carried accession's listed second",
        covers=("shared_group", "ambiguous_mapping", "multiple_windows"),
        protein="Q00341-2",
        amino_acid="Y",
        position=324,
        localization_prob="0.96",
        intended_mapping=("ambiguous", "multiple_sequence_windows"),
        windows=(Site("Q00341", 288), Site("Q00341-2", 324)),
        group=(("Q00341", 288), ("Q00341-2", 324)),
        leading_proteins="Q00341-2",
        gene_names="HDLBP",
        rationale=(
            "The first listed window belongs to another group member. A "
            "comparison that reads only the first window would report a false "
            "window disagreement."
        ),
    ),
    CaseDefinition(
        case_id="residue-error-padded-window",
        title="Wrong residue with a padded window",
        covers=("residue_error", "carried_through"),
        protein="P30566",
        amino_acid="T",
        position=12,
        localization_prob="0.98",
        intended_mapping=("sequence_disagreement", "residue_mismatch"),
        windows=(Site("P30566", 12),),
        gene_names="ADSL",
        rationale=(
            "The true residue at position 12 is serine. A padded window skips "
            "PhosPy's centre check, so the row is built unchanged and only the "
            "independent comparison or the FASTA stage sees the error."
        ),
    ),
    CaseDefinition(
        case_id="coordinate-error-same-residue",
        title="Shifted coordinate that lands on the same residue letter",
        covers=("coordinate_error", "carried_through", "window_disagreement"),
        protein="P46379",
        amino_acid="S",
        position=973,
        localization_prob="0.97",
        intended_mapping=AGREEMENT,
        windows=(Site("P46379", 964),),
        gene_names="BAG6",
        rationale=(
            "The window belongs to serine 964 but the row reports position 973, "
            "which is also a serine. Residue agreement holds, the window "
            "disagrees, and the site stays out of annotation coverage although "
            "position 973 carries a qualifying annotation."
        ),
    ),
    CaseDefinition(
        case_id="coordinate-error-different-residue",
        title="Shifted coordinate that lands on another residue",
        covers=("coordinate_error", "carried_through"),
        protein="Q00341",
        amino_acid="S",
        position=32,
        localization_prob="0.96",
        intended_mapping=("sequence_disagreement", "residue_mismatch"),
        windows=(Site("Q00341", 31),),
        gene_names="HDLBP",
    ),
    CaseDefinition(
        case_id="coordinate-error-out-of-bounds",
        title="Position beyond the end of the sequence",
        covers=("coordinate_error", "carried_through"),
        protein="Q00341",
        amino_acid="S",
        position=1300,
        localization_prob="0.95",
        intended_mapping=("sequence_disagreement", "position_out_of_bounds"),
        windows=(Site("Q00341", 1247),),
        gene_names="HDLBP",
    ),
    CaseDefinition(
        case_id="isoform-coordinate-under-canonical-accession",
        title="Isoform coordinate reported under the canonical accession",
        covers=("coordinate_error", "isoform_coordinates_differ", "carried_through"),
        protein="P46379",
        amino_acid="S",
        position=994,
        localization_prob="0.86",
        intended_mapping=("sequence_disagreement", "residue_mismatch"),
        windows=(Site("P46379-3", 994),),
        gene_names="BAG6",
        rationale=(
            "Position 994 is valid on isoform 3 only. On the canonical sequence "
            "it is a glycine."
        ),
    ),
    CaseDefinition(
        case_id="accession-not-in-reference",
        title="TrEMBL accession absent from the reference",
        covers=("unevaluable_mapping",),
        protein="A0A024R4E5",
        amino_acid="S",
        position=31,
        localization_prob="0.89",
        intended_mapping=("unresolved", "accession_not_in_reference"),
        windows=("RSGLVPQQIKVATLNSEEESDPPTYKDAFPP",),
        gene_names="HDLBP",
        peptide_site=Site("Q00341", 31),
        rationale=(
            "The accession and window are those of a member of the protein group "
            "in PXD063667 row 0. Nothing in the reference can evaluate them."
        ),
    ),
    CaseDefinition(
        case_id="secondary-accession",
        title="Secondary accession of one entry",
        covers=("unevaluable_mapping",),
        protein="B4DTQ2",
        amino_acid="S",
        position=317,
        localization_prob="0.93",
        intended_mapping=("unresolved", "secondary_accession"),
        windows=(Site("Q00341", 317),),
        gene_names="HDLBP",
    ),
    CaseDefinition(
        case_id="ambiguous-secondary-accession",
        title="Secondary accession shared by two entries",
        covers=("unevaluable_mapping", "ambiguous_mapping"),
        protein="Q99406",
        amino_acid="S",
        position=16,
        localization_prob="0.91",
        intended_mapping=("ambiguous", "ambiguous_secondary_accession"),
        windows=(Site("P0CG34", 16),),
        gene_names="TMSB15A;TMSB15B",
    ),
    CaseDefinition(
        case_id="missing-isoform-not-described",
        title="Isoform declared without a sequence",
        covers=("unevaluable_mapping", "isoform"),
        protein="P20963-2",
        amino_acid="Y",
        position=72,
        localization_prob="0.92",
        intended_mapping=("unresolved", "missing_isoform_sequence"),
        windows=(Site("P20963", 72),),
        gene_names="CD247",
    ),
    CaseDefinition(
        case_id="undeclared-isoform-id",
        title="Isoform-style ID the entry does not declare",
        covers=("unevaluable_mapping", "isoform"),
        protein="Q00341-3",
        amino_acid="S",
        position=1252,
        localization_prob="0.94",
        intended_mapping=("unresolved", "undeclared_isoform"),
        windows=(Site("Q00341", 1252),),
        gene_names="HDLBP",
    ),
    CaseDefinition(
        case_id="reverse-hit",
        title="Reverse-database hit",
        covers=("workflow_attrition",),
        protein="REV__Q00341",
        amino_acid="S",
        position=1238,
        localization_prob="0.985",
        intended_mapping=("not_evaluated", "reverse"),
        group=(),
        leading_proteins="REV__Q00341",
        reverse=True,
        decoy_of="Q00341",
        rationale=(
            "Laid out like the reverse rows of a genuine table: blank protein "
            "group, gene name and window. The peptide is taken from the reversed "
            "Q00341 sequence, in which position 1238 is serine 31 of the forward "
            "sequence."
        ),
    ),
    CaseDefinition(
        case_id="potential-contaminant",
        title="Contaminant hit",
        covers=("workflow_attrition",),
        protein="CON__P00761",
        amino_acid="S",
        position=99,
        localization_prob="0.832291",
        intended_mapping=("not_evaluated", "potential_contaminant"),
        windows=("FNGNTLDNDIMLIKLSSPATLNSRVATVSLP",),
        contaminant=True,
        peptide_literal="LS(0.832)S(0.704)PAT(0.253)LNS(0.211)R",
        rationale=(
            "Accession, position, localisation probability, window and peptide "
            "are those of PXD063667 row 1938, a porcine trypsin contaminant."
        ),
    ),
    CaseDefinition(
        case_id="blank-gene-name",
        title="Valid site with a blank gene name",
        covers=("workflow_attrition", "canonical"),
        protein="Q16851",
        amino_acid="S",
        position=13,
        localization_prob="0.999",
        intended_mapping=AGREEMENT,
        windows=(Site("Q16851", 13),),
        rationale=(
            "The site is sequence-consistent and annotated, but a blank gene "
            "name aborts the import, so the benchmark excludes the row first and "
            "compares it with the reference from the staged file only."
        ),
    ),
    CaseDefinition(
        case_id="localisation-below-threshold",
        title="Valid site with localisation below 0.75",
        covers=("workflow_attrition", "canonical", "phosphothreonine"),
        protein="P28482",
        amino_acid="T",
        position=190,
        localization_prob="0.552179",
        intended_mapping=AGREEMENT,
        windows=(Site("P28482", 190),),
        gene_names="MAPK1",
        cross_check=DatasetCrossCheck("7263", "DPDHDHTGFLTEYVATRWYRAPEIMLNSKGY"),
    ),
    CaseDefinition(
        case_id="unflagged-reverse-prefix",
        title="Carried reverse accession with a blank Reverse flag",
        covers=("workflow_attrition", "unevaluable_mapping"),
        protein="REV__H3BV60",
        amino_acid="S",
        position=72,
        localization_prob="1",
        intended_mapping=("unresolved", "accession_not_in_reference"),
        windows=("AAAAAAAAAAAAAAAWAAAAAAAAAAAAAAA",),
        peptide_literal="AAAS(1)AAA",
        group=(("Q9HB15", 5),),
        leading_proteins="REV__H3BV60",
        gene_names="GENE1",
        rationale="Synthetic row shaped after PXD066687 row 7035. Its carried accession differs from the protein group and its window centre is W.",
    ),
    CaseDefinition(
        case_id="isolated-residue-error-unpadded-window",
        title="Wrong residue with an unpadded window",
        covers=("residue_error", "rejected_by_phospy"),
        protein="Q00341",
        amino_acid="S",
        position=437,
        localization_prob="0.99",
        intended_mapping=("sequence_disagreement", "residue_mismatch"),
        windows=(Site("Q00341", 437),),
        gene_names="HDLBP",
        table_id="isolated-residue-error-unpadded-window",
        rationale=(
            "The true residue is tyrosine and the window centre shows it. PhosPy "
            "compares the centre of an unpadded window with the site residue."
        ),
    ),
    CaseDefinition(
        case_id="isolated-interior-site-without-window",
        title="Valid interior site with no supplied window",
        covers=("canonical", "window_derived_by_phospy"),
        protein="Q00341",
        amino_acid="S",
        position=317,
        localization_prob="0.99",
        intended_mapping=AGREEMENT,
        gene_names="HDLBP",
        peptide_site=Site("Q00341", 317),
        table_id="isolated-interior-site-without-window",
        rationale=(
            "The only fixture row for which PhosPy computes a sequence window. "
            "The expected window is derived here from the pinned sequence."
        ),
    ),
    CaseDefinition(
        case_id="isolated-terminal-site-without-window",
        title="Valid C-terminal site with no supplied window",
        covers=("canonical", "c_terminal", "rejected_by_phospy"),
        protein="Q00341",
        amino_acid="T",
        position=1261,
        localization_prob="0.99",
        intended_mapping=AGREEMENT,
        gene_names="HDLBP",
        peptide_site=Site("Q00341", 1261),
        table_id="isolated-terminal-site-without-window",
    ),
    CaseDefinition(
        case_id="isolated-duplicate-site-first-row",
        title="First of two rows for one site",
        covers=("duplicate_site", "rejected_by_phospy"),
        protein="Q00341",
        amino_acid="S",
        position=1247,
        localization_prob="0.99",
        intended_mapping=AGREEMENT,
        windows=(Site("Q00341", 1247),),
        gene_names="HDLBP",
        table_id="isolated-duplicate-site",
    ),
    CaseDefinition(
        case_id="isolated-duplicate-site-second-row",
        title="Second of two rows for one site",
        covers=("duplicate_site", "rejected_by_phospy"),
        protein="Q00341",
        amino_acid="S",
        position=1247,
        localization_prob="0.88",
        intended_mapping=AGREEMENT,
        windows=(Site("Q00341", 1247),),
        gene_names="HDLBP",
        table_id="isolated-duplicate-site",
    ),
)


class FixtureGenerationError(Exception):
    """A case definition contradicts the pinned reference or the fixture rules."""


# ---------------------------------------------------------------------------
# Reference subset
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Reference:
    sequences: Mapping[str, str]
    accession_rows: Mapping[str, Mapping[str, str]]
    annotations: Mapping[tuple[str, int], tuple[Mapping[str, str], ...]]
    projection: Mapping[str, tuple[tuple[int, int, int, int, str], ...]]
    declared_absent: frozenset[str]
    manifest: Mapping[str, Any]


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def load_reference(reference_dir: Path) -> Reference:
    sequences: dict[str, list[str]] = {}
    current: list[str] | None = None
    for line in (
        (reference_dir / "sequences.fasta").read_text(encoding="utf-8").splitlines()
    ):
        if line.startswith(">"):
            accession = line.split("|")[1]
            if accession in sequences:
                raise FixtureGenerationError(f"FASTA repeats {accession}")
            current = sequences.setdefault(accession, [])
        elif current is not None:
            current.append(line)
    annotations: dict[tuple[str, int], list[Mapping[str, str]]] = {}
    for row in _read_tsv(reference_dir / "phospho_annotations.tsv"):
        annotations.setdefault((row["sequence_id"], int(row["position"])), []).append(
            row
        )
    projection: dict[str, list[tuple[int, int, int, int, str]]] = {}
    for row in _read_tsv(reference_dir / "isoform_projection.tsv"):
        projection.setdefault(row["isoform_id"], []).append(
            (
                int(row["isoform_start"]),
                int(row["isoform_end"]),
                int(row["canonical_start"]),
                int(row["canonical_end"]),
                row["canonical_accession"],
            )
        )
    manifest = json.loads(
        (reference_dir / "reference_manifest.json").read_text(encoding="utf-8")
    )
    return Reference(
        sequences={key: "".join(parts) for key, parts in sequences.items()},
        accession_rows={
            row["accession"]: row for row in _read_tsv(reference_dir / "accessions.tsv")
        },
        annotations={key: tuple(rows) for key, rows in annotations.items()},
        projection={key: tuple(rows) for key, rows in projection.items()},
        declared_absent=frozenset(
            str(item["accession"])
            for item in manifest["scope"]["declared_absent_accessions"]
        ),
        manifest=manifest,
    )


def reference_window(sequence: str, position: int) -> str:
    """Return the 31-residue window centred on a one-based position."""

    left = sequence[max(0, position - 1 - WINDOW_FLANK) : position - 1]
    right = sequence[position : position + WINDOW_FLANK]
    return (
        WINDOW_PAD * (WINDOW_FLANK - len(left))
        + left
        + sequence[position - 1]
        + right
        + WINDOW_PAD * (WINDOW_FLANK - len(right))
    )


def terminus(sequence: str, position: int) -> str | None:
    near_n = position <= WINDOW_FLANK
    near_c = position > len(sequence) - WINDOW_FLANK
    if near_n and near_c:
        return "both"
    if near_n:
        return "n_terminal"
    if near_c:
        return "c_terminal"
    return None


def accession_class(reference: Reference, accession: str) -> str:
    row = reference.accession_rows.get(accession)
    if row is not None:
        return row["accession_class"]
    if accession not in reference.declared_absent:
        raise FixtureGenerationError(
            f"{accession} is not in the reference subset and is not declared "
            "absent in reference/selection.json"
        )
    match = ISOFORM_STYLE_ID.match(accession)
    if match is not None:
        base = reference.accession_rows.get(match.group("base"))
        if base is not None and base["accession_class"] == "canonical":
            return "undeclared_isoform"
    return "not_in_reference"


# ---------------------------------------------------------------------------
# Row construction
# ---------------------------------------------------------------------------


def _site_window(reference: Reference, source: Site | str) -> str:
    if isinstance(source, str):
        return source
    return reference_window(reference.sequences[source.sequence_id], source.position)


def _probability_text(localization_prob: str) -> str:
    text = f"{float(localization_prob):.3f}".rstrip("0").rstrip(".")
    return text or "0"


def _peptide(reference: Reference, case: CaseDefinition) -> str:
    """Build the ``Phospho (STY) Probabilities`` cell.

    The site-level lane never reads this column, but the importer requires it.
    The cell is the pinned sequence from six residues before to six after the
    site the supplied window belongs to, with the probability after the site.
    """

    if case.peptide_literal is not None:
        return case.peptide_literal
    if case.decoy_of is not None:
        site = Site(case.decoy_of, case.position)
        sequence = reference.sequences[case.decoy_of][::-1]
        if sequence[case.position - 1] != case.amino_acid:
            raise FixtureGenerationError(
                f"{case.case_id}: reversed {case.decoy_of} has no "
                f"{case.amino_acid} at position {case.position}"
            )
    else:
        selected = case.peptide_site
        if selected is None:
            first = case.windows[0] if case.windows else None
            if not isinstance(first, Site):
                raise FixtureGenerationError(f"{case.case_id}: no peptide source")
            selected = first
        site = selected
        sequence = reference.sequences[site.sequence_id]
    start = max(1, site.position - PEPTIDE_FLANK)
    end = min(len(sequence), site.position + PEPTIDE_FLANK)
    return (
        sequence[start - 1 : site.position]
        + f"({_probability_text(case.localization_prob)})"
        + sequence[site.position : end]
    )


def _intensities(row_index: int, zero_columns: Sequence[int]) -> list[str]:
    """Deterministic placeholder intensities with no scientific meaning."""

    values = []
    for column_index in range(len(INTENSITY_COLUMNS)):
        if column_index in zero_columns:
            values.append("0")
        else:
            values.append(
                str((row_index + 1) * 1_000_000 + (column_index + 1) * 10_000)
            )
    return values


def build_row(
    reference: Reference,
    case: CaseDefinition,
    row_index: int,
) -> dict[str, str]:
    group = case.group if case.group is not None else ((case.protein, case.position),)
    leading = case.leading_proteins
    if leading is None:
        leading = group[0][0] if group else case.protein
    windows = [_site_window(reference, source) for source in case.windows]
    row = {
        "Proteins": ";".join(accession for accession, _ in group),
        "Positions within proteins": ";".join(str(position) for _, position in group),
        "Leading proteins": leading,
        "Protein": case.protein,
        "Gene names": case.gene_names,
        "Localization prob": case.localization_prob,
        "Amino acid": case.amino_acid,
        "Sequence window": ";".join(windows),
        "Phospho (STY) Probabilities": _peptide(reference, case),
        "Reverse": "+" if case.reverse else "",
        "Potential contaminant": "+" if case.contaminant else "",
        "id": str(row_index),
        "Position": str(case.position),
    }
    row.update(
        zip(
            INTENSITY_COLUMNS,
            _intensities(row_index, case.zero_intensity_columns),
            strict=True,
        )
    )
    return row


def render_table(rows: Sequence[Mapping[str, str]]) -> bytes:
    """Render a table as a genuine export is encoded: UTF-8 with BOM, tabs, LF."""

    handle = io.StringIO(newline="")
    writer = csv.DictWriter(
        handle,
        fieldnames=list(TABLE_COLUMNS),
        delimiter="\t",
        lineterminator="\n",
        quoting=csv.QUOTE_NONE,
    )
    writer.writeheader()
    writer.writerows(rows)
    return UTF8_BOM + handle.getvalue().encode("utf-8")


# ---------------------------------------------------------------------------
# Reference and benchmark expectations
# ---------------------------------------------------------------------------


def _annotation_summary(
    reference: Reference,
    sequence_id: str,
    position: int,
) -> dict[str, Any] | None:
    rows = [
        row
        for row in reference.annotations.get((sequence_id, position), ())
        if row["comparable"] == "true"
    ]
    if not rows:
        return None
    evidence: list[str] = []
    for row in rows:
        if row["qualifying"] == "true":
            evidence.extend(row["qualifying_evidence"].split(";"))
    return {
        "sequence_id": sequence_id,
        "position": position,
        "annotation_count": len(rows),
        "modifications": sorted({row["modification"] for row in rows}),
        "qualifying": any(row["qualifying"] == "true" for row in rows),
        "qualifying_evidence": evidence,
    }


def _project(
    reference: Reference,
    isoform_id: str,
    position: int,
) -> dict[str, Any] | None:
    for (
        iso_start,
        iso_end,
        canonical_start,
        _,
        canonical_accession,
    ) in reference.projection.get(isoform_id, ()):
        if iso_start <= position <= iso_end:
            canonical_position = canonical_start + (position - iso_start)
            return {
                "canonical_accession": canonical_accession,
                "canonical_position": canonical_position,
                "canonical_residue": reference.sequences[canonical_accession][
                    canonical_position - 1
                ],
            }
    return None


def reference_expectation(reference: Reference, case: CaseDefinition) -> dict[str, Any]:
    if case.reverse or case.contaminant:
        return {
            "accession": case.protein,
            "accession_class": None,
            "sequence_id": None,
            "isoform_id": None,
            "sequence_length": None,
            "position": case.position,
            "position_in_sequence": None,
            "reference_residue": None,
            "reference_window": None,
            "near_terminus": None,
            "canonical_projection": None,
            "annotation": None,
        }
    cls = accession_class(reference, case.protein)
    expectation: dict[str, Any] = {
        "accession": case.protein,
        "accession_class": cls,
        "sequence_id": None,
        "isoform_id": None,
        "sequence_length": None,
        "position": case.position,
        "position_in_sequence": None,
        "reference_residue": None,
        "reference_window": None,
        "near_terminus": None,
        "canonical_projection": None,
        "annotation": None,
    }
    if cls not in EVALUABLE_CLASSES:
        return expectation
    sequence_id = reference.accession_rows[case.protein]["sequence_id"]
    sequence = reference.sequences[sequence_id]
    in_sequence = 1 <= case.position <= len(sequence)
    expectation.update(
        {
            "sequence_id": sequence_id,
            "isoform_id": case.protein if cls == "isoform" else None,
            "sequence_length": len(sequence),
            "position_in_sequence": in_sequence,
        }
    )
    if not in_sequence:
        return expectation
    expectation.update(
        {
            "reference_residue": sequence[case.position - 1],
            "reference_window": reference_window(sequence, case.position),
            "near_terminus": terminus(sequence, case.position),
        }
    )
    if cls == "isoform":
        own = _annotation_summary(reference, sequence_id, case.position)
        projected = _project(reference, sequence_id, case.position)
        expectation["canonical_projection"] = projected
        projected_annotation = (
            _annotation_summary(
                reference,
                projected["canonical_accession"],
                projected["canonical_position"],
            )
            if projected is not None
            else None
        )
        expectation["annotation"] = {
            "isoform_coordinates": own,
            "projected_canonical": projected_annotation,
        }
    else:
        expectation["annotation"] = {
            "canonical": _annotation_summary(reference, sequence_id, case.position)
        }
    return expectation


def benchmark_expectation(
    reference: Reference,
    case: CaseDefinition,
    expected_reference: Mapping[str, Any],
    windows: Sequence[str],
) -> dict[str, Any]:
    group = case.group if case.group is not None else ((case.protein, case.position),)
    distinct_positions = {position for _, position in group}
    if not group:
        composition = "unreadable"
    elif len(group) == 1:
        composition = "single_member"
    elif len(distinct_positions) == 1:
        composition = "shared_same_position"
    else:
        composition = "shared_differing_positions"
    shared_group = {
        "member_count": len(group),
        "positions_differ": len(distinct_positions) > 1,
        "window_count": len(windows),
        "composition": composition,
    }
    distinct_windows = list(dict.fromkeys(windows))
    cls = expected_reference["accession_class"]

    if case.reverse:
        mapping = ("not_evaluated", "reverse")
    elif case.contaminant:
        mapping = ("not_evaluated", "potential_contaminant")
    elif cls in AMBIGUOUS_CLASS_REASONS:
        mapping = ("ambiguous", AMBIGUOUS_CLASS_REASONS[cls])
    elif cls in UNRESOLVED_CLASS_REASONS:
        mapping = ("unresolved", UNRESOLVED_CLASS_REASONS[cls])
    elif len(distinct_windows) > 1:
        mapping = ("ambiguous", "multiple_sequence_windows")
    elif not expected_reference["position_in_sequence"]:
        mapping = ("sequence_disagreement", "position_out_of_bounds")
    elif expected_reference["reference_residue"] != case.amino_acid:
        mapping = ("sequence_disagreement", "residue_mismatch")
    else:
        mapping = ("sequence_agreement", None)

    if mapping[0] != "sequence_agreement":
        window = (
            "not_comparable",
            mapping[1]
            if mapping[1] == "multiple_sequence_windows"
            else "mapping_not_sequence_agreement",
        )
    elif not distinct_windows:
        window = ("not_comparable", "no_supplied_window")
    elif distinct_windows[0] == expected_reference["reference_window"]:
        window = ("window_agreement", None)
    else:
        window = ("window_disagreement", None)

    annotation_basis = None
    if mapping[0] != "sequence_agreement":
        annotation = ("not_comparable", "mapping_not_sequence_agreement")
    elif window[0] == "window_disagreement":
        annotation = ("not_comparable", "window_disagreement")
    else:
        details = expected_reference["annotation"]
        if cls == "isoform":
            own = details["isoform_coordinates"]
            projected = details["projected_canonical"]
            has_projection = expected_reference["canonical_projection"] is not None
            if own is not None and own["qualifying"]:
                annotation, annotation_basis = (
                    ("qualifying_annotation", None),
                    "isoform",
                )
            elif projected is not None and projected["qualifying"]:
                annotation = ("qualifying_annotation", None)
                annotation_basis = "projected_canonical"
            elif own is None and not has_projection:
                annotation = ("not_comparable", "isoform_site_without_projection")
            else:
                annotation_basis = (
                    "projected_canonical" if has_projection else "isoform"
                )
                annotation = (
                    "no_qualifying_annotation",
                    "non_qualifying_annotation_only"
                    if own is not None or projected is not None
                    else "no_annotation",
                )
        else:
            canonical = details["canonical"]
            annotation_basis = "canonical"
            if canonical is not None and canonical["qualifying"]:
                annotation = ("qualifying_annotation", None)
            else:
                annotation = (
                    "no_qualifying_annotation",
                    "no_annotation"
                    if canonical is None
                    else "non_qualifying_annotation_only",
                )

    reference_window_index = None
    if expected_reference["reference_window"] in windows:
        reference_window_index = (
            windows.index(expected_reference["reference_window"]) + 1
        )
    return {
        "mapping_outcome": mapping[0],
        "mapping_reason": mapping[1],
        "window_outcome": window[0],
        "window_reason": window[1],
        "annotation_outcome": annotation[0],
        "annotation_reason": annotation[1],
        "annotation_basis": annotation_basis,
        "sequence_consistent": (
            mapping[0] == "sequence_agreement" and window[0] != "window_disagreement"
        ),
        "shared_group": shared_group,
        "supplied_window_matching_reference": reference_window_index,
    }


# ---------------------------------------------------------------------------
# Workflow expectations
# ---------------------------------------------------------------------------


def fasta_stage_status(
    reference: Reference,
    case: CaseDefinition,
    supplied_window: str,
) -> str:
    """Apply the documented order of PhosPy's FASTA site-sequence checks.

    The FASTA stage looks the accession text up exactly, so only records of
    ``sequences.fasta`` count. Statuses are tested in the order of audit
    section 4: accession, bounds, residue, flanks, then the supplied window.
    """

    sequence = reference.sequences.get(case.protein)
    if sequence is None:
        return "accession_not_found"
    if case.position > len(sequence):
        return "site_out_of_bounds"
    if sequence[case.position - 1] != case.amino_acid:
        return "residue_mismatch"
    if not supplied_window and (
        case.position - WINDOW_FLANK < 1 or case.position + WINDOW_FLANK > len(sequence)
    ):
        return "insufficient_flanking_sequence"
    derived = reference_window(sequence, case.position)
    if supplied_window and supplied_window != derived:
        return "existing_sequence_conflict"
    return "resolved"


def _builder_accepts_window(case: CaseDefinition, window: str) -> str | None:
    """Return why the builder's documented window checks reject a window."""

    if not window:
        return "missing_site_sequence"
    if len(window) < 3 or not set(window) <= BUILDER_WINDOW_ALPHABET:
        return "site_sequence_invalid_characters"
    if window.isalpha() and len(window) % 2 == 1:
        if window[len(window) // 2] != case.amino_acid:
            return "window_centre_residue_mismatch"
    return None


def workflow_expectation(
    reference: Reference,
    case: CaseDefinition,
    row: Mapping[str, str],
) -> dict[str, Any]:
    site_token = f"{case.amino_acid}{case.position}"
    if STRICT_SITE_TOKEN.match(site_token) is None:
        raise FixtureGenerationError(f"{case.case_id}: site token {site_token!r}")
    window_cell = row["Sequence window"]
    expectation: dict[str, Any] = {
        "benchmark_exclusion": None,
        "importer_outcome": "retained",
        "candidate": {
            "row_id": row["id"],
            "protein_accession": case.protein,
            "site": site_token,
            "site_sequence": window_cell,
            "localisation_confidence": case.localization_prob,
        },
        "builder_outcome": {"without_fasta": "built", "with_fasta": "built"},
        "build_failure": None,
        "fasta_stage_status": None,
        "expected_output": None,
        "outcome_if_not_excluded": None,
    }
    if case.table_id == MAIN_TABLE_ID:
        if not case.gene_names and not (case.reverse or case.contaminant):
            expectation.update(
                {
                    "benchmark_exclusion": {
                        "stage": "before_import",
                        "reason": "blank_gene_name",
                    },
                    "importer_outcome": "not_passed",
                    "candidate": None,
                    "builder_outcome": {
                        "without_fasta": "not_passed",
                        "with_fasta": "not_passed",
                    },
                    "outcome_if_not_excluded": {
                        "stage": "import",
                        "outcome": "import_fails",
                        "reason": "blank_gene_name",
                    },
                }
            )
            return expectation
        removal = None
        if case.reverse:
            removal = "removed_reverse"
        elif case.contaminant:
            removal = "removed_contaminant"
        elif case.protein.startswith("REV__"):
            removal = "removed_reverse_prefix"
        elif case.protein.startswith("CON__"):
            removal = "removed_contaminant_prefix"
        if removal:
            expectation.update(
                {
                    "importer_outcome": removal,
                    "candidate": None,
                    "builder_outcome": {
                        "without_fasta": "not_passed",
                        "with_fasta": "not_passed",
                    },
                }
            )
            return expectation
        # (benchmark exclusion reason, why the build would fail without it)
        exclusion: tuple[str, str] | None = None
        if ";" in window_cell:
            exclusion = (
                "multiple_sequence_windows",
                "site_sequence_invalid_characters",
            )
        elif float(case.localization_prob) < LOCALISATION_THRESHOLD:
            exclusion = (
                "localisation_below_threshold",
                "localisation_below_threshold",
            )
        if exclusion is not None:
            expectation.update(
                {
                    "benchmark_exclusion": {
                        "stage": "before_build",
                        "reason": exclusion[0],
                    },
                    "builder_outcome": {
                        "without_fasta": "not_passed",
                        "with_fasta": "not_passed",
                    },
                    "outcome_if_not_excluded": {
                        "stage": "build",
                        "outcome": "build_fails",
                        "reason": exclusion[1],
                    },
                }
            )
            return expectation
        rejection = _builder_accepts_window(case, window_cell)
        if rejection is not None:
            raise FixtureGenerationError(
                f"{case.case_id}: a main-table row must pass the builder's window "
                f"checks, but {rejection}; move it to an isolated table"
            )
        expectation["fasta_stage_status"] = fasta_stage_status(
            reference, case, window_cell
        )
        expectation["expected_output"] = {
            "protein_accession": case.protein,
            "site": site_token,
            "site_sequence": window_cell,
            "site_sequence_origin": "supplied",
            "value_handling": "preserved",
        }
        return expectation

    table = _isolated_table(case.table_id)
    expectation["builder_outcome"] = {
        "without_fasta": table.without_fasta[0],
        "with_fasta": table.with_fasta[0],
    }
    status = fasta_stage_status(reference, case, window_cell)
    failures: dict[str, Any] = {}
    for label, (outcome, reason) in (
        ("without_fasta", table.without_fasta),
        ("with_fasta", table.with_fasta),
    ):
        if outcome != "build_fails":
            continue
        failures[label] = {"reason": reason}
        if reason == "site_sequence_unresolved":
            failures[label]["fasta_stage_status"] = status
    expectation["build_failure"] = failures or None
    if table.with_fasta[0] == "built":
        if status != "resolved":
            raise FixtureGenerationError(
                f"{case.case_id}: expected a resolved FASTA status, got {status}"
            )
        sequence = reference.sequences[case.protein]
        expectation["fasta_stage_status"] = status
        expectation["expected_output"] = {
            "protein_accession": case.protein,
            "site": site_token,
            "site_sequence": reference_window(sequence, case.position),
            "site_sequence_origin": (
                "supplied" if window_cell else "derived_by_phospy"
            ),
            "value_handling": "preserved" if window_cell else "derived",
            "applies_to": "with_fasta",
        }
    return expectation


def _isolated_table(table_id: str) -> IsolatedTable:
    for table in ISOLATED_TABLES:
        if table.table_id == table_id:
            return table
    raise FixtureGenerationError(f"unknown table {table_id}")


def _check_isolated_expectations(
    reference: Reference,
    table: IsolatedTable,
    cases: Sequence[CaseDefinition],
    rows: Sequence[Mapping[str, str]],
) -> None:
    """Confirm each isolated table fails, or builds, for the documented reason."""

    windows = [row["Sequence window"] for row in rows]
    rejections = [
        _builder_accepts_window(case, window)
        for case, window in zip(cases, windows, strict=True)
    ]
    statuses = [
        fasta_stage_status(reference, case, window)
        for case, window in zip(cases, windows, strict=True)
    ]
    keys = [(case.protein, case.amino_acid, case.position) for case in cases]
    observed_without: tuple[str, str | None]
    observed_with: tuple[str, str | None]
    if "window_centre_residue_mismatch" in rejections:
        observed_without = observed_with = (
            "build_fails",
            "window_centre_residue_mismatch",
        )
    elif len(set(keys)) < len(keys):
        observed_without = observed_with = ("build_fails", "duplicate_site_key")
    elif "missing_site_sequence" in rejections:
        observed_without = ("build_fails", "missing_site_sequence")
        observed_with = (
            ("built", None)
            if all(status == "resolved" for status in statuses)
            else ("build_fails", "site_sequence_unresolved")
        )
    else:
        observed_without = observed_with = ("built", None)
    if (observed_without, observed_with) != (table.without_fasta, table.with_fasta):
        raise FixtureGenerationError(
            f"{table.table_id}: declared outcome {table.without_fasta}, "
            f"{table.with_fasta} but the documented rules give {observed_without}, "
            f"{observed_with}"
        )


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------


def _case_payload(
    reference: Reference,
    case: CaseDefinition,
    row: Mapping[str, str],
) -> dict[str, Any]:
    windows = [window for window in row["Sequence window"].split(";") if window]
    group = case.group if case.group is not None else ((case.protein, case.position),)
    expected_reference = reference_expectation(reference, case)
    expected_benchmark = benchmark_expectation(
        reference, case, expected_reference, windows
    )
    derived = (
        expected_benchmark["mapping_outcome"],
        expected_benchmark["mapping_reason"],
    )
    if derived != case.intended_mapping:
        raise FixtureGenerationError(
            f"{case.case_id}: intended {case.intended_mapping} but the pinned "
            f"reference gives {derived}"
        )
    for accession, position in group:
        sequence = reference.sequences.get(accession)
        if sequence is None or accession == case.protein:
            continue
        if not (
            1 <= position <= len(sequence) and sequence[position - 1] == case.amino_acid
        ):
            raise FixtureGenerationError(
                f"{case.case_id}: group member {accession} has no "
                f"{case.amino_acid} at position {position}"
            )
    cross_checks = []
    if case.cross_check is not None:
        if case.cross_check.sequence_window != expected_reference["reference_window"]:
            raise FixtureGenerationError(
                f"{case.case_id}: the PXD063667 window differs from the reference"
            )
        cross_checks.append(
            {
                "source": "PXD063667 Phospho_STY_Sites.txt (doi:10.6019/PXD063667)",
                "row_id": case.cross_check.row_id,
                "protein": case.protein,
                "position": case.position,
                "sequence_window": case.cross_check.sequence_window,
                "check": (
                    "the window MaxQuant derived from its search database for the "
                    "same accession and position equals reference_window"
                ),
            }
        )
    return {
        "case_id": case.case_id,
        "title": case.title,
        "covers": list(case.covers),
        "table_id": case.table_id,
        "row_id": row["id"],
        "rationale": case.rationale,
        "input": {
            "protein": case.protein,
            "position": case.position,
            "amino_acid": case.amino_acid,
            "sequence_windows": windows,
            "proteins": [accession for accession, _ in group],
            "positions_within_proteins": [position for _, position in group],
            "leading_proteins": row["Leading proteins"],
            "gene_names": case.gene_names,
            "localization_prob": case.localization_prob,
            "reverse": case.reverse,
            "potential_contaminant": case.contaminant,
        },
        "reference_expectation": expected_reference,
        "benchmark_expectation": expected_benchmark,
        "workflow_expectation": workflow_expectation(reference, case, row),
        "cross_checks": cross_checks,
    }


def _table_counts(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    def count(predicate: Any) -> int:
        return sum(1 for case in cases if predicate(case["workflow_expectation"]))

    exclusion_reasons: dict[str, int] = {}
    for case in cases:
        exclusion = case["workflow_expectation"]["benchmark_exclusion"]
        if exclusion is not None:
            key = f"{exclusion['stage']}:{exclusion['reason']}"
            exclusion_reasons[key] = exclusion_reasons.get(key, 0) + 1
    statuses: dict[str, int] = {}
    for case in cases:
        status = case["workflow_expectation"]["fasta_stage_status"]
        built = case["workflow_expectation"]["builder_outcome"]["with_fasta"]
        if status is not None and built == "built":
            statuses[status] = statuses.get(status, 0) + 1
    excluded_before_import = count(
        lambda item: (
            item["benchmark_exclusion"] is not None
            and item["benchmark_exclusion"]["stage"] == "before_import"
        )
    )
    return {
        "counting_unit": "table row",
        "rows": len(cases),
        "excluded_before_import": excluded_before_import,
        "passed_to_importer": len(cases) - excluded_before_import,
        "removed_by_importer": {
            "reverse_prefix": count(
                lambda item: item["importer_outcome"] == "removed_reverse_prefix"
            ),
            "contaminant_prefix": count(
                lambda item: item["importer_outcome"] == "removed_contaminant_prefix"
            ),
            "reverse": count(
                lambda item: item["importer_outcome"] == "removed_reverse"
            ),
            "potential_contaminant": count(
                lambda item: item["importer_outcome"] == "removed_contaminant"
            ),
        },
        "importer_candidates": count(
            lambda item: item["importer_outcome"] == "retained"
        ),
        "excluded_before_build": count(
            lambda item: (
                item["benchmark_exclusion"] is not None
                and item["benchmark_exclusion"]["stage"] == "before_build"
            )
        ),
        "benchmark_exclusions_by_reason": dict(sorted(exclusion_reasons.items())),
        "passed_to_builder": count(
            lambda item: item["builder_outcome"]["with_fasta"] != "not_passed"
        ),
        "built_with_fasta": count(
            lambda item: item["builder_outcome"]["with_fasta"] == "built"
        ),
        "built_without_fasta": count(
            lambda item: item["builder_outcome"]["without_fasta"] == "built"
        ),
        "fasta_stage_status_of_built_rows": dict(sorted(statuses.items())),
    }


def _outcome_counts(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    counts: dict[str, dict[str, int]] = {
        "mapping_outcome": {},
        "window_outcome": {},
        "annotation_outcome": {},
    }
    for case in cases:
        for key, bucket in counts.items():
            value = case["benchmark_expectation"][key]
            bucket[value] = bucket.get(value, 0) + 1
    return {key: dict(sorted(bucket.items())) for key, bucket in counts.items()}


def build_fixture(reference: Reference) -> dict[str, Any]:
    """Return every generated file as bytes, keyed by relative path."""

    case_ids = [case.case_id for case in CASES]
    if len(set(case_ids)) != len(case_ids):
        raise FixtureGenerationError("case IDs must be unique")
    table_paths = {MAIN_TABLE_ID: MAIN_TABLE_PATH}
    table_paths.update(
        {table.table_id: table.relative_path for table in ISOLATED_TABLES}
    )
    rows_by_table: dict[str, list[dict[str, str]]] = {key: [] for key in table_paths}
    cases_by_table: dict[str, list[CaseDefinition]] = {key: [] for key in table_paths}
    payloads: list[dict[str, Any]] = []
    for case in CASES:
        if case.table_id not in table_paths:
            raise FixtureGenerationError(f"{case.case_id}: unknown table")
        table_rows = rows_by_table[case.table_id]
        row = build_row(reference, case, len(table_rows))
        table_rows.append(row)
        cases_by_table[case.table_id].append(case)
        payloads.append(_case_payload(reference, case, row))

    main_keys = [
        (case.protein, case.amino_acid, case.position)
        for case in cases_by_table[MAIN_TABLE_ID]
    ]
    if len(set(main_keys)) != len(main_keys):
        raise FixtureGenerationError("the main table repeats an accession and site")
    for table in ISOLATED_TABLES:
        _check_isolated_expectations(
            reference,
            table,
            cases_by_table[table.table_id],
            rows_by_table[table.table_id],
        )

    tables = []
    for table_id, relative_path in table_paths.items():
        table_cases = [case for case in payloads if case["table_id"] == table_id]
        retained = [
            case["input"]
            for case in table_cases
            if case["workflow_expectation"]["candidate"] is not None
        ]
        passed = [
            case["input"]
            for case in table_cases
            if case["workflow_expectation"]["importer_outcome"] != "not_passed"
        ]
        entry: dict[str, Any] = {
            "table_id": table_id,
            "relative_path": relative_path,
            "row_count": len(table_cases),
            "expected_importer_diagnostics": {
                "prefix_derived_rows": {
                    flag: sum(
                        not row[flag] and row["protein"].startswith(prefix)
                        for row in passed
                    )
                    for flag, prefix in (
                        ("reverse", "REV__"),
                        ("potential_contaminant", "CON__"),
                    )
                },
                "identity_source": "scalar_pair",
                "protein_group_rows": sum(len(row["proteins"]) > 1 for row in retained),
                "multi_window_rows": sum(
                    len(set(row["sequence_windows"])) > 1 for row in retained
                ),
                "multi_site_rows": 0,
                "peptide_evidence_rows": 0,
            },
        }
        if table_id == MAIN_TABLE_ID:
            entry["purpose"] = (
                "One table for a single import and build after the documented "
                "benchmark exclusions. Rows PhosPy carries through unchanged, "
                "including deliberate errors, stay in this table."
            )
            entry["run"] = "with_benchmark_exclusions"
            entry["expected_counts"] = _table_counts(table_cases)
        else:
            isolated = _isolated_table(table_id)
            entry["purpose"] = isolated.purpose
            entry["run"] = "alone_without_benchmark_exclusions"
            entry["expected_run_outcome"] = {
                "importer": "import_succeeds",
                "importer_candidates": len(table_cases),
                "builder_without_fasta": {
                    "outcome": isolated.without_fasta[0],
                    "reason": isolated.without_fasta[1],
                },
                "builder_with_fasta": {
                    "outcome": isolated.with_fasta[0],
                    "reason": isolated.with_fasta[1],
                },
            }
        tables.append(entry)

    manifest = reference.manifest
    expected = {
        "expected_results_schema_version": EXPECTED_SCHEMA_VERSION,
        "fixture_family": FIXTURE_FAMILY,
        "reference": {
            "manifest": f"{REFERENCE_DIRNAME}/reference_manifest.json",
            "reference_id": manifest["reference_id"],
            "database": manifest["source"]["database"],
            "release": manifest["source"]["release"],
            "organism": manifest["organism"],
        },
        "expected_value_authority": {
            "reference_expectation": (
                "derived from the pinned sequences and annotation tables in "
                "reference/ by standard-library code that does not import PhosPy"
            ),
            "benchmark_expectation": (
                "the classification rules of the audit note, section 6.4, applied "
                "to reference_expectation and the input row"
            ),
            "workflow_expectation": (
                "the importer and builder behaviour documented in the audit note, "
                "sections 4, 5 and 8, applied to the input row and the pinned "
                "sequences; not captured from a PhosPy run"
            ),
        },
        "conventions": {
            "window_width": 2 * WINDOW_FLANK + 1,
            "window_flank": WINDOW_FLANK,
            "terminal_padding": WINDOW_PAD,
            "positions": "one-based on the sequence named by sequence_id",
            "localisation_threshold": LOCALISATION_THRESHOLD,
            "comparison_population": (
                "rows that are neither reverse nor contaminant, read from the "
                "input table"
            ),
        },
        "vocabulary": VOCABULARY,
        "workflow_configuration": WORKFLOW_CONFIGURATION,
        "input_tables": tables,
        "expected_outcome_counts": _outcome_counts(
            [case for case in payloads if case["table_id"] == MAIN_TABLE_ID]
        ),
        "cases": payloads,
    }

    files: dict[str, bytes] = {
        relative_path: render_table(rows_by_table[table_id])
        for table_id, relative_path in table_paths.items()
    }
    files[EXPECTED_RESULTS_PATH] = _json_bytes(expected)
    files[PROVENANCE_PATH] = _provenance_text(reference).encode("utf-8")
    return files


def _provenance_text(reference: Reference) -> str:
    source = reference.manifest["source"]
    organism = reference.manifest["organism"]
    return "\n".join(
        (
            "# UniProtKB phosphosite mapping fixture provenance",
            "",
            "This directory is a manifest-governed test fixture family. It is not",
            "runtime reference data and is not packaged with PhosPy.",
            "",
            "## Reference subset",
            "",
            f"- Source: {source['database']} release {source['release']}, dated",
            f"  {source['release_date']}.",
            f"- Organism: {organism['scientific_name']}, NCBI taxon",
            f"  {organism['taxonomy_id']}.",
            f"- Content: {reference.manifest['scope']['entry_count']} entries under",
            "  `reference/`, listed in `reference/selection.json`.",
            f"- Attribution: {source['attribution']}.",
            f"- Licence: {source['licence']['name']},",
            f"  {source['licence']['url']}.",
            "- Changes: sequence records are copied unchanged. Accession classes,",
            "  annotation rows and projection segments are tables derived by",
            "  `scripts/active/prepare_uniprot_phosphosite_reference.py`.",
            "",
            "## Input tables",
            "",
            "The rows under `inputs/` are constructed for this fixture in the column",
            "layout of a genuine MaxQuant `Phospho (STY)Sites.txt`. Intensities are",
            "placeholders with no scientific meaning. Windows and peptides come from",
            "the pinned sequences except for the synthetic window and peptide of the",
            "unflagged reverse row shaped after PXD066687 row 7035. Three kinds of",
            "value come from PRIDE project",
            "PXD063667 (doi:10.6019/PXD063667, CC0): the contaminant row, the window",
            "of the TrEMBL accession, and the localisation probability of the seven",
            "rows whose site also occurs in that project. The cross-check windows",
            "quoted in `expected/expected_results.json` are from the same project.",
            "",
            "## Expected results",
            "",
            "`expected/expected_results.json` is written by",
            f"`{GENERATOR_LABEL}`.",
            "No value in it is produced by PhosPy.",
            "",
            "## Guide",
            "",
            "Staging, verification and the case table are described in",
            "`benchmarks/uniprot_phosphosite_mapping/reference-and-fixture.md`.",
            "",
        )
    )


def _json_bytes(payload: Mapping[str, Any]) -> bytes:
    return (json.dumps(payload, indent=2) + "\n").encode("utf-8")


def _sha256(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


FILE_ROLES: Mapping[str, str] = {
    PROVENANCE_PATH: "provenance and attribution",
    EXPECTED_RESULTS_PATH: "expected results for every case",
    MAIN_TABLE_PATH: "main input table",
    f"{REFERENCE_DIRNAME}/reference_manifest.json": "reference subset manifest",
    f"{REFERENCE_DIRNAME}/selection.json": "reference subset selection",
    f"{REFERENCE_DIRNAME}/sequences.fasta": "pinned canonical and isoform sequences",
    f"{REFERENCE_DIRNAME}/accessions.tsv": "accession classes",
    f"{REFERENCE_DIRNAME}/phospho_annotations.tsv": "phospho annotations and evidence",
    f"{REFERENCE_DIRNAME}/isoform_projection.tsv": "isoform to canonical projection",
}


def build_manifest(
    *,
    files: Mapping[str, bytes],
    reference: Reference,
    timestamp: str,
    outdir_label: str,
) -> dict[str, Any]:
    source = reference.manifest["source"]
    entries = []
    for relative_path in sorted(files):
        entries.append(
            {
                "relative_path": relative_path,
                "role": FILE_ROLES.get(relative_path, "isolated input table"),
                "sha256": _sha256(files[relative_path]),
            }
        )
    return {
        "manifest_schema_version": "fixture-manifest-v1",
        "fixture_family": FIXTURE_FAMILY,
        "classification": "regression",
        "evidence_category": "regression",
        "generator": GENERATOR_LABEL,
        "generator_sha256": _sha256(Path(__file__).resolve().read_bytes()),
        "command": f"python {GENERATOR_LABEL} --outdir {outdir_label}",
        "seed": None,
        "generation_timestamp_utc": timestamp,
        "source_policy": (
            "constructed MaxQuant-layout input rows on real sequences; reference "
            "expectations derived from a pinned UniProtKB/Swiss-Prot release by "
            "standard-library code independent of PhosPy; workflow expectations "
            "restate documented PhosPy behaviour; not external parity"
        ),
        "byte_policy": BYTE_POLICY,
        "encoding_note": (
            "input tables under inputs/ start with a UTF-8 byte-order mark, as "
            "genuine MaxQuant exports do"
        ),
        "software_versions": {"python": "runtime-independent"},
        "notes": (
            "Frozen fixture for the UniProtKB phosphosite mapping benchmark. It "
            "checks site identity and sequence context only. It says nothing "
            "about localisation confidence, quantification or whether a site is "
            "phosphorylated."
        ),
        "reference": {
            "reference_id": reference.manifest["reference_id"],
            "database": source["database"],
            "release": source["release"],
            "release_date": source["release_date"],
            "organism": reference.manifest["organism"],
            "manifest": f"{REFERENCE_DIRNAME}/reference_manifest.json",
            "generator": reference.manifest["generator"],
        },
        "redistribution_metadata": {
            "reference_subset": {
                "licence": source["licence"]["name"],
                "licence_url": source["licence"]["url"],
                "attribution": source["attribution"],
                "scope": "the files under reference/ listed in this manifest",
            },
            "dataset_literals": {
                "source": "PRIDE project PXD063667, doi:10.6019/PXD063667",
                "licence": "Creative Commons Public Domain (CC0)",
                "scope": (
                    "one contaminant row, one TrEMBL accession with its window, "
                    "seven localisation probabilities, and the cross-check "
                    "windows quoted in the expected results"
                ),
            },
        },
        "files": entries,
    }


def generate(outdir: Path, reference_dir: Path, timestamp: str, label: str) -> None:
    reference = load_reference(reference_dir)
    files = build_fixture(reference)
    for name in REFERENCE_FILES:
        files[f"{REFERENCE_DIRNAME}/{name}"] = (reference_dir / name).read_bytes()
    manifest = build_manifest(
        files=files,
        reference=reference,
        timestamp=timestamp,
        outdir_label=label,
    )
    files["MANIFEST.json"] = _json_bytes(manifest)
    for relative_path, payload in files.items():
        path = outdir / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)


def _repository_label(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return path.as_posix()


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Regenerate the frozen UniProtKB phosphosite mapping fixture from the "
            "committed reference subset."
        )
    )
    parser.add_argument(
        "--outdir",
        default=str(DEFAULT_OUTPUT_DIR),
        help="Directory where the fixture family is written.",
    )
    parser.add_argument(
        "--reference-dir",
        default=None,
        help=(
            "Prepared reference subset to read. Defaults to the committed "
            "tests/fixtures/uniprot_phosphosite_mapping/reference."
        ),
    )
    parser.add_argument(
        "--timestamp",
        default=DEFAULT_TIMESTAMP,
        help="Reproducible generation timestamp recorded in the manifest.",
    )
    parser.add_argument(
        "--manifest-outdir-label",
        default=None,
        help=argparse.SUPPRESS,
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    outdir = Path(args.outdir)
    reference_dir = (
        Path(args.reference_dir)
        if args.reference_dir
        else DEFAULT_OUTPUT_DIR / REFERENCE_DIRNAME
    )
    label = args.manifest_outdir_label or _repository_label(outdir)
    generate(outdir, reference_dir, args.timestamp, label)
    print(f"fixture_family={FIXTURE_FAMILY}")
    print(f"cases={len(CASES)}")
    print(f"outdir={outdir.as_posix()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
