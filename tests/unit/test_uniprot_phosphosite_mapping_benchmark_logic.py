"""Unit tests for the UniProtKB phosphosite mapping benchmark's own logic.

A small synthetic reference directory stands in for the pinned reference, so
these tests reach the classes and edge cases the frozen fixture does not hold.
They test benchmark code. They are not evidence about UniProtKB or about a
real dataset.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import pytest

from benchmarks.measure_uniprot_phosphosite_mapping import main as benchmark_main
from benchmarks.uniprot_phosphosite_mapping.comparison import (
    SiteComparison,
    SiteObservation,
    compare_site,
    expected_fasta_stage_status,
    reference_window,
    terminus_proximity,
)
from benchmarks.uniprot_phosphosite_mapping.reference import (
    PinnedReference,
    PinnedReferenceError,
    ReferenceScopeError,
    WindowConvention,
    load_reference,
)
from benchmarks.uniprot_phosphosite_mapping.report import (
    ROWS_INCLUDED,
    ROWS_OMITTED,
    assemble_report,
    per_row_table,
)
from benchmarks.uniprot_phosphosite_mapping.staged_table import (
    PXD063667_INTENSITY_COLUMNS,
    BenchmarkInputError,
    GroupComposition,
    parse_staged_rows,
    read_staged_table,
)
from benchmarks.uniprot_phosphosite_mapping.summaries import (
    ratio,
    summarise_population,
)
from benchmarks.uniprot_phosphosite_mapping.table_run import (
    ROUTE_PAIR,
    ROUTE_POSITION,
    _built_group_composition,
    _discordant_rows,
    reconstruct_lineage,
    run_table,
)
from benchmarks.uniprot_phosphosite_mapping.workflow import (
    REASON_UNCLASSIFIED,
    STAGE_BUILD,
    BuildObservation,
    classify_failure,
)
from phospy.api import PhosPyInputError

CONVENTION = WindowConvention(flank=15, width=31, padding="_")
_FILLER = "ACDEFGHIKLMNPQRVW"


def _sequence(length: int, residues: dict[int, str]) -> str:
    """A sequence without S, T or Y except at the given one-based positions."""

    letters = list((_FILLER * 8)[:length])
    for position, residue in residues.items():
        letters[position - 1] = residue
    return "".join(letters)


CANONICAL = _sequence(60, {5: "S", 20: "S", 25: "T", 30: "T", 40: "Y", 58: "S"})
# Residues 11 to 15 of the canonical sequence are missing.
ISOFORM_2 = CANONICAL[:10] + CANONICAL[15:]
# Residues 1 to 10 are replaced by twelve residues the canonical form lacks.
ISOFORM_6 = "MKSWWWWWWWWW" + CANONICAL[10:]
SHORT = _sequence(20, {10: "S"})

SEQUENCES = {
    "P00001": CANONICAL,
    "P00002": SHORT,
    "P00001-2": ISOFORM_2,
    "P00001-6": ISOFORM_6,
}
ACCESSION_ROWS = (
    ("A00001", "secondary", "P00001", "", ""),
    ("A00002", "ambiguous_secondary", "P00001;P00002", "", ""),
    ("P00001", "canonical", "P00001", "P00001", "60"),
    ("P00001-1", "displayed_isoform", "P00001", "P00001", "60"),
    ("P00001-2", "isoform", "P00001", "P00001-2", "55"),
    ("P00001-3", "missing_isoform", "P00001", "", ""),
    ("P00001-4", "secondary_isoform", "P00001", "", ""),
    ("P00001-5", "ambiguous_secondary_isoform", "P00001", "", ""),
    ("P00001-6", "isoform", "P00001", "P00001-6", "62"),
    ("P00002", "canonical", "P00002", "P00002", "20"),
)
# sequence_id, basis, position, modification, residue on the sequence,
# comparable, qualifying, qualifying evidence
ANNOTATION_ROWS = (
    (
        "P00001",
        "canonical",
        20,
        "Phosphoserine",
        "S",
        True,
        True,
        "ECO:0007744|PubMed:1",
    ),
    ("P00001", "canonical", 20, "Phosphoserine", "S", True, False, ""),
    ("P00001", "canonical", 30, "Phosphothreonine", "T", True, False, ""),
    # Annotated as phosphoserine where the pinned sequence has threonine.
    (
        "P00001",
        "canonical",
        25,
        "Phosphoserine",
        "T",
        False,
        True,
        "ECO:0000269|PubMed:2",
    ),
    (
        "P00001-2",
        "isoform",
        25,
        "Phosphothreonine",
        "T",
        True,
        True,
        "ECO:0000269|PubMed:3",
    ),
)
PROJECTION_ROWS = (
    ("P00001-2", "P00001", 1, 10, 1, 10),
    ("P00001-2", "P00001", 11, 55, 16, 60),
    ("P00001-6", "P00001", 13, 62, 11, 60),
)


def _write_reference(
    directory: Path,
    *,
    scope: dict[str, Any] | None = None,
    taxonomy_id: int = 9606,
) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    fasta = "".join(
        f">sp|{accession}|TEST_HUMAN Test OS=Homo sapiens OX=9606 GN=TST\n{sequence}\n"
        for accession, sequence in SEQUENCES.items()
    )
    accessions = (
        "accession\taccession_class\tentry_accessions\tentry_names\tsequence_id\t"
        "sequence_length\tisoform_sequence_source\tisoform_projection\t"
        "primary_isoform_ids\n"
    ) + "".join(
        f"{accession}\t{accession_class}\t{entries}\tTEST_HUMAN\t{sequence_id}\t"
        f"{length}\t\t\t\n"
        for accession, accession_class, entries, sequence_id, length in ACCESSION_ROWS
    )
    annotations = (
        "entry_accession\tsequence_id\tcoordinate_basis\tposition\tmodification\t"
        "annotated_residue\tsequence_residue\tcomparable\tqualifying\t"
        "qualifying_evidence\tother_evidence\tnote\n"
    ) + "".join(
        f"P00001\t{sequence_id}\t{basis}\t{position}\t{modification}\t"
        f"{modification[7].upper()}\t{residue}\t{str(comparable).lower()}\t"
        f"{str(qualifying).lower()}\t{evidence}\t\t{modification}\n"
        for (
            sequence_id,
            basis,
            position,
            modification,
            residue,
            comparable,
            qualifying,
            evidence,
        ) in ANNOTATION_ROWS
    )
    projections = (
        "isoform_id\tcanonical_accession\tisoform_start\tisoform_end\t"
        "canonical_start\tcanonical_end\n"
    ) + "".join("\t".join(str(cell) for cell in row) + "\n" for row in PROJECTION_ROWS)

    files = []
    for name, text in (
        ("sequences.fasta", fasta),
        ("accessions.tsv", accessions),
        ("phospho_annotations.tsv", annotations),
        ("isoform_projection.tsv", projections),
    ):
        data = text.encode("utf-8")
        (directory / name).write_bytes(data)
        files.append(
            {
                "relative_path": name,
                "sha256": hashlib.sha256(data).hexdigest(),
                "size_bytes": len(data),
                "record_count": text.count("\n") - 1,
            }
        )
    manifest = {
        "manifest_schema_version": "uniprot-phosphosite-reference-v1",
        "reference_id": "synthetic-benchmark-unit-test-reference",
        "scope": scope
        or {"kind": "organism", "description": "synthetic", "entry_count": 2},
        "organism": {"scientific_name": "Homo sapiens", "taxonomy_id": taxonomy_id},
        "source": {
            "database": "synthetic",
            "release": "none",
            "release_date": "none",
            "licence": {"name": "not applicable"},
            "attribution": "synthetic test data",
        },
        "conventions": {
            "sequence_window": {"width": 31, "flank": 15, "terminal_padding": "_"}
        },
        "files": files,
    }
    (directory / "reference_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    return directory


@pytest.fixture(scope="module")
def reference(tmp_path_factory: pytest.TempPathFactory) -> PinnedReference:
    return load_reference(_write_reference(tmp_path_factory.mktemp("reference")))


def _site(
    reference: PinnedReference,
    accession: str,
    residue: str,
    position: int,
    *,
    windows: tuple[str, ...] | None = None,
) -> SiteComparison:
    """Compare a site that supplies the correct window unless told otherwise."""

    if windows is None:
        record = reference.accessions.get(accession)
        if record is not None and record.sequence_id is not None:
            sequence = reference.sequences[record.sequence_id]
            windows = (reference_window(sequence, position, reference.window),)
        else:
            windows = ("A" * 31,)
    return compare_site(
        reference,
        SiteObservation(
            accession=accession, residue=residue, position=position, windows=windows
        ),
    )


def _summary(comparisons: list[SiteComparison]) -> dict[str, Any]:
    return summarise_population(
        population="test",
        description="test population",
        values_read_from="test",
        counting_unit="row",
        comparisons=comparisons,
    )


def test_window_is_padded_beyond_either_terminus() -> None:
    sequence = "MASACDEFGHIKLMNPQRVW"

    window = reference_window(sequence, 3, CONVENTION)

    assert window == "_" * 13 + sequence[:18]
    assert len(window) == 31
    assert window[15] == "S"
    assert reference_window(sequence, 20, CONVENTION) == sequence[4:] + "_" * 15
    # A protein shorter than the window is padded on both sides.
    assert reference_window(sequence, 10, CONVENTION) == "_" * 6 + sequence + "_" * 5


@pytest.mark.parametrize(
    ("length", "position", "expected"),
    (
        (100, 15, "n_terminal"),
        (100, 16, None),
        (100, 85, None),
        (100, 86, "c_terminal"),
        (20, 3, "n_terminal"),
        (20, 10, "both"),
    ),
)
def test_terminus_proximity_counts_residues_on_each_side(
    length: int, position: int, expected: str | None
) -> None:
    assert terminus_proximity(length, position, 15) == expected


@pytest.mark.parametrize(
    ("accession", "accession_class", "outcome", "reason"),
    (
        ("A00001", "secondary", "unresolved", "secondary_accession"),
        (
            "A00002",
            "ambiguous_secondary",
            "ambiguous",
            "ambiguous_secondary_accession",
        ),
        ("P00001-3", "missing_isoform", "unresolved", "missing_isoform_sequence"),
        ("P00001-4", "secondary_isoform", "unresolved", "secondary_isoform"),
        (
            "P00001-5",
            "ambiguous_secondary_isoform",
            "ambiguous",
            "ambiguous_secondary_isoform",
        ),
        ("P00001-9", "undeclared_isoform", "unresolved", "undeclared_isoform"),
        (
            "A0A000TREMBL",
            "not_in_reference",
            "unresolved",
            "accession_not_in_reference",
        ),
        ("A00001-2", "not_in_reference", "unresolved", "accession_not_in_reference"),
    ),
)
def test_unevaluable_accession_classes_are_never_disagreement(
    reference: PinnedReference,
    accession: str,
    accession_class: str,
    outcome: str,
    reason: str,
) -> None:
    comparison = _site(reference, accession, "S", 20)

    assert comparison.reference["accession_class"] == accession_class
    assert comparison.reference["sequence_id"] is None
    assert comparison.reference["annotation"] is None
    assert comparison.benchmark["mapping_outcome"] == outcome
    assert comparison.benchmark["mapping_reason"] == reason
    assert comparison.benchmark["window_outcome"] == "not_comparable"
    assert comparison.benchmark["annotation_outcome"] == "not_comparable"
    assert comparison.benchmark["sequence_consistent"] is False


def test_displayed_isoform_is_evaluated_on_the_canonical_sequence(
    reference: PinnedReference,
) -> None:
    comparison = _site(reference, "P00001-1", "S", 20)

    assert comparison.reference["accession_class"] == "displayed_isoform"
    assert comparison.reference["sequence_id"] == "P00001"
    assert comparison.reference["isoform_id"] is None
    assert comparison.benchmark["mapping_outcome"] == "sequence_agreement"
    assert comparison.benchmark["annotation_basis"] == "canonical"
    assert comparison.benchmark["annotation_outcome"] == "qualifying_annotation"


def test_subset_reference_stops_on_an_unknown_accession_it_does_not_declare_absent(
    tmp_path: Path,
) -> None:
    subset = load_reference(
        _write_reference(
            tmp_path / "subset",
            scope={
                "kind": "entry_subset",
                "entry_count": 2,
                "declared_absent_accessions": [
                    {
                        "accession": "A0A000TREMBL",
                        "absent_from_organism_reference": True,
                    },
                    {"accession": "P00001-9", "absent_from_organism_reference": True},
                ],
            },
        )
    )

    assert subset.classify("A0A000TREMBL") == "not_in_reference"
    assert subset.classify("P00001-9") == "undeclared_isoform"
    with pytest.raises(ReferenceScopeError, match="Q99999"):
        subset.classify("Q99999")
    with pytest.raises(ReferenceScopeError, match="Q99999"):
        _site(subset, "Q99999", "S", 20, windows=("A" * 31, "C" * 31))
    with pytest.raises(ReferenceScopeError, match="P00001-8"):
        _site(subset, "P00001-8", "S", 20)


def test_missing_annotation_and_missing_reference_entry_have_different_denominators(
    reference: PinnedReference,
) -> None:
    annotated = _site(reference, "P00001", "S", 20)
    unannotated = _site(reference, "P00001", "Y", 40)
    non_qualifying_only = _site(reference, "P00001", "T", 30)
    no_reference_entry = _site(reference, "A0A000TREMBL", "S", 20)
    no_isoform_sequence = _site(reference, "P00001-3", "S", 20)
    isoform_without_projection = _site(reference, "P00001-6", "S", 3)

    # A missing annotation on a sequence-consistent site: status unknown, and
    # the site stays in the coverage denominator.
    assert unannotated.benchmark["sequence_consistent"] is True
    assert unannotated.benchmark["annotation_outcome"] == "no_qualifying_annotation"
    assert unannotated.benchmark["annotation_reason"] == "no_annotation"
    assert non_qualifying_only.benchmark["annotation_reason"] == (
        "non_qualifying_annotation_only"
    )
    # Insufficient reference information: unevaluable, outside the denominator
    # and never a disagreement.
    for comparison in (no_reference_entry, no_isoform_sequence):
        assert comparison.benchmark["mapping_outcome"] == "unresolved"
        assert comparison.benchmark["annotation_outcome"] == "not_comparable"
        assert comparison.benchmark["annotation_reason"] == (
            "mapping_not_sequence_agreement"
        )
    # Sequence-consistent, but neither coordinate system reaches the
    # annotation set: outside the denominator as well.
    assert isoform_without_projection.benchmark["sequence_consistent"] is True
    assert isoform_without_projection.benchmark["annotation_outcome"] == (
        "not_comparable"
    )
    assert isoform_without_projection.benchmark["annotation_reason"] == (
        "isoform_site_without_projection"
    )

    summary = _summary(
        [
            annotated,
            unannotated,
            non_qualifying_only,
            no_reference_entry,
            no_isoform_sequence,
            isoform_without_projection,
        ]
    )
    coverage = summary["annotation"]["coverage"]
    assert (coverage["numerator"], coverage["denominator"]) == (1, 3)
    assert coverage["without_qualifying_annotation"] == 2
    assert coverage["phosphorylation_status_without_qualifying_annotation"] == (
        "unknown in the reference"
    )
    assert summary["annotation"]["not_comparable_rows"] == 3
    assert summary["annotation"]["not_comparable_reasons"] == {
        "isoform_site_without_projection": 1,
        "mapping_not_sequence_agreement": 2,
    }
    mapping = summary["mapping"]
    assert mapping["evaluable_rows"] == 4
    assert mapping["unevaluable_rows"] == 2
    assert mapping["counts"]["sequence_disagreement"] == 0
    assert mapping["exact_sequence_agreement"]["denominator"] == 4


def test_annotation_status_takes_no_part_in_sequence_or_window_agreement(
    reference: PinnedReference,
) -> None:
    annotated = _site(reference, "P00001", "S", 20).benchmark
    unannotated = _site(reference, "P00001", "S", 58).benchmark

    assert annotated["annotation_outcome"] != unannotated["annotation_outcome"]
    for key in (
        "mapping_outcome",
        "mapping_reason",
        "window_outcome",
        "sequence_consistent",
    ):
        assert annotated[key] == unannotated[key]


def test_empty_denominators_are_reported_as_unavailable(
    reference: PinnedReference,
) -> None:
    summary = _summary([_site(reference, "A0A000TREMBL", "S", 20)])

    for block in (
        summary["mapping"]["exact_sequence_agreement"],
        summary["mapping"]["sequence_disagreement"],
        summary["window"]["exact_window_agreement"],
        summary["annotation"]["coverage"],
    ):
        assert block["denominator"] == 0
        assert block["fraction"] is None
        assert block["status"] == "unavailable"
    assert ratio(0, 0)["status"] == "unavailable"
    assert ratio(1, 4) == {
        "numerator": 1,
        "denominator": 4,
        "fraction": 0.25,
        "status": "available",
    }
    assert _summary([])["annotation"]["coverage"]["status"] == "unavailable"


def test_several_annotations_at_one_position_are_one_site(
    reference: PinnedReference,
) -> None:
    found = _site(reference, "P00001", "S", 20).reference["annotation"]["canonical"]

    assert found["annotation_count"] == 2
    assert found["modifications"] == ["Phosphoserine"]
    assert found["qualifying"] is True
    assert found["qualifying_evidence"] == ["ECO:0007744|PubMed:1"]


def test_annotation_of_a_residue_the_sequence_lacks_is_not_used(
    reference: PinnedReference,
) -> None:
    comparison = _site(reference, "P00001", "T", 25)

    assert comparison.benchmark["mapping_outcome"] == "sequence_agreement"
    assert comparison.reference["annotation"] == {"canonical": None}
    assert comparison.benchmark["annotation_outcome"] == "no_qualifying_annotation"
    assert comparison.benchmark["annotation_reason"] == "no_annotation"


def test_isoform_site_uses_its_own_coordinates_then_the_projection(
    reference: PinnedReference,
) -> None:
    own = _site(reference, "P00001-2", "T", 25)
    projected = _site(reference, "P00001-2", "S", 15)
    projected_unannotated = _site(reference, "P00001-2", "Y", 35)

    assert own.reference["canonical_projection"] == {
        "canonical_accession": "P00001",
        "canonical_position": 30,
        "canonical_residue": "T",
    }
    assert own.benchmark["annotation_outcome"] == "qualifying_annotation"
    assert own.benchmark["annotation_basis"] == "isoform"
    assert projected.reference["annotation"]["isoform_coordinates"] is None
    assert projected.reference["annotation"]["projected_canonical"]["position"] == 20
    assert projected.benchmark["annotation_outcome"] == "qualifying_annotation"
    assert projected.benchmark["annotation_basis"] == "projected_canonical"
    assert projected_unannotated.benchmark["annotation_outcome"] == (
        "no_qualifying_annotation"
    )
    assert projected_unannotated.benchmark["annotation_basis"] == "projected_canonical"
    assert projected_unannotated.benchmark["annotation_reason"] == "no_annotation"


def test_isoform_position_equal_to_a_canonical_number_is_not_projected(
    reference: PinnedReference,
) -> None:
    # Position 3 of isoform 6 lies in replaced sequence. Canonical position 3
    # exists, but equal numbers are not evidence.
    comparison = _site(reference, "P00001-6", "S", 3)

    assert comparison.reference["canonical_projection"] is None
    assert comparison.reference["annotation"] == {
        "isoform_coordinates": None,
        "projected_canonical": None,
    }


def test_disagreement_reasons_and_window_disagreement(
    reference: PinnedReference,
) -> None:
    wrong_residue = _site(reference, "P00001", "T", 20)
    out_of_bounds = _site(reference, "P00001", "S", 61)
    shifted = _site(
        reference,
        "P00001",
        "S",
        20,
        windows=(reference_window(CANONICAL, 21, CONVENTION),),
    )

    assert wrong_residue.benchmark["mapping_reason"] == "residue_mismatch"
    assert wrong_residue.benchmark["supplied_window_matching_reference"] == 1
    assert out_of_bounds.benchmark["mapping_reason"] == "position_out_of_bounds"
    assert out_of_bounds.reference["position_in_sequence"] is False
    assert out_of_bounds.reference["reference_window"] is None
    assert shifted.benchmark["mapping_outcome"] == "sequence_agreement"
    assert shifted.benchmark["window_outcome"] == "window_disagreement"
    assert shifted.benchmark["sequence_consistent"] is False
    # The position carries a qualifying annotation, but a site whose window
    # disagrees is not sequence-consistent and stays out of coverage.
    assert shifted.reference["annotation"]["canonical"]["qualifying"] is True
    assert shifted.benchmark["annotation_outcome"] == "not_comparable"
    assert shifted.benchmark["annotation_reason"] == "window_disagreement"


def test_several_windows_are_ambiguous_and_the_matching_one_is_recorded(
    reference: PinnedReference,
) -> None:
    correct = reference_window(CANONICAL, 20, CONVENTION)
    comparison = _site(reference, "P00001", "S", 20, windows=("W" * 31, correct))
    repeated = _site(reference, "P00001", "S", 20, windows=(correct, correct))
    blank = _site(reference, "P00001", "S", 20, windows=())

    assert comparison.benchmark["mapping_outcome"] == "ambiguous"
    assert comparison.benchmark["mapping_reason"] == "multiple_sequence_windows"
    assert comparison.reference["accession_class"] == "canonical"
    assert comparison.benchmark["window_reason"] == "multiple_sequence_windows"
    assert comparison.benchmark["supplied_window_matching_reference"] == 2
    assert comparison.benchmark["annotation_outcome"] == "not_comparable"
    assert repeated.benchmark["window_outcome"] == "window_agreement"
    assert blank.benchmark["mapping_outcome"] == "sequence_agreement"
    assert blank.benchmark["window_reason"] == "no_supplied_window"
    assert blank.benchmark["sequence_consistent"] is True


def test_absent_accession_with_multiple_distinct_windows_is_ambiguous(
    reference: PinnedReference,
) -> None:
    multiple = _site(
        reference,
        "A0A000TREMBL",
        "S",
        20,
        windows=("A" * 31, "C" * 31),
    )
    single = _site(reference, "A0A000TREMBL", "S", 20, windows=("A" * 31,))
    repeated = _site(
        reference,
        "A0A000TREMBL",
        "S",
        20,
        windows=("A" * 31, "A" * 31),
    )
    known_agreement = _site(reference, "P00001", "S", 20)

    assert multiple.reference["accession_class"] == "not_in_reference"
    assert multiple.benchmark["mapping_outcome"] == "ambiguous"
    assert multiple.benchmark["mapping_reason"] == "multiple_sequence_windows"
    assert multiple.benchmark["window_outcome"] == "not_comparable"
    assert multiple.benchmark["window_reason"] == "multiple_sequence_windows"
    assert multiple.benchmark["annotation_outcome"] == "not_comparable"
    for comparison in (single, repeated):
        assert comparison.reference["accession_class"] == "not_in_reference"
        assert comparison.benchmark["mapping_outcome"] == "unresolved"
        assert comparison.benchmark["mapping_reason"] == "accession_not_in_reference"

    summary = _summary([multiple, single, known_agreement])
    assert summary["mapping"]["accession_classes"] == {
        "canonical": 1,
        "not_in_reference": 2,
    }
    assert summary["mapping"]["evaluable_rows"] == 1
    assert summary["window"]["exact_window_agreement"]["denominator"] == 1
    assert summary["annotation"]["coverage"]["denominator"] == 1


def test_window_agreement_is_reported_by_terminus_proximity(
    reference: PinnedReference,
) -> None:
    summary = _summary(
        [
            _site(reference, "P00001", "S", 20),
            _site(reference, "P00001", "S", 5),
            _site(reference, "P00001", "S", 58),
            _site(reference, "P00002", "S", 10),
            _site(reference, "P00001", "S", 20, windows=()),
        ]
    )

    window = summary["window"]
    assert window["exact_window_agreement"]["numerator"] == 4
    assert window["exact_window_agreement"]["denominator"] == 4
    assert window["not_comparable_reasons"] == {"no_supplied_window": 1}
    assert set(window["by_terminus_proximity"]) == {
        "both",
        "c_terminal",
        "interior",
        "n_terminal",
    }


def test_expected_fasta_stage_status_follows_the_order_of_the_stage(
    reference: PinnedReference,
) -> None:
    window = CANONICAL[4:35]

    def status(
        accession: str, residue: str, position: int, supplied: str | None
    ) -> str:
        return expected_fasta_stage_status(
            reference,
            accession=accession,
            residue=residue,
            position=position,
            supplied_window=supplied,
        )

    assert status("P00001-1", "S", 20, window) == "accession_not_found"
    assert status("P00001", "S", 61, window) == "site_out_of_bounds"
    assert status("P00001", "T", 20, window) == "residue_mismatch"
    assert status("P00001", "S", 5, None) == "insufficient_flanking_sequence"
    assert status("P00001", "S", 5, window) == "existing_sequence_conflict"
    assert status("P00001", "S", 5, "_" * 11 + CANONICAL[:20]) == "resolved"
    assert status("P00001", "S", 20, window) == "resolved"
    assert status("P00001", "S", 20, None) == "resolved"
    assert status("P00001", "S", 20, "W" * 31) == "existing_sequence_conflict"


def test_reference_loader_rejects_a_file_the_manifest_does_not_pin(
    tmp_path: Path,
) -> None:
    directory = _write_reference(tmp_path / "reference")
    load_reference(directory)

    path = directory / "phospho_annotations.tsv"
    path.write_bytes(path.read_bytes().replace(b"\ttrue\ttrue\t", b"\ttrue\tfalse\t"))

    with pytest.raises(PinnedReferenceError, match="phospho_annotations.tsv"):
        load_reference(directory)


@pytest.mark.parametrize(
    ("field", "value"), [("sha256", "0" * 64), ("record_count", 0)]
)
def test_reference_pin_rejects_changed_file_metadata(
    tmp_path: Path, field: str, value: str | int
) -> None:
    directory = _write_reference(tmp_path / "reference")
    manifest_path = directory / "reference_manifest.json"

    other = json.loads(manifest_path.read_text(encoding="utf-8"))
    other["files"][0][field] = value
    other_path = tmp_path / "other_manifest.json"
    other_path.write_text(json.dumps(other), encoding="utf-8")
    with pytest.raises(
        PinnedReferenceError, match="reference manifest differs .* in files"
    ):
        load_reference(directory, expected_manifest_path=other_path)


def test_lineage_is_rebuilt_from_the_carried_identity() -> None:
    lineage = reconstruct_lineage(
        [("7", "P1", "S10"), ("8", "P2", "T20"), ("9", "P3", "Y30")],
        [("P1", "S10"), ("P2", "T20"), ("P3", "Y30")],
    )

    assert lineage.dataset_position == {"7": 0, "8": 1, "9": 2}
    assert set(lineage.route.values()) == {ROUTE_PAIR}
    assert lineage.routes_agree is True
    assert lineage.unmatched_sources == ()
    assert lineage.rows_consolidated == 0


def test_rows_merged_into_one_site_key_are_not_reported_as_lost() -> None:
    # Two source rows share an identity and the dataset has one row for it,
    # as a duplicate policy that merges rows would leave it.
    lineage = reconstruct_lineage(
        [("1", "P1", "S10"), ("2", "P1", "S10"), ("3", "P2", "T20")],
        [("P1", "S10"), ("P2", "T20")],
    )

    assert lineage.dataset_position == {"1": 0, "2": 0, "3": 1}
    assert lineage.rows_consolidated == 1
    assert lineage.unmatched_sources == ()
    assert lineage.unmatched_dataset_positions == ()
    assert lineage.position_route_available is False


def test_lineage_reports_a_lost_row_and_recovers_a_changed_identity() -> None:
    lost = reconstruct_lineage(
        [("1", "P1", "S10"), ("2", "P2", "T20")], [("P1", "S10")]
    )
    changed = reconstruct_lineage(
        [("1", "P1", "S10"), ("2", "P2", "T20")], [("P1", "S10"), ("P2", "T21")]
    )

    assert lost.unmatched_sources == ("2",)
    assert changed.dataset_position == {"1": 0, "2": 1}
    assert changed.route == {"1": ROUTE_PAIR, "2": ROUTE_POSITION}
    assert changed.routes_agree is False


def test_unknown_phospy_failure_is_reported_as_unclassified() -> None:
    failure = classify_failure(STAGE_BUILD, PhosPyInputError("a check added later"))

    assert failure.reason == REASON_UNCLASSIFIED
    assert failure.error_type == "PhosPyInputError"
    assert failure.message == "a check added later"
    assert failure.to_payload()["public_error_types"] == [
        "PhosPyInputError",
        "PhosPyError",
    ]


@pytest.mark.parametrize(
    ("without_fasta", "with_fasta", "expected_counts"),
    [
        ("named", "named", (1, 0, 0, 0)),
        ("other", "other", (0, 0, 1, 0)),
        ("unnamed", "unnamed", (0, 0, 1, 0)),
        ("named", "unnamed", (1, 0, 0, 0)),
        ("other", "named", (1, 0, 0, 0)),
        ("named", "flagged", (1, 0, 0, 0)),
        ("other", "flagged", (0, 1, 0, 0)),
        ("kept", "other", (0, 0, 1, 0)),
        ("other", "kept", (0, 0, 1, 0)),
        ("kept", "kept", (0, 0, 0, 1)),
        ("kept", "missing_from_dataset", (0, 0, 1, 0)),
        ("missing_from_dataset", "missing_from_dataset", (0, 0, 1, 0)),
    ],
)
def test_discordant_row_attribution_across_build_modes(
    tmp_path: Path,
    without_fasta: str,
    with_fasta: str,
    expected_counts: tuple[int, int, int, int],
) -> None:
    path = _write_table(
        tmp_path / "sites.txt",
        [
            {
                "id": "1",
                "Protein": "P00001",
                "Position": "20",
                "Amino acid": "S",
                "Gene names": "TST",
                "Localization prob": "0.99",
                "Sequence window": "",
            }
        ],
    )
    rows = parse_staged_rows(read_staged_table(path))
    messages = {
        "named": "invalid site 'protein_identifier=P00001|residue=S|position=20'",
        "other": "invalid site 'protein_identifier=P00001|residue=S|position=201'",
        "unnamed": "invalid site",
    }
    outcomes = {}
    builds = {}
    scenarios = {"without_fasta": without_fasta, "with_fasta": with_fasta}
    for mode, scenario in scenarios.items():
        failure = (
            classify_failure(STAGE_BUILD, PhosPyInputError(messages[scenario]))
            if scenario in messages
            else None
        )
        outcomes[mode] = "build_fails" if failure else "built"
        builds[mode] = BuildObservation(
            mode=mode,
            outcome=outcomes[mode],
            failure=failure,
            not_run_reason=None,
            request_route=None,
            site_metadata=None,
            report={},
            fasta_stage=None,
        )
        if scenario == "missing_from_dataset":
            outcomes[mode] = scenario
    record = {
        "row_id": "1",
        "benchmark": {
            "mapping_outcome": "sequence_disagreement",
            "mapping_reason": "residue_mismatch",
        },
        "workflow": {
            "builder_outcome": outcomes,
            "fasta_stage_status": "residue_mismatch"
            if with_fasta == "flagged"
            else None,
        },
    }

    summary = _discordant_rows(rows, [record], builds)
    (entry,) = summary["entries"]
    for mode, scenario in scenarios.items():
        response = entry["phospy_response"][mode]
        if scenario in messages:
            assert response == {
                "response": "rejected"
                if scenario == "named"
                else "build_failed_response_unobserved",
                "check": REASON_UNCLASSIFIED,
                "row_named_in_error": scenario == "named",
            }
    assert ("phospy_rejection" in entry["detected_by"]) == (
        "named" in scenarios.values()
    )
    assert ("phospy_fasta_stage_diagnostics" in entry["detected_by"]) == (
        with_fasta == "flagged"
    )
    counts = (
        summary["rejected_by_phospy"],
        summary["kept_and_flagged_only_in_phospy_fasta_diagnostics"],
        summary["phospy_response_unobserved"],
        summary["found_by_benchmark_only"],
    )
    assert counts == expected_counts
    assert sum(counts) == summary["rows"] == 1
    assert (
        summary["found_by_benchmark_only_kept_by_phospy_without_a_flag"]
        == expected_counts[3]
    )
    assert summary["found_by_benchmark_only_never_passed_to_the_builder"] == 0


_TABLE_COLUMNS = (
    "Proteins",
    "Positions within proteins",
    "Leading proteins",
    "Protein",
    "Gene names",
    "Localization prob",
    "Amino acid",
    "Sequence window",
    "Phospho (STY) Probabilities",
    *PXD063667_INTENSITY_COLUMNS,
    "Reverse",
    "Potential contaminant",
    "id",
    "Position",
)


def _write_table(
    path: Path, rows: list[dict[str, str]], *, extra_columns: tuple[str, ...] = ()
) -> Path:
    columns = (*_TABLE_COLUMNS, *extra_columns)
    lines = ["\t".join(columns)]
    for row in rows:
        cells = {column: "1000" for column in PXD063667_INTENSITY_COLUMNS}
        cells.update(
            {
                "Proteins": row["Protein"],
                "Positions within proteins": row["Position"],
                "Leading proteins": row["Protein"],
                "Phospho (STY) Probabilities": "AAAS(1)AAA",
                "Reverse": "",
                "Potential contaminant": "",
            }
        )
        cells.update(row)
        lines.append("\t".join(cells[column] for column in columns))
    path.write_bytes(("﻿" + "\n".join(lines) + "\n").encode("utf-8"))
    return path


@pytest.fixture
def dataset_cli_args(tmp_path: Path) -> list[str]:
    directory = _write_reference(tmp_path / "reference")
    rows = [
        {
            "id": str(position),
            "Protein": "P00001",
            "Position": str(position),
            "Amino acid": CANONICAL[position - 1],
            "Gene names": "TST",
            "Localization prob": "0.99",
            "Sequence window": reference_window(CANONICAL, position, CONVENTION),
            "Reporter B": first,
            "Reporter A": second,
        }
        for position, first, second in [(20, "", "200"), (30, "300", "")]
    ]
    path = _write_table(
        tmp_path / "sites.txt", rows, extra_columns=("Reporter A", "Reporter B")
    )
    return ["--input", str(path), "--reference-dir", str(directory)]


@pytest.mark.parametrize(
    ("options", "expected_columns", "missing_values"),
    [
        pytest.param(
            ["--intensity-column", "Reporter B", "--intensity-column", "Reporter A"],
            ["Reporter B", "Reporter A"],
            2,
            id="repeated-option",
        ),
        pytest.param(
            [],
            [
                "Intensity A1.1",
                "Intensity A1.2",
                "Intensity B1.1",
                "Intensity B1.2",
                "Intensity C1.1",
                "Intensity C1.2",
                "Intensity D1.1",
                "Intensity D1.2",
            ],
            0,
            id="pxd063667-default",
        ),
    ],
)
def test_dataset_cli_intensity_columns(
    dataset_cli_args: list[str],
    tmp_path: Path,
    options: list[str],
    expected_columns: list[str],
    missing_values: int,
) -> None:
    report_path = tmp_path / "report.json"
    assert (
        benchmark_main([*dataset_cli_args, "--report-path", str(report_path), *options])
        == 0
    )
    scientific = json.loads(report_path.read_text(encoding="utf-8"))[
        "scientific_output"
    ]
    mapping = scientific["workflow_configuration"]["column_mapping"]
    assert mapping["intensity_columns"] == expected_columns
    importer = scientific["tables"][0]["workflow"]["import"]["reported_by_importer"]
    assert importer["missing_intensity_values"] == missing_values


def test_dataset_cli_rejects_missing_intensity_column(
    dataset_cli_args: list[str],
    capsys: pytest.CaptureFixture[str],
) -> None:
    status = benchmark_main(
        [*dataset_cli_args, "--intensity-column", "Absent sample", "--no-report"]
    )

    assert status == 2
    assert "Absent sample" in capsys.readouterr().err


def test_run_table_accounts_for_overlapping_exclusions_and_doubly_flagged_rows(
    tmp_path: Path,
) -> None:
    directory = _write_reference(tmp_path / "reference")
    reference = load_reference(directory)
    window_20 = reference_window(CANONICAL, 20, CONVENTION)
    window_30 = reference_window(CANONICAL, 30, CONVENTION)
    window_40 = reference_window(CANONICAL, 40, CONVENTION)
    table_path = _write_table(
        tmp_path / "sites.txt",
        [
            {
                "id": "10",
                "Protein": "P00001",
                "Position": "20",
                "Positions within proteins": "invalid",
                "Amino acid": "S",
                "Gene names": "TST",
                "Localization prob": "0.99",
                "Sequence window": window_20,
            },
            {
                "id": "11",
                "Protein": "P00001",
                "Position": "30",
                "Amino acid": "T",
                "Gene names": "TST",
                "Localization prob": "0.5",
                "Sequence window": f"{window_30};{'W' * 31}",
            },
            {
                "id": "12",
                "Protein": "REV__P00001",
                "Position": "7",
                "Amino acid": "S",
                "Gene names": "",
                "Localization prob": "0.9",
                "Sequence window": "",
                "Proteins": "",
                "Positions within proteins": "",
                "Reverse": "+",
                "Potential contaminant": "+",
            },
            {
                "id": "13",
                "Protein": "P00001",
                "Position": "40",
                "Amino acid": "Y",
                "Gene names": "",
                "Localization prob": "0.95",
                "Sequence window": window_40,
            },
        ],
    )

    run = run_table(
        read_staged_table(table_path),
        table_id="synthetic",
        reference=reference,
        reference_directory=directory,
        apply_benchmark_exclusions=True,
        intensity_columns=PXD063667_INTENSITY_COLUMNS,
    )

    counts = run["attrition"]["counts"]
    assert counts["rows"] == 4
    assert counts["excluded_before_import"] == 1
    assert counts["passed_to_importer"] == 3
    assert counts["removed_by_importer"] == {
        "reverse": 1,
        "potential_contaminant": 0,
        "reverse_prefix": 0,
        "contaminant_prefix": 0,
    }
    assert counts["importer_candidates"] == 2
    assert counts["excluded_before_build"] == 1
    assert counts["benchmark_exclusions_by_reason"] == {
        "before_build:localisation_below_threshold": 1,
        "before_build:multiple_sequence_windows": 1,
        "before_import:blank_gene_name": 1,
    }
    assert counts["rows_meeting_several_exclusion_reasons"] == 1
    assert counts["passed_to_builder"] == 1
    assert counts["built_without_fasta"] == 1
    assert counts["built_with_fasta"] == 1
    importer = run["attrition"]["reconciliation"]["importer"]
    assert importer["flags_read_from_staged_table_by_benchmark"] == {
        "reverse": 1,
        "potential_contaminant": 1,
        "both_flags": 1,
        "rows_flagged": 1,
    }
    assert importer["benchmark_reading_agrees_with_importer_report"] is True
    assert run["attrition"]["unexplained_attrition"]["rows"] == 0

    records = {record["row_id"]: record for record in run["rows"]}
    assert records["11"]["workflow"]["benchmark_exclusion"] == {
        "stage": "before_build",
        "reason": "multiple_sequence_windows",
    }
    assert records["11"]["workflow"]["benchmark_exclusion_reasons"] == [
        "multiple_sequence_windows",
        "localisation_below_threshold",
    ]
    assert records["12"]["benchmark"]["mapping_reason"] == "reverse"
    assert records["12"]["workflow"]["importer_outcome"] == "removed_reverse"
    # An excluded row is still compared with the reference from the staged file.
    assert records["13"]["benchmark"]["mapping_outcome"] == "sequence_agreement"
    assert records["13"]["workflow"]["importer_outcome"] == "not_passed"
    assert records["10"]["workflow"]["output"]["with_fasta"]["value_handling"] == (
        "preserved"
    )
    for population in (
        "staged_table",
        "importer_candidates",
        "built_dataset_with_fasta",
    ):
        summary = next(
            item for item in run["summaries"] if item["population"] == population
        )
        unreadable = summary["by_group_composition"]["unreadable"]
        assert unreadable["sequence_agreement"]["numerator"] == 1
        assert unreadable["sequence_consistent"] == 1

    table = per_row_table([run]).splitlines()
    assert len(table) == 5
    assert table[2].split("\t")[:3] == ["synthetic", "11", "P00001"]


def test_run_table_refuses_a_reference_for_another_organism(tmp_path: Path) -> None:
    directory = _write_reference(tmp_path / "reference", taxonomy_id=10090)
    table_path = _write_table(
        tmp_path / "sites.txt",
        [
            {
                "id": "0",
                "Protein": "P00001",
                "Position": "20",
                "Amino acid": "S",
                "Gene names": "TST",
                "Localization prob": "0.99",
                "Sequence window": reference_window(CANONICAL, 20, CONVENTION),
            }
        ],
    )

    with pytest.raises(BenchmarkInputError, match="10090"):
        run_table(
            read_staged_table(table_path),
            table_id="synthetic",
            reference=load_reference(directory),
            reference_directory=directory,
            apply_benchmark_exclusions=True,
            intensity_columns=PXD063667_INTENSITY_COLUMNS,
        )


@pytest.mark.parametrize(
    ("override", "message"),
    (
        ({"id": "0"}, "unique"),
        ({"Reverse": "yes"}, "Reverse"),
        ({"Position": "twenty"}, "position"),
    ),
)
def test_staged_table_reading_is_fail_closed(
    tmp_path: Path, override: dict[str, str], message: str
) -> None:
    base = {
        "Protein": "P00001",
        "Position": "20",
        "Amino acid": "S",
        "Gene names": "TST",
        "Localization prob": "0.99",
        "Sequence window": "A" * 31,
    }
    table_path = _write_table(
        tmp_path / "sites.txt", [{"id": "0", **base}, {"id": "1", **base, **override}]
    )

    with pytest.raises(BenchmarkInputError, match=message):
        parse_staged_rows(read_staged_table(table_path))


@pytest.mark.parametrize(
    ("proteins", "positions", "composition"),
    (
        ("P00001", "20", GroupComposition.SINGLE_MEMBER),
        ("P00001;;P00002; ", "20; ;020;", GroupComposition.SHARED_SAME_POSITION),
        ("P00001;P00002", "20;21", GroupComposition.SHARED_DIFFERING_POSITIONS),
        (";", "20", GroupComposition.UNREADABLE),
        ("P00001", "", GroupComposition.UNREADABLE),
        ("P00001;P00002", "20", GroupComposition.UNREADABLE),
        ("P00001", "20;21", GroupComposition.UNREADABLE),
        ("P00001;P00002", "20;2.5", GroupComposition.UNREADABLE),
        ("P00001", "0", GroupComposition.UNREADABLE),
        ("P00001", "-20", GroupComposition.UNREADABLE),
    ),
)
def test_staged_group_composition(
    tmp_path: Path, proteins: str, positions: str, composition: GroupComposition
) -> None:
    path = _write_table(
        tmp_path / "sites.txt",
        [
            {
                "id": "0",
                "Protein": "P00001",
                "Position": "20",
                "Amino acid": "S",
                "Gene names": "TST",
                "Localization prob": "0.99",
                "Sequence window": "",
                "Proteins": proteins,
                "Positions within proteins": positions,
            }
        ],
    )
    (row,) = parse_staged_rows(read_staged_table(path))
    assert row.group_composition == composition
    assert row.position == 20


def test_built_group_composition_uses_all_contributing_rows() -> None:
    assert _built_group_composition({GroupComposition.SINGLE_MEMBER}) == "single_member"
    assert _built_group_composition(set()) == "unreadable"
    assert (
        _built_group_composition(
            {GroupComposition.SINGLE_MEMBER, GroupComposition.SHARED_SAME_POSITION}
        )
        == "mixed_source_compositions"
    )
    assert (
        _built_group_composition(
            {GroupComposition.UNREADABLE, GroupComposition.SINGLE_MEMBER}
        )
        == "mixed_source_compositions"
    )


def test_scientific_digest_ignores_run_metadata_and_omitted_row_records() -> None:
    scientific_output = {
        "inputs": {},
        "tables": [{"table_id": "t", "rows": [{"row_id": "0"}], "summaries": []}],
    }

    first = assemble_report(
        mode="dataset",
        scientific_output=scientific_output,
        run_metadata={"generated_at_utc": "2026-01-01T00:00:00+00:00"},
        per_row_records=ROWS_INCLUDED,
    )
    second = assemble_report(
        mode="dataset",
        scientific_output=scientific_output,
        run_metadata={"generated_at_utc": "2027-06-30T12:00:00+00:00"},
        per_row_records=ROWS_OMITTED,
    )

    assert first["scientific_output_sha256"] == second["scientific_output_sha256"]
    assert first["scientific_output"]["tables"][0]["rows"] == [{"row_id": "0"}]
    assert "rows" not in second["scientific_output"]["tables"][0]
    assert (
        first["scientific_output"]["tables"][0]["per_row_records"]["sha256"]
        == second["scientific_output"]["tables"][0]["per_row_records"]["sha256"]
    )
    assert second["scientific_output"]["tables"][0]["per_row_records"] == {
        "count": 1,
        "sha256": first["scientific_output"]["tables"][0]["per_row_records"]["sha256"],
        "included": False,
    }
