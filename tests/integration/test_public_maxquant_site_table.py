from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

import pandas as pd
import pytest

from phospy.api import (
    AnalysisReadyDatasetBuilder,
    DatasetLocalisationConfig,
    DatasetPreprocessingConfig,
    Organism,
    PhosphositeImportResult,
    import_maxquant_site_table,
)
from phospy.api.advanced import DatasetSiteSequenceResolutionConfig
from phospy.core.errors import PhosPyInputError

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"
pytestmark = pytest.mark.integration


def test_public_maxquant_defaults_infer_only_label_free_experiments() -> None:
    imported = import_maxquant_site_table(
        FIXTURES / "maxquant" / "phospho_sty_sites_label_free.txt"
    )

    assert imported.phospho_matrix_candidate.columns.tolist() == ["A1.1", "A1.2"]
    assert imported.phospho_matrix_candidate.to_numpy().tolist() == [
        [240.0, 360.0],
        [480.0, 720.0],
    ]
    diagnostics = imported.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    assert diagnostics["excluded_multiplicity_columns"] == 6
    maxquant = imported.quality_report.format_specific["maxquant"]
    assert isinstance(maxquant, Mapping)
    assert maxquant["excluded_multiplicity_columns"] == 6


def test_public_maxquant_defaults_reject_summed_and_label_resolved_families() -> None:
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(
            FIXTURES / "maxquant" / "phospho_sty_sites_labelled.txt"
        )

    assert str(error.value) == (
        "MaxQuant sample names nest at whitespace boundaries "
        "(nested: 6, non-nested: 5). MaxQuant also uses this pattern for label totals "
        "and label-resolved columns. Pass intensity_columns."
    )


def test_reporter_ion_site_table_requires_explicit_channels() -> None:
    path = FIXTURES / "maxquant" / "phospho_sty_sites_reporter_ion.txt"
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(path)
    assert str(error.value) == (
        "MaxQuant multiplicity columns lack unsuffixed counterparts "
        "('Reporter intensity corrected ': 48). Pass intensity_columns."
    )

    source = pd.read_csv(path, sep="\t")
    headers = [header for header in source if header.startswith("Reporter ")]
    result = import_maxquant_site_table(path, intensity_columns=headers)
    matrix = result.phospho_matrix_candidate
    assert matrix.columns.tolist() == headers
    assert matrix.to_numpy().tolist() == source[headers].to_numpy().tolist()


@pytest.mark.parametrize(
    ("fixture", "headers"),
    [
        ("label_free", ["Intensity", "Intensity A1.1___1"]),
        (
            "labelled",
            [
                "Intensity A1.1",
                "Intensity L",
                "Intensity L A1.1",
                "Intensity L A1.1___1",
            ],
        ),
    ],
)
def test_public_maxquant_explicit_intensity_columns_bypass_inference(
    fixture: str, headers: list[str]
) -> None:
    path = FIXTURES / "maxquant" / f"phospho_sty_sites_{fixture}.txt"
    imported = import_maxquant_site_table(path, intensity_columns=headers)
    source = pd.read_csv(path, sep="\t")

    assert imported.phospho_matrix_candidate.columns.tolist() == headers
    assert imported.phospho_matrix_candidate.to_numpy().tolist() == (
        source.loc[:, headers].to_numpy().tolist()
    )
    diagnostics = imported.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    assert diagnostics["excluded_multiplicity_columns"] == 0


def test_public_maxquant_defaults_select_scalar_site_over_first_group_member(
    tmp_path: Path,
) -> None:
    source = pd.read_csv(
        FIXTURES / "maxquant" / "phospho_sty_sites_scalar.txt",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    source.loc[0, ["Protein", "Position"]] = ["P22222-2", "25"]
    path = tmp_path / "Phospho (STY)Sites.txt"
    source.to_csv(path, sep="\t", index=False)

    imported = import_maxquant_site_table(path)

    assert isinstance(imported, PhosphositeImportResult)
    assert imported.peptide_evidence is None
    candidates = imported.site_metadata_candidate
    assert candidates.index.tolist() == ["10"]
    assert candidates["protein_accession"].tolist() == ["P22222-2"]
    assert candidates["site"].tolist() == ["S25"]
    assert candidates["site_sequence"].tolist() == [source.at[0, "Sequence window"]]
    assert imported.sample_column_mapping == {
        "Intensity Control": "Control",
        "Intensity Stim": "Stim",
    }
    maxquant = imported.quality_report.format_specific["maxquant"]
    assert isinstance(maxquant, Mapping)
    adaptation = maxquant["adaptation"]
    assert adaptation["identity_source"] == "scalar_pair"
    assert adaptation["protein_group_rows"] == 1

    dataset = AnalysisReadyDatasetBuilder().run(
        imported.to_dataset_build_request(
            organism=Organism.HUMAN, input_intensity_scale="linear"
        )
    )
    assert dataset.site_metadata["protein_accession"].tolist() == ["P22222-2"]
    assert dataset.site_metadata["site"].tolist() == ["S25"]
    assert (
        dataset.site_metadata["site_sequence"].tolist()
        == candidates["site_sequence"].tolist()
    )
    assert dataset.phospho.to_numpy().tolist() == [[1000.0, 2000.0]]


def test_public_maxquant_uses_header_gene_in_dataset_display_id() -> None:
    imported = import_maxquant_site_table(
        FIXTURES / "maxquant" / "phospho_sty_sites_gene_headers.txt"
    )
    dataset = AnalysisReadyDatasetBuilder().run(
        imported.to_dataset_build_request(
            organism=Organism.HUMAN, input_intensity_scale="linear"
        )
    )

    metadata = dataset.site_metadata.set_index("protein_accession")
    assert metadata.at["Q15424-2", "gene_symbol"] == "SAFB"
    assert metadata.at["Q15424-2", "display_id"] == "SAFB;S25;"
    assert metadata.at["P49840", "display_id"] == "GSK3B;S278;"


def test_public_maxquant_removes_blank_genes_and_builds_site_dataset(
    tmp_path: Path,
) -> None:
    source = pd.read_csv(
        FIXTURES / "maxquant" / "phospho_sty_sites_scalar.txt",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    assert isinstance(source, pd.DataFrame)
    blank_gene_row = source.iloc[:1].assign(id="50", **{"Gene names": ""})
    path = tmp_path / "Phospho (STY)Sites.txt"
    pd.concat([source, blank_gene_row]).to_csv(path, sep="\t", index=False)

    imported = import_maxquant_site_table(path, blank_gene_policy="remove")

    assert imported.site_metadata_candidate.index.tolist() == ["10"]
    diagnostics = imported.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    assert diagnostics["filtering"]["blank_gene_rows_removed"] == 1
    report = imported.quality_report
    maxquant_quality = report.format_specific["maxquant"]
    assert isinstance(maxquant_quality, Mapping)
    assert maxquant_quality["filtering"]["blank_gene_column"] == "Gene names"
    assert (report.rows_read, report.rows_retained, report.rows_dropped) == (4, 1, 3)
    warning = "MaxQuant removed 1 row with blank gene names in column 'Gene names'."
    assert imported.warnings == report.warnings == (warning,)

    dataset = AnalysisReadyDatasetBuilder().run(
        imported.to_dataset_build_request(
            organism=Organism.HUMAN, input_intensity_scale="linear"
        )
    )
    assert dataset.site_metadata["gene_symbol"].tolist() == ["GENE1"]
    assert dataset.site_metadata["protein_accession"].tolist() == ["P11111"]
    assert dataset.phospho.to_numpy().tolist() == [[1000.0, 2000.0]]


def test_public_maxquant_accepts_explicit_benchmark_configuration() -> None:
    source = pd.read_csv(
        FIXTURES / "uniprot_phosphosite_mapping" / "inputs" / "phospho_sty_sites.txt",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    ).set_index("id", drop=False)
    intensity_columns = [
        "Intensity A1.1",
        "Intensity A1.2",
        "Intensity B1.1",
        "Intensity B1.2",
        "Intensity C1.1",
        "Intensity C1.2",
        "Intensity D1.1",
        "Intensity D1.2",
    ]
    imported = import_maxquant_site_table(
        source.loc[["0", "26", "27"]],
        column_mapping={
            "protein_accession": "Protein",
            "site_position": "Position",
            "amino_acid": "Amino acid",
            "row_id": "id",
            "gene_symbol": "Gene names",
            "localisation_confidence": "Localization prob",
            "site_sequence": "Sequence window",
            "potential_contaminant": "Potential contaminant",
            "reverse": "Reverse",
        },
        intensity_columns=intensity_columns,
        contaminant_policy="remove",
        reverse_policy="remove",
        localisation_confidence_scale="probability",
    )

    assert imported.site_metadata_candidate.index.tolist() == ["0"]
    assert imported.quality_report.flagged_rows.reverse.count == 1
    assert imported.quality_report.flagged_rows.contaminant.count == 1
    assert imported.quality_report.rows_dropped == 2
    assert imported.sample_column_mapping == {
        column: column for column in intensity_columns
    }
    assert imported.site_metadata_candidate["localisation_confidence"].tolist() == [
        0.976553
    ]

    dataset = AnalysisReadyDatasetBuilder().run(
        imported.to_dataset_build_request(
            organism=Organism.HUMAN,
            input_intensity_scale="linear",
            preprocessing_config=DatasetPreprocessingConfig(
                localisation=DatasetLocalisationConfig(
                    mode="require_threshold",
                    min_confidence=0.75,
                    confidence_column="localisation_confidence",
                )
            ),
        )
    )
    assert dataset.site_metadata["protein_accession"].tolist() == ["Q00341"]
    assert dataset.site_metadata["site"].tolist() == ["S31"]
    assert dataset.site_metadata["site_sequence"].tolist() == [
        source.at["0", "Sequence window"]
    ]
    assert dataset.phospho.columns.tolist() == intensity_columns


def test_default_prefix_filter_allows_row_7035_table_to_build() -> None:
    result = import_maxquant_site_table(
        FIXTURES / "maxquant" / "phospho_sty_sites_prefix_flags.txt"
    )
    filtering = result.quality_report.format_specific["maxquant"]["filtering"]
    assert filtering["potential_contaminant_flag_rows"] == 1
    assert filtering["potential_contaminant_prefix_rows"] == 1
    assert filtering["reverse_prefix_rows"] == 1
    dataset = AnalysisReadyDatasetBuilder().run(
        result.to_dataset_build_request(
            organism=Organism.HUMAN, input_intensity_scale="linear"
        )
    )
    assert dataset.site_metadata["protein_accession"].tolist() == ["P55555"]
    assert dataset.site_metadata["site"].tolist() == ["Y50"]


@pytest.mark.parametrize(
    ("protein", "position", "supplied", "expected", "policy", "action"),
    [
        ("SACDE", 1, "__SAC", "__SAC", "preserve_existing", "validate_existing"),
        ("ACDES", 5, "DES__", "DES__", "preserve_existing", "validate_existing"),
        ("ASA", 2, "_ASA_", "_ASA_", "preserve_existing", "validate_existing"),
        ("SACDE", 1, "_SAC", "__SAC", "preserve_existing", "preserve_existing"),
        ("SACDE", 1, "_AS_C", "__SAC", "preserve_existing", "preserve_existing"),
        ("SACDE", 1, "__S_C", "__SAC", "preserve_existing", "preserve_existing"),
        ("SACDE", 1, "__SAT", "__SAC", "replace_existing", "replace_existing"),
        ("SACDE", 1, "__SAT", "__SAC", "error", "error"),
    ],
)
def test_maxquant_terminal_windows_against_fasta(
    tmp_path: Path,
    protein: str,
    position: int,
    supplied: str,
    expected: str,
    policy: str,
    action: str,
) -> None:
    source = (
        pd.read_csv(
            FIXTURES / "maxquant" / "phospho_sty_sites_scalar.txt",
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        .iloc[:1]
        .copy()
    )
    source.loc[0, ["Position", "Sequence window"]] = [str(position), supplied]
    path = tmp_path / "sites.txt"
    source.to_csv(path, sep="\t", index=False)
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(f">P11111\n{protein}\n", encoding="utf-8")
    request = import_maxquant_site_table(path).to_dataset_build_request(
        organism=Organism.HUMAN,
        input_intensity_scale="linear",
        preprocessing_config=DatasetPreprocessingConfig(
            site_sequence_resolution=DatasetSiteSequenceResolutionConfig(
                fasta_path=str(fasta),
                flank_size=2,
                conflict_policy=policy,
            )
        ),
    )
    if policy == "error":
        with pytest.raises(PhosPyInputError, match="conflict_policy='error'") as error:
            AnalysisReadyDatasetBuilder().run(request)
        (row,) = error.value.diagnostics["row_diagnostics"]
        assert (row["status"], row["action"], row["fasta_site_sequence"]) == (
            "existing_sequence_conflict",
            action,
            expected,
        )
        return

    dataset = AnalysisReadyDatasetBuilder().run(request)
    (diagnostic,) = dataset.processing_state.site_sequence_resolution.row_diagnostics
    assert diagnostic.status == (
        "resolved" if supplied == expected else "existing_sequence_conflict"
    )
    assert diagnostic.action == action
    assert diagnostic.existing_site_sequence == supplied
    assert diagnostic.fasta_site_sequence == expected
    final = expected if policy == "replace_existing" else supplied
    assert diagnostic.resolved_site_sequence == final
    assert dataset.site_metadata["site_sequence"].tolist() == [final]
