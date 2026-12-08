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

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"
pytestmark = pytest.mark.integration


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
