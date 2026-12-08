from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

import pandas as pd
import pytest

from phospy.api import AnalysisReadyDatasetBuilder, Organism
from phospy.core.errors import PhosPyInputError, PhosPyValidationError
from phospy.core.evidence.dataset_resolution.models import (
    DATASET_MULTI_SITE_POLICY_SPLIT,
    DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE,
)
from phospy.io.readers import (
    MaxQuantPhosphositeImporter,
    MaxQuantPhosphositeImportRequest,
)

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "tests" / "fixtures" / "maxquant"

pytestmark = pytest.mark.integration


def test_maxquant_importer_output_feeds_site_level_dataset_builder() -> None:
    imported = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_scalar.txt"
        )
    )

    dataset = AnalysisReadyDatasetBuilder().run(
        imported.to_dataset_build_request(
            organism=Organism.HUMAN,
            input_intensity_scale="linear",
        )
    )

    assert imported.site_metadata_candidate.index.tolist() == ["10"]
    assert imported.site_metadata_candidate["localisation_confidence"].tolist() == [
        0.95
    ]
    assert imported.phospho_matrix_candidate.to_numpy().tolist() == [[1000.0, 2000.0]]
    diagnostics = imported.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    columns = diagnostics["resolved_columns"]
    assert isinstance(columns, Mapping)
    assert columns["protein_accession"] == "Protein"
    assert columns["site_position"] == "Position"
    adaptation = diagnostics["adaptation"]
    assert isinstance(adaptation, Mapping)
    assert adaptation["identity_source"] == "scalar_pair"
    assert adaptation["protein_group_rows"] == 1
    assert adaptation["multi_window_rows"] == 0
    assert dataset.phospho.to_numpy().tolist() == [[1000.0, 2000.0]]
    assert dataset.site_metadata["site"].tolist() == ["S10"]
    assert dataset.site_metadata["protein_id"].tolist() == ["P11111"]
    assert dataset.site_metadata["site_sequence"].tolist() == (
        imported.site_metadata_candidate["site_sequence"].tolist()
    )
    assert dataset.site_metadata.index.name == "site_key"
    assert dataset.site_metadata.index.astype(str).str.startswith("phospy:v1").all()
    assert imported.peptide_evidence is None
    assert imported.warnings == ()
    with pytest.raises(PhosPyInputError, match="no peptide_evidence candidate"):
        imported.to_dataset_build_request(
            site_resolution_mode=DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE,
            multi_site_policy=DATASET_MULTI_SITE_POLICY_SPLIT,
            organism=Organism.HUMAN,
            input_intensity_scale="linear",
        )


def test_maxquant_site_level_builder_rejects_delimited_windows() -> None:
    source = pd.read_csv(
        FIXTURES / "phospho_sty_sites_group.txt",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    row = source.loc[source["id"] == "21"]
    imported = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=row)
    )
    assert (
        imported.site_metadata_candidate["site_sequence"].tolist()
        == row["Sequence window"].tolist()
    )
    diagnostics = imported.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    adaptation = diagnostics["adaptation"]
    assert isinstance(adaptation, Mapping)
    assert adaptation["multi_window_rows"] == 1

    with pytest.raises(
        PhosPyValidationError, match="plausible amino-acid context strings"
    ):
        AnalysisReadyDatasetBuilder().run(
            imported.to_dataset_build_request(
                organism=Organism.HUMAN, input_intensity_scale="linear"
            )
        )


def test_maxquant_multisite_peptide_evidence_feeds_dataset_builder_split_policy() -> (
    None
):
    imported = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_multisite.txt"
        )
    )

    dataset = AnalysisReadyDatasetBuilder().run(
        imported.to_dataset_build_request(
            site_resolution_mode=DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE,
            multi_site_policy=DATASET_MULTI_SITE_POLICY_SPLIT,
            organism=Organism.HUMAN,
            input_intensity_scale="linear",
        )
    )

    display_ids = set(dataset.site_metadata.loc[:, "display_id"].tolist())
    assert display_ids == {"MAPK1;S10;", "MAPK1;T12;", "AKT1;S473;"}
    assert dataset.phospho.shape == (3, 2)
    assert dataset.preprocessing_report is not None
    resolution_rows = dataset.preprocessing_report.operations.loc[
        dataset.preprocessing_report.operations.loc[:, "stage"]
        == "peptide_evidence_resolution"
    ]
    assert int(resolution_rows.shape[0]) == 1
    parameters = resolution_rows.iloc[0]["parameters"]
    assert parameters["input_mode"] == DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE
    assert parameters["multi_site_policy"] == DATASET_MULTI_SITE_POLICY_SPLIT
    assert int(parameters["split_observations"]) == 1
