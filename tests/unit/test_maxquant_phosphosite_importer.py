from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

import pandas as pd
import pytest

from phospy.api import (
    AnalysisReadyDatasetBuilder,
    Contrast,
    DatasetPreprocessingConfig,
    DifferentialAnalysisRequest,
    DifferentialAnalysisWorkflow,
    ExperimentalDesign,
    Organism,
    PhosphositeImportResult,
    SampleDesignRecord,
    import_maxquant_site_table,
)
from phospy.api.advanced import (
    DatasetIntensityTransformConfig,
    DatasetSiteMatrixConfig,
    DifferentialAnalysisConfig,
    EmpiricalBayesConfig,
)
from phospy.core.errors import PhosPyInputError
from phospy.core.evidence.dataset_resolution.models import (
    DATASET_MULTI_SITE_POLICY_REJECT,
    DATASET_MULTI_SITE_POLICY_SPLIT,
    DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE,
)
from phospy.core.evidence.quantification_depth import (
    QUANTIFICATION_DEPTH_KIND_PEPTIDE_COUNT,
    QUANTIFICATION_DEPTH_KIND_PSM_COUNT,
)
from phospy.differential.moderation.config import (
    EMPIRICAL_BAYES_TREND_COVARIATE_QUANTIFICATION_DEPTH,
)
from phospy.io.importers.contracts import (
    IMPORTER_QUALITY_STATUS_NOT_APPLICABLE,
    IMPORTER_QUALITY_STATUS_REPORTED,
)
from phospy.io.readers import (
    MaxQuantColumnMapping,
    MaxQuantPhosphositeImporter,
    MaxQuantPhosphositeImportRequest,
)

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "tests" / "fixtures" / "maxquant"


def _depth_source(
    depth: list[object],
    *,
    proteins: list[str] | None = None,
    genes: list[str] | None = None,
    residues: list[str] | None = None,
    positions: list[object] | None = None,
) -> pd.DataFrame:
    genes = genes or ["MAPK1", "AKT1", "GSK3B", "MTOR", "RPS6KB1"][: len(depth)]
    residues = residues or ["S", "S", "S", "S", "T"][: len(depth)]
    positions = positions or [10, 473, 9, 2448, 389][: len(depth)]
    proteins = (
        proteins or ["P28482", "P31749", "P49841", "P42345", "P23443"][: len(depth)]
    )
    return pd.DataFrame(
        {
            "Proteins": proteins,
            "Gene names": genes,
            "Amino acid": residues,
            "Positions within proteins": [str(position) for position in positions],
            "Localization prob": ["0.95"] * len(depth),
            "Sequence": ["AAAAA" + residue + "AAAA" for residue in residues],
            "Modified sequence": [
                "AAAAA(ph)" + residue + "AAAA" for residue in residues
            ],
            "Sequence window": [
                ("A" * 15) + residue + ("A" * 15) for residue in residues
            ],
            "Intensity A_1": [10.0 + row for row in range(len(depth))],
            "Intensity A_2": [11.0 + row for row in range(len(depth))],
            "Intensity B_1": [20.0 + row for row in range(len(depth))],
            "Intensity B_2": [22.0 + row for row in range(len(depth))],
            "Depth": depth,
            "Potential contaminant": [""] * len(depth),
            "Reverse": [""] * len(depth),
        }
    )


def _depth_mapping(
    *,
    kind: str = QUANTIFICATION_DEPTH_KIND_PSM_COUNT,
) -> MaxQuantColumnMapping:
    return MaxQuantColumnMapping(
        quantification_depth="Depth",
        quantification_depth_kind=kind,  # type: ignore[arg-type]
    )


def _build_dataset(
    import_result: PhosphositeImportResult,
    *,
    site_resolution_mode: str,
    multi_site_policy: str | None = None,
    site_matrix_duplicate_policy: str | None = None,
):
    preprocessing_config = DatasetPreprocessingConfig(
        intensity_transform=DatasetIntensityTransformConfig(
            policy="log2",
            pseudocount=1.0,
        )
    )
    if site_matrix_duplicate_policy is not None:
        preprocessing_config = DatasetPreprocessingConfig(
            intensity_transform=DatasetIntensityTransformConfig(
                policy="log2",
                pseudocount=1.0,
            ),
            site_matrix=DatasetSiteMatrixConfig(
                policy="build_from_metadata",
                duplicate_site_policy=site_matrix_duplicate_policy,
            ),
        )
    return AnalysisReadyDatasetBuilder().run(
        import_result.to_dataset_build_request(
            site_resolution_mode=site_resolution_mode,
            multi_site_policy=(
                multi_site_policy
                if multi_site_policy is not None
                else (
                    DATASET_MULTI_SITE_POLICY_REJECT
                    if site_resolution_mode
                    == DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE
                    else None
                )
            ),
            organism=Organism.HUMAN,
            input_intensity_scale="linear",
            preprocessing_config=preprocessing_config,
        )
    )


def _depth_design() -> ExperimentalDesign:
    return ExperimentalDesign(
        samples=(
            SampleDesignRecord(
                sample_id="A_1",
                condition="A",
                biological_replicate_id="A_r1",
            ),
            SampleDesignRecord(
                sample_id="A_2",
                condition="A",
                biological_replicate_id="A_r2",
            ),
            SampleDesignRecord(
                sample_id="B_1",
                condition="B",
                biological_replicate_id="B_r1",
            ),
            SampleDesignRecord(
                sample_id="B_2",
                condition="B",
                biological_replicate_id="B_r2",
            ),
        )
    )


def test_maxquant_importer_reads_caller_shaped_peptide_columns() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_standard.txt"
        )
    )

    assert isinstance(result, PhosphositeImportResult)
    phospho = result.phospho_matrix_candidate
    assert list(phospho.columns) == ["Control", "Stim"]
    assert phospho.shape == (2, 2)
    assert float(phospho.iloc[0]["Control"]) == pytest.approx(10.0)
    metadata = result.site_metadata_candidate
    assert metadata.loc[:, "gene_symbol"].tolist() == ["MAPK1", "AKT1"]
    assert metadata.loc[:, "site"].tolist() == ["S10", "S473"]
    assert metadata.loc[:, "protein_accession"].tolist() == ["P28482", "P31749"]
    assert metadata.loc[:, "protein_id"].tolist() == ["P28482", "P31749"]
    assert metadata.index.astype(str).str.startswith("maxquant:P").all()
    assert "MAPK1;S10;" not in metadata.index.astype(str).tolist()
    assert result.localisation_confidence_column == "localisation_confidence"
    assert metadata.loc[:, "localisation_confidence"].tolist() == pytest.approx(
        [0.95, 0.91]
    )
    assert result.diagnostics["maxquant"]["filtering"]["removed_rows"] == 2


def test_maxquant_caller_shaped_grouped_multisite_rows_remain_candidates() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_realistic_variants.txt"
        )
    )

    phospho = result.phospho_matrix_candidate
    assert list(phospho.columns) == ["Control", "Stim"]
    assert phospho.shape == (2, 2)
    assert float(phospho.iloc[0]["Control"]) == pytest.approx(1000.0)
    metadata = result.site_metadata_candidate
    assert metadata.loc[:, "gene_symbol"].tolist() == ["MAPK1", "AKT1"]
    assert metadata.loc[:, "site"].tolist() == ["S10", "S473,T308"]
    assert metadata.loc[:, "protein_accession"].tolist() == ["P28482", "P31749"]
    assert metadata.index.astype(str).tolist() == [
        "maxquant:P28482:S10:row1",
        "maxquant:P31749:S473,T308:row2",
    ]
    assert "site_sequence" not in metadata.columns
    assert metadata.loc[:, "localisation_confidence"].tolist() == pytest.approx(
        [0.97, 0.78]
    )

    evidence = result.peptide_evidence
    assert evidence is not None
    assert evidence.loc[:, "site_string"].tolist() == ["S10", "S473;T308"]
    assert evidence.loc[:, "site_id"].tolist() == [
        "MAPK1;S10;",
        "AKT1;S473,T308;",
    ]
    assert evidence.loc[:, "multi_site"].tolist() == [False, True]
    assert "site_sequence" not in evidence.columns

    maxquant_diagnostics = result.diagnostics["maxquant"]
    assert maxquant_diagnostics["filtering"]["removed_rows"] == 2
    adaptation = maxquant_diagnostics["adaptation"]
    assert adaptation["protein_group_rows_collapsed_to_first_accession"] == 1
    assert adaptation["gene_group_rows_collapsed_to_first_symbol"] == 1
    assert "gene_group_rows_selected_from_header" not in adaptation
    assert "gene_group_rows_unconfirmed" not in adaptation
    assert adaptation["multi_site_rows"] == 1
    assert any("protein-group rows" in warning for warning in result.warnings)
    assert any(
        "gene-name group rows" in warning and "display_id" in warning
        for warning in result.warnings
    )
    assert any("multi-site candidates" in warning for warning in result.warnings)
    assert result.quality_report.warnings == result.warnings


def _site_fixture(name: str) -> pd.DataFrame:
    table = pd.read_csv(
        FIXTURES / f"phospho_sty_sites_{name}.txt",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    assert isinstance(table, pd.DataFrame)
    return table


def _maxquant_adaptation(result: PhosphositeImportResult) -> Mapping[str, object]:
    maxquant = result.diagnostics["maxquant"]
    assert isinstance(maxquant, Mapping)
    adaptation = maxquant["adaptation"]
    assert isinstance(adaptation, Mapping)
    return adaptation


@pytest.mark.parametrize("identity_source", ["scalar_pair", "protein_group"])
def test_maxquant_site_table_selects_gene_for_carried_accession(
    identity_source: str,
) -> None:
    source = _site_fixture("gene_headers")
    if identity_source == "protein_group":
        source = source.drop(columns=["Protein", "Position"])

    result = import_maxquant_site_table(source)

    metadata = result.site_metadata_candidate
    assert metadata.index.tolist() == ["4184", "709", "42", "43", "44", "45"]
    assert metadata["protein_accession"].iloc[:2].tolist() == ["Q15424-2", "P49840"]
    assert metadata["gene_symbol"].tolist() == [
        "SAFB",
        "GSK3B",
        "NIPBL",
        "GENE1",
        "GENE2",
        "SAFB2",
    ]
    adaptation = _maxquant_adaptation(result)
    assert adaptation["identity_source"] == identity_source
    assert adaptation["gene_group_rows_collapsed_to_first_symbol"] == 5
    assert adaptation["gene_group_rows_selected_from_header"] == 2
    assert adaptation["gene_group_rows_unconfirmed"] == 3
    assert adaptation["gene_group_rows_changed_from_first_symbol"] == 1
    report = result.quality_report
    maxquant_quality = report.format_specific["maxquant"]
    assert isinstance(maxquant_quality, Mapping)
    assert maxquant_quality["adaptation"] == adaptation
    assert (
        result.warnings
        == report.warnings
        == (
            "MaxQuant retained the first listed gene symbol for 3 row(s) with "
            "unconfirmed gene labels. The label may belong to another member of "
            "the protein group and is used in display_id.",
        )
    )


@pytest.mark.parametrize(
    "headers",
    [
        "",
        "sp|Q15424|SAFB_HUMAN Scaffold attachment factor B GN=SAFB PE=1",
        "Q15424-2 Isoform 2 GN=SAFB PE=1",
        "sp|Q15424-2| Isoform 2 GN=SAFB PE=1",
        "sp|Q15424-2|SAFB_HUMAN Isoform 2 XGN=SAFB PE=1",
        "sp|Q15424-2|SAFB_HUMAN Isoform 2",
    ],
)
def test_maxquant_site_table_requires_exact_fasta_accession_and_gene_tag(
    headers: str,
) -> None:
    source = _site_fixture("gene_headers").iloc[:1].assign(**{"Fasta headers": headers})
    result = import_maxquant_site_table(source)

    assert result.site_metadata_candidate["gene_symbol"].tolist() == ["SAFB2"]
    assert _maxquant_adaptation(result)["gene_group_rows_unconfirmed"] == 1


@pytest.mark.parametrize("complete", [False, True])
def test_maxquant_requires_complete_gene_in_final_header(complete: bool) -> None:
    source = _site_fixture("gene_headers")
    row = source.loc[source["id"] == "45"].rename(
        columns={"Fasta headers": "FASTA HEADERS"}
    )
    if complete:
        row["FASTA HEADERS"] += "2 PE=1 SV=1"

    result = import_maxquant_site_table(row)

    assert result.site_metadata_candidate["gene_symbol"].tolist() == ["SAFB2"]
    adaptation = _maxquant_adaptation(result)
    assert adaptation["gene_group_rows_selected_from_header"] == int(complete)
    assert adaptation["gene_group_rows_unconfirmed"] == int(not complete)
    assert adaptation["gene_group_rows_changed_from_first_symbol"] == 0
    assert bool(result.warnings) == (not complete)


def test_maxquant_site_table_without_fasta_headers_keeps_first_gene() -> None:
    result = import_maxquant_site_table(
        FIXTURES / "phospho_sty_sites_no_gene_headers.txt"
    )

    assert result.site_metadata_candidate["gene_symbol"].tolist() == ["GSK3B"]
    adaptation = _maxquant_adaptation(result)
    assert adaptation["gene_group_rows_collapsed_to_first_symbol"] == 1
    assert adaptation["gene_group_rows_selected_from_header"] == 0
    assert adaptation["gene_group_rows_unconfirmed"] == 1
    assert adaptation["gene_group_rows_changed_from_first_symbol"] == 0


def test_maxquant_site_table_warns_only_for_unconfirmed_gene_groups() -> None:
    source = _site_fixture("gene_headers").iloc[[0, 3, 4]].copy()
    result = import_maxquant_site_table(source)

    assert _maxquant_adaptation(result)["gene_group_rows_selected_from_header"] == 2
    assert _maxquant_adaptation(result)["gene_group_rows_unconfirmed"] == 0
    assert result.warnings == ()


def test_maxquant_group_route_matches_exact_accession_to_its_position() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_group.txt"
        )
    )

    metadata = result.site_metadata_candidate
    assert metadata.index.tolist() == ["20", "21", "22"]
    assert metadata["protein_accession"].tolist() == ["P22222-2", "P11111", "P33333"]
    assert metadata["site"].tolist() == ["S25", "S31", "S32"]
    assert metadata["localisation_confidence"].tolist() == pytest.approx(
        [0.97, 0.92, 0.94]
    )
    assert metadata["site_sequence"].tolist() == (
        _site_fixture("group")["Sequence window"].iloc[:3].tolist()
    )
    assert result.peptide_evidence is None
    assert result.phospho_matrix_candidate.to_numpy().tolist() == [
        [100.0, 101.0],
        [200.0, 202.0],
        [300.0, 303.0],
    ]
    diagnostics = result.quality_report.format_specific["maxquant"]
    assert isinstance(diagnostics, Mapping)
    columns = diagnostics["resolved_columns"]
    assert isinstance(columns, Mapping)
    assert columns["protein_accession"] == "Proteins"
    assert columns["site_position"] == "Positions within proteins"
    assert columns["leading_proteins"] == "Leading proteins"
    adaptation = diagnostics["adaptation"]
    assert isinstance(adaptation, Mapping)
    assert adaptation["identity_source"] == "protein_group"
    assert adaptation["protein_group_rows"] == 3
    assert adaptation["multi_window_rows"] == 1
    assert adaptation["multi_site_rows"] == 0


def test_maxquant_explicit_group_route_accepts_reduced_and_custom_headers() -> None:
    source = _site_fixture("group").iloc[:1].drop(columns="Leading proteins")
    for table, mapping in (
        (source, MaxQuantColumnMapping()),
        (
            source.rename(
                columns={"Proteins": "Members", "Positions within proteins": "Offsets"}
            ),
            MaxQuantColumnMapping(group_proteins="Members", group_positions="Offsets"),
        ),
    ):
        result = MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=table, column_mapping=mapping, input_layout="site_table"
            )
        )
        assert result.site_metadata_candidate["protein_accession"].tolist() == [
            "P11111"
        ]
        assert result.site_metadata_candidate["site"].tolist() == ["S10"]


def test_maxquant_rejects_malformed_group_pairings_with_source_rows() -> None:
    with pytest.raises(PhosPyInputError, match=r"5 retained row\(s\)") as caught:
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=FIXTURES / "phospho_sty_sites_group_invalid.txt"
            )
        )
    assert str(caught.value) == (
        "MaxQuant invalid identity in 5 retained row(s) using columns 'Proteins', "
        "'Positions within proteins', 'Leading proteins', 'Amino acid'; examples: "
        "id='30', id='31', id='32', id='33', id='34'; selected accession 'P22222' "
        "has no match in the protein group; selected accession 'P11111' has "
        "conflicting group positions; protein and position lists must have equal "
        "lengths; expected one protein accession, got ''; expected a positive "
        "one-based position, got '0'"
    )


@pytest.mark.parametrize("column", ["Protein", "Position"])
def test_maxquant_rejects_partial_scalar_schema(column: str) -> None:
    source = _site_fixture("scalar").drop(columns=column)
    with pytest.raises(
        PhosPyInputError, match="both scalar identity columns 'Protein' and 'Position'"
    ):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=source)
        )


def test_maxquant_rejects_invalid_scalar_rows_without_group_fallback() -> None:
    source = _site_fixture("scalar")
    malformed = pd.concat(
        [
            source.iloc[:1].assign(id="40", Protein=""),
            source.iloc[:1].assign(id="41", Protein="P11111;P22222-2"),
            source.iloc[:1].assign(id="42", Position=""),
            source.iloc[:1].assign(id="43", Position="10.5"),
            source.iloc[:1].assign(id="44", **{"Amino acid": "S;T"}),
        ],
        ignore_index=True,
    )
    with pytest.raises(
        PhosPyInputError,
        match=r"5 retained row\(s\).*'Protein'.*'Position'.*'Amino acid'",
    ) as caught:
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=malformed)
        )
    for row_id in ("40", "41", "42", "43", "44"):
        assert f"id={row_id!r}" in str(caught.value)


def test_maxquant_scalar_identity_can_differ_from_first_group_pair() -> None:
    source = _site_fixture("scalar").iloc[:1].assign(Protein="P22222-2", Position="25")
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=source)
    )
    assert result.site_metadata_candidate["protein_accession"].tolist() == ["P22222-2"]
    assert result.site_metadata_candidate["site"].tolist() == ["S25"]


def test_maxquant_caller_shaped_peptide_can_use_position_header() -> None:
    source = _depth_source([7]).rename(
        columns={"Positions within proteins": "Position"}
    )
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=source)
    )
    assert result.peptide_evidence is not None
    assert result.site_metadata_candidate["site"].tolist() == ["S10"]


@pytest.mark.parametrize(
    ("name", "site", "site_string"),
    [
        ("single", "S10", "S10"),
        ("peptide_sequence", "S10", "S10"),
        ("multisite", "S10,T12", "S10;T12"),
    ],
)
def test_maxquant_auto_prefers_peptide_sequence_over_scalar_headers(
    name: str, site: str, site_string: str
) -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / f"peptide_scalar_headers_{name}.txt"
        )
    )

    assert _maxquant_adaptation(result)["identity_source"] == "peptide_sites"
    assert result.site_metadata_candidate["site"].tolist() == [site]
    evidence = result.peptide_evidence
    assert evidence is not None
    assert evidence["site_string"].tolist() == [site_string]


def test_maxquant_auto_prefers_mapped_peptide_sequence() -> None:
    source = pd.read_csv(
        FIXTURES / "peptide_scalar_headers_single.txt", sep="\t"
    ).rename(columns={"Sequence": "Peptide"})
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=source,
            column_mapping=MaxQuantColumnMapping(peptide_sequence="Peptide"),
        )
    )
    assert result.peptide_evidence is not None
    assert _maxquant_adaptation(result)["identity_source"] == "peptide_sites"


@pytest.mark.parametrize(
    "mapping",
    [
        MaxQuantColumnMapping(modified_peptide_sequence="Modified sequence"),
        MaxQuantColumnMapping(unique_feature_id="Evidence ID"),
    ],
)
def test_maxquant_auto_peptide_mapping_requires_peptide_sequence(
    mapping: MaxQuantColumnMapping,
) -> None:
    source = pd.read_csv(FIXTURES / "peptide_scalar_headers_single.txt", sep="\t")
    source = source.drop(columns="Sequence").assign(**{"Evidence ID": "feature"})
    with pytest.raises(PhosPyInputError, match=r"column_mapping\.peptide_sequence"):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=source, column_mapping=mapping)
        )


def test_maxquant_explicit_layout_overrides_auto() -> None:
    source = FIXTURES / "peptide_scalar_headers_single.txt"
    peptide_result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=source, input_layout="peptide_evidence")
    )
    assert peptide_result.peptide_evidence is not None

    site_result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=source, input_layout="site_table")
    )
    public_result = import_maxquant_site_table(source)
    for result in (site_result, public_result):
        assert result.peptide_evidence is None
        assert _maxquant_adaptation(result)["identity_source"] == "scalar_pair"
        assert result.site_metadata_candidate["site"].tolist() == ["S10"]


@pytest.mark.parametrize("leading", [False, True])
def test_maxquant_peptide_lists_ignore_empty_tokens(leading: bool) -> None:
    source = pd.read_csv(FIXTURES / "peptide_trailing_separators.txt", sep="\t")
    if leading:
        source = source.assign(
            **{"Amino acid": ";S;T", "Positions within proteins": ";10;12"}
        )
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=source)
    )
    assert result.site_metadata_candidate["site"].tolist() == ["S10,T12"]
    evidence = result.peptide_evidence
    assert evidence is not None
    assert evidence["site_string"].tolist() == ["S10;T12"]


def test_maxquant_site_table_rejects_empty_list_elements() -> None:
    source = pd.read_csv(FIXTURES / "peptide_trailing_separators.txt", sep="\t")
    assert isinstance(source, pd.DataFrame)
    with pytest.raises(PhosPyInputError, match="amino_acid values must be one of"):
        import_maxquant_site_table(source)

    # Reach the group position parser with a valid site residue and accession list.
    source = source.assign(**{"Amino acid": "S", "Proteins": "P11111;P22222"})
    with pytest.raises(PhosPyInputError, match="positive one-based position, got ''"):
        import_maxquant_site_table(source)


def test_maxquant_site_table_honours_explicit_site_columns() -> None:
    source = (
        _site_fixture("scalar")
        .iloc[:1]
        .rename(
            columns={
                "Protein": "Accession",
                "Position": "Offset",
                "Amino acid": "Residue",
            }
        )
        .assign(Reported="S25", Accession="P22222-2", Offset="25")
    )
    request = MaxQuantPhosphositeImportRequest(
        source=source,
        input_layout="site_table",
        column_mapping=MaxQuantColumnMapping(
            protein_accession="Accession",
            site_position="Offset",
            amino_acid="Residue",
            modified_site="Reported",
        ),
    )
    result = MaxQuantPhosphositeImporter().run(request)
    assert result.site_metadata_candidate["protein_accession"].tolist() == ["P22222-2"]
    assert result.site_metadata_candidate["site"].tolist() == ["S25"]
    source["Reported"] = "S10"
    with pytest.raises(PhosPyInputError, match="'Reported' must agree with S25"):
        MaxQuantPhosphositeImporter().run(request)


@pytest.mark.parametrize(
    "field", ["peptide_sequence", "modified_peptide_sequence", "unique_feature_id"]
)
def test_maxquant_site_table_rejects_explicit_peptide_column_mappings(
    field: str,
) -> None:
    with pytest.raises(
        PhosPyInputError, match="site-table import does not accept peptide-evidence"
    ):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=FIXTURES / "phospho_sty_sites_scalar.txt",
                column_mapping=MaxQuantColumnMapping(
                    **{field: "Phospho (STY) Probabilities"}
                ),
                input_layout="site_table",
            )
        )


def test_maxquant_counts_blank_genes_after_requested_flag_policies() -> None:
    source = _site_fixture("scalar")
    source = pd.concat(
        [
            source,
            source.iloc[:1].assign(id="50", **{"Gene names": ""}),
            source.iloc[:1].assign(id="51", **{"Gene names": "  "}),
        ],
        ignore_index=True,
    )
    with pytest.raises(
        PhosPyInputError,
        match=r"2 retained row\(s\).*blank gene names.*'Gene names'.*id='50'.*id='51'",
    ):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=source)
        )
    with pytest.raises(
        PhosPyInputError, match=r"3 retained row\(s\).*blank gene names.*id='11'"
    ):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=source, reverse_policy="flag")
        )


def test_maxquant_explicit_blank_gene_error_preserves_counted_message() -> None:
    source = _site_fixture("scalar")
    source.loc[0, "Gene names"] = " "

    with pytest.raises(PhosPyInputError) as error:
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=source, blank_gene_policy="error")
        )

    assert str(error.value) == (
        "MaxQuant Gene names must contain non-empty values; 1 retained row(s) "
        "have blank gene names in column 'Gene names'; examples: id='10'"
    )


def test_maxquant_removes_blank_gene_rows_after_flag_removal() -> None:
    source = _site_fixture("scalar").rename(columns={"Gene names": "Symbol"})
    source = pd.concat(
        [
            source,
            source.iloc[:1].assign(id="50", Symbol=None),
            source.iloc[:1].assign(id="51", Symbol="  "),
        ],
        ignore_index=True,
    )
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=source,
            column_mapping=MaxQuantColumnMapping(gene_symbol="Symbol"),
            blank_gene_policy="remove",
        )
    )

    assert result.site_metadata_candidate.index.tolist() == ["10"]
    assert result.phospho_matrix_candidate.index.tolist() == ["10"]
    diagnostics = result.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    filtering = diagnostics["filtering"]
    assert filtering["blank_gene_policy"] == "remove"
    assert filtering["blank_gene_column"] == "Symbol"
    assert filtering["blank_gene_rows_removed"] == 2
    assert filtering["blank_gene_contaminant_rows_removed"] == 0
    assert filtering["blank_gene_reverse_rows_removed"] == 0
    assert filtering["removed_rows"] == 4
    assert filtering["retained_row_count"] == 1
    report = result.quality_report
    maxquant_quality = report.format_specific["maxquant"]
    assert isinstance(maxquant_quality, Mapping)
    assert maxquant_quality["filtering"] == filtering
    assert (report.rows_read, report.rows_retained, report.rows_dropped) == (5, 1, 4)
    assert result.warnings == (
        "MaxQuant removed 2 rows with blank gene names in column 'Symbol'.",
    )
    assert report.warnings == result.warnings


def test_maxquant_applies_blank_gene_policy_to_retained_contaminants() -> None:
    source = _site_fixture("scalar")
    named_contaminant = source.iloc[:1].assign(
        id="50", **{"Potential contaminant": "+"}
    )
    source = pd.concat([source, named_contaminant])

    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=source, contaminant_policy="flag", blank_gene_policy="remove"
        )
    )

    candidates = result.site_metadata_candidate
    assert candidates.index.tolist() == ["10", "50"]
    assert candidates["maxquant_potential_contaminant"].tolist() == [False, True]
    diagnostics = result.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    assert diagnostics["filtering"]["blank_gene_rows_removed"] == 1
    assert result.quality_report.flagged_rows.contaminant.count == 2
    assert result.quality_report.rows_dropped == 2


def test_maxquant_counts_each_flag_on_blank_gene_removals() -> None:
    source = _site_fixture("scalar")
    source.loc[1, "Potential contaminant"] = "+"
    named = source.iloc[:1].assign(id="50", **{"Potential contaminant": "+"})
    result = import_maxquant_site_table(
        pd.concat([source, named]),
        contaminant_policy="flag",
        reverse_policy="flag",
        blank_gene_policy="remove",
    )
    report = result.quality_report
    assert report.flagged_rows.contaminant.count == 3
    assert report.flagged_rows.reverse.count == 1
    for payload in (result.diagnostics, report.format_specific):
        filtering = payload["maxquant"]["filtering"]
        assert filtering["blank_gene_rows_removed"] == 2
        assert filtering["blank_gene_contaminant_rows_removed"] == 2
        assert filtering["blank_gene_reverse_rows_removed"] == 1
    assert result.warnings == report.warnings
    assert any(
        "Flags on those rows: 2 potential contaminant, 1 reverse." in warning
        for warning in result.warnings
    )


def test_maxquant_rejects_invalid_blank_gene_policy() -> None:
    with pytest.raises(PhosPyInputError) as error:
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=_site_fixture("scalar"), blank_gene_policy="flag"
            )
        )

    assert str(error.value) == (
        "maxquant import request blank_gene_policy must be one of: 'error', 'remove'"
    )


def test_maxquant_rejects_removing_all_remaining_blank_gene_rows() -> None:
    source = _site_fixture("scalar")
    source.loc[0, "Gene names"] = ""

    with pytest.raises(PhosPyInputError) as error:
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=source, blank_gene_policy="remove")
        )

    assert str(error.value) == (
        "MaxQuant importer removed all 1 remaining row(s) because gene names "
        "in column 'Gene names' were blank"
    )


@pytest.mark.parametrize("accessions", ["P28482", "P28482;P31749"])
def test_maxquant_requires_one_residue_per_peptide_position(accessions: str) -> None:
    source = _depth_source(
        [7], proteins=[accessions], residues=["S;"], positions=["10;12;"]
    )
    with pytest.raises(PhosPyInputError, match="same number of site tokens"):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(source=source)
        )


def test_maxquant_importer_supports_custom_column_mapping() -> None:
    source = pd.DataFrame(
        {
            "accession": ["Q16539", "P28482"],
            "symbol": ["MAPK14", "MAPK1"],
            "site_token": ["Y182", "T185"],
            "loc_percent": ["95", "92"],
            "pep": ["AAAAAYAAAA", "BBBBBTBBBB"],
            "mod_pep": ["AAAAA(ph)YAAAA", "BBBBB(ph)TBBBB"],
            "raw control": ["100", "110"],
            "raw stim": ["120", "130"],
            "contam": ["", ""],
            "rev": ["", ""],
        }
    )

    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=source,
            column_mapping=MaxQuantColumnMapping(
                protein_accession="accession",
                gene_symbol="symbol",
                modified_site="site_token",
                localisation_confidence="loc_percent",
                peptide_sequence="pep",
                modified_peptide_sequence="mod_pep",
                intensity_columns={
                    "raw control": "control",
                    "raw stim": "stim",
                },
                potential_contaminant="contam",
                reverse="rev",
            ),
            localisation_confidence_scale="percent",
            source_name="custom_maxquant",
        )
    )

    assert result.source_name == "custom_maxquant"
    assert result.sample_column_mapping == {
        "raw control": "control",
        "raw stim": "stim",
    }
    assert list(result.phospho_matrix_candidate.columns) == ["control", "stim"]
    assert result.site_metadata_candidate.loc[:, "site"].tolist() == ["Y182", "T185"]
    assert result.site_metadata_candidate.loc[
        :, "localisation_confidence"
    ].tolist() == (pytest.approx([0.95, 0.92]))


def test_maxquant_explicit_depth_mapping_emits_canonical_metadata_and_provenance() -> (
    None
):
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source([3, 4, 5]),
            column_mapping=_depth_mapping(kind=QUANTIFICATION_DEPTH_KIND_PEPTIDE_COUNT),
        )
    )

    metadata = result.site_metadata_candidate
    assert metadata.loc[:, "quantification_depth"].tolist() == pytest.approx(
        [3.0, 4.0, 5.0]
    )
    evidence = result.peptide_evidence
    assert evidence is not None
    assert evidence.loc[:, "quantification_depth"].tolist() == pytest.approx(
        [3.0, 4.0, 5.0]
    )
    maxquant_diagnostics = result.diagnostics["maxquant"]
    assert maxquant_diagnostics["resolved_columns"]["quantification_depth"] == "Depth"
    assert (
        maxquant_diagnostics["resolved_columns"]["quantification_depth_kind"]
        == QUANTIFICATION_DEPTH_KIND_PEPTIDE_COUNT
    )
    depth_diagnostics = maxquant_diagnostics["adaptation"]["quantification_depth"]
    assert depth_diagnostics["status"] == "reported"
    assert depth_diagnostics["source_column"] == "Depth"
    assert depth_diagnostics["output_column"] == "quantification_depth"
    assert depth_diagnostics["quantification_depth_kind"] == (
        QUANTIFICATION_DEPTH_KIND_PEPTIDE_COUNT
    )
    report_depth = result.quality_report.format_specific["maxquant"]["adaptation"][
        "quantification_depth"
    ]
    assert report_depth["source_column"] == "Depth"
    assert report_depth["output_column"] == "quantification_depth"


def test_maxquant_depth_mapping_is_optional_and_not_inferred() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=_depth_source([3, 4, 5]))
    )

    assert "quantification_depth" not in result.site_metadata_candidate.columns
    evidence = result.peptide_evidence
    assert evidence is not None
    assert "quantification_depth" not in evidence.columns
    maxquant_diagnostics = result.diagnostics["maxquant"]
    assert maxquant_diagnostics["resolved_columns"]["quantification_depth"] is None
    assert (
        maxquant_diagnostics["adaptation"]["quantification_depth"]["status"]
        == "not_mapped"
    )


@pytest.mark.parametrize(
    ("depth_values", "message"),
    (
        ([3, "", 5], "missing values"),
        ([3, "bad", 5], "numeric count values"),
        ([3, 0, 5], ">= 1"),
        ([3, 4.5, 5], "integer-valued"),
    ),
)
def test_maxquant_explicit_depth_mapping_rejects_invalid_counts(
    depth_values: list[object],
    message: str,
) -> None:
    with pytest.raises(PhosPyInputError, match=message):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=_depth_source(depth_values),
                column_mapping=_depth_mapping(),
            )
        )


def test_maxquant_depth_mapping_requires_explicit_supported_depth_kind() -> None:
    with pytest.raises(PhosPyInputError, match="quantification_depth_kind requires"):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=_depth_source([3, 4]),
                column_mapping=MaxQuantColumnMapping(
                    quantification_depth_kind=QUANTIFICATION_DEPTH_KIND_PSM_COUNT
                ),
            )
        )

    with pytest.raises(PhosPyInputError, match="quantification_depth_kind"):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=_depth_source([3, 4]),
                column_mapping=MaxQuantColumnMapping(quantification_depth="Depth"),
            )
        )

    with pytest.raises(PhosPyInputError, match="quantification_depth_kind"):
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=_depth_source([3, 4]),
                column_mapping=MaxQuantColumnMapping(
                    quantification_depth="Depth",
                    quantification_depth_kind="spectral_count",  # type: ignore[arg-type]
                ),
            )
        )


def test_maxquant_explicit_intensity_override_selects_lfq_columns() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_raw_and_lfq.txt",
            column_mapping=MaxQuantColumnMapping(
                intensity_columns={
                    "LFQ intensity Control": "control_lfq",
                    "LFQ intensity Stim": "stim_lfq",
                },
            ),
        )
    )

    assert result.sample_column_mapping == {
        "LFQ intensity Control": "control_lfq",
        "LFQ intensity Stim": "stim_lfq",
    }
    phospho = result.phospho_matrix_candidate
    assert list(phospho.columns) == ["control_lfq", "stim_lfq"]
    assert phospho.iloc[:, 0].tolist() == pytest.approx([100.0, 200.0])
    assert phospho.iloc[:, 1].tolist() == pytest.approx([120.0, 210.0])


def test_maxquant_lfq_intensity_columns_are_detected_when_raw_absent() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_lfq_only.txt"
        )
    )

    assert result.sample_column_mapping == {
        "LFQ intensity Control": "Control",
        "LFQ intensity Stim": "Stim",
    }
    phospho = result.phospho_matrix_candidate
    assert list(phospho.columns) == ["Control", "Stim"]
    assert phospho.iloc[:, 0].tolist() == pytest.approx([101.0, 202.0])
    assert phospho.iloc[:, 1].tolist() == pytest.approx([121.0, 222.0])


def test_maxquant_mixed_raw_and_lfq_detection_requires_explicit_mapping() -> None:
    with pytest.raises(PhosPyInputError) as error:
        MaxQuantPhosphositeImporter().run(
            MaxQuantPhosphositeImportRequest(
                source=FIXTURES / "phospho_sty_sites_raw_and_lfq.txt"
            )
        )
    assert str(error.value) == (
        "MaxQuant importer inferred multiple intensity columns for the same inferred "
        "sample IDs. Configure MaxQuantColumnMapping.intensity_columns to select one "
        "quantitative family or provide unique sample IDs. ambiguous_sample_ids="
        "'Control': Intensity Control, LFQ intensity Control; "
        "'Stim': Intensity Stim, LFQ intensity Stim"
    )


def test_maxquant_infers_one_per_experiment_family_without_multiplicity() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=_site_fixture("label_free"))
    )

    assert result.sample_column_mapping == {
        "Intensity A1.1": "A1.1",
        "Intensity A1.2": "A1.2",
    }
    diagnostics = result.diagnostics["maxquant"]
    assert isinstance(diagnostics, Mapping)
    assert diagnostics["excluded_multiplicity_columns"] == 6
    maxquant = result.quality_report.format_specific["maxquant"]
    assert isinstance(maxquant, Mapping)
    assert maxquant["excluded_multiplicity_columns"] == 6


def test_maxquant_multiplicity_only_table_reports_missing_counterparts() -> None:
    source = _site_fixture("label_free").drop(
        columns=["Intensity A1.1", "Intensity A1.2"]
    )
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(source)
    assert str(error.value) == (
        "MaxQuant multiplicity columns lack unsuffixed counterparts "
        "('Intensity ': 6). Pass intensity_columns."
    )
    header = "Intensity A1.1___1"
    result = import_maxquant_site_table(source, intensity_columns=[header])
    assert result.phospho_matrix_candidate.columns.tolist() == [header]


def test_maxquant_unpaired_counts_precede_duplicate_sample_ids() -> None:
    source = _site_fixture("reporter_ion").rename(
        columns={"Intensity Rep 1 horas": "LFQ intensity Rep 2 horas"}
    )
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(source)
    assert str(error.value) == (
        "MaxQuant multiplicity columns lack unsuffixed counterparts "
        "('Intensity ': 3, 'Reporter intensity corrected ': 48). Pass intensity_columns."
    )


def test_maxquant_rejects_multiple_prefixes_before_checking_nested_names() -> None:
    source = (
        _site_fixture("labelled")
        .loc[
            :,
            [
                "Protein",
                "Position",
                "Amino acid",
                "Gene names",
                "Localization prob",
                "Intensity L",
                "Intensity L A1.1",
                "Intensity A1.1",
            ],
        ]
        .rename(columns={"Intensity A1.1": "LFQ intensity A1.1"})
    )
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(source)
    assert str(error.value) == (
        "MaxQuant matched multiple intensity prefixes "
        "('Intensity ': 2, 'LFQ intensity ': 1). Pass intensity_columns."
    )
    headers = ["Intensity L", "Intensity L A1.1"]
    result = import_maxquant_site_table(source, intensity_columns=headers)
    assert result.phospho_matrix_candidate.columns.tolist() == headers


@pytest.mark.parametrize("fixture", ["label_totals", "experiment_totals"])
def test_maxquant_detects_nesting_with_either_total(fixture: str) -> None:
    source = _site_fixture(fixture)
    with pytest.raises(PhosPyInputError, match="nested: 4, non-nested: 2"):
        import_maxquant_site_table(source)
    headers = ["Intensity L A", "Intensity H B"]
    result = import_maxquant_site_table(source, intensity_columns=headers)
    assert result.phospho_matrix_candidate.columns.tolist() == headers


@pytest.mark.parametrize("short_name", ["Control", "Control 2", "2 horas", "horas"])
def test_maxquant_checks_every_whitespace_boundary(short_name: str) -> None:
    source = (
        _site_fixture("experiment_totals")
        .rename(
            columns={
                "Intensity A": "Intensity " + short_name,
                "Intensity B": "Intensity Control 2 horas",
            }
        )
        .drop(
            columns=["Intensity L A", "Intensity H A", "Intensity L B", "Intensity H B"]
        )
    )
    with pytest.raises(PhosPyInputError, match="nested: 1, non-nested: 1"):
        import_maxquant_site_table(source)
    headers = ["Intensity " + short_name, "Intensity Control 2 horas"]
    result = import_maxquant_site_table(source, intensity_columns=headers)
    assert result.phospho_matrix_candidate.columns.tolist() == headers


def test_maxquant_infers_complete_experiment_names_with_spaces() -> None:
    source = _site_fixture("reporter_ion").filter(regex="^(?!Reporter )")
    result = import_maxquant_site_table(source)
    assert result.phospho_matrix_candidate.columns.tolist() == [
        f"Rep {i} horas" for i in range(1, 5)
    ]


def test_maxquant_no_matching_prefix_requests_public_override() -> None:
    source = _site_fixture("label_free").filter(regex="^(?!Intensity )")
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(source)
    assert str(error.value) == (
        "MaxQuant importer could not infer intensity columns. Pass intensity_columns."
    )


def test_maxquant_localisation_probability_strings_become_threshold_ready_numeric() -> (
    None
):
    source = pd.DataFrame(
        {
            "Proteins": ["P28482", "P31749"],
            "Gene names": ["MAPK1", "AKT1"],
            "Amino acid": ["S", "S"],
            "Positions within proteins": ["10", "473"],
            "Phospho (STY) Probabilities": ["AAAAS(0.98)S(0.80)", "S(0.93)T(0.95)"],
            "Sequence": ["AAAAASAAAA", "BBBBBSBBBB"],
            "Modified sequence": ["AAAAA(ph)SAAAA", "BBBBB(ph)SBBBB"],
            "Intensity A": ["1.0", "2.0"],
            "Intensity B": ["3.0", "4.0"],
            "Potential contaminant": ["", ""],
            "Reverse": ["", ""],
        }
    )

    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=source)
    )

    confidence = result.site_metadata_candidate.loc[:, "localisation_confidence"]
    assert confidence.tolist() == pytest.approx([0.80, 0.93])
    assert all(isinstance(value, float) for value in confidence.tolist())
    assert all(0.0 <= float(value) <= 1.0 for value in confidence.tolist())
    assert result.diagnostics["localisation_confidence"]["scale"] == "probability"
    assert _maxquant_adaptation(result)["localisation_confidence"] == {
        "source_column": "Phospho (STY) Probabilities",
        "rules": ["minimum_candidate_probability"],
    }


@pytest.mark.parametrize("explicit_mapping", [False, True])
def test_maxquant_site_table_uses_probability_at_position_in_peptide(
    explicit_mapping: bool,
) -> None:
    source = _site_fixture("peptide_probabilities")
    mapping = MaxQuantColumnMapping()
    if explicit_mapping:
        source = source.assign(**{"Localization prob": "0.5"})
        mapping = MaxQuantColumnMapping(
            localisation_confidence="Phospho (STY) Probabilities"
        )
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(source=source, column_mapping=mapping)
    )

    confidence = result.site_metadata_candidate["localisation_confidence"]
    assert confidence.iloc[:2].tolist() == pytest.approx([0.977, 0.997])
    assert pd.isna(confidence.iloc[2])
    assert result.quality_report.localisation_confidence.missing_count == 1
    adaptation = _maxquant_adaptation(result)
    assert adaptation["identity_source"] == "scalar_pair"
    assert adaptation["localisation_confidence"] == {
        "source_column": "Phospho (STY) Probabilities",
        "rules": ["probability_at_position_in_peptide"],
    }


@pytest.mark.parametrize(
    ("position", "reason"),
    [
        ("6", "position 6 points to 'T', expected 'S'"),
        ("99", "position 99 exceeds peptide length 7"),
        ("abc", "values must be positive integers"),
        ("2", "position 2 points to 'A', expected 'S'"),
    ],
)
def test_maxquant_rejects_invalid_peptide_index(position: str, reason: str) -> None:
    source = (
        _site_fixture("peptide_probabilities")
        .iloc[:1]
        .assign(
            **{
                "Phospho (STY) Probabilities": "AAAS(0.984)PT(0.016)K",
                "Position in peptide": position,
            }
        )
    )
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(source)
    assert "1 retained row(s)" in str(error.value)
    assert "examples: id='0'" in str(error.value)
    assert reason in str(error.value)


def test_maxquant_counts_invalid_peptide_indices_with_mapped_source_ids() -> None:
    source = _site_fixture("peptide_probabilities").rename(
        columns={"id": "Row", "Amino acid": "Residue"}
    )
    source["Position in peptide"] = ["6", "99", "abc"]
    source["Row"] = ["site-31", "site-42", "site-53"]
    with pytest.raises(PhosPyInputError) as error:
        import_maxquant_site_table(
            source, column_mapping={"row_id": "Row", "amino_acid": "Residue"}
        )
    assert (
        "3 retained row(s) using columns 'Position in peptide', 'Phospho (STY) Probabilities', "
        "'Residue'; examples: Row='site-31', Row='site-42', Row='site-53'"
    ) in str(error.value)


def test_maxquant_matches_indexed_residue_case_insensitively() -> None:
    source = (
        _site_fixture("peptide_probabilities")
        .iloc[:1]
        .assign(**{"Phospho (STY) Probabilities": "AAAs(0.984)PT(0.016)K"})
    )
    result = import_maxquant_site_table(source)
    assert result.site_metadata_candidate["localisation_confidence"].iloc[
        0
    ] == pytest.approx(0.984)


def test_maxquant_site_table_probability_strings_require_position_in_peptide() -> None:
    source = _site_fixture("peptide_probabilities").drop(columns="Position in peptide")
    with pytest.raises(PhosPyInputError, match="requires 'Position in peptide'"):
        import_maxquant_site_table(source)

    direct = import_maxquant_site_table(source.assign(**{"Localization prob": "0.91"}))
    assert direct.site_metadata_candidate["localisation_confidence"].tolist() == (
        pytest.approx([0.91, 0.91, 0.91])
    )
    assert _maxquant_adaptation(direct)["localisation_confidence"] == {
        "source_column": "Localization prob",
        "rules": ["direct"],
    }


@pytest.mark.parametrize("route", ["scalar", "group"])
@pytest.mark.parametrize("policy", ["remove", "flag", "error"])
@pytest.mark.parametrize(
    ("name", "prefix", "row_id"),
    [("reverse", "REV__", "7035"), ("contaminant", "CON__", "7036")],
)
def test_maxquant_carried_accession_policy(
    route: str, policy: str, name: str, prefix: str, row_id: str
) -> None:
    source = _site_fixture("prefix_flags")
    source = source.loc[source["id"].isin([row_id, "7038"])].copy()
    if route == "group":
        source = source.drop(columns=["Protein", "Position"])
        if policy == "flag" and name == "reverse":
            with pytest.raises(PhosPyInputError) as caught:
                import_maxquant_site_table(source, reverse_policy=policy)
            assert str(caught.value) == (
                "MaxQuant invalid identity in 1 retained row(s) using columns "
                "'Proteins', 'Positions within proteins', 'Leading proteins', "
                "'Amino acid'; examples: id='7035'; selected accession 'REV__H3BV60' "
                "has no match in the protein group. Among the failing rows, "
                'reverse_policy="flag" kept 1 and contaminant_policy="flag" kept 0, '
                'and switching the corresponding policy to "remove" drops those rows.'
            )
            source.loc[source["id"] == row_id, "Proteins"] = "REV__H3BV60"
    kwargs = {f"{name}_policy": policy}
    if policy == "error":
        with pytest.raises(PhosPyInputError, match=rf"1 (potential )?{name} row"):
            import_maxquant_site_table(source, **kwargs)
        return
    result = import_maxquant_site_table(source, **kwargs)
    label = "potential_contaminant" if name == "contaminant" else name
    counts = result.diagnostics["maxquant"]["filtering"]
    assert counts[f"{label}_prefix_rows"] == 1
    assert counts[f"{label}_flag_rows"] == 0
    assert result.quality_report.format_specific["maxquant"]["filtering"] == counts
    warnings = [
        message
        for message in result.warnings
        if "carried accession prefixes" in message
    ]
    assert len(warnings) == 1 and f"{prefix}: 1 row(s) (id='{row_id}')" in warnings[0]
    metadata = result.site_metadata_candidate
    if policy == "remove":
        assert metadata["protein_accession"].tolist() == ["P55555"]
    else:
        assert metadata[f"maxquant_{label}"].tolist() == [True, False]


def test_maxquant_scalar_identity_error_counts_only_failing_flagged_rows() -> None:
    source = _site_fixture("prefix_flags")
    source.loc[source["id"] != "7036", "Position"] = "0"
    with pytest.raises(PhosPyInputError) as caught:
        import_maxquant_site_table(
            source, reverse_policy="flag", contaminant_policy="flag"
        )
    assert str(caught.value) == (
        "MaxQuant invalid identity in 3 retained row(s) using columns "
        "'Protein', 'Position', 'Amino acid'; examples: id='7035', id='7037', "
        "id='7038'; "
        + "; ".join(["expected a positive one-based position, got '0'"] * 3)
        + '. Among the failing rows, reverse_policy="flag" kept 1 and '
        'contaminant_policy="flag" kept 1, and switching the corresponding '
        'policy to "remove" drops those rows.'
    )


@pytest.mark.parametrize(
    "accession_column", ["Protein", "Leading proteins", "Proteins"]
)
@pytest.mark.parametrize(
    "has_flags", [True, False], ids=["flag-columns", "no-flag-columns"]
)
@pytest.mark.parametrize("has_prefixes", [True, False], ids=["prefixes", "no-prefixes"])
def test_maxquant_flagged_rows_report_sources(
    accession_column: str, has_flags: bool, has_prefixes: bool
) -> None:
    source = _site_fixture("prefix_flags")
    if accession_column == "Proteins":
        source["Proteins"] = source["Protein"]
        source["Positions within proteins"] = source["Position"]
        source = source.drop(columns=["Leading proteins"])
    if accession_column != "Protein":
        source = source.drop(columns=["Protein", "Position"])
    if not has_prefixes:
        source = source.loc[source["id"].isin(["7037", "7038"])].copy()
        source.loc[source["id"] == "7037", "Reverse"] = "+"
    if not has_flags:
        source = source.drop(columns=["Reverse", "Potential contaminant"])

    flags = import_maxquant_site_table(source).quality_report.flagged_rows
    for metric, column, count in (
        (flags.reverse, "Reverse", int(has_prefixes or has_flags)),
        (
            flags.contaminant,
            "Potential contaminant",
            int(has_prefixes) + int(has_flags),
        ),
    ):
        assert metric.status == IMPORTER_QUALITY_STATUS_REPORTED
        assert metric.policy == "remove"
        assert metric.count == count
        assert metric.source_column == (column if has_flags else accession_column)
        if not has_flags:
            assert metric.reason == (
                f"MaxQuant {column.lower()} column was not found. "
                "Count derived from carried accession prefixes"
            )
        elif has_prefixes:
            assert (
                metric.reason
                == f"{column.lower()} count includes carried accession prefix matches"
            )
        else:
            assert metric.reason is None


def test_maxquant_absent_flag_columns_use_only_exact_carried_prefixes() -> None:
    source = _site_fixture("prefix_flags").drop(
        columns=["Reverse", "Potential contaminant"]
    )
    source.loc[source["id"] == "7037", "Protein"] = "rev__P33333"
    result = import_maxquant_site_table(source)
    assert result.site_metadata_candidate["protein_accession"].tolist() == [
        "rev__P33333",
        "P55555",
    ]
    assert result.quality_report.flagged_rows.reverse.count == 1
    assert result.quality_report.flagged_rows.contaminant.count == 1
    assert (
        sum("only prefix-derived handling" in warning for warning in result.warnings)
        == 2
    )


def test_matching_column_and_prefix_count_once_under_each_policy() -> None:
    source = _site_fixture("prefix_flags")
    source.loc[source["id"] == "7035", "Reverse"] = "+"
    source.loc[source["id"] == "7036", "Potential contaminant"] = "+"
    result = import_maxquant_site_table(source)
    counts = result.diagnostics["maxquant"]["filtering"]
    assert counts["reverse_rows"] == counts["reverse_flag_rows"] == 1
    assert (
        counts["potential_contaminant_rows"]
        == counts["potential_contaminant_flag_rows"]
        == 2
    )
    assert (
        counts["reverse_prefix_rows"]
        == counts["potential_contaminant_prefix_rows"]
        == 0
    )
    assert all(
        "carried accession prefixes" not in warning for warning in result.warnings
    )


def test_maxquant_contaminants_and_reverse_hits_are_removed_by_default() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_standard.txt"
        )
    )

    metadata = result.site_metadata_candidate
    assert metadata.loc[:, "gene_symbol"].tolist() == ["MAPK1", "AKT1"]
    filtering = result.diagnostics["maxquant"]["filtering"]
    assert filtering["potential_contaminant_rows"] == 1
    assert filtering["reverse_rows"] == 1
    assert filtering["removed_rows"] == 2

    report = result.quality_report
    assert report.row_count_status == IMPORTER_QUALITY_STATUS_REPORTED
    assert report.rows_read == 4
    assert report.rows_retained == 2
    assert report.rows_dropped == 2
    assert [
        (column.source_column, column.sample_id)
        for column in report.detected_intensity_columns
    ] == [
        ("Intensity Control", "Control"),
        ("Intensity Stim", "Stim"),
    ]
    assert report.missing_intensity.total_missing_values == 0
    assert report.localisation_confidence.source_column == "Localization prob"
    assert report.localisation_confidence.row_count == 2
    assert report.flagged_rows.contaminant.status == (IMPORTER_QUALITY_STATUS_REPORTED)
    assert report.flagged_rows.contaminant.count == 1
    assert report.flagged_rows.contaminant.source_column == "Potential contaminant"
    assert report.flagged_rows.contaminant.policy == "remove"
    assert report.flagged_rows.reverse.count == 1
    assert report.flagged_rows.reverse.source_column == "Reverse"
    assert report.flagged_rows.reverse.policy == "remove"
    assert report.flagged_rows.decoy.status == IMPORTER_QUALITY_STATUS_NOT_APPLICABLE
    assert report.format_specific["maxquant"]["filtering"]["removed_rows"] == 2


def test_maxquant_contaminants_and_reverse_hits_can_be_flagged() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_standard.txt",
            contaminant_policy="flag",
            reverse_policy="flag",
        )
    )

    metadata = result.site_metadata_candidate
    assert metadata.shape[0] == 4
    assert metadata.loc[:, "maxquant_potential_contaminant"].tolist() == [
        False,
        False,
        True,
        False,
    ]
    assert metadata.loc[:, "maxquant_reverse"].tolist() == [
        False,
        False,
        False,
        True,
    ]
    evidence = result.peptide_evidence
    assert evidence is not None
    assert "maxquant_potential_contaminant" in evidence.columns
    assert "maxquant_reverse" in evidence.columns
    assert result.quality_report.rows_retained == 4
    assert result.quality_report.rows_dropped == 0
    assert result.quality_report.flagged_rows.contaminant.policy == "flag"
    assert result.quality_report.flagged_rows.reverse.policy == "flag"


def test_maxquant_multisite_rows_are_retained_as_peptide_evidence() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=FIXTURES / "phospho_sty_sites_multisite.txt"
        )
    )

    metadata = result.site_metadata_candidate
    assert metadata.loc[:, "site"].tolist() == ["S10,T12", "S473"]
    evidence = result.peptide_evidence
    assert evidence is not None
    assert evidence.loc[:, "site_string"].tolist() == ["S10;T12", "S473"]
    assert evidence.loc[:, "site_id"].tolist() == ["MAPK1;S10,T12;", "AKT1;S473;"]
    assert evidence.loc[:, "multi_site"].tolist() == [True, False]
    assert any("multi-site candidates" in warning for warning in result.warnings)


def test_maxquant_depth_survives_dataset_build_without_protein_group_multiplication() -> (
    None
):
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source(
                [7],
                proteins=["P28482;P28482-2"],
                genes=["MAPK1"],
                residues=["S"],
                positions=[10],
            ),
            column_mapping=_depth_mapping(),
        )
    )
    dataset = _build_dataset(result, site_resolution_mode="site_level_resolved")

    metadata = dataset.site_metadata
    assert metadata.loc[:, "quantification_depth"].tolist() == pytest.approx([7.0])
    assert (
        result.diagnostics["maxquant"]["adaptation"][
            "protein_group_rows_collapsed_to_first_accession"
        ]
        == 1
    )


def test_maxquant_site_matrix_aggregate_preserves_identical_depth_without_summing() -> (
    None
):
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source(
                [7, 7],
                proteins=["P28482", "P28482"],
                genes=["MAPK1", "MAPK1"],
                residues=["S", "S"],
                positions=[10, 10],
            ),
            column_mapping=_depth_mapping(),
        )
    )

    dataset = _build_dataset(
        result,
        site_resolution_mode="site_level_resolved",
        site_matrix_duplicate_policy="aggregate_mean",
    )

    metadata = dataset.site_metadata
    assert metadata.shape[0] == 1
    assert pd.api.types.is_numeric_dtype(metadata.loc[:, "quantification_depth"].dtype)
    assert metadata.loc[:, "quantification_depth"].tolist() == pytest.approx([7.0])


def test_maxquant_site_matrix_aggregate_marks_conflicting_depth_unavailable() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source(
                [7, 9],
                proteins=["P28482", "P28482"],
                genes=["MAPK1", "MAPK1"],
                residues=["S", "S"],
                positions=[10, 10],
            ),
            column_mapping=_depth_mapping(),
        )
    )

    dataset = _build_dataset(
        result,
        site_resolution_mode="site_level_resolved",
        site_matrix_duplicate_policy="aggregate_mean",
    )

    metadata = dataset.site_metadata
    assert metadata.shape[0] == 1
    assert pd.api.types.is_numeric_dtype(metadata.loc[:, "quantification_depth"].dtype)
    assert pd.isna(metadata.loc[:, "quantification_depth"].iloc[0])


def test_maxquant_peptide_evidence_build_preserves_identical_collapsed_depth() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source(
                [7, 7],
                proteins=["P28482", "P28482"],
                genes=["MAPK1", "MAPK1"],
                residues=["S", "S"],
                positions=[10, 10],
            ),
            column_mapping=_depth_mapping(),
        )
    )

    dataset = _build_dataset(
        result,
        site_resolution_mode=DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE,
    )

    metadata = dataset.site_metadata
    assert metadata.shape[0] == 1
    assert metadata.loc[:, "display_id"].tolist() == ["MAPK1;S10;"]
    assert metadata.loc[:, "quantification_depth"].tolist() == pytest.approx([7.0])


def test_maxquant_peptide_evidence_build_marks_conflicting_depth_unavailable() -> None:
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source(
                [7, 9],
                proteins=["P28482", "P28482"],
                genes=["MAPK1", "MAPK1"],
                residues=["S", "S"],
                positions=[10, 10],
            ),
            column_mapping=_depth_mapping(),
        )
    )

    dataset = _build_dataset(
        result,
        site_resolution_mode=DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE,
    )

    metadata = dataset.site_metadata
    assert metadata.shape[0] == 1
    assert pd.isna(metadata.loc[:, "quantification_depth"].iloc[0])


def test_maxquant_split_multisite_depth_is_unavailable_without_count_multiplication() -> (
    None
):
    result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source(
                [7],
                proteins=["P28482"],
                genes=["MAPK1"],
                residues=["S"],
                positions=[10],
            ).assign(
                Sequence="AAAAASASAAAA",
                **{
                    "Modified sequence": "AAAAAS(ph)AS(ph)AAAA",
                    "Modified site": "S10;S12",
                },
            ),
            column_mapping=_depth_mapping(),
        )
    )

    dataset = _build_dataset(
        result,
        site_resolution_mode=DATASET_SITE_RESOLUTION_MODE_PEPTIDE_EVIDENCE,
        multi_site_policy=DATASET_MULTI_SITE_POLICY_SPLIT,
    )

    metadata = dataset.site_metadata.sort_index()
    assert metadata.loc[:, "display_id"].tolist() == ["MAPK1;S10;", "MAPK1;S12;"]
    assert metadata.loc[:, "quantification_depth"].isna().all()


def test_maxquant_imported_depth_supports_downstream_depth_aware_differential() -> None:
    import_result = MaxQuantPhosphositeImporter().run(
        MaxQuantPhosphositeImportRequest(
            source=_depth_source([3, 4, 5, 6, 7]),
            column_mapping=_depth_mapping(),
        )
    )
    dataset = _build_dataset(import_result, site_resolution_mode="site_level_resolved")

    result = DifferentialAnalysisWorkflow().run(
        DifferentialAnalysisRequest(
            dataset=dataset,
            design=_depth_design(),
            contrasts=(
                Contrast(
                    name="B_vs_A",
                    numerator_condition="B",
                    denominator_condition="A",
                ),
            ),
            config=DifferentialAnalysisConfig(
                empirical_bayes=EmpiricalBayesConfig(
                    trend=True,
                    trend_covariate=(
                        EMPIRICAL_BAYES_TREND_COVARIATE_QUANTIFICATION_DEPTH
                    ),
                    quantification_depth_kind=QUANTIFICATION_DEPTH_KIND_PSM_COUNT,
                ),
            ),
        )
    )

    diagnostics = result.quantification_depth_trend_diagnostics
    assert diagnostics is not None
    assert diagnostics.quantification_depth.tolist() == pytest.approx(
        [3.0, 4.0, 5.0, 6.0, 7.0]
    )
    assert diagnostics.quantification_depth_kind == QUANTIFICATION_DEPTH_KIND_PSM_COUNT
    assert "B_vs_A" in result.contrast_tables
