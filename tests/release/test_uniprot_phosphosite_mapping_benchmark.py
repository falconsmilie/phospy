"""Regression assertions for the UniProtKB phosphosite mapping benchmark.

The frozen fixture is run through the public MaxQuant importer and the
analysis-ready dataset builder by the benchmark entry point, and its
expectations are asserted at each observable boundary and in the benchmark
output. The expected values come from ``expected_results.json``, which was
prepared without PhosPy. This is regression evidence for PhosPy's mapping
behaviour and for the benchmark's own accounting. It is not external parity.
"""

from __future__ import annotations

import ast
import csv
import hashlib
import importlib.util
import json
import shutil
import socket
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

pytestmark = [pytest.mark.release_gate, pytest.mark.reproducibility]

ROOT = Path(__file__).resolve().parents[2]
FIXTURE_DIR = ROOT / "tests" / "fixtures" / "uniprot_phosphosite_mapping"
SCRIPT = ROOT / "benchmarks" / "measure_uniprot_phosphosite_mapping.py"
PACKAGE_DIR = ROOT / "benchmarks" / "uniprot_phosphosite_mapping"
MAIN_TABLE = "inputs/phospho_sty_sites.txt"
EXPECTED_RESULTS = "expected/expected_results.json"
EXPECTED = json.loads((FIXTURE_DIR / EXPECTED_RESULTS).read_text(encoding="utf-8"))
CASES = EXPECTED["cases"]
MODES = ("without_fasta", "with_fasta")
CORRUPTION_COVERS = {"residue_error", "coordinate_error"}


def _case_id(case: dict[str, Any]) -> str:
    return str(case["case_id"])


def _load_benchmark() -> ModuleType:
    name = "uniprot_phosphosite_mapping_benchmark_under_test"
    spec = importlib.util.spec_from_file_location(name, SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def benchmark() -> ModuleType:
    return _load_benchmark()


@pytest.fixture(scope="module")
def fixture_run(benchmark: ModuleType) -> Any:
    return benchmark.run_fixture()


@pytest.fixture(scope="module")
def scientific(fixture_run: Any) -> dict[str, Any]:
    return fixture_run.report["scientific_output"]


def _table(scientific: dict[str, Any], table_id: str) -> dict[str, Any]:
    return next(
        table for table in scientific["tables"] if table["table_id"] == table_id
    )


def _record(scientific: dict[str, Any], case: dict[str, Any]) -> dict[str, Any]:
    table = _table(scientific, case["table_id"])
    return next(row for row in table["rows"] if row["row_id"] == case["row_id"])


def _summary(table: dict[str, Any], population: str) -> dict[str, Any]:
    return next(
        summary for summary in table["summaries"] if summary["population"] == population
    )


def _repin(fixture_dir: Path, relative_path: str) -> None:
    """Record the current digest of one fixture file in the copied manifest."""

    manifest_path = fixture_dir / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    digest = hashlib.sha256((fixture_dir / relative_path).read_bytes()).hexdigest()
    for entry in manifest["files"]:
        if entry["relative_path"] == relative_path:
            entry["sha256"] = digest
    manifest_path.write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n"
    )


def _copy_fixture(tmp_path: Path) -> Path:
    return Path(shutil.copytree(FIXTURE_DIR, tmp_path / "fixture"))


def _shift_position(fixture_dir: Path, *, row_id: str, position: str) -> None:
    """Introduce a coordinate error into one row of the copied main table."""

    path = fixture_dir / MAIN_TABLE
    lines = path.read_bytes().decode("utf-8-sig").split("\n")
    header = lines[0].split("\t")
    for index, line in enumerate(lines[1:], start=1):
        cells = line.split("\t")
        if len(cells) == len(header) and cells[header.index("id")] == row_id:
            cells[header.index("Position")] = position
            cells[header.index("Positions within proteins")] = position
            lines[index] = "\t".join(cells)
    path.write_bytes(("﻿" + "\n".join(lines)).encode("utf-8"))
    _repin(fixture_dir, MAIN_TABLE)


def test_fixture_command_verifies_every_expectation(scientific: dict[str, Any]) -> None:
    verification = scientific["fixture_verification"]

    assert verification["status"] == "verified"
    assert verification["cases"] == len(CASES) == 36
    assert verification["checks_failed"] == 0
    assert verification["failed_checks"] == []
    assert verification["checks_run"] == len(verification["checks"]) > 400
    # Every check names who produced the value it tests.
    assert set(verification["checks_by_owner"]) == {
        "benchmark",
        "phospy_builder",
        "phospy_fasta_stage",
        "phospy_importer",
    }
    assert all(owner["run"] > 0 for owner in verification["checks_by_owner"].values())


def test_main_table_runs_once_with_exclusions_and_isolated_tables_alone(
    scientific: dict[str, Any],
) -> None:
    declared = {table["table_id"]: table["run"] for table in EXPECTED["input_tables"]}
    observed = {table["table_id"]: table["run"] for table in scientific["tables"]}

    assert observed == declared
    assert observed["main"] == "with_benchmark_exclusions"
    assert (
        sum(run == "alone_without_benchmark_exclusions" for run in observed.values())
        == 4
    )
    for table in scientific["tables"]:
        # Every table is built with and without the reference FASTA.
        assert tuple(table["workflow"]["builds"]) == MODES
        assert all(
            build["outcome"] in {"built", "build_fails"}
            for build in table["workflow"]["builds"].values()
        )


@pytest.mark.parametrize("case", CASES, ids=_case_id)
def test_case_identity_window_and_annotation_equal_expected_results(
    case: dict[str, Any], scientific: dict[str, Any]
) -> None:
    record = _record(scientific, case)

    assert record["input"] == case["input"]
    assert record["reference"] == case["reference_expectation"]
    assert record["benchmark"] == case["benchmark_expectation"]


@pytest.mark.parametrize("case", CASES, ids=_case_id)
def test_case_workflow_boundaries_equal_expected_results(
    case: dict[str, Any], scientific: dict[str, Any]
) -> None:
    workflow = _record(scientific, case)["workflow"]
    assumed = case["workflow_expectation"]

    assert workflow["benchmark_exclusion"] == assumed["benchmark_exclusion"]
    assert workflow["importer_outcome"] == assumed["importer_outcome"]
    if assumed["candidate"] is None:
        assert workflow["candidate"] is None
    else:
        candidate = workflow["candidate"]
        for key in ("row_id", "protein_accession", "site", "site_sequence"):
            assert candidate[key] == assumed["candidate"][key]
        assert candidate["localisation_confidence"] == float(
            assumed["candidate"]["localisation_confidence"]
        )
    assert workflow["builder_outcome"] == assumed["builder_outcome"]
    assert workflow["build_failure"] == assumed["build_failure"]
    assert workflow["fasta_stage_status"] == assumed["fasta_stage_status"]

    output = assumed["expected_output"]
    for mode in MODES:
        observed = workflow["output"][mode]
        if output is None or output.get("applies_to", mode) != mode:
            assert observed is None
            continue
        for key in (
            "protein_accession",
            "site",
            "site_sequence",
            "site_sequence_origin",
            "value_handling",
        ):
            assert observed[key] == output[key]
        # Built rows that supplied a window carry it through unchanged.
        if output["value_handling"] == "preserved":
            assert all(observed["preserved"].values())


def test_excluded_rows_are_rejected_by_phospy_when_passed_alone(
    scientific: dict[str, Any],
) -> None:
    probes = {
        (probe["table_id"], probe["row_id"]): probe
        for probe in scientific["exclusion_probes"]
    }
    excluded = [
        case for case in CASES if case["workflow_expectation"]["benchmark_exclusion"]
    ]

    assert len(excluded) == len(probes) == 4
    for case in excluded:
        probe = probes[(case["table_id"], case["row_id"])]
        assert (
            probe["outcome_if_not_excluded"]
            == (case["workflow_expectation"]["outcome_if_not_excluded"])
        )
    assert {
        probe["outcome_if_not_excluded"]["reason"] for probe in probes.values()
    } == {
        "blank_gene_name",
        "site_sequence_invalid_characters",
        "localisation_below_threshold",
    }


def test_main_table_row_ledger_reconciles_every_row(scientific: dict[str, Any]) -> None:
    main = _table(scientific, "main")
    declared = next(
        table for table in EXPECTED["input_tables"] if table["table_id"] == "main"
    )["expected_counts"]
    attrition = main["attrition"]
    counts = attrition["counts"]

    for key, value in declared.items():
        assert counts[key] == value, key
    # The stages add up, each in its own unit.
    assert (
        counts["rows"]
        == counts["excluded_before_import"] + counts["passed_to_importer"]
    )
    assert counts["passed_to_importer"] == counts["importer_candidates"] + sum(
        counts["removed_by_importer"].values()
    )
    assert counts["importer_candidates"] == (
        counts["excluded_before_build"] + counts["passed_to_builder"]
    )
    assert attrition["unexplained_attrition"] == {
        "rows": 0,
        "row_ids": [],
        "definition": attrition["unexplained_attrition"]["definition"],
    }
    assert attrition["lineage_unavailable"]["site_keys"] == 0
    importer = attrition["reconciliation"]["importer"]
    assert importer["owner"] == "phospy_importer"
    assert importer["benchmark_reading_agrees_with_importer_report"] is True
    for mode in MODES:
        builder = attrition["reconciliation"]["builder"][mode]
        assert builder["rows_passed"] == builder["site_keys_built"] == 24
        assert builder["rows_passed_unit"] == "candidate row"
        assert builder["site_keys_built_unit"] == "site key"
        assert builder["rows_consolidated_into_a_shared_site_key"] == 0
        assert builder["source_rows_without_a_site_key"] == []
        assert builder["lineage"]["routes_agree"] is True
        assert builder["reported_by_builder"]["site_attrition_summary"] == {
            "input_rows": 24,
            "output_rows": 24,
            "rows_removed_during_preprocessing": 0,
            "rows_removed_invalid_or_missing_site_identifiers": 0,
            "duplicate_sites_merged_or_resolved": 0,
        }


def test_isolated_tables_show_where_phospy_rejects_or_derives(
    scientific: dict[str, Any],
) -> None:
    for declared in EXPECTED["input_tables"]:
        if "expected_run_outcome" not in declared:
            continue
        table = _table(scientific, declared["table_id"])
        assert table["workflow"]["run_outcome"] == declared["expected_run_outcome"]
        for mode in MODES:
            build = table["workflow"]["builds"][mode]
            if build["outcome"] == "build_fails":
                # The rejection is attributed from the public exception.
                assert build["failure"]["reason"] != "unclassified"
                assert "PhosPyError" in build["failure"]["public_error_types"]
                assert build["failure"]["message"]

    derived = _table(scientific, "isolated-interior-site-without-window")
    output = derived["rows"][0]["workflow"]["output"]
    assert output["without_fasta"] is None
    assert output["with_fasta"]["site_sequence_origin"] == "derived_by_phospy"
    assert (
        output["with_fasta"]["site_sequence"]
        == (derived["rows"][0]["reference"]["reference_window"])
    )
    # The window PhosPy derived is compared with the reference like any other.
    assert derived["rows"][0]["stages"]["dataset"]["with_fasta"]["window_outcome"] == (
        "window_agreement"
    )


def test_fasta_stage_statuses_are_read_per_row_and_recomputed(
    scientific: dict[str, Any],
) -> None:
    main = _table(scientific, "main")
    stage = main["workflow"]["builds"]["with_fasta"]["fasta_stage"]

    assert stage["owner"] == "phospy_fasta_stage"
    assert stage["available"] is True
    assert stage["fasta_sha256_equals_reference_file"] is True
    assert stage["flank_size"] == 15
    assert stage["status_counts"] == {
        "accession_not_found": 6,
        "existing_sequence_conflict": 1,
        "insufficient_flanking_sequence": 4,
        "residue_mismatch": 3,
        "resolved": 9,
        "site_out_of_bounds": 1,
    }
    builds = main["workflow"]["builds"]
    summary = builds["with_fasta"]["reported_by_builder"][
        "site_sequence_resolution_summary"
    ]
    assert (
        summary["provided_by_input"] == summary["final_sequence_complete_sites"] == 24
    )
    assert summary["unresolved"] == 0
    validation = summary["fasta_validation"]
    statuses = stage["status_counts"]
    assert validation["status"] == "available"
    assert validation["counting_unit"] == "FASTA stage input row"
    assert validation["counts"] == {
        "confirmed_supplied": statuses["resolved"],
        "conflicting_window": statuses["existing_sequence_conflict"],
        "residue_mismatch": statuses["residue_mismatch"],
        "site_out_of_bounds": statuses["site_out_of_bounds"],
        "comparison_unavailable": statuses["accession_not_found"]
        + statuses["insufficient_flanking_sequence"],
        "skipped": 0,
        "filled_from_fasta": 0,
    }
    assert sum(validation["counts"].values()) == validation["denominator"] == 24
    without = builds["without_fasta"]["reported_by_builder"][
        "site_sequence_resolution_summary"
    ]
    assert without["fasta_validation"]["status"] == "not_run"
    recomputed = stage["recomputed_by_benchmark"]
    assert recomputed["owner"] == "benchmark"
    assert recomputed["rows_compared"] == recomputed["rows_agreeing"] == 24
    assert recomputed["status_counts"] == stage["status_counts"]
    assert "fasta_stage" not in main["workflow"]["builds"]["without_fasta"]


def test_summaries_give_counts_denominators_and_units(
    scientific: dict[str, Any],
) -> None:
    main = _table(scientific, "main")
    staged = _summary(main, "staged_table")

    assert main["outcome_counts_all_rows"] == EXPECTED["expected_outcome_counts"]
    assert staged["counting_unit"] == "staged table row"
    assert (staged["rows"], staged["rows_not_evaluated"], staged["rows_compared"]) == (
        31,
        2,
        29,
    )
    mapping = staged["mapping"]
    assert mapping["owner"] == "benchmark"
    assert mapping["counts"] == {
        "sequence_agreement": 17,
        "sequence_disagreement": 4,
        "ambiguous": 3,
        "unresolved": 5,
    }
    assert mapping["reasons"]["sequence_disagreement"] == {
        "position_out_of_bounds": 1,
        "residue_mismatch": 3,
    }
    # Unevaluable rows are apart from discordant rows.
    assert (mapping["evaluable_rows"], mapping["unevaluable_rows"]) == (21, 8)
    assert mapping["exact_sequence_agreement"]["numerator"] == 17
    assert mapping["exact_sequence_agreement"]["denominator"] == 21
    assert mapping["sequence_disagreement"]["denominator"] == 21
    window = staged["window"]["exact_window_agreement"]
    assert (window["numerator"], window["denominator"]) == (16, 17)
    assert staged["window"]["counts"]["window_disagreement"] == 1

    built = _summary(main, "built_dataset_with_fasta")
    assert built["counting_unit"] == "site key"
    assert built["values_read_from"] == "built dataset site metadata"
    assert built["rows"] == 24
    assert built["mapping"]["counts"]["ambiguous"] == 1


@pytest.mark.parametrize(
    ("population", "members", "agreement", "coverage"),
    (
        ("staged_table", 31, 17, (11, 15)),
        ("importer_candidates", 27, 16, (10, 14)),
    ),
)
def test_group_composition_breakdown_reconciles_headline_counts(
    scientific: dict[str, Any],
    population: str,
    members: int,
    agreement: int,
    coverage: tuple[int, int],
) -> None:
    groups = _summary(_table(scientific, "main"), population)["by_group_composition"]
    assert set(groups) == {
        "single_member",
        "shared_same_position",
        "shared_differing_positions",
        "unreadable",
    }
    assert sum(group["members"] for group in groups.values()) == members
    assert (
        sum(
            group["mapping_outcomes"]["sequence_agreement"] for group in groups.values()
        )
        == agreement
    )
    assert (
        tuple(
            sum(group["annotation_coverage"][field] for group in groups.values())
            for field in ("numerator", "denominator")
        )
        == coverage
    )
    for composition in ("shared_same_position", "shared_differing_positions"):
        assert groups[composition]["sequence_agreement"]["numerator"] >= 1
        assert groups[composition]["annotation_coverage"]["denominator"] >= 1
    assert groups["unreadable"]["annotation_coverage"]["status"] == "unavailable"
    assert groups["unreadable"]["members"] == (1 if population == "staged_table" else 0)


def test_annotation_coverage_keeps_unknown_status_apart_from_unavailable_comparison(
    scientific: dict[str, Any],
) -> None:
    main = _table(scientific, "main")
    annotation = _summary(main, "staged_table")["annotation"]
    records = {
        case["case_id"]: _record(scientific, case)["benchmark"] for case in CASES
    }

    coverage = annotation["coverage"]
    assert (coverage["numerator"], coverage["denominator"]) == (11, 15)
    assert coverage["without_qualifying_annotation"] == 4
    assert coverage["status"] == "available"
    assert coverage["phosphorylation_status_without_qualifying_annotation"] == (
        "unknown in the reference"
    )
    assert annotation["no_qualifying_annotation_reasons"] == {
        "no_annotation": 3,
        "non_qualifying_annotation_only": 1,
    }
    assert annotation["not_comparable_reasons"] == {
        "isoform_site_without_projection": 1,
        "mapping_not_sequence_agreement": 12,
        "window_disagreement": 1,
    }

    # A missing annotation on a sequence-consistent site: denominator only.
    missing_annotation = records["n-terminal-site-without-annotation"]
    assert missing_annotation["sequence_consistent"] is True
    assert missing_annotation["annotation_outcome"] == "no_qualifying_annotation"
    # Insufficient reference information: unevaluable, outside the denominator.
    for case_id in (
        "accession-not-in-reference",
        "secondary-accession",
        "missing-isoform-not-described",
        "undeclared-isoform-id",
    ):
        assert records[case_id]["mapping_outcome"] == "unresolved"
        assert records[case_id]["annotation_outcome"] == "not_comparable"
    assert records["isoform-specific-sequence"]["sequence_consistent"] is True
    assert (
        records["isoform-specific-sequence"]["annotation_outcome"] == "not_comparable"
    )
    # A wrong position that happens to carry an annotation is not covered.
    assert records["coordinate-error-same-residue"]["annotation_outcome"] == (
        "not_comparable"
    )


def test_each_corrupted_input_is_attributed_to_phospy_or_the_benchmark(
    scientific: dict[str, Any],
) -> None:
    evidence = {
        entry["case_id"]: entry
        for entry in scientific["fixture_verification"]["corrupted_inputs"]
    }
    corrupted = {
        case["case_id"] for case in CASES if set(case["covers"]) & CORRUPTION_COVERS
    }

    assert set(evidence) == corrupted
    assert len(corrupted) == 6
    for entry in evidence.values():
        assert "benchmark_reference_comparison" in entry["detected_by"]
        assert entry["benchmark_finding"]["outcome"] in {
            "sequence_disagreement",
            "window_disagreement",
        }

    rejected = evidence["isolated-residue-error-unpadded-window"]
    assert "phospy_rejection" in rejected["detected_by"]
    for mode in MODES:
        assert rejected["phospy_response"][mode] == {
            "response": "rejected",
            "check": "window_centre_residue_mismatch",
            "row_named_in_error": True,
        }

    carried = {
        "residue-error-padded-window": "residue_mismatch",
        "coordinate-error-same-residue": "existing_sequence_conflict",
        "coordinate-error-different-residue": "residue_mismatch",
        "coordinate-error-out-of-bounds": "site_out_of_bounds",
        "isoform-coordinate-under-canonical-accession": "residue_mismatch",
    }
    for case_id, fasta_status in carried.items():
        entry = evidence[case_id]
        # Without the FASTA PhosPy builds the row unchanged: only the
        # independent comparison sees the error.
        assert entry["phospy_response"]["without_fasta"]["response"] == (
            "kept_without_a_flag"
        )
        assert entry["phospy_response"]["with_fasta"] == {
            "response": "kept_and_flagged_in_fasta_diagnostics",
            "fasta_stage_status": fasta_status,
        }
        assert "phospy_rejection" not in entry["detected_by"]
        assert "phospy_fasta_stage_diagnostics" in entry["detected_by"]


def test_report_states_configuration_inputs_and_check_owners(
    fixture_run: Any, scientific: dict[str, Any]
) -> None:
    report = fixture_run.report
    configuration = scientific["workflow_configuration"]
    assumed = EXPECTED["workflow_configuration"]

    assert report["report_schema_version"] == "uniprot-phosphosite-mapping-benchmark-v1"
    assert report["mode"] == "fixture"
    for key in (
        "column_mapping",
        "contaminant_policy",
        "reverse_policy",
        "localisation",
    ):
        assert configuration[key] == assumed[key]
    assert configuration["import_routes"] == assumed["import_routes"]
    assert configuration["import_routes"]["importer"] == (
        "phospy.api.import_maxquant_site_table"
    )
    assert any(
        entry["owner"] == "phospy_importer"
        and "identity selection" in entry["check"]
        and "workflow.import.failure" in entry["reported_in"]
        for entry in scientific["check_attribution"]
    )
    assert any(
        entry["owner"] == "benchmark" and entry["check"] == "protein-group composition"
        for entry in scientific["check_attribution"]
    )
    assert {entry["owner"] for entry in scientific["check_attribution"]} == {
        "benchmark",
        "phospy_builder",
        "phospy_fasta_stage",
        "phospy_importer",
    }
    reference = scientific["inputs"]["reference"]
    assert reference["release"] == "2026_03"
    assert reference["scope"]["kind"] == "entry_subset"
    assert reference["scope"]["declared_absent_accessions"] == [
        "A0A024R4E5",
        "Q00341-3",
        "REV__H3BV60",
    ]
    assert {entry["relative_path"] for entry in reference["files"]} == {
        "sequences.fasta",
        "accessions.tsv",
        "phospho_annotations.tsv",
        "isoform_projection.tsv",
    }
    # Nothing run-specific sits in the scientific output.
    encoded = json.dumps(scientific)
    assert str(ROOT) not in encoded
    assert str(ROOT).replace("\\", "\\\\") not in encoded
    assert "generated_at_utc" not in encoded
    assert report["run_metadata"]["generated_at_utc"]
    assert report["run_metadata"]["environment"]["phospy"]


def test_identical_inputs_reproduce_the_scientific_output(
    benchmark: ModuleType, fixture_run: Any
) -> None:
    again = benchmark.run_fixture()

    assert again.report["scientific_output"] == fixture_run.report["scientific_output"]
    assert (
        again.report["scientific_output_sha256"]
        == fixture_run.report["scientific_output_sha256"]
    )
    assert again.per_row_table == fixture_run.per_row_table


def test_dataset_mode_uses_the_same_logic_as_the_fixture(
    benchmark: ModuleType, scientific: dict[str, Any], tmp_path: Path
) -> None:
    reference_dir = FIXTURE_DIR / "reference"
    result = benchmark.run_dataset(
        input_path=FIXTURE_DIR / MAIN_TABLE,
        reference_directory=reference_dir,
        table_id="main",
        per_row_records="include",
    )
    dataset = result.report["scientific_output"]

    assert result.report["mode"] == "dataset"
    assert "fixture_verification" not in dataset
    assert dataset["tables"] == [_table(scientific, "main")]
    assert (
        dataset["inputs"]["staged_table"]["sha256"]
        == hashlib.sha256((FIXTURE_DIR / MAIN_TABLE).read_bytes()).hexdigest()
    )
    assert dataset["inputs"]["staged_table"]["file_name"] == "phospho_sty_sites.txt"

    manifest_path = reference_dir / "reference_manifest.json"
    expected_manifest = tmp_path / manifest_path.name
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    expected_manifest.write_text(
        json.dumps(manifest, sort_keys=True, separators=(",", ":")), encoding="utf-8"
    )
    report_path = tmp_path / "dataset.json"
    rows_path = tmp_path / "dataset-rows.tsv"
    exit_code = benchmark.main(
        [
            "--input",
            str(FIXTURE_DIR / MAIN_TABLE),
            "--reference-dir",
            str(reference_dir),
            "--expected-reference-manifest",
            str(expected_manifest),
            "--table-id",
            "main",
            "--report-path",
            str(report_path),
            "--rows-table",
            str(rows_path),
        ]
    )

    assert exit_code == 0
    omitted = json.loads(report_path.read_text(encoding="utf-8"))
    assert "rows" not in omitted["scientific_output"]["tables"][0]
    assert (
        omitted["scientific_output_sha256"] == result.report["scientific_output_sha256"]
    )
    rows = rows_path.read_text(encoding="utf-8")
    assert rows == result.per_row_table
    assert len(rows.splitlines()) == 32


@pytest.mark.parametrize(
    ("change", "diagnostic"),
    [
        ("terminal-padding", "in conventions"),
        ("declared-absent", "in scope"),
        ("sequence-bytes", "sequences.fasta does not match the reference manifest"),
        ("self-pin", "--expected-reference-manifest must be a distinct file"),
        ("hardlinked-pin", "--expected-reference-manifest must be a distinct file"),
    ],
)
def test_dataset_cli_rejects_changed_reference_before_workflow(
    benchmark: ModuleType,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    change: str,
    diagnostic: str,
) -> None:
    original = FIXTURE_DIR / "reference"
    reference = Path(shutil.copytree(original, tmp_path / "reference"))
    expected_manifest = original / "reference_manifest.json"
    if change == "self-pin":
        expected_manifest = reference / expected_manifest.name
    elif change == "hardlinked-pin":
        expected_manifest = tmp_path / "pin.json"
        try:
            expected_manifest.hardlink_to(reference / "reference_manifest.json")
        except OSError as error:
            pytest.skip(f"hard links unavailable: {error}")
    elif change == "sequence-bytes":
        fasta = reference / "sequences.fasta"
        fasta.write_bytes(fasta.read_bytes().replace(b"sp|", b"xx|", 1))
    else:
        manifest = json.loads(expected_manifest.read_text(encoding="utf-8"))
        if change == "terminal-padding":
            manifest["conventions"]["sequence_window"]["terminal_padding"] = "-"
        else:
            manifest["scope"]["declared_absent_accessions"] = []
        (reference / expected_manifest.name).write_text(
            json.dumps(manifest), encoding="utf-8"
        )

    def unexpected_workflow(**_kwargs: Any) -> None:
        pytest.fail("the workflow ran with a changed reference")

    monkeypatch.setitem(
        vars(benchmark), "dataset_scientific_output", unexpected_workflow
    )
    exit_code = benchmark.main(
        [
            "--input",
            str(FIXTURE_DIR / MAIN_TABLE),
            "--reference-dir",
            str(reference),
            "--expected-reference-manifest",
            str(expected_manifest),
            "--no-report",
        ]
    )

    assert exit_code == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    error = str(captured.err)
    assert error.startswith("benchmark_error=")
    assert diagnostic in error


def test_a_coordinate_error_introduced_into_the_input_is_detected(
    benchmark: ModuleType, tmp_path: Path
) -> None:
    fixture_dir = _copy_fixture(tmp_path)
    # Row 1 is the valid canonical phosphothreonine P28482 T185. Position 186
    # of that sequence is a glutamate.
    _shift_position(fixture_dir, row_id="1", position="186")

    result = benchmark.run_fixture(fixture_directory=fixture_dir)
    scientific = result.report["scientific_output"]
    verification = scientific["fixture_verification"]
    record = next(
        row for row in _table(scientific, "main")["rows"] if row["row_id"] == "1"
    )

    assert result.fixture_verified is False
    assert verification["status"] == "failed"
    failed = {
        (check["subject"], check["check"]) for check in verification["failed_checks"]
    }
    assert ("case:canonical-phosphothreonine", "benchmark_outcomes") in failed
    assert ("case:canonical-phosphothreonine", "fasta_stage_status") in failed
    assert ("tables run with benchmark exclusions", "outcome_counts") in failed
    # The benchmark found the mismatch. PhosPy built the row unchanged without
    # the FASTA and recorded the mismatch only in its FASTA diagnostics.
    assert record["benchmark"]["mapping_outcome"] == "sequence_disagreement"
    assert record["benchmark"]["mapping_reason"] == "residue_mismatch"
    assert record["reference"]["reference_residue"] == "E"
    assert record["workflow"]["builder_outcome"] == {
        "without_fasta": "built",
        "with_fasta": "built",
    }
    assert record["workflow"]["fasta_stage_status"] == "residue_mismatch"
    entry = next(
        entry
        for entry in _table(scientific, "main")["discordant_rows"]["entries"]
        if entry["row_id"] == "1"
    )
    assert entry["detected_by"] == [
        "benchmark_reference_comparison",
        "phospy_fasta_stage_diagnostics",
    ]


def test_a_changed_expectation_fails_exactly_the_check_it_belongs_to(
    benchmark: ModuleType, tmp_path: Path
) -> None:
    fixture_dir = _copy_fixture(tmp_path)
    expected_path = fixture_dir / EXPECTED_RESULTS
    expected = json.loads(expected_path.read_text(encoding="utf-8"))
    case = next(c for c in expected["cases"] if c["case_id"] == "secondary-accession")
    case["workflow_expectation"]["fasta_stage_status"] = "resolved"
    expected_path.write_text(
        json.dumps(expected, indent=1) + "\n", encoding="utf-8", newline="\n"
    )
    _repin(fixture_dir, EXPECTED_RESULTS)

    verification = benchmark.run_fixture(fixture_directory=fixture_dir).report[
        "scientific_output"
    ]["fixture_verification"]

    assert verification["status"] == "failed"
    assert verification["checks_failed"] == 1
    assert verification["failed_checks"] == [
        {
            "check": "fasta_stage_status",
            "subject": "case:secondary-accession",
            "owner": "phospy_fasta_stage",
            "passed": False,
            "expected": "resolved",
            "observed": "accession_not_found",
        }
    ]


def test_fixture_files_must_match_the_fixture_manifest(
    benchmark: ModuleType, tmp_path: Path
) -> None:
    fixture_dir = _copy_fixture(tmp_path)
    path = fixture_dir / MAIN_TABLE
    path.write_bytes(path.read_bytes().replace(b"0.976553", b"0.976554"))

    with pytest.raises(Exception, match="phospho_sty_sites.txt") as raised:
        benchmark.run_fixture(fixture_directory=fixture_dir)

    assert type(raised.value).__name__ == "BenchmarkInputError"


def test_command_line_runs_the_fixture_offline(
    benchmark: ModuleType, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    report_path = tmp_path / "reports" / "fixture.json"
    rows_path = tmp_path / "reports" / "fixture-rows.tsv"

    exit_code = benchmark.main(
        ["--fixture", "--report-path", str(report_path), "--rows-table", str(rows_path)]
    )
    output = dict(
        line.split("=", maxsplit=1) for line in capsys.readouterr().out.splitlines()
    )

    assert exit_code == 0
    assert output["benchmark"] == "uniprot_phosphosite_mapping"
    assert output["fixture_status"] == "verified"
    assert output["fixture_checks_failed"] == "0"
    assert output["network_access"] == "blocked"
    assert output["counting_unit"] == "staged_table_row"
    assert (output["sequence_agreement"], output["evaluable_rows"]) == ("17", "21")
    assert (
        output["annotation_qualifying"],
        output["annotation_coverage_denominator"],
    ) == (
        "11",
        "15",
    )
    assert output["discordant_rows_phospy_response_unobserved"] == "0"
    assert output["corrupted_inputs"] == "6"
    assert output["corrupted_inputs_rejected_by_phospy"] == "1"
    written = json.loads(report_path.read_text(encoding="utf-8"))
    for table in written["scientific_output"]["tables"]:
        summary = table["discordant_rows"]
        assert summary["rows"] == (
            summary["rejected_by_phospy"]
            + summary["kept_and_flagged_only_in_phospy_fasta_diagnostics"]
            + summary["phospy_response_unobserved"]
            + summary["found_by_benchmark_only"]
        )
    assert written["scientific_output_sha256"] == output["scientific_output_sha256"]
    assert b"\r\n" not in report_path.read_bytes()
    with rows_path.open(encoding="utf-8", newline="") as stream:
        rows = {
            (row["table_id"], row["row_id"]): row["group_composition"]
            for row in csv.DictReader(stream, delimiter="\t")
        }
    assert rows == {
        (case["table_id"], case["row_id"]): case["benchmark_expectation"][
            "shared_group"
        ]["composition"]
        for case in CASES
    }


def test_command_line_exit_codes_separate_failed_fixture_from_bad_input(
    benchmark: ModuleType, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    fixture_dir = _copy_fixture(tmp_path)
    _shift_position(fixture_dir, row_id="1", position="186")

    failed = benchmark.main(
        ["--fixture", "--fixture-dir", str(fixture_dir), "--no-report"]
    )
    failed_output = capsys.readouterr().out
    bad_input = benchmark.main(
        [
            "--input",
            str(tmp_path / "missing.txt"),
            "--reference-dir",
            str(FIXTURE_DIR / "reference"),
            "--no-report",
        ]
    )
    captured = capsys.readouterr()

    assert failed == 1
    assert "fixture_status=failed" in failed_output
    assert "report_path=not_written" in failed_output
    assert bad_input == 2
    assert captured.err.startswith("benchmark_error=")


def test_network_is_blocked_only_for_the_duration_of_a_run(
    benchmark: ModuleType,
) -> None:
    with benchmark.network_blocked():
        with pytest.raises(benchmark.NetworkAccessBlockedError):
            socket.socket()
        with pytest.raises(benchmark.NetworkAccessBlockedError):
            socket.create_connection(("localhost", 9))

    socket.socket().close()


def test_benchmark_does_not_use_the_fixture_generator_or_verifier() -> None:
    sources = [SCRIPT, *sorted(PACKAGE_DIR.glob("*.py"))]

    assert len(sources) >= 9
    for path in sources:
        source = path.read_text(encoding="utf-8")
        assert "generate_uniprot_phosphosite_mapping_fixture" not in source
        assert "verify_uniprot_phosphosite_mapping_fixture" not in source
        assert "uniprot_reference_preparation" not in source
        assert "spec_from_file_location" not in source
        for node in ast.walk(ast.parse(source, filename=str(path))):
            modules: list[str] = []
            if isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module is not None:
                modules = [node.module]
            for module in modules:
                assert module.split(".")[0] not in {"scripts", "tests"}, (
                    f"{path.name} imports {module}"
                )
