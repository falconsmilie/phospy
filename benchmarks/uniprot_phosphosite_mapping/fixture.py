"""Run the frozen fixture and assert its expectations.

The fixture is run with the same code as a real dataset. This module adds only
what is fixture-specific: each isolated table is run alone without the
benchmark-owned exclusions, every excluded row is also passed alone to show
what PhosPy does with it, and the outcome of every run is compared with
``expected/expected_results.json``.

Nothing is imported from the fixture generator or verifier under
``scripts/active``. The expected values and the values compared with them are
therefore computed independently.
"""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from .reference import PinnedReference, load_reference
from .report import (
    CHECK_ATTRIBUTION,
    OWNER_BENCHMARK,
    conventions,
    file_identity,
)
from .staged_table import (
    COLUMN_ROW_ID,
    PXD063667_INTENSITY_COLUMNS,
    BenchmarkInputError,
    read_staged_table,
)
from .table_run import (
    DETECTED_BY_REJECTION,
    OWNER_BUILDER,
    OWNER_FASTA_STAGE,
    OWNER_IMPORTER,
    RUN_ALONE,
    RUN_WITH_EXCLUSIONS,
    run_table,
)
from .workflow import (
    BUILD_FAILS,
    BUILT,
    IMPORT_FAILS,
    LOCALISATION_THRESHOLD,
    MODE_WITH_FASTA,
    STAGE_BUILD,
    STAGE_IMPORT,
    describe_configuration,
)

FIXTURE_MANIFEST_NAME = "MANIFEST.json"
EXPECTED_RESULTS_PATH = "expected/expected_results.json"
REFERENCE_DIRECTORY_NAME = "reference"
EXPECTED_SCHEMA_VERSION = "uniprot-phosphosite-mapping-expected-v1"
STATUS_VERIFIED = "verified"
STATUS_FAILED = "failed"

# Fixture cases marked with one of these are the deliberately corrupted inputs.
_CORRUPTION_COVERS = frozenset({"residue_error", "coordinate_error"})
_COVER_REJECTED = "rejected_by_phospy"
_COVER_CARRIED = "carried_through"
_CONFIGURATION_KEYS = (
    "source",
    "importer",
    "import_routes",
    "input_layout",
    "column_mapping",
    "contaminant_policy",
    "reverse_policy",
    "localisation_confidence_scale",
    "localisation",
    "site_matrix",
)


@dataclass(frozen=True, slots=True)
class FixtureCheck:
    """One assertion, attributed to whoever produced the observed value."""

    check: str
    subject: str
    owner: str
    passed: bool
    expected: Any
    observed: Any

    def to_payload(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "check": self.check,
            "subject": self.subject,
            "owner": self.owner,
            "passed": self.passed,
        }
        if not self.passed:
            payload["expected"] = self.expected
            payload["observed"] = self.observed
        return payload


def fixture_scientific_output(fixture_directory: Path) -> dict[str, Any]:
    """Run every fixture table and verify it against the expected results."""

    manifest = _load_json(fixture_directory / FIXTURE_MANIFEST_NAME)
    pinned = {entry["relative_path"]: entry["sha256"] for entry in manifest["files"]}
    expected_path = fixture_directory / EXPECTED_RESULTS_PATH
    _require_pinned(expected_path, fixture_directory, pinned)
    expected = _load_json(expected_path)
    if expected.get("expected_results_schema_version") != EXPECTED_SCHEMA_VERSION:
        raise BenchmarkInputError(
            "unsupported expected-results schema: "
            f"{expected.get('expected_results_schema_version')!r}"
        )

    reference_directory = fixture_directory / REFERENCE_DIRECTORY_NAME
    _require_pinned(
        fixture_directory / expected["reference"]["manifest"],
        fixture_directory,
        pinned,
    )
    reference = load_reference(reference_directory)

    runs: list[dict[str, Any]] = []
    table_identities: list[dict[str, Any]] = []
    probes: list[dict[str, Any]] = []
    for declared in expected["input_tables"]:
        table_path = fixture_directory / declared["relative_path"]
        _require_pinned(table_path, fixture_directory, pinned)
        if declared["run"] not in (RUN_WITH_EXCLUSIONS, RUN_ALONE):
            raise BenchmarkInputError(
                f"fixture table {declared['table_id']!r} has the unknown run mode "
                f"{declared['run']!r}"
            )
        table = read_staged_table(table_path)
        run = run_table(
            table,
            table_id=declared["table_id"],
            reference=reference,
            reference_directory=reference_directory,
            apply_benchmark_exclusions=declared["run"] == RUN_WITH_EXCLUSIONS,
            intensity_columns=PXD063667_INTENSITY_COLUMNS,
        )
        runs.append(run)
        table_identities.append(
            {
                "table_id": declared["table_id"],
                "relative_path": declared["relative_path"],
                **file_identity(table_path),
            }
        )
        probes.extend(
            _probe_excluded_rows(
                table,
                run,
                reference=reference,
                reference_directory=reference_directory,
            )
        )

    checks = verify_fixture_runs(
        expected=expected, runs=runs, probes=probes, reference=reference
    )
    failed = [check for check in checks if not check.passed]
    return {
        "inputs": {
            "fixture": {
                "fixture_family": manifest.get("fixture_family"),
                "manifest_sha256": hashlib.sha256(
                    (fixture_directory / FIXTURE_MANIFEST_NAME).read_bytes()
                ).hexdigest(),
                "expected_results": {
                    "relative_path": EXPECTED_RESULTS_PATH,
                    **file_identity(expected_path),
                },
                "tables": table_identities,
            },
            "reference": reference.identity(),
        },
        "workflow_configuration": describe_configuration(
            flank=reference.window.flank, intensity_columns=PXD063667_INTENSITY_COLUMNS
        ),
        "conventions": conventions(reference),
        "check_attribution": [dict(entry) for entry in CHECK_ATTRIBUTION],
        "tables": runs,
        "exclusion_probes": probes,
        "fixture_verification": {
            "status": STATUS_FAILED if failed else STATUS_VERIFIED,
            "cases": len(expected["cases"]),
            "checks_run": len(checks),
            "checks_failed": len(failed),
            "checks_by_owner": _owner_counts(checks),
            "failed_checks": [check.to_payload() for check in failed],
            "corrupted_inputs": _corrupted_inputs(expected, runs),
            "checks": [check.to_payload() for check in checks],
        },
    }


def verify_fixture_runs(
    *,
    expected: Mapping[str, Any],
    runs: Sequence[Mapping[str, Any]],
    probes: Sequence[Mapping[str, Any]],
    reference: PinnedReference,
) -> list[FixtureCheck]:
    """Compare the benchmark output with every expectation of the fixture."""

    checks: list[FixtureCheck] = []
    runs_by_table = {run["table_id"]: run for run in runs}
    probes_by_row = {(probe["table_id"], probe["row_id"]): probe for probe in probes}
    cases_by_row: dict[tuple[str, str], Mapping[str, Any]] = {
        (case["table_id"], case["row_id"]): case for case in expected["cases"]
    }

    checks.append(
        _check(
            "reference_id",
            "reference",
            OWNER_BENCHMARK,
            expected["reference"]["reference_id"],
            reference.manifest.get("reference_id"),
        )
    )
    checks.extend(_configuration_checks(expected, reference))

    for declared in expected["input_tables"]:
        table_id = declared["table_id"]
        run = runs_by_table[table_id]
        subject = f"table:{table_id}"
        records = {record["row_id"]: record for record in run["rows"]}
        checks.append(
            _check(
                "row_count",
                subject,
                OWNER_BENCHMARK,
                declared["row_count"],
                len(records),
            )
        )
        case_rows = sorted(
            row_id for (case_table, row_id) in cases_by_row if case_table == table_id
        )
        checks.append(
            _check(
                "one_case_per_row", subject, OWNER_BENCHMARK, case_rows, sorted(records)
            )
        )
        checks.extend(_table_checks(declared, run, subject))
        for row_id, record in records.items():
            case = cases_by_row.get((table_id, row_id))
            if case is None:
                continue
            checks.extend(
                _case_checks(case, record, probes_by_row.get((table_id, row_id)), run)
            )

    main_runs = [run for run in runs if run["run"] == RUN_WITH_EXCLUSIONS]
    checks.append(
        _check(
            "outcome_counts",
            "tables run with benchmark exclusions",
            OWNER_BENCHMARK,
            expected["expected_outcome_counts"],
            _summed_outcome_counts(main_runs),
        )
    )
    return checks


def _configuration_checks(
    expected: Mapping[str, Any], reference: PinnedReference
) -> list[FixtureCheck]:
    configured = describe_configuration(
        flank=reference.window.flank, intensity_columns=PXD063667_INTENSITY_COLUMNS
    )
    assumed = expected["workflow_configuration"]
    subject = "workflow_configuration"
    checks = [
        _check(key, subject, OWNER_BENCHMARK, assumed[key], configured[key])
        for key in _CONFIGURATION_KEYS
    ]
    checks.append(
        _check(
            "fasta_stage",
            subject,
            OWNER_BENCHMARK,
            {
                "mode": assumed["fasta_stage"]["mode"],
                "flank_size": assumed["fasta_stage"]["flank_size"],
            },
            {
                "mode": configured["fasta_stage"]["mode"],
                "flank_size": configured["fasta_stage"]["flank_size"],
            },
        )
    )
    declared = expected["conventions"]
    checks.append(
        _check(
            "conventions",
            "conventions",
            OWNER_BENCHMARK,
            {
                "window_width": declared["window_width"],
                "window_flank": declared["window_flank"],
                "terminal_padding": declared["terminal_padding"],
                "localisation_threshold": declared["localisation_threshold"],
            },
            {
                "window_width": reference.window.width,
                "window_flank": reference.window.flank,
                "terminal_padding": reference.window.padding,
                "localisation_threshold": LOCALISATION_THRESHOLD,
            },
        )
    )
    return checks


def _table_checks(
    declared: Mapping[str, Any], run: Mapping[str, Any], subject: str
) -> list[FixtureCheck]:
    checks: list[FixtureCheck] = []
    attrition = run["attrition"]
    checks.append(
        _check(
            "site_table_import_diagnostics",
            subject,
            OWNER_IMPORTER,
            declared["expected_importer_diagnostics"],
            run["workflow"]["import"]["reported_by_importer"],
            subset=True,
        )
    )
    if "expected_counts" in declared:
        checks.append(
            _check(
                "row_ledger",
                subject,
                OWNER_BENCHMARK,
                declared["expected_counts"],
                attrition["counts"],
                subset=True,
            )
        )
    if "expected_run_outcome" in declared:
        checks.append(
            _check(
                "run_outcome",
                subject,
                OWNER_BUILDER,
                declared["expected_run_outcome"],
                run["workflow"]["run_outcome"],
            )
        )
    importer = attrition["reconciliation"]["importer"]
    if "benchmark_reading_agrees_with_importer_report" in importer:
        checks.append(
            _check(
                "importer_report_reconciles_with_staged_table",
                subject,
                OWNER_IMPORTER,
                True,
                importer["benchmark_reading_agrees_with_importer_report"],
            )
        )
    checks.append(
        _check(
            "no_unexplained_attrition",
            subject,
            OWNER_BENCHMARK,
            {"unexplained_rows": 0, "site_keys_without_lineage": 0},
            {
                "unexplained_rows": attrition["unexplained_attrition"]["rows"],
                "site_keys_without_lineage": attrition["lineage_unavailable"][
                    "site_keys"
                ],
            },
        )
    )
    fasta_build = run["workflow"]["builds"].get(MODE_WITH_FASTA, {})
    fasta_stage = fasta_build.get("fasta_stage")
    if fasta_stage is not None:
        recomputed = fasta_stage.get("recomputed_by_benchmark", {})
        checks.append(
            _check(
                "fasta_digest_reported_by_phospy_equals_reference_file",
                subject,
                OWNER_FASTA_STAGE,
                True,
                fasta_stage.get("fasta_sha256_equals_reference_file"),
            )
        )
        checks.append(
            _check(
                "fasta_stage_statuses_equal_benchmark_recomputation",
                subject,
                OWNER_FASTA_STAGE,
                {"disagreeing_row_ids": []},
                {"disagreeing_row_ids": recomputed.get("disagreeing_row_ids")},
            )
        )
    return checks


def _case_checks(
    case: Mapping[str, Any],
    record: Mapping[str, Any],
    probe: Mapping[str, Any] | None,
    run: Mapping[str, Any],
) -> list[FixtureCheck]:
    subject = f"case:{case['case_id']}"
    assumed = case["workflow_expectation"]
    workflow = record["workflow"]
    checks = [
        _check("input", subject, OWNER_BENCHMARK, case["input"], record["input"]),
        _check(
            "reference",
            subject,
            OWNER_BENCHMARK,
            case["reference_expectation"],
            record["reference"],
        ),
        _check(
            "benchmark_outcomes",
            subject,
            OWNER_BENCHMARK,
            case["benchmark_expectation"],
            record["benchmark"],
        ),
        _check(
            "benchmark_exclusion",
            subject,
            OWNER_BENCHMARK,
            assumed["benchmark_exclusion"],
            workflow["benchmark_exclusion"],
        ),
        _check(
            "importer_outcome",
            subject,
            OWNER_IMPORTER,
            assumed["importer_outcome"],
            workflow["importer_outcome"],
        ),
        _check(
            "importer_candidate",
            subject,
            OWNER_IMPORTER,
            _expected_candidate(assumed["candidate"]),
            workflow["candidate"],
            subset=True,
        ),
        _check(
            "builder_outcome",
            subject,
            OWNER_BUILDER,
            assumed["builder_outcome"],
            workflow["builder_outcome"],
        ),
        _check(
            "build_failure",
            subject,
            OWNER_BUILDER,
            assumed["build_failure"],
            workflow["build_failure"],
        ),
        _check(
            "fasta_stage_status",
            subject,
            OWNER_FASTA_STAGE,
            assumed["fasta_stage_status"],
            workflow["fasta_stage_status"],
        ),
    ]

    output: Mapping[str, Any] | None = assumed["expected_output"]
    for mode, observed in workflow["output"].items():
        # An expectation marked with ``applies_to`` holds for that build only.
        wanted: dict[str, Any] | None = None
        if output is not None and output.get("applies_to", mode) == mode:
            wanted = {
                key: value for key, value in output.items() if key != "applies_to"
            }
        checks.append(
            _check(
                f"dataset_output_{mode}",
                subject,
                OWNER_BUILDER,
                wanted,
                observed,
                subset=True,
            )
        )

    unexcluded = assumed["outcome_if_not_excluded"]
    checks.append(
        _check(
            "outcome_if_not_excluded",
            subject,
            OWNER_IMPORTER
            if unexcluded is not None and unexcluded["stage"] == STAGE_IMPORT
            else OWNER_BUILDER,
            unexcluded,
            None if probe is None else probe["outcome_if_not_excluded"],
        )
    )

    covers = set(case["covers"])
    if covers & _CORRUPTION_COVERS:
        entry = _discordant_entry(run, record["row_id"])
        rejected = entry is not None and DETECTED_BY_REJECTION in entry["detected_by"]
        checks.append(
            _check(
                "corrupted_input_detected",
                subject,
                OWNER_BENCHMARK,
                {
                    "found_by_benchmark": True,
                    "rejected_by_phospy": _COVER_REJECTED in covers,
                },
                {
                    "found_by_benchmark": entry is not None,
                    "rejected_by_phospy": rejected,
                },
            )
        )
    return checks


def _probe_excluded_rows(
    table: pd.DataFrame,
    run: Mapping[str, Any],
    *,
    reference: PinnedReference,
    reference_directory: Path,
) -> list[dict[str, Any]]:
    """Pass each excluded row alone, without exclusions, and record the outcome.

    With several failing rows in one build PhosPy reports one cause, so the
    reason a row has to be excluded is observable only when it is passed alone.
    """

    probes: list[dict[str, Any]] = []
    for record in run["rows"]:
        exclusion = record["workflow"]["benchmark_exclusion"]
        if exclusion is None:
            continue
        alone = run_table(
            table[table[COLUMN_ROW_ID] == record["row_id"]],
            table_id=f"{run['table_id']}:row-{record['row_id']}",
            reference=reference,
            reference_directory=reference_directory,
            apply_benchmark_exclusions=False,
            intensity_columns=PXD063667_INTENSITY_COLUMNS,
        )
        workflow = alone["workflow"]
        builds = workflow["builds"]
        outcome: dict[str, Any] | None
        if workflow["import"]["outcome"] == IMPORT_FAILS:
            outcome = {
                "stage": STAGE_IMPORT,
                "outcome": IMPORT_FAILS,
                "reason": workflow["import"]["failure"]["reason"],
            }
        else:
            reasons = {
                build["failure"]["reason"] if build["failure"] else None
                for build in builds.values()
            }
            if all(build["outcome"] == BUILD_FAILS for build in builds.values()) and (
                len(reasons) == 1
            ):
                outcome = {
                    "stage": STAGE_BUILD,
                    "outcome": BUILD_FAILS,
                    "reason": reasons.pop(),
                }
            else:
                # The row was accepted in at least one mode, or rejected on
                # different checks: the exclusion is not justified as recorded.
                outcome = None
        probes.append(
            {
                "table_id": run["table_id"],
                "row_id": record["row_id"],
                "benchmark_exclusion": exclusion,
                "outcome_if_not_excluded": outcome,
                "import_outcome": workflow["import"]["outcome"],
                "build_outcomes": {
                    mode: {
                        "outcome": build["outcome"],
                        "reason": build["failure"]["reason"]
                        if build["failure"]
                        else None,
                        "built": build["outcome"] == BUILT,
                    }
                    for mode, build in builds.items()
                },
            }
        )
    return probes


def _corrupted_inputs(
    expected: Mapping[str, Any], runs: Sequence[Mapping[str, Any]]
) -> list[dict[str, Any]]:
    """For each deliberate residue or coordinate error, who caught it and how."""

    runs_by_table = {run["table_id"]: run for run in runs}
    evidence: list[dict[str, Any]] = []
    for case in expected["cases"]:
        covers = set(case["covers"])
        if not covers & _CORRUPTION_COVERS:
            continue
        entry = _discordant_entry(runs_by_table[case["table_id"]], case["row_id"])
        evidence.append(
            {
                "case_id": case["case_id"],
                "table_id": case["table_id"],
                "row_id": case["row_id"],
                "corruption": sorted(covers & _CORRUPTION_COVERS),
                "expected_handling": (
                    _COVER_REJECTED if _COVER_REJECTED in covers else _COVER_CARRIED
                ),
                "reported_site": None if entry is None else entry["site"],
                "protein": None if entry is None else entry["protein"],
                "benchmark_finding": None
                if entry is None
                else entry["benchmark_finding"],
                "phospy_response": None if entry is None else entry["phospy_response"],
                "detected_by": [] if entry is None else entry["detected_by"],
            }
        )
    return evidence


def _discordant_entry(run: Mapping[str, Any], row_id: str) -> Mapping[str, Any] | None:
    for entry in run["discordant_rows"]["entries"]:
        if entry["row_id"] == row_id:
            return entry
    return None


def _expected_candidate(candidate: Mapping[str, Any] | None) -> dict[str, Any] | None:
    """The fixture quotes the localisation as table text; the candidate is a number."""

    if candidate is None:
        return None
    return {
        **candidate,
        "localisation_confidence": float(candidate["localisation_confidence"]),
    }


def _summed_outcome_counts(
    runs: Sequence[Mapping[str, Any]],
) -> dict[str, dict[str, int]]:
    summed: dict[str, Counter[str]] = {}
    for run in runs:
        for field, counts in run["outcome_counts_all_rows"].items():
            summed.setdefault(field, Counter()).update(counts)
    return {
        field: {key: counts[key] for key in sorted(counts)}
        for field, counts in summed.items()
    }


def _check(
    check: str,
    subject: str,
    owner: str,
    expected: Any,
    observed: Any,
    *,
    subset: bool = False,
) -> FixtureCheck:
    passed = _contains(expected, observed) if subset else _equal(expected, observed)
    return FixtureCheck(
        check=check,
        subject=subject,
        owner=owner,
        passed=passed,
        expected=expected,
        observed=observed,
    )


def _equal(expected: Any, observed: Any) -> bool:
    """Equality that does not let ``True`` stand for ``1``."""

    if isinstance(expected, Mapping) and isinstance(observed, Mapping):
        return expected.keys() == observed.keys() and all(
            _equal(value, observed[key]) for key, value in expected.items()
        )
    if isinstance(expected, list) and isinstance(observed, list):
        return len(expected) == len(observed) and all(
            _equal(left, right) for left, right in zip(expected, observed, strict=True)
        )
    if isinstance(expected, bool) or isinstance(observed, bool):
        return expected is observed
    return bool(expected == observed)


def _contains(expected: Any, observed: Any) -> bool:
    """Every expected key is present and equal; the output may say more."""

    if isinstance(expected, Mapping):
        return isinstance(observed, Mapping) and all(
            key in observed and _contains(value, observed[key])
            for key, value in expected.items()
        )
    return _equal(expected, observed)


def _owner_counts(checks: Sequence[FixtureCheck]) -> dict[str, dict[str, int]]:
    owners: dict[str, dict[str, int]] = {}
    for check in checks:
        counts = owners.setdefault(check.owner, {"run": 0, "failed": 0})
        counts["run"] += 1
        counts["failed"] += not check.passed
    return {owner: owners[owner] for owner in sorted(owners)}


def _require_pinned(
    path: Path, fixture_directory: Path, pinned: Mapping[str, str]
) -> None:
    relative = path.relative_to(fixture_directory).as_posix()
    if relative not in pinned:
        raise BenchmarkInputError(f"fixture manifest does not list {relative}")
    if not path.is_file():
        raise BenchmarkInputError(f"fixture file not found: {path}")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != pinned[relative]:
        raise BenchmarkInputError(
            f"fixture file {relative} has sha256 {digest}, but "
            f"{FIXTURE_MANIFEST_NAME} pins {pinned[relative]}"
        )


def _load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise BenchmarkInputError(f"fixture file not found: {path}")
    loaded = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(loaded, dict):
        raise BenchmarkInputError(f"{path.name} does not hold a JSON object")
    return loaded
