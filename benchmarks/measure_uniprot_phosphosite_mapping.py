"""Benchmark PhosPy phosphosite mapping against a pinned UniProtKB reference.

Runs a staged MaxQuant site table through the public MaxQuant importer and the
analysis-ready dataset builder, and compares site identity and sequence context
at each observable boundary with a pinned UniProtKB/Swiss-Prot reference
directory. Reports mapping outcomes, sequence-window agreement, annotation
coverage and row attrition, each with its counting unit and denominator, and
says for every check whether PhosPy or the benchmark performed it.

This benchmark measures scientific agreement, not runtime. It needs no network:
socket creation is blocked for the whole run.

Real dataset::

    python benchmarks/measure_uniprot_phosphosite_mapping.py \
        --input <staged Phospho_STY_Sites.txt> --reference-dir <reference directory>

Frozen fixture, with its regression assertions::

    python benchmarks/measure_uniprot_phosphosite_mapping.py --fixture

The JSON report goes to ``benchmarks/reports/`` unless ``--report-path`` names
another file. See ``benchmarks/uniprot_phosphosite_mapping/mapping-benchmark.md``.
"""
# ruff: noqa: E402

from __future__ import annotations

import argparse
import json
import socket
import sys
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "benchmarks"
for _path in (BENCHMARKS, ROOT / "src"):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))

from uniprot_phosphosite_mapping.fixture import (
    STATUS_VERIFIED,
    fixture_scientific_output,
)
from uniprot_phosphosite_mapping.reference import (
    PinnedReferenceError,
    load_reference,
)
from uniprot_phosphosite_mapping.report import (
    BENCHMARK_NAME,
    MODE_DATASET,
    MODE_FIXTURE,
    ROWS_INCLUDED,
    ROWS_OMITTED,
    assemble_report,
    build_run_metadata,
    dataset_scientific_output,
    file_identity,
    headline_metrics,
    per_row_table,
)
from uniprot_phosphosite_mapping.staged_table import (
    PXD063667_INTENSITY_COLUMNS,
    BenchmarkInputError,
)

REPORTS_DIRECTORY = ROOT / "benchmarks/reports"
DEFAULT_FIXTURE_DIRECTORY = ROOT / "tests" / "fixtures" / "uniprot_phosphosite_mapping"
DEFAULT_TABLE_ID = "staged_table"

EXIT_OK = 0
EXIT_FIXTURE_FAILED = 1
EXIT_INPUT_ERROR = 2


class NetworkAccessBlockedError(RuntimeError):
    """The benchmark tried to open a socket."""


@dataclass(frozen=True, slots=True)
class BenchmarkResult:
    """A report and the per-row classifications it was built from."""

    report: dict[str, Any]
    per_row_table: str

    @property
    def fixture_verified(self) -> bool:
        verification = self.report["scientific_output"].get("fixture_verification")
        return verification is not None and verification["status"] == STATUS_VERIFIED


def default_report_path(mode: str) -> Path:
    return REPORTS_DIRECTORY / f"uniprot-phosphosite-mapping-{mode}.json"


def run_dataset(
    *,
    input_path: Path,
    reference_directory: Path,
    table_id: str = DEFAULT_TABLE_ID,
    intensity_columns: Sequence[str] = PXD063667_INTENSITY_COLUMNS,
    expected_input_sha256: str | None = None,
    expected_reference_manifest: Path | None = None,
    per_row_records: str = ROWS_OMITTED,
    argv: Sequence[str] = (),
) -> BenchmarkResult:
    """Benchmark one staged table against a reference directory."""

    if not input_path.is_file():
        raise BenchmarkInputError(f"staged input table not found: {input_path}")
    if expected_input_sha256 is not None:
        observed = file_identity(input_path)["sha256"]
        if observed != expected_input_sha256.lower():
            raise BenchmarkInputError(
                f"staged input table has sha256 {observed}, expected "
                f"{expected_input_sha256.lower()}"
            )
    reference = load_reference(
        reference_directory, expected_manifest_path=expected_reference_manifest
    )
    scientific_output = dataset_scientific_output(
        input_path=input_path,
        reference=reference,
        reference_directory=reference_directory,
        table_id=table_id,
        intensity_columns=intensity_columns,
    )
    report = assemble_report(
        mode=MODE_DATASET,
        scientific_output=scientific_output,
        run_metadata=build_run_metadata(
            argv=argv,
            paths={
                "input": input_path.resolve(),
                "reference_directory": reference_directory.resolve(),
                "expected_reference_manifest": (
                    None
                    if expected_reference_manifest is None
                    else expected_reference_manifest.resolve()
                ),
            },
            repository_root=ROOT,
        ),
        per_row_records=per_row_records,
    )
    return BenchmarkResult(
        report=report, per_row_table=per_row_table(scientific_output["tables"])
    )


def run_fixture(
    *,
    fixture_directory: Path = DEFAULT_FIXTURE_DIRECTORY,
    per_row_records: str = ROWS_INCLUDED,
    argv: Sequence[str] = (),
) -> BenchmarkResult:
    """Run the frozen fixture and assert its expectations."""

    if not fixture_directory.is_dir():
        raise BenchmarkInputError(f"fixture directory not found: {fixture_directory}")
    scientific_output = fixture_scientific_output(fixture_directory)
    report = assemble_report(
        mode=MODE_FIXTURE,
        scientific_output=scientific_output,
        run_metadata=build_run_metadata(
            argv=argv,
            paths={"fixture_directory": fixture_directory.resolve()},
            repository_root=ROOT,
        ),
        per_row_records=per_row_records,
    )
    return BenchmarkResult(
        report=report, per_row_table=per_row_table(scientific_output["tables"])
    )


def write_report(report: dict[str, Any], path: Path) -> Path:
    """Write the report as UTF-8 JSON with LF line endings."""

    encoded = json.dumps(
        report, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False
    )
    return _write_text(encoded + "\n", path)


def write_per_row_table(table: str, path: Path) -> Path:
    """Write the per-row classifications as UTF-8 with LF line endings."""

    return _write_text(table, path)


def _write_text(text: str, path: Path) -> Path:
    resolved = path.resolve()
    resolved.parent.mkdir(parents=True, exist_ok=True)
    resolved.write_text(text, encoding="utf-8", newline="\n")
    return resolved


@contextmanager
def network_blocked() -> Iterator[None]:
    """Make any attempt to open a socket fail for the duration of the run."""

    def refuse(*_args: object, **_kwargs: object) -> None:
        raise NetworkAccessBlockedError(
            "the phosphosite mapping benchmark must not open a network connection"
        )

    original_socket = socket.socket
    original_create_connection = socket.create_connection
    socket.socket = refuse  # type: ignore[assignment,misc]
    socket.create_connection = refuse  # type: ignore[assignment]
    try:
        yield
    finally:
        socket.socket = original_socket  # type: ignore[misc]
        socket.create_connection = original_create_connection


def _parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Benchmark PhosPy phosphosite mapping against a pinned UniProtKB "
            "reference, offline."
        )
    )
    parser.add_argument(
        "--fixture",
        action="store_true",
        help="run the frozen fixture and assert its expected outcomes",
    )
    parser.add_argument(
        "--fixture-dir",
        type=Path,
        default=DEFAULT_FIXTURE_DIRECTORY,
        help="fixture directory (default: tests/fixtures/uniprot_phosphosite_mapping)",
    )
    parser.add_argument(
        "--input",
        type=Path,
        help="staged MaxQuant Phospho (STY)Sites table; required without --fixture",
    )
    parser.add_argument(
        "--reference-dir",
        type=Path,
        help="prepared reference directory; required without --fixture",
    )
    parser.add_argument(
        "--table-id",
        default=DEFAULT_TABLE_ID,
        help="label for the staged table in the report",
    )
    parser.add_argument(
        "--expected-input-sha256",
        help="stop unless the staged table has this SHA-256",
    )
    parser.add_argument(
        "--intensity-column",
        action="append",
        help=(
            "exact per-sample intensity header; repeat once for each sample "
            "(default: the eight PXD063667 intensity headers)"
        ),
    )
    parser.add_argument(
        "--expected-reference-manifest",
        type=Path,
        help=(
            "require the complete parsed staged reference manifest to match a distinct "
            "JSON manifest outside the reference directory before import. A copy also "
            "matches, so use the committed repository pin for an authoritative check"
        ),
    )
    parser.add_argument(
        "--report-path",
        type=Path,
        help=(
            "where to write the JSON report (default: benchmarks/reports/"
            "uniprot-phosphosite-mapping-<mode>.json, which git ignores)"
        ),
    )
    parser.add_argument(
        "--no-report",
        action="store_true",
        help="print the metrics only and write no report",
    )
    parser.add_argument(
        "--per-row-records",
        choices=(ROWS_INCLUDED, ROWS_OMITTED),
        help=(
            "keep or leave out the full per-row records in the written report "
            "(default: include with --fixture, omit otherwise); their digest and "
            "the scientific-output digest are recorded either way"
        ),
    )
    parser.add_argument(
        "--rows-table",
        type=Path,
        help=(
            "also write the per-row classifications as a tab-separated table, "
            "one line per staged row"
        ),
    )
    args = parser.parse_args(argv)
    if args.fixture and (args.input is not None or args.reference_dir is not None):
        parser.error("--fixture takes no --input or --reference-dir")
    if args.fixture and args.intensity_column is not None:
        parser.error("--intensity-column is only available in dataset mode")
    if not args.fixture and (args.input is None or args.reference_dir is None):
        parser.error("--input and --reference-dir are required without --fixture")
    return args


def main(argv: Sequence[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    args = _parse_args(arguments)
    try:
        with network_blocked():
            if args.fixture:
                result = run_fixture(
                    fixture_directory=args.fixture_dir,
                    per_row_records=args.per_row_records or ROWS_INCLUDED,
                    argv=arguments,
                )
            else:
                result = run_dataset(
                    input_path=args.input,
                    reference_directory=args.reference_dir,
                    table_id=args.table_id,
                    intensity_columns=args.intensity_column
                    or PXD063667_INTENSITY_COLUMNS,
                    expected_input_sha256=args.expected_input_sha256,
                    expected_reference_manifest=args.expected_reference_manifest,
                    per_row_records=args.per_row_records or ROWS_OMITTED,
                    argv=arguments,
                )
    except (BenchmarkInputError, PinnedReferenceError) as error:
        print(f"benchmark_error={error}", file=sys.stderr)
        return EXIT_INPUT_ERROR

    report = result.report
    print(f"benchmark={BENCHMARK_NAME}")
    for key, value in headline_metrics(report).items():
        print(f"{key}={value}")
    print("network_access=blocked")
    if args.no_report:
        print("report_path=not_written")
    else:
        written = write_report(
            report, args.report_path or default_report_path(report["mode"])
        )
        print(f"report_path={written}")
    if args.rows_table is not None:
        written = write_per_row_table(result.per_row_table, args.rows_table)
        print(f"rows_table_path={written}")
    if args.fixture and not result.fixture_verified:
        return EXIT_FIXTURE_FAILED
    return EXIT_OK


if __name__ == "__main__":
    raise SystemExit(main())
