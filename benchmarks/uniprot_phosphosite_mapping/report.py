"""Assemble the benchmark report.

The report has two parts. ``scientific_output`` is a function of the inputs,
the settings and the code only: it holds no timestamp and no local path, so two
runs on the same inputs give the same bytes and the same digest.
``run_metadata`` holds everything specific to one run and stays outside any
reproducibility comparison.
"""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path
from typing import Any

from .reference import PinnedReference
from .staged_table import read_staged_table
from .summaries import OWNER_BENCHMARK
from .table_run import (
    DETECTED_BY_BENCHMARK,
    DETECTED_BY_FASTA_STAGE,
    DETECTED_BY_REJECTION,
    OWNER_BUILDER,
    OWNER_FASTA_STAGE,
    OWNER_IMPORTER,
    run_table,
)
from .workflow import FASTA_MODES, LOCALISATION_THRESHOLD, describe_configuration

BENCHMARK_NAME = "uniprot_phosphosite_mapping"
REPORT_SCHEMA_VERSION = "uniprot-phosphosite-mapping-benchmark-v1"
MODE_DATASET = "dataset"
MODE_FIXTURE = "fixture"
ROWS_INCLUDED = "include"
ROWS_OMITTED = "omit"

PER_ROW_TABLE_COLUMNS = (
    "table_id",
    "row_id",
    "protein",
    "amino_acid",
    "position",
    "localization_prob",
    "reverse",
    "potential_contaminant",
    "group_member_count",
    "group_composition",
    "window_count",
    "accession_class",
    "sequence_id",
    "mapping_outcome",
    "mapping_reason",
    "window_outcome",
    "window_reason",
    "near_terminus",
    "annotation_outcome",
    "annotation_reason",
    "annotation_basis",
    "sequence_consistent",
    "benchmark_exclusion_stage",
    "benchmark_exclusion_reasons",
    "importer_outcome",
    *(
        f"{field}_{mode}"
        for mode in FASTA_MODES
        for field in ("builder_outcome", "value_handling")
    ),
    "fasta_stage_status",
)

# Who performs each check. A check PhosPy does not perform is never credited to
# it: the benchmark's reference comparison is independent of the workflow.
CHECK_ATTRIBUTION: tuple[Mapping[str, str], ...] = (
    {
        "check": "site-table identity selection and retained-row identity and gene validation",
        "owner": OWNER_IMPORTER,
        "observed_through": "import diagnostics or the public exception class and message",
        "reported_in": "workflow.import.reported_by_importer and workflow.import.failure",
    },
    {
        "check": "reverse and contaminant rows removed",
        "owner": OWNER_IMPORTER,
        "observed_through": "quality_report of the import result",
        "reported_in": "attrition.reconciliation.importer",
    },
    {
        "check": (
            "site token form, window alphabet, window centre against the "
            "residue, localisation threshold, duplicate site keys, missing window"
        ),
        "owner": OWNER_BUILDER,
        "observed_through": (
            "the exception class and message identify the failed check. A row is "
            "counted as rejected only when the failure names its site"
        ),
        "reported_in": "workflow.builds.<mode>.failure",
    },
    {
        "check": (
            "accession, position, residue and window of each row against the "
            "supplied FASTA"
        ),
        "owner": OWNER_FASTA_STAGE,
        "observed_through": (
            "row_diagnostics in the provenance of the site_sequence_resolution "
            "stage; the row is kept whatever the status when it supplies a window"
        ),
        "reported_in": "workflow.builds.with_fasta.fasta_stage",
    },
    {
        "check": "FASTA-stage status recomputed from the reference FASTA",
        "owner": OWNER_BENCHMARK,
        "observed_through": "the reference directory",
        "reported_in": "workflow.builds.with_fasta.fasta_stage.recomputed_by_benchmark",
    },
    {
        "check": (
            "accession, site token, window and localisation equal before and "
            "after the build"
        ),
        "owner": OWNER_BENCHMARK,
        "observed_through": (
            "candidate tables joined to the built dataset by accession and site, "
            "with row position as the second route"
        ),
        "reported_in": "workflow.builds.<mode>.preservation",
    },
    {
        "check": "rows excluded before import or build, with the reason",
        "owner": OWNER_BENCHMARK,
        "observed_through": "the staged table and the candidate tables",
        "reported_in": "attrition.counts",
    },
    {
        "check": "protein-group composition",
        "owner": OWNER_BENCHMARK,
        "observed_through": "staged Proteins and Positions within proteins, joined by row lineage",
        "reported_in": "rows.benchmark.shared_group.composition and summaries.by_group_composition",
    },
    {
        "check": (
            "accession class, bounds, residue agreement, reference window "
            "including termini, shared and ambiguous mapping, isoform "
            "projection, annotation coverage and evidence"
        ),
        "owner": OWNER_BENCHMARK,
        "observed_through": "the pinned reference and the staged table",
        "reported_in": "summaries and rows",
    },
)


def dataset_scientific_output(
    *,
    input_path: Path,
    reference: PinnedReference,
    reference_directory: Path,
    table_id: str,
    intensity_columns: Sequence[str],
) -> dict[str, Any]:
    """Run one staged table with the benchmark-owned exclusions."""

    table = read_staged_table(input_path, intensity_columns=intensity_columns)
    run = run_table(
        table,
        table_id=table_id,
        reference=reference,
        reference_directory=reference_directory,
        apply_benchmark_exclusions=True,
        intensity_columns=intensity_columns,
    )
    return {
        "inputs": {
            "staged_table": {"table_id": table_id, **file_identity(input_path)},
            "reference": reference.identity(),
        },
        "workflow_configuration": describe_configuration(
            flank=reference.window.flank, intensity_columns=intensity_columns
        ),
        "conventions": conventions(reference),
        "check_attribution": [dict(entry) for entry in CHECK_ATTRIBUTION],
        "tables": [run],
    }


def conventions(reference: PinnedReference) -> dict[str, Any]:
    """The counting and comparison rules every summary follows."""

    window = reference.window
    return {
        "site_identity": (
            "accession exactly as the workflow carries it, residue and one-based "
            "position on that accession's sequence"
        ),
        "sequence_window": {
            "width": window.width,
            "flank": window.flank,
            "terminal_padding": window.padding,
            "comparison": "exact string equality",
        },
        "comparison_population": (
            "rows that are neither reverse nor contaminant, read from the staged "
            "table, including rows the benchmark excludes before import or build"
        ),
        "sequence_consistent": (
            "mapping outcome sequence_agreement and window outcome not "
            "window_disagreement"
        ),
        "several_sequence_windows": (
            "a row with more than one distinct window is ambiguous"
        ),
        "unevaluable": (
            "ambiguous and unresolved rows are unevaluable and are never counted "
            "as sequence disagreement"
        ),
        "shared_groups": (
            "evaluated on the carried accession and its position; group size, "
            "differing positions and window count are reported, not judged"
        ),
        "group_composition": (
            "After dropping blank list elements, paired accession and position lists "
            "yield single_member, shared_same_position or shared_differing_positions. "
            "Empty or unequal-length lists or invalid one-based positions yield "
            "unreadable. Importer candidates inherit their staged row's composition. "
            "Built site keys inherit their contributing rows' composition, with "
            "mixed_source_compositions when those values differ and unreadable "
            "when no source is linked."
        ),
        "annotation_coverage_by_group_composition": (
            "Headline coverage includes shared groups judged on the carried "
            "accession. For strictly uniquely mapped sites use single_member."
        ),
        "annotation": (
            "a sequence-consistent, comparable site without a qualifying "
            "annotation has unknown phosphorylation status in the reference and "
            "counts in the coverage denominator only"
        ),
        "rows_flagged_reverse_and_contaminant": (
            "reported under reverse; the importer reconciliation counts them"
        ),
        "localisation_threshold": LOCALISATION_THRESHOLD,
        "localisation": (
            "the source table's probability; used to stratify and to exclude rows "
            "the builder would reject, never compared with the reference"
        ),
        "reference_scope": (
            "with a subset reference an unknown accession is not_in_reference only "
            "when the manifest declares it absent; any other stops the run"
        ),
    }


def file_identity(path: Path) -> dict[str, Any]:
    """Name, size and SHA-256 of a file. No directory is recorded."""

    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
            size += len(block)
    return {"file_name": path.name, "size_bytes": size, "sha256": digest.hexdigest()}


def canonical_json(payload: object) -> str:
    """One byte representation per value: sorted keys, no NaN, no padding."""

    return json.dumps(
        payload,
        sort_keys=True,
        ensure_ascii=False,
        allow_nan=False,
        separators=(",", ":"),
    )


def sha256_of(payload: object) -> str:
    return hashlib.sha256(canonical_json(payload).encode("utf-8")).hexdigest()


def assemble_report(
    *,
    mode: str,
    scientific_output: Mapping[str, Any],
    run_metadata: Mapping[str, Any],
    per_row_records: str = ROWS_INCLUDED,
) -> dict[str, Any]:
    """Join the two parts and pin the scientific part by digest.

    The digest is taken over the complete scientific output, per-row records
    included, whether or not the written report keeps those records.
    """

    digest = sha256_of(scientific_output)
    written = dict(scientific_output)
    written["tables"] = [
        _table_for_report(table, per_row_records)
        for table in scientific_output["tables"]
    ]
    return {
        "report_schema_version": REPORT_SCHEMA_VERSION,
        "benchmark": BENCHMARK_NAME,
        "mode": mode,
        "scientific_output_sha256": digest,
        "scientific_output_digest_scope": (
            "canonical JSON of the complete scientific output, per-row records included"
        ),
        "scientific_output": written,
        "run_metadata": dict(run_metadata),
    }


def build_run_metadata(
    *, argv: Sequence[str], paths: Mapping[str, Path | None], repository_root: Path
) -> dict[str, Any]:
    """Facts about this run. None of them enters the scientific digest."""

    return {
        "generated_at_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "command": [Path(sys.argv[0]).name, *argv],
        "paths": {
            name: None if path is None else str(path) for name, path in paths.items()
        },
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "phospy": _distribution_version("phospy"),
            "pandas": _distribution_version("pandas"),
            "numpy": _distribution_version("numpy"),
        },
        "source": _source_revision(repository_root),
        "network": "socket creation blocked for the whole run",
    }


def headline_metrics(report: Mapping[str, Any]) -> dict[str, Any]:
    """The ``key=value`` metrics printed by the entry point."""

    scientific = report["scientific_output"]
    table = scientific["tables"][0]
    staged = next(
        summary
        for summary in table["summaries"]
        if summary["population"] == "staged_table"
    )
    counts = table["attrition"]["counts"]
    mapping = staged["mapping"]
    window = staged["window"]["exact_window_agreement"]
    coverage = staged["annotation"]["coverage"]
    discordant = table["discordant_rows"]
    metrics: dict[str, Any] = {
        "mode": report["mode"],
        "table_id": table["table_id"],
        "counting_unit": "staged_table_row",
        "table_rows": counts["rows"],
        "rows_not_evaluated": staged["rows_not_evaluated"],
        "rows_compared": staged["rows_compared"],
        "sequence_agreement": mapping["counts"]["sequence_agreement"],
        "sequence_disagreement": mapping["counts"]["sequence_disagreement"],
        "evaluable_rows": mapping["evaluable_rows"],
        "ambiguous": mapping["counts"]["ambiguous"],
        "unresolved": mapping["counts"]["unresolved"],
        "window_agreement": window["numerator"],
        "window_comparable_rows": window["denominator"],
        "annotation_qualifying": coverage["numerator"],
        "annotation_coverage_denominator": coverage["denominator"],
        "annotation_coverage_status": coverage["status"],
        "annotation_without_qualifying": coverage["without_qualifying_annotation"],
        "excluded_before_import": counts["excluded_before_import"],
        "removed_by_importer": sum(counts["removed_by_importer"].values()),
        "importer_candidates": counts["importer_candidates"],
        "excluded_before_build": counts["excluded_before_build"],
        "passed_to_builder": counts["passed_to_builder"],
        "built_without_fasta": _metric(counts.get("built_without_fasta")),
        "built_with_fasta": _metric(counts.get("built_with_fasta")),
        "unexplained_attrition_rows": table["attrition"]["unexplained_attrition"][
            "rows"
        ],
        "discordant_rows": discordant["rows"],
        "discordant_rows_rejected_by_phospy": discordant["rejected_by_phospy"],
        "discordant_rows_phospy_response_unobserved": discordant[
            "phospy_response_unobserved"
        ],
        "discordant_rows_flagged_only_in_fasta_diagnostics": discordant[
            "kept_and_flagged_only_in_phospy_fasta_diagnostics"
        ],
        "discordant_rows_found_by_benchmark_only": discordant[
            "found_by_benchmark_only"
        ],
        "discordant_rows_never_passed_to_the_builder": discordant[
            "found_by_benchmark_only_never_passed_to_the_builder"
        ],
    }
    verification = scientific.get("fixture_verification")
    if verification is not None:
        corrupted = verification["corrupted_inputs"]
        metrics.update(
            {
                "fixture_tables": len(scientific["tables"]),
                "fixture_cases": verification["cases"],
                "fixture_checks_run": verification["checks_run"],
                "fixture_checks_failed": verification["checks_failed"],
                "corrupted_inputs": len(corrupted),
                "corrupted_inputs_rejected_by_phospy": sum(
                    DETECTED_BY_REJECTION in entry["detected_by"] for entry in corrupted
                ),
                "corrupted_inputs_flagged_in_fasta_diagnostics": sum(
                    DETECTED_BY_FASTA_STAGE in entry["detected_by"]
                    for entry in corrupted
                ),
                "corrupted_inputs_found_by_benchmark": sum(
                    DETECTED_BY_BENCHMARK in entry["detected_by"] for entry in corrupted
                ),
                "fixture_status": verification["status"],
            }
        )
    metrics["scientific_output_sha256"] = report["scientific_output_sha256"]
    return metrics


def per_row_table(tables: Sequence[Mapping[str, Any]]) -> str:
    """Per-row classifications as a tab-separated table, one line per row.

    It carries the outcome of every staged row in a form small enough to keep
    and to compare between runs. ``tables`` must still hold their row records.
    """

    lines = ["\t".join(PER_ROW_TABLE_COLUMNS)]
    for table in tables:
        for record in table["rows"]:
            source = record["input"]
            reference = record["reference"]
            benchmark = record["benchmark"]
            workflow = record["workflow"]
            exclusion = workflow["benchmark_exclusion"]
            cells: list[object] = [
                table["table_id"],
                record["row_id"],
                source["protein"],
                source["amino_acid"],
                source["position"],
                source["localization_prob"],
                source["reverse"],
                source["potential_contaminant"],
                benchmark["shared_group"]["member_count"],
                benchmark["shared_group"]["composition"],
                benchmark["shared_group"]["window_count"],
                reference["accession_class"],
                reference["sequence_id"],
                benchmark["mapping_outcome"],
                benchmark["mapping_reason"],
                benchmark["window_outcome"],
                benchmark["window_reason"],
                reference["near_terminus"],
                benchmark["annotation_outcome"],
                benchmark["annotation_reason"],
                benchmark["annotation_basis"],
                benchmark["sequence_consistent"],
                None if exclusion is None else exclusion["stage"],
                ";".join(workflow["benchmark_exclusion_reasons"]),
                workflow["importer_outcome"],
            ]
            for mode in FASTA_MODES:
                output = workflow["output"].get(mode)
                cells.append(workflow["builder_outcome"].get(mode))
                cells.append(None if output is None else output["value_handling"])
            cells.append(workflow["fasta_stage_status"])
            lines.append("\t".join(_cell(value) for value in cells))
    return "\n".join(lines) + "\n"


def _cell(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _table_for_report(table: Mapping[str, Any], per_row_records: str) -> dict[str, Any]:
    written = dict(table)
    rows = written.pop("rows")
    written["per_row_records"] = {
        "count": len(rows),
        "sha256": sha256_of(rows),
        "included": per_row_records == ROWS_INCLUDED,
    }
    if per_row_records == ROWS_INCLUDED:
        written["rows"] = rows
    return written


def _metric(value: object) -> object:
    return "unavailable" if value is None else value


def _distribution_version(name: str) -> str | None:
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def _source_revision(repository_root: Path) -> dict[str, Any]:
    def git(*arguments: str) -> str | None:
        try:
            completed = subprocess.run(
                ["git", *arguments],
                cwd=repository_root,
                capture_output=True,
                text=True,
                check=False,
            )
        except OSError:
            return None
        return completed.stdout.strip() if completed.returncode == 0 else None

    status = git("status", "--porcelain")
    return {
        "git_commit": git("rev-parse", "HEAD"),
        "working_tree_clean": None if status is None else status == "",
    }
