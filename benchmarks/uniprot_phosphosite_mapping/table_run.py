"""Run one staged table through the public workflow and account for every row.

The same function serves the frozen fixture and the real dataset. It captures
the observable records at three boundaries (the staged table, the importer
candidates and the built dataset), compares each with the pinned reference,
and reconciles the row counts between them.

Counting units change along the way: table rows become candidate rows and then
site keys. The ledger states the unit at every stage and matches rows to
dataset rows by the identity the workflow carries, so a move from row counts to
site-key counts is never reported as data loss.
"""

from __future__ import annotations

import math
import re
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from .comparison import (
    FASTA_STATUS_CONFLICT,
    FASTA_STATUS_OUT_OF_BOUNDS,
    FASTA_STATUS_RESIDUE_MISMATCH,
    MAPPING_DISAGREEMENT,
    WINDOW_DISAGREEMENT,
    SiteComparison,
    SiteObservation,
    compare_site,
    expected_fasta_stage_status,
)
from .reference import SEQUENCES_FILE_NAME, PinnedReference
from .staged_table import (
    COLUMN_ROW_ID,
    LIST_SEPARATOR,
    BenchmarkInputError,
    GroupComposition,
    StagedRow,
    parse_staged_rows,
)
from .summaries import (
    MIXED_SOURCE_COMPOSITIONS,
    OWNER_BENCHMARK,
    RESPONSE_FLAGGED,
    RESPONSE_KEPT,
    RESPONSE_REJECTED,
    RESPONSE_UNOBSERVED,
    GroupEntry,
    outcome_counts,
    summarise_discordant_rows,
    summarise_population,
    unavailable_population,
)
from .workflow import (
    BUILD_FAILS,
    BUILT,
    FASTA_MODES,
    HUMAN_TAXONOMY_ID,
    IMPORT_FAILS,
    IMPORT_SUCCEEDS,
    LOCALISATION_THRESHOLD,
    MODE_WITH_FASTA,
    NOT_RUN,
    BuildObservation,
    ImportObservation,
    build_not_run,
    run_build,
    run_import,
)

RUN_WITH_EXCLUSIONS = "with_benchmark_exclusions"
RUN_ALONE = "alone_without_benchmark_exclusions"

STAGE_BEFORE_IMPORT = "before_import"
STAGE_BEFORE_BUILD = "before_build"
EXCLUSION_BLANK_GENE = "blank_gene_name"
EXCLUSION_MULTIPLE_WINDOWS = "multiple_sequence_windows"
EXCLUSION_LOW_LOCALISATION = "localisation_below_threshold"

IMPORTER_RETAINED = "retained"
IMPORTER_REMOVED_REVERSE_PREFIX = "removed_reverse_prefix"
IMPORTER_REMOVED_CONTAMINANT_PREFIX = "removed_contaminant_prefix"
IMPORTER_REMOVED_REVERSE = "removed_reverse"
IMPORTER_REMOVED_CONTAMINANT = "removed_contaminant"
IMPORTER_REMOVED_UNEXPLAINED = "removed_unexplained"
ROW_NOT_PASSED = "not_passed"
ROW_MISSING_FROM_DATASET = "missing_from_dataset"

ORIGIN_SUPPLIED = "supplied"
ORIGIN_DERIVED = "derived_by_phospy"
HANDLING_PRESERVED = "preserved"
HANDLING_DERIVED = "derived"
HANDLING_CHANGED = "changed"

ROUTE_PAIR = "accession_and_site_pair"
ROUTE_POSITION = "row_position"

OWNER_IMPORTER = "phospy_importer"
OWNER_BUILDER = "phospy_builder"
OWNER_FASTA_STAGE = "phospy_fasta_stage"

UNIT_TABLE_ROW = "table row"
UNIT_CANDIDATE_ROW = "candidate row"
UNIT_SITE_KEY = "site key"

DETECTED_BY_BENCHMARK = "benchmark_reference_comparison"
DETECTED_BY_REJECTION = "phospy_rejection"
DETECTED_BY_FASTA_STAGE = "phospy_fasta_stage_diagnostics"

# FASTA-stage statuses that say the row disagrees with the supplied FASTA. The
# other non-resolved statuses say only that the stage could not validate it.
_FASTA_MISMATCH_STATUSES = frozenset(
    {FASTA_STATUS_RESIDUE_MISMATCH, FASTA_STATUS_OUT_OF_BOUNDS, FASTA_STATUS_CONFLICT}
)
_SITE_TOKEN = re.compile(r"([A-Z])([1-9][0-9]*)")


@dataclass(frozen=True, slots=True)
class LineageResult:
    """Which dataset row each row passed to the builder became."""

    dataset_position: Mapping[str, int]
    route: Mapping[str, str]
    unmatched_sources: tuple[str, ...]
    unmatched_dataset_positions: tuple[int, ...]
    rows_consolidated: int
    position_route_available: bool
    routes_agree: bool | None


def reconstruct_lineage(
    sources: Sequence[tuple[str, str, str]], dataset: Sequence[tuple[str, str]]
) -> LineageResult:
    """Match source rows to dataset rows without a row ID in the dataset.

    ``sources`` are ``(row_id, accession, site)`` in the order passed to the
    builder, ``dataset`` the ``(accession, site)`` pairs in dataset order. The
    first route groups by the carried identity, which also explains rows a
    duplicate policy merged into one site key. The second route is the row
    position, usable only when the row counts are equal. It recovers a row
    whose identity the build changed.
    """

    positions_by_pair: dict[tuple[str, str], list[int]] = {}
    for position, pair in enumerate(dataset):
        positions_by_pair.setdefault(pair, []).append(position)

    matched: dict[str, int] = {}
    route: dict[str, str] = {}
    for row_id, accession, site in sources:
        positions = positions_by_pair.get((accession, site), [])
        if len(positions) == 1:
            matched[row_id] = positions[0]
            route[row_id] = ROUTE_PAIR

    position_route_available = len(sources) == len(dataset)
    routes_agree: bool | None = None
    if position_route_available:
        routes_agree = all(
            matched.get(row_id) == position
            for position, (row_id, _, _) in enumerate(sources)
        )
        claimed = set(matched.values())
        for position, (row_id, _, _) in enumerate(sources):
            if row_id not in matched and position not in claimed:
                matched[row_id] = position
                route[row_id] = ROUTE_POSITION
                claimed.add(position)

    used = Counter(matched.values())
    return LineageResult(
        dataset_position=matched,
        route=route,
        unmatched_sources=tuple(
            row_id for row_id, _, _ in sources if row_id not in matched
        ),
        unmatched_dataset_positions=tuple(
            position for position in range(len(dataset)) if position not in used
        ),
        rows_consolidated=sum(count - 1 for count in used.values()),
        position_route_available=position_route_available,
        routes_agree=routes_agree,
    )


def run_table(
    table: pd.DataFrame,
    *,
    table_id: str,
    reference: PinnedReference,
    reference_directory: Path,
    apply_benchmark_exclusions: bool,
    intensity_columns: Sequence[str],
    fasta_modes: Sequence[str] = FASTA_MODES,
) -> dict[str, Any]:
    """Import, build and compare one table. Returns its section of the report."""

    if reference.taxonomy_id != HUMAN_TAXONOMY_ID:
        raise BenchmarkInputError(
            f"the reference covers taxon {reference.taxonomy_id}, but the selected "
            f"workflow builds a human dataset (taxon {HUMAN_TAXONOMY_ID})"
        )
    rows = parse_staged_rows(table)
    staged = {
        row.row_id: compare_site(
            reference, row.observation(), shared_group=row.shared_group()
        )
        for row in rows
    }

    exclusions: dict[str, list[dict[str, str]]] = {}
    if apply_benchmark_exclusions:
        for row in rows:
            if row.has_blank_gene_name and not row.flagged:
                exclusions[row.row_id] = [
                    _exclusion(STAGE_BEFORE_IMPORT, EXCLUSION_BLANK_GENE)
                ]
    passed_to_importer = [row.row_id for row in rows if row.row_id not in exclusions]

    if passed_to_importer:
        handed = table[table[COLUMN_ROW_ID].isin(set(passed_to_importer))]
        import_observation = run_import(handed, intensity_columns=intensity_columns)
    else:
        import_observation = ImportObservation(
            outcome=NOT_RUN, failure=None, result=None, candidates=None, report={}
        )
    candidates = _candidate_blocks(import_observation)

    if apply_benchmark_exclusions:
        for row_id, candidate in candidates.items():
            reasons = _before_build_exclusion_reasons(candidate)
            if reasons:
                exclusions[row_id] = [
                    _exclusion(STAGE_BEFORE_BUILD, reason) for reason in reasons
                ]
    passed_to_builder = [row_id for row_id in candidates if row_id not in exclusions]
    excluded_before_build = [row_id for row_id in candidates if row_id in exclusions]

    builds: dict[str, BuildObservation] = {}
    for mode in fasta_modes:
        if import_observation.result is None:
            builds[mode] = build_not_run(mode, "the import returned no candidates")
        elif not passed_to_builder:
            builds[mode] = build_not_run(
                mode, "no candidate row was passed to the builder"
            )
        else:
            builds[mode] = run_build(
                import_observation.result,
                mode=mode,
                reference_fasta=reference_directory / SEQUENCES_FILE_NAME,
                flank=reference.window.flank,
                keep_row_ids=passed_to_builder if excluded_before_build else None,
            )

    datasets = {
        mode: _dataset_view(builds[mode], candidates, passed_to_builder)
        for mode in fasta_modes
    }

    # One comparison per dataset row, so the built-dataset summaries count site
    # keys even if several source rows were merged into one.
    rows_by_id = {row.row_id: row for row in rows}
    dataset_row_comparisons: dict[str, list[SiteComparison | None]] = {}
    dataset_groups: dict[str, list[GroupEntry]] = {}
    for mode in fasta_modes:
        view = datasets[mode]
        if view is None:
            continue
        first_source: dict[int, str] = {}
        compositions_by_position: dict[int, set[GroupComposition]] = {}
        for source_id, position in view.lineage.dataset_position.items():
            first_source.setdefault(position, source_id)
            compositions_by_position.setdefault(position, set()).add(
                rows_by_id[source_id].group_composition
            )
        dataset_row_comparisons[mode] = [
            _carried_comparison(
                reference, record, rows_by_id.get(first_source.get(position, ""))
            )
            for position, record in enumerate(view.records)
        ]
        dataset_groups[mode] = [
            (
                _built_group_composition(compositions_by_position.get(position, set())),
                comparison,
            )
            for position, comparison in enumerate(dataset_row_comparisons[mode])
        ]

    passed_to_importer_set = set(passed_to_importer)
    passed_to_builder_set = set(passed_to_builder)
    row_records: list[dict[str, Any]] = []
    candidate_groups: list[GroupEntry] = []
    expected_fasta_status: dict[str, str] = {}
    for row in rows:
        candidate = candidates.get(row.row_id)
        candidate_comparison = _carried_comparison(reference, candidate, row)
        if candidate is not None:
            candidate_groups.append((row.group_composition.value, candidate_comparison))
        if candidate is not None and row.row_id in passed_to_builder_set:
            expected = _expected_fasta_status(reference, candidate)
            if expected is not None:
                expected_fasta_status[row.row_id] = expected

        builder_outcome: dict[str, str] = {}
        build_failure: dict[str, dict[str, str]] = {}
        outputs: dict[str, dict[str, Any] | None] = {}
        dataset_stage: dict[str, dict[str, Any] | None] = {}
        fasta_stage_status: str | None = None
        for mode in fasta_modes:
            observation = builds[mode]
            view = datasets[mode]
            outputs[mode] = None
            dataset_stage[mode] = None
            if row.row_id not in passed_to_builder_set:
                builder_outcome[mode] = ROW_NOT_PASSED
            elif observation.outcome == BUILD_FAILS:
                assert observation.failure is not None
                builder_outcome[mode] = BUILD_FAILS
                build_failure[mode] = {"reason": observation.failure.reason}
                if observation.failure.fasta_stage_status is not None:
                    build_failure[mode]["fasta_stage_status"] = (
                        observation.failure.fasta_stage_status
                    )
            elif view is None or row.row_id not in view.lineage.dataset_position:
                builder_outcome[mode] = ROW_MISSING_FROM_DATASET
            else:
                assert candidate is not None
                builder_outcome[mode] = BUILT
                position = view.lineage.dataset_position[row.row_id]
                record = view.records[position]
                outputs[mode] = _output_block(
                    candidate, record, view.lineage.route[row.row_id]
                )
                dataset_stage[mode] = _stage_block(
                    record, dataset_row_comparisons[mode][position]
                )
                if mode == MODE_WITH_FASTA:
                    fasta_stage_status = _row_fasta_status(observation, record)

        row_exclusions = exclusions.get(row.row_id, [])
        row_records.append(
            {
                "row_id": row.row_id,
                "input": row.input_block(),
                "reference": staged[row.row_id].reference,
                "benchmark": staged[row.row_id].benchmark,
                "workflow": {
                    "benchmark_exclusion": (
                        row_exclusions[0] if row_exclusions else None
                    ),
                    "benchmark_exclusion_reasons": [
                        exclusion["reason"] for exclusion in row_exclusions
                    ],
                    "importer_outcome": _importer_outcome(
                        row,
                        passed=row.row_id in passed_to_importer_set,
                        import_observation=import_observation,
                        retained=candidate is not None,
                    ),
                    "candidate": _public_candidate(candidate),
                    "builder_outcome": builder_outcome,
                    "build_failure": build_failure or None,
                    "fasta_stage_status": fasta_stage_status,
                    "fasta_stage_status_expected_by_benchmark": (
                        expected_fasta_status.get(row.row_id)
                    ),
                    "output": outputs,
                },
                "stages": {
                    "candidate": _stage_block(candidate, candidate_comparison),
                    "dataset": dataset_stage,
                },
            }
        )

    return {
        "table_id": table_id,
        "run": RUN_WITH_EXCLUSIONS if apply_benchmark_exclusions else RUN_ALONE,
        "attrition": _attrition(
            rows=rows,
            row_records=row_records,
            staged=staged,
            candidates=candidates,
            passed_to_importer=passed_to_importer,
            passed_to_builder=passed_to_builder,
            import_observation=import_observation,
            builds=builds,
            datasets=datasets,
        ),
        "workflow": _workflow_section(
            reference=reference,
            row_records=row_records,
            candidates=candidates,
            import_observation=import_observation,
            builds=builds,
        ),
        "outcome_counts_all_rows": outcome_counts(list(staged.values())),
        "summaries": _summaries(
            rows=rows,
            staged=staged,
            candidate_groups=candidate_groups,
            dataset_groups=dataset_groups,
            import_observation=import_observation,
            builds=builds,
        ),
        "discordant_rows": _discordant_rows(rows, row_records, builds),
        "rows": row_records,
    }


def _built_group_composition(compositions: set[GroupComposition]) -> str:
    if len(compositions) > 1:
        return MIXED_SOURCE_COMPOSITIONS
    return next(iter(compositions), GroupComposition.UNREADABLE).value


@dataclass(frozen=True, slots=True)
class _DatasetView:
    records: tuple[dict[str, Any], ...]
    lineage: LineageResult


def _exclusion(stage: str, reason: str) -> dict[str, str]:
    return {"stage": stage, "reason": reason}


def _candidate_blocks(
    import_observation: ImportObservation,
) -> dict[str, dict[str, Any]]:
    """One block per importer candidate, keyed by the table's own row ID."""

    frame = import_observation.candidates
    if frame is None:
        return {}
    blocks: dict[str, dict[str, Any]] = {}
    for row_id, record in zip(
        frame.index, frame.to_dict(orient="records"), strict=True
    ):
        blocks[str(row_id)] = {
            "row_id": str(row_id),
            "protein_accession": _text(record.get("protein_accession")),
            "protein_id": _text(record.get("protein_id")),
            "site": _text(record.get("site")),
            "site_sequence": _text(record.get("site_sequence")),
            "localisation_confidence": _number(record.get("localisation_confidence")),
            "gene_symbol": _text(record.get("gene_symbol")),
        }
    return blocks


def _public_candidate(candidate: Mapping[str, Any] | None) -> dict[str, Any] | None:
    """The candidate as the fixture records it: a blank window is ``""``."""

    if candidate is None:
        return None
    return {
        "row_id": candidate["row_id"],
        "protein_accession": candidate["protein_accession"],
        "site": candidate["site"],
        "site_sequence": candidate["site_sequence"] or "",
        "site_sequence_missing": candidate["site_sequence"] is None,
        "localisation_confidence": candidate["localisation_confidence"],
    }


def _before_build_exclusion_reasons(candidate: Mapping[str, Any]) -> list[str]:
    reasons: list[str] = []
    window = candidate["site_sequence"]
    if window is not None and LIST_SEPARATOR in window:
        reasons.append(EXCLUSION_MULTIPLE_WINDOWS)
    localisation = candidate["localisation_confidence"]
    if localisation is not None and localisation < LOCALISATION_THRESHOLD:
        reasons.append(EXCLUSION_LOW_LOCALISATION)
    return reasons


def _importer_outcome(
    row: StagedRow,
    *,
    passed: bool,
    import_observation: ImportObservation,
    retained: bool,
) -> str:
    if not passed:
        return ROW_NOT_PASSED
    if import_observation.outcome == IMPORT_FAILS:
        return IMPORT_FAILS
    if retained:
        return IMPORTER_RETAINED
    # A row flagged both ways is reported under reverse. The ledger counts
    # such rows separately.
    if row.reverse:
        return IMPORTER_REMOVED_REVERSE
    if row.potential_contaminant:
        return IMPORTER_REMOVED_CONTAMINANT
    if row.protein.startswith("REV__"):
        return IMPORTER_REMOVED_REVERSE_PREFIX
    if row.protein.startswith("CON__"):
        return IMPORTER_REMOVED_CONTAMINANT_PREFIX
    return IMPORTER_REMOVED_UNEXPLAINED


def _dataset_view(
    observation: BuildObservation,
    candidates: Mapping[str, Mapping[str, Any]],
    passed_to_builder: Sequence[str],
) -> _DatasetView | None:
    frame = observation.site_metadata
    if frame is None:
        return None
    records = tuple(
        {
            "site_key": str(site_key),
            "protein_accession": _text(record.get("protein_accession")),
            "protein_id": _text(record.get("protein_id")),
            "site": _text(record.get("site")),
            "site_sequence": _text(record.get("site_sequence")),
            "localisation_confidence": _number(record.get("localisation_confidence")),
            "gene_symbol": _text(record.get("gene_symbol")),
        }
        for site_key, record in zip(
            frame.index, frame.to_dict(orient="records"), strict=True
        )
    )
    lineage = reconstruct_lineage(
        [
            (
                row_id,
                str(candidates[row_id]["protein_accession"]),
                str(candidates[row_id]["site"]),
            )
            for row_id in passed_to_builder
        ],
        [(str(record["protein_accession"]), str(record["site"])) for record in records],
    )
    return _DatasetView(records=records, lineage=lineage)


def _carried_comparison(
    reference: PinnedReference,
    carried: Mapping[str, Any] | None,
    row: StagedRow | None,
) -> SiteComparison | None:
    """Compare the identity one boundary carries with the reference.

    Returns ``None`` when the boundary carries no single-site identity, for
    example a multi-site token. Such a row is reported, not compared.
    """

    if carried is None or carried["protein_accession"] is None:
        return None
    match = _SITE_TOKEN.fullmatch(carried["site"] or "")
    if match is None:
        return None
    window = carried["site_sequence"]
    windows = (
        tuple(token for token in window.split(LIST_SEPARATOR) if token)
        if window
        else ()
    )
    return compare_site(
        reference,
        SiteObservation(
            accession=carried["protein_accession"],
            residue=match[1],
            position=int(match[2]),
            windows=windows,
            reverse=row is not None and row.reverse,
            potential_contaminant=row is not None and row.potential_contaminant,
        ),
    )


def _stage_block(
    carried: Mapping[str, Any] | None, comparison: SiteComparison | None
) -> dict[str, Any] | None:
    if carried is None:
        return None
    block: dict[str, Any] = {
        "protein_accession": carried["protein_accession"],
        "site": carried["site"],
        "site_sequence": carried["site_sequence"],
        "compared": comparison is not None,
    }
    if comparison is not None:
        block["accession_class"] = comparison.reference["accession_class"]
        for key in (
            "mapping_outcome",
            "mapping_reason",
            "window_outcome",
            "window_reason",
            "annotation_outcome",
            "annotation_reason",
            "annotation_basis",
        ):
            block[key] = comparison.benchmark[key]
    return block


def _expected_fasta_status(
    reference: PinnedReference, candidate: Mapping[str, Any]
) -> str | None:
    match = _SITE_TOKEN.fullmatch(candidate["site"] or "")
    if match is None or candidate["protein_accession"] is None:
        return None
    return expected_fasta_stage_status(
        reference,
        accession=candidate["protein_accession"],
        residue=match[1],
        position=int(match[2]),
        supplied_window=candidate["site_sequence"],
    )


def _row_fasta_status(
    observation: BuildObservation, record: Mapping[str, Any]
) -> str | None:
    stage = observation.fasta_stage
    if stage is None or not stage.get("row_status"):
        return None
    found = stage["row_status"].get(record["site_key"])
    return None if found is None else found["status"]


def _output_block(
    candidate: Mapping[str, Any], record: Mapping[str, Any], route: str
) -> dict[str, Any]:
    """What the build did to the values of one row. Owner: the benchmark."""

    preserved = {
        "protein_accession": (
            candidate["protein_accession"] == record["protein_accession"]
        ),
        "protein_id": candidate["protein_id"] == record["protein_id"],
        "site": candidate["site"] == record["site"],
        "site_sequence": candidate["site_sequence"] == record["site_sequence"],
        "localisation_confidence": (
            candidate["localisation_confidence"] == record["localisation_confidence"]
        ),
    }
    window_derived = (
        candidate["site_sequence"] is None and record["site_sequence"] is not None
    )
    identity_preserved = preserved["protein_accession"] and preserved["site"]
    if window_derived and identity_preserved:
        handling = HANDLING_DERIVED
    elif identity_preserved and preserved["site_sequence"]:
        handling = HANDLING_PRESERVED
    else:
        handling = HANDLING_CHANGED
    return {
        "site_key": record["site_key"],
        "protein_accession": record["protein_accession"],
        "site": record["site"],
        "site_sequence": record["site_sequence"],
        "site_sequence_origin": ORIGIN_DERIVED if window_derived else ORIGIN_SUPPLIED,
        "value_handling": handling,
        "preserved": preserved,
        "gene_symbol_change": _gene_symbol_change(
            candidate["gene_symbol"], record["gene_symbol"]
        ),
        "lineage_route": route,
    }


def _gene_symbol_change(before: str | None, after: str | None) -> str:
    if before == after:
        return "unchanged"
    if before is not None and after is not None and before.upper() == after.upper():
        return "case_only"
    return "other"


def _attrition(
    *,
    rows: Sequence[StagedRow],
    row_records: Sequence[Mapping[str, Any]],
    staged: Mapping[str, SiteComparison],
    candidates: Mapping[str, Mapping[str, Any]],
    passed_to_importer: Sequence[str],
    passed_to_builder: Sequence[str],
    import_observation: ImportObservation,
    builds: Mapping[str, BuildObservation],
    datasets: Mapping[str, _DatasetView | None],
) -> dict[str, Any]:
    """The row ledger, with a unit at every stage and an explicit residual."""

    by_id = {row.row_id: row for row in rows}
    passed_set = set(passed_to_importer)
    importer_outcomes = Counter(
        record["workflow"]["importer_outcome"] for record in row_records
    )
    exclusion_reasons: Counter[str] = Counter()
    rows_with_several_reasons = 0
    excluded_before_import = 0
    excluded_before_build = 0
    for record in row_records:
        exclusion = record["workflow"]["benchmark_exclusion"]
        if exclusion is None:
            continue
        reasons = record["workflow"]["benchmark_exclusion_reasons"]
        rows_with_several_reasons += len(reasons) > 1
        for reason in reasons:
            exclusion_reasons[f"{exclusion['stage']}:{reason}"] += 1
        if exclusion["stage"] == STAGE_BEFORE_IMPORT:
            excluded_before_import += 1
        else:
            excluded_before_build += 1

    passed_rows = [by_id[row_id] for row_id in passed_to_importer]
    unexplained_removals = [
        record["row_id"]
        for record in row_records
        if record["workflow"]["importer_outcome"] == IMPORTER_REMOVED_UNEXPLAINED
    ]
    unexpected_candidates = sorted(set(candidates) - passed_set)
    removed_rows = (
        importer_outcomes[IMPORTER_REMOVED_REVERSE]
        + importer_outcomes[IMPORTER_REMOVED_CONTAMINANT]
        + importer_outcomes[IMPORTER_REMOVED_REVERSE_PREFIX]
        + importer_outcomes[IMPORTER_REMOVED_CONTAMINANT_PREFIX]
        + len(unexplained_removals)
    )
    importer_report = import_observation.report
    benchmark_flag_reading = {
        "reverse": sum(row.reverse for row in passed_rows),
        "potential_contaminant": sum(row.potential_contaminant for row in passed_rows),
        "both_flags": sum(
            row.reverse and row.potential_contaminant for row in passed_rows
        ),
        "rows_flagged": sum(row.flagged for row in passed_rows),
    }
    prefix_counts = {
        "reverse": sum(
            not row.reverse and row.protein.startswith("REV__") for row in passed_rows
        ),
        "potential_contaminant": sum(
            not row.potential_contaminant and row.protein.startswith("CON__")
            for row in passed_rows
        ),
    }
    importer_reconciliation: dict[str, Any] = {
        "owner": OWNER_IMPORTER,
        "counting_unit": UNIT_TABLE_ROW,
        "outcome": import_observation.outcome,
        "rows_passed": len(passed_to_importer),
        "candidate_rows": len(candidates),
        "rows_removed": removed_rows,
        "flags_read_from_staged_table_by_benchmark": benchmark_flag_reading,
        "reported_by_importer": {
            key: importer_report.get(key)
            for key in (
                "rows_read",
                "rows_retained",
                "rows_dropped",
                "flagged_rows",
                "prefix_derived_rows",
            )
        },
        "removed_rows_without_a_flag_or_prefix": unexplained_removals,
        "candidate_rows_without_a_passed_row": unexpected_candidates,
    }
    if import_observation.outcome == IMPORT_SUCCEEDS:
        importer_reconciliation["benchmark_reading_agrees_with_importer_report"] = (
            importer_report.get("rows_read") == len(passed_to_importer)
            and importer_report.get("rows_retained") == len(candidates)
            and importer_report.get("rows_dropped") == removed_rows
            and importer_report.get("prefix_derived_rows") == prefix_counts
            and importer_report.get("flagged_rows")
            == {
                name: benchmark_flag_reading[name] + count
                for name, count in prefix_counts.items()
            }
            and sum(
                row.flagged or row.protein.startswith(("REV__", "CON__"))
                for row in passed_rows
            )
            == removed_rows
        )

    builder_reconciliation: dict[str, Any] = {}
    built_counts: dict[str, int | None] = {}
    missing_rows: set[str] = set()
    lineage_unavailable = 0
    distinct_passed = len(
        {
            (candidates[row_id]["protein_accession"], candidates[row_id]["site"])
            for row_id in passed_to_builder
        }
    )
    for mode, observation in builds.items():
        view = datasets[mode]
        entry: dict[str, Any] = {
            "owner": OWNER_BUILDER,
            "outcome": observation.outcome,
            "rows_passed": len(passed_to_builder),
            "rows_passed_unit": UNIT_CANDIDATE_ROW,
            "distinct_accession_and_site_pairs_passed": distinct_passed,
        }
        if view is None:
            built_counts[mode] = None
            if observation.failure is not None:
                entry["rows_not_built"] = len(passed_to_builder)
                entry["explained_by"] = (
                    f"the build was rejected as a whole: {observation.failure.reason}"
                )
            else:
                entry["not_run_reason"] = observation.not_run_reason
        else:
            lineage = view.lineage
            # The ledger is in table rows throughout: this is the number of
            # rows that reached the dataset. The site keys are counted below.
            built_counts[mode] = len(lineage.dataset_position)
            missing_rows.update(lineage.unmatched_sources)
            lineage_unavailable += len(lineage.unmatched_dataset_positions)
            routes = Counter(lineage.route.values())
            entry.update(
                {
                    "site_keys_built": len(view.records),
                    "site_keys_built_unit": UNIT_SITE_KEY,
                    "source_rows_matched_to_a_site_key": len(lineage.dataset_position),
                    "rows_consolidated_into_a_shared_site_key": (
                        lineage.rows_consolidated
                    ),
                    "source_rows_without_a_site_key": list(lineage.unmatched_sources),
                    "site_keys_without_a_source_row": len(
                        lineage.unmatched_dataset_positions
                    ),
                    "lineage": {
                        "owner": OWNER_BENCHMARK,
                        "why": (
                            "the built dataset keeps no source row ID, so lineage "
                            "is rebuilt from the carried identity"
                        ),
                        "rows_matched_by_accession_and_site_pair": routes[ROUTE_PAIR],
                        "rows_matched_by_row_position_only": routes[ROUTE_POSITION],
                        "row_position_route_available": (
                            lineage.position_route_available
                        ),
                        "routes_agree": lineage.routes_agree,
                    },
                    "reported_by_builder": {
                        "site_attrition_summary": observation.report.get(
                            "site_attrition_summary"
                        ),
                        "duplicate_site_resolution_rows": observation.report.get(
                            "duplicate_site_resolution_rows"
                        ),
                        "row_audit_rows": observation.report.get("row_audit_rows"),
                    },
                }
            )
        builder_reconciliation[mode] = entry

    fasta_status_counts: dict[str, int] | None = None
    if MODE_WITH_FASTA in builds and datasets[MODE_WITH_FASTA] is not None:
        fasta_status_counts = _sorted_counts(
            record["workflow"]["fasta_stage_status"]
            for record in row_records
            if record["workflow"]["builder_outcome"].get(MODE_WITH_FASTA) == BUILT
        )

    unexplained = sorted(set(unexplained_removals) | missing_rows, key=_row_order(rows))
    counts = {
        "counting_unit": UNIT_TABLE_ROW,
        "rows": len(rows),
        "excluded_before_import": excluded_before_import,
        "passed_to_importer": len(passed_to_importer),
        "removed_by_importer": {
            "reverse": importer_outcomes[IMPORTER_REMOVED_REVERSE],
            "potential_contaminant": importer_outcomes[IMPORTER_REMOVED_CONTAMINANT],
            "reverse_prefix": importer_outcomes[IMPORTER_REMOVED_REVERSE_PREFIX],
            "contaminant_prefix": importer_outcomes[
                IMPORTER_REMOVED_CONTAMINANT_PREFIX
            ],
        },
        "importer_candidates": len(candidates),
        "excluded_before_build": excluded_before_build,
        "benchmark_exclusions_by_reason": {
            key: exclusion_reasons[key] for key in sorted(exclusion_reasons)
        },
        "rows_meeting_several_exclusion_reasons": rows_with_several_reasons,
        "passed_to_builder": len(passed_to_builder),
        "fasta_stage_status_of_built_rows": fasta_status_counts,
    }
    for mode, built in built_counts.items():
        counts[f"built_{mode}"] = built

    return {
        "counts": counts,
        "counting_units": {
            "staged_table": (
                "table row: one modified residue within one protein group; the "
                "id column is unique"
            ),
            "importer_candidates": (
                "candidate row: one per table row the importer retained, indexed "
                "by the table's id"
            ),
            "built_dataset": (
                "site key: one dataset row per site key; under site_matrix "
                "as_input a duplicate site key fails the build, so a candidate "
                "row and a site key are the same unit"
            ),
        },
        "distinct_site_identities": {
            "staged_table": len(
                {comparison.observation.identity for comparison in staged.values()}
            ),
            "passed_to_builder": distinct_passed,
        },
        "reconciliation": {
            "importer": importer_reconciliation,
            "builder": builder_reconciliation,
        },
        "unexplained_attrition": {
            "rows": len(unexplained),
            "row_ids": unexplained,
            "definition": (
                "rows the importer removed without a matching flag or carried accession prefix, "
                "and rows passed to a successful build that have no site key"
            ),
        },
        "lineage_unavailable": {
            "site_keys": lineage_unavailable,
            "definition": "site keys of a built dataset that match no source row",
        },
    }


def _workflow_section(
    *,
    reference: PinnedReference,
    row_records: Sequence[Mapping[str, Any]],
    candidates: Mapping[str, Mapping[str, Any]],
    import_observation: ImportObservation,
    builds: Mapping[str, BuildObservation],
) -> dict[str, Any]:
    """What PhosPy did, per boundary, with the owner of each observation."""

    reference_fasta_sha256 = next(
        identity["sha256"]
        for identity in reference.file_identities
        if identity["relative_path"] == SEQUENCES_FILE_NAME
    )
    build_sections: dict[str, Any] = {}
    run_outcome: dict[str, Any] = {
        "importer": import_observation.outcome,
        "importer_candidates": len(candidates),
    }
    for mode, observation in builds.items():
        failure = observation.failure
        run_outcome[f"builder_{mode}"] = {
            "outcome": observation.outcome,
            "reason": None if failure is None else failure.reason,
        }
        section: dict[str, Any] = {
            "owner": OWNER_BUILDER,
            "outcome": observation.outcome,
            "not_run_reason": observation.not_run_reason,
            "request_route": observation.request_route,
            "failure": None if failure is None else failure.to_payload(),
            "reported_by_builder": observation.report or None,
        }
        if observation.outcome == BUILT:
            built = [
                record
                for record in row_records
                if record["workflow"]["builder_outcome"][mode] == BUILT
            ]
            section["preservation"] = _preservation(built, mode)
            if mode == MODE_WITH_FASTA:
                section["fasta_stage"] = _fasta_stage_section(
                    observation, built, reference_fasta_sha256
                )
        build_sections[mode] = section

    import_failure = import_observation.failure
    return {
        "import": {
            "owner": OWNER_IMPORTER,
            "outcome": import_observation.outcome,
            "failure": None if import_failure is None else import_failure.to_payload(),
            "reported_by_importer": import_observation.report or None,
        },
        "builds": build_sections,
        "run_outcome": run_outcome,
    }


def _preservation(built: Sequence[Mapping[str, Any]], mode: str) -> dict[str, Any]:
    """Whether the build carried each candidate value through unchanged."""

    outputs = [record["workflow"]["output"][mode] for record in built]
    return {
        "owner": OWNER_BENCHMARK,
        "counting_unit": "built row with lineage to its candidate row",
        "rows_compared": len(outputs),
        "protein_accession_preserved": sum(
            output["preserved"]["protein_accession"] for output in outputs
        ),
        "protein_id_preserved": sum(
            output["preserved"]["protein_id"] for output in outputs
        ),
        "site_preserved": sum(output["preserved"]["site"] for output in outputs),
        "site_sequence_preserved": sum(
            output["preserved"]["site_sequence"] for output in outputs
        ),
        "site_sequence_derived_by_phospy": sum(
            output["site_sequence_origin"] == ORIGIN_DERIVED for output in outputs
        ),
        "localisation_confidence_preserved": sum(
            output["preserved"]["localisation_confidence"] for output in outputs
        ),
        "value_handling": _sorted_counts(
            output["value_handling"] for output in outputs
        ),
        "gene_symbol_change": _sorted_counts(
            output["gene_symbol_change"] for output in outputs
        ),
        "rows_with_changed_identity_or_window": [
            record["row_id"]
            for record, output in zip(built, outputs, strict=True)
            if output["value_handling"] == HANDLING_CHANGED
        ],
    }


def _fasta_stage_section(
    observation: BuildObservation,
    built: Sequence[Mapping[str, Any]],
    reference_fasta_sha256: str,
) -> dict[str, Any]:
    """PhosPy's per-row FASTA validation, beside the benchmark's recomputation."""

    stage = observation.fasta_stage
    if stage is None or not stage.get("available") or stage.get("row_status") is None:
        return {
            "owner": OWNER_FASTA_STAGE,
            "available": False,
            "reason": (
                "the provenance diagnostics of the site_sequence_resolution stage "
                "did not have the expected per-row layout"
            ),
        }
    observed = [record["workflow"]["fasta_stage_status"] for record in built]
    expected = [
        record["workflow"]["fasta_stage_status_expected_by_benchmark"]
        for record in built
    ]
    disagreeing = [
        record["row_id"]
        for record, seen, wanted in zip(built, observed, expected, strict=True)
        if seen != wanted
    ]
    return {
        "owner": OWNER_FASTA_STAGE,
        "available": True,
        "counting_unit": "built row",
        "fasta_sha256": stage["fasta_sha256"],
        "fasta_sha256_equals_reference_file": (
            stage["fasta_sha256"] == reference_fasta_sha256
        ),
        "resolver_version": stage["resolver_version"],
        "flank_size": stage["flank_size"],
        "mode": stage["mode"],
        "conflict_policy": stage["conflict_policy"],
        "reported_counts": stage["reported_counts"],
        "status_counts": _sorted_counts(observed),
        "recomputed_by_benchmark": {
            "owner": OWNER_BENCHMARK,
            "status_counts": _sorted_counts(expected),
            "rows_compared": len(built),
            "rows_agreeing": len(built) - len(disagreeing),
            "disagreeing_row_ids": disagreeing,
        },
    }


def _summaries(
    *,
    rows: Sequence[StagedRow],
    staged: Mapping[str, SiteComparison],
    candidate_groups: Sequence[GroupEntry],
    dataset_groups: Mapping[str, Sequence[GroupEntry]],
    import_observation: ImportObservation,
    builds: Mapping[str, BuildObservation],
) -> list[dict[str, Any]]:
    compared_rows = [row for row in rows if not row.flagged]
    at_or_above = [
        row
        for row in compared_rows
        if row.localisation_probability is not None
        and row.localisation_probability >= LOCALISATION_THRESHOLD
    ]
    below = [
        row
        for row in compared_rows
        if row.localisation_probability is not None
        and row.localisation_probability < LOCALISATION_THRESHOLD
    ]
    staged_unit = "staged table row"
    summaries = [
        summarise_population(
            population="staged_table",
            description=(
                "every row of the staged table; reverse and contaminant rows are "
                "not evaluated, and the rows compared include those the "
                "benchmark excludes before import or build"
            ),
            values_read_from="staged table",
            counting_unit=staged_unit,
            comparisons=[staged[row.row_id] for row in rows],
            group_entries=(
                (row.group_composition.value, staged[row.row_id]) for row in rows
            ),
        ),
        summarise_population(
            population="staged_table_localisation_at_or_above_threshold",
            description=(
                "compared rows whose Localization prob is at or above "
                f"{LOCALISATION_THRESHOLD}"
            ),
            values_read_from="staged table",
            counting_unit=staged_unit,
            comparisons=[staged[row.row_id] for row in at_or_above],
        ),
        summarise_population(
            population="staged_table_localisation_below_threshold",
            description=(
                f"compared rows whose Localization prob is below "
                f"{LOCALISATION_THRESHOLD}; they never pass through the builder"
            ),
            values_read_from="staged table",
            counting_unit=staged_unit,
            comparisons=[staged[row.row_id] for row in below],
        ),
    ]

    candidate_population = "importer_candidates"
    candidate_description = (
        "candidate rows the importer returned, including those the benchmark "
        "excludes before the build"
    )
    if import_observation.outcome == IMPORT_SUCCEEDS:
        summaries.append(
            summarise_population(
                population=candidate_population,
                description=candidate_description,
                values_read_from="importer candidate tables",
                counting_unit=UNIT_CANDIDATE_ROW,
                comparisons=[
                    found for _, found in candidate_groups if found is not None
                ],
                group_entries=candidate_groups,
            )
        )
    else:
        summaries.append(
            unavailable_population(
                population=candidate_population,
                description=candidate_description,
                reason=f"import outcome: {import_observation.outcome}",
            )
        )

    for mode, observation in builds.items():
        population = f"built_dataset_{mode}"
        description = f"rows of the dataset built {mode.replace('_', ' ')}"
        if observation.outcome == BUILT:
            groups = dataset_groups[mode]
            summaries.append(
                summarise_population(
                    population=population,
                    description=description,
                    values_read_from="built dataset site metadata",
                    counting_unit=UNIT_SITE_KEY,
                    comparisons=[found for _, found in groups if found is not None],
                    group_entries=groups,
                    built_site_keys=True,
                )
            )
        else:
            reason = (
                observation.failure.reason
                if observation.failure is not None
                else observation.not_run_reason
            )
            summaries.append(
                unavailable_population(
                    population=population,
                    description=description,
                    reason=f"build outcome: {observation.outcome} ({reason})",
                )
            )
    return summaries


def _discordant_rows(
    rows: Sequence[StagedRow],
    row_records: Sequence[Mapping[str, Any]],
    builds: Mapping[str, BuildObservation],
) -> dict[str, Any]:
    """For every mismatch the benchmark found, what PhosPy did with the row.

    Record each mode's observed response. A failed build provides evidence
    of rejection only for sites identified in its error message.
    """

    entries: list[dict[str, Any]] = []
    for row, record in zip(rows, row_records, strict=True):
        benchmark = record["benchmark"]
        if benchmark["mapping_outcome"] == MAPPING_DISAGREEMENT:
            finding = {
                "outcome": MAPPING_DISAGREEMENT,
                "reason": benchmark["mapping_reason"],
            }
        elif benchmark["window_outcome"] == WINDOW_DISAGREEMENT:
            finding = {"outcome": WINDOW_DISAGREEMENT, "reason": None}
        else:
            continue

        workflow = record["workflow"]
        responses: dict[str, dict[str, Any]] = {}
        for mode, observation in builds.items():
            outcome = workflow["builder_outcome"][mode]
            if outcome == BUILD_FAILS:
                assert observation.failure is not None
                named = observation.failure.names_site(
                    row.protein, row.amino_acid, row.position
                )
                responses[mode] = {
                    "response": RESPONSE_REJECTED if named else RESPONSE_UNOBSERVED,
                    "check": observation.failure.reason,
                    "row_named_in_error": named,
                }
            elif outcome == BUILT:
                status = (
                    workflow["fasta_stage_status"] if mode == MODE_WITH_FASTA else None
                )
                if status in _FASTA_MISMATCH_STATUSES:
                    responses[mode] = {
                        "response": RESPONSE_FLAGGED,
                        "fasta_stage_status": status,
                    }
                else:
                    responses[mode] = {
                        "response": RESPONSE_KEPT,
                        "fasta_stage_status": status,
                    }
            else:
                responses[mode] = {"response": outcome}

        detected_by = [DETECTED_BY_BENCHMARK]
        observed = {response["response"] for response in responses.values()}
        if RESPONSE_REJECTED in observed:
            detected_by.append(DETECTED_BY_REJECTION)
        if RESPONSE_FLAGGED in observed:
            detected_by.append(DETECTED_BY_FASTA_STAGE)
        entries.append(
            {
                "row_id": record["row_id"],
                "protein": row.protein,
                "site": f"{row.amino_acid}{row.position}",
                "benchmark_finding": finding,
                "phospy_response": responses,
                "reached_the_builder": any(
                    outcome != ROW_NOT_PASSED
                    for outcome in workflow["builder_outcome"].values()
                ),
                "detected_by": detected_by,
            }
        )

    return summarise_discordant_rows(entries)


def _row_order(rows: Sequence[StagedRow]) -> Any:
    order = {row.row_id: index for index, row in enumerate(rows)}
    return lambda row_id: order[row_id]


def _sorted_counts(values: Any) -> dict[str, int]:
    counted = Counter(str(value) for value in values)
    return {key: counted[key] for key in sorted(counted)}


def _text(value: object) -> str | None:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    text = str(value)
    return text if text.strip() != "" else None


def _number(value: object) -> float | None:
    if value is None:
        return None
    number = float(value)  # type: ignore[arg-type]
    return None if math.isnan(number) else number
