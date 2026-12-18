"""Summaries of reference comparisons, with a stated unit and denominator.

Every summary counts rows of one named population. Unevaluable rows
(``ambiguous`` and ``unresolved``) are kept apart from discordant rows
(``sequence_disagreement``) and never enter a disagreement count. A summary
whose denominator is empty is reported as unavailable, not as zero.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Sequence
from typing import Any

from .comparison import (
    ANNOTATION_NONE_QUALIFYING,
    ANNOTATION_QUALIFYING,
    MAPPING_AGREEMENT,
    MAPPING_AMBIGUOUS,
    MAPPING_DISAGREEMENT,
    MAPPING_NOT_EVALUATED,
    MAPPING_UNRESOLVED,
    NOT_COMPARABLE,
    WINDOW_AGREEMENT,
    WINDOW_DISAGREEMENT,
    SiteComparison,
)
from .staged_table import GroupComposition

OWNER_BENCHMARK = "benchmark"
STATUS_AVAILABLE = "available"
STATUS_UNAVAILABLE = "unavailable"
INTERIOR = "interior"
MIXED_SOURCE_COMPOSITIONS = "mixed_source_compositions"
RESPONSE_REJECTED = "rejected"
RESPONSE_FLAGGED = "kept_and_flagged_in_fasta_diagnostics"
RESPONSE_KEPT = "kept_without_a_flag"
RESPONSE_UNOBSERVED = "build_failed_response_unobserved"
ROW_NOT_PASSED = "not_passed"
GroupEntry = tuple[str, SiteComparison | None]

_MAPPING_OUTCOMES = (
    MAPPING_AGREEMENT,
    MAPPING_DISAGREEMENT,
    MAPPING_AMBIGUOUS,
    MAPPING_UNRESOLVED,
    MAPPING_NOT_EVALUATED,
)
_WINDOW_OUTCOMES = (WINDOW_AGREEMENT, WINDOW_DISAGREEMENT, NOT_COMPARABLE)
_ANNOTATION_OUTCOMES = (
    ANNOTATION_QUALIFYING,
    ANNOTATION_NONE_QUALIFYING,
    NOT_COMPARABLE,
)


def ratio(numerator: int, denominator: int) -> dict[str, Any]:
    """A count with its denominator. An empty denominator is unavailable."""

    if denominator == 0:
        return {
            "numerator": numerator,
            "denominator": 0,
            "fraction": None,
            "status": STATUS_UNAVAILABLE,
        }
    return {
        "numerator": numerator,
        "denominator": denominator,
        "fraction": numerator / denominator,
        "status": STATUS_AVAILABLE,
    }


def outcome_counts(comparisons: Sequence[SiteComparison]) -> dict[str, dict[str, int]]:
    """Plain outcome counts over every row given, flagged rows included."""

    return {
        "mapping_outcome": _counts(c.benchmark["mapping_outcome"] for c in comparisons),
        "window_outcome": _counts(c.benchmark["window_outcome"] for c in comparisons),
        "annotation_outcome": _counts(
            c.benchmark["annotation_outcome"] for c in comparisons
        ),
    }


def summarise_discordant_rows(entries: list[dict[str, Any]]) -> dict[str, Any]:
    """Count each row once, using observed responses across both modes."""

    counts: Counter[str] = Counter()
    for entry in entries:
        responses = {r["response"] for r in entry["phospy_response"].values()}
        if RESPONSE_REJECTED in responses:
            counts[RESPONSE_REJECTED] += 1
        elif RESPONSE_FLAGGED in responses:
            counts[RESPONSE_FLAGGED] += 1
        elif responses - {ROW_NOT_PASSED} == {RESPONSE_KEPT}:
            counts[RESPONSE_KEPT] += 1
        elif entry["reached_the_builder"]:
            counts["unobserved"] += 1
        else:
            counts["never_passed"] += 1

    return {
        "definition": (
            "rows the independent comparison found discordant: sequence "
            "disagreement, or a supplied window that differs from the reference "
            "window. Count each row once across build modes. A failure naming the "
            "site takes precedence, followed by a FASTA flag. Otherwise, count "
            "a row as unobserved if any build mode that received it failed to "
            "report on it, as kept without a flag if every mode that received "
            "it kept it without a flag, or as never passed if no mode received it."
        ),
        "counting_unit": "staged table row",
        "rows": len(entries),
        "rejected_by_phospy": counts[RESPONSE_REJECTED],
        "kept_and_flagged_only_in_phospy_fasta_diagnostics": counts[RESPONSE_FLAGGED],
        "phospy_response_unobserved": counts["unobserved"],
        "found_by_benchmark_only": counts[RESPONSE_KEPT] + counts["never_passed"],
        "found_by_benchmark_only_kept_by_phospy_without_a_flag": counts[RESPONSE_KEPT],
        "found_by_benchmark_only_never_passed_to_the_builder": counts["never_passed"],
        "entries": entries,
    }


def summarise_population(
    *,
    population: str,
    description: str,
    values_read_from: str,
    counting_unit: str,
    comparisons: Sequence[SiteComparison],
    group_entries: Iterable[GroupEntry] | None = None,
    built_site_keys: bool = False,
) -> dict[str, Any]:
    """Mapping, window and annotation summaries for one population of rows."""

    compared = [
        comparison
        for comparison in comparisons
        if comparison.benchmark["mapping_outcome"] != MAPPING_NOT_EVALUATED
    ]
    summary = {
        "population": population,
        "description": description,
        "values_read_from": values_read_from,
        "counting_unit": counting_unit,
        "status": STATUS_AVAILABLE,
        "rows": len(comparisons),
        "rows_not_evaluated": len(comparisons) - len(compared),
        "rows_compared": len(compared),
        "distinct_site_identities_compared": len(
            {comparison.observation.identity for comparison in compared}
        ),
        "mapping": _mapping_summary(compared),
        "window": _window_summary(compared),
        "annotation": _annotation_summary(compared),
    }
    if group_entries is not None:
        summary["by_group_composition"] = _group_composition_breakdown(
            group_entries, built_site_keys=built_site_keys
        )
    return summary


def _group_composition_breakdown(
    entries: Iterable[GroupEntry], *, built_site_keys: bool
) -> dict[str, Any]:
    groups: dict[str, list[SiteComparison | None]] = {
        composition.value: [] for composition in GroupComposition
    }
    if built_site_keys:
        groups[MIXED_SOURCE_COMPOSITIONS] = []
    for composition, comparison in entries:
        groups[composition].append(comparison)
    return {
        composition: _group_composition_summary(members)
        for composition, members in groups.items()
    }


def _group_composition_summary(
    members: Sequence[SiteComparison | None],
) -> dict[str, Any]:
    compared = [member for member in members if member is not None]
    mapping = Counter(member.benchmark["mapping_outcome"] for member in compared)
    agreement = mapping[MAPPING_AGREEMENT]
    evaluable = agreement + mapping[MAPPING_DISAGREEMENT]
    consistent = [
        member for member in compared if member.benchmark["sequence_consistent"]
    ]
    annotation = Counter(
        member.benchmark["annotation_outcome"] for member in consistent
    )
    qualifying = annotation[ANNOTATION_QUALIFYING]
    return {
        "members": len(members),
        "members_without_comparison": len(members) - len(compared),
        "mapping_outcomes": {
            outcome: mapping[outcome] for outcome in _MAPPING_OUTCOMES
        },
        "sequence_agreement": {
            **ratio(agreement, evaluable),
            "denominator_definition": "sequence agreement plus sequence disagreement",
        },
        "sequence_consistent": len(consistent),
        "annotation_outcomes_among_sequence_consistent": {
            outcome: annotation[outcome] for outcome in _ANNOTATION_OUTCOMES
        },
        "annotation_coverage": {
            **ratio(qualifying, qualifying + annotation[ANNOTATION_NONE_QUALIFYING]),
            "denominator_definition": (
                "sequence-consistent members comparable with the pinned annotation set"
            ),
        },
    }


def unavailable_population(
    *, population: str, description: str, reason: str
) -> dict[str, Any]:
    return {
        "population": population,
        "description": description,
        "status": STATUS_UNAVAILABLE,
        "reason": reason,
    }


def _mapping_summary(compared: Sequence[SiteComparison]) -> dict[str, Any]:
    counts = Counter(c.benchmark["mapping_outcome"] for c in compared)
    agreement = counts[MAPPING_AGREEMENT]
    disagreement = counts[MAPPING_DISAGREEMENT]
    unevaluable = counts[MAPPING_AMBIGUOUS] + counts[MAPPING_UNRESOLVED]
    evaluable = agreement + disagreement
    reasons: dict[str, dict[str, int]] = {}
    for outcome in (MAPPING_DISAGREEMENT, MAPPING_AMBIGUOUS, MAPPING_UNRESOLVED):
        reasons[outcome] = _counts(
            c.benchmark["mapping_reason"]
            for c in compared
            if c.benchmark["mapping_outcome"] == outcome
        )
    return {
        "owner": OWNER_BENCHMARK,
        "counts": {
            outcome: counts[outcome]
            for outcome in _MAPPING_OUTCOMES
            if outcome != MAPPING_NOT_EVALUATED
        },
        "reasons": reasons,
        "accession_classes": _counts(c.reference["accession_class"] for c in compared),
        "evaluable_rows": evaluable,
        "evaluable_definition": (
            "the carried accession resolves to one pinned sequence and the row "
            "offers at most one sequence window: sequence_agreement plus "
            "sequence_disagreement"
        ),
        "unevaluable_rows": unevaluable,
        "unevaluable_definition": (
            "ambiguous plus unresolved; never counted as disagreement"
        ),
        "exact_sequence_agreement": {
            **ratio(agreement, evaluable),
            "denominator_definition": "evaluable rows",
        },
        "sequence_disagreement": {
            **ratio(disagreement, evaluable),
            "denominator_definition": "evaluable rows",
        },
        "unevaluable": {
            **ratio(unevaluable, len(compared)),
            "denominator_definition": "rows compared",
        },
    }


def _window_summary(compared: Sequence[SiteComparison]) -> dict[str, Any]:
    counts = Counter(c.benchmark["window_outcome"] for c in compared)
    agreement = counts[WINDOW_AGREEMENT]
    disagreement = counts[WINDOW_DISAGREEMENT]
    by_terminus: dict[str, dict[str, int]] = {}
    for comparison in compared:
        outcome = comparison.benchmark["window_outcome"]
        if outcome == NOT_COMPARABLE:
            continue
        proximity = comparison.reference["near_terminus"] or INTERIOR
        by_terminus.setdefault(
            proximity, {WINDOW_AGREEMENT: 0, WINDOW_DISAGREEMENT: 0}
        )[outcome] += 1
    return {
        "owner": OWNER_BENCHMARK,
        "counts": {outcome: counts[outcome] for outcome in _WINDOW_OUTCOMES},
        "not_comparable_reasons": _counts(
            c.benchmark["window_reason"]
            for c in compared
            if c.benchmark["window_outcome"] == NOT_COMPARABLE
        ),
        "exact_window_agreement": {
            **ratio(agreement, agreement + disagreement),
            "denominator_definition": (
                "rows with sequence agreement, exactly one supplied window and a "
                "reference window derived independently from the pinned sequence"
            ),
        },
        "by_terminus_proximity": {key: by_terminus[key] for key in sorted(by_terminus)},
    }


def _annotation_summary(compared: Sequence[SiteComparison]) -> dict[str, Any]:
    counts = Counter(c.benchmark["annotation_outcome"] for c in compared)
    qualifying = counts[ANNOTATION_QUALIFYING]
    without = counts[ANNOTATION_NONE_QUALIFYING]
    by_basis: dict[str, dict[str, int]] = {}
    for comparison in compared:
        outcome = comparison.benchmark["annotation_outcome"]
        if outcome == NOT_COMPARABLE:
            continue
        basis = comparison.benchmark["annotation_basis"]
        by_basis.setdefault(
            basis, {ANNOTATION_QUALIFYING: 0, ANNOTATION_NONE_QUALIFYING: 0}
        )[outcome] += 1
    return {
        "owner": OWNER_BENCHMARK,
        "counts": {outcome: counts[outcome] for outcome in _ANNOTATION_OUTCOMES},
        "coverage": {
            **ratio(qualifying, qualifying + without),
            "denominator_definition": (
                "uniquely mapped, sequence-consistent rows that are comparable "
                "with the pinned annotation set"
            ),
            "without_qualifying_annotation": without,
            "phosphorylation_status_without_qualifying_annotation": (
                "unknown in the reference"
            ),
        },
        "no_qualifying_annotation_reasons": _counts(
            c.benchmark["annotation_reason"]
            for c in compared
            if c.benchmark["annotation_outcome"] == ANNOTATION_NONE_QUALIFYING
        ),
        "not_comparable_rows": counts[NOT_COMPARABLE],
        "not_comparable_reasons": _counts(
            c.benchmark["annotation_reason"]
            for c in compared
            if c.benchmark["annotation_outcome"] == NOT_COMPARABLE
        ),
        "by_annotation_basis": {key: by_basis[key] for key in sorted(by_basis)},
        "use": (
            "coverage only; annotation status takes no part in sequence agreement "
            "or in any workflow check"
        ),
    }


def _counts(values: Any) -> dict[str, int]:
    counted = Counter(str(value) for value in values)
    return {key: counted[key] for key in sorted(counted)}
