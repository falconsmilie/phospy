"""Compare one reported phosphosite with the pinned reference.

Everything here is computed by the benchmark from the reference directory.
PhosPy takes no part in it. The outcome and reason values are the ones defined
under ``vocabulary`` in the fixture's ``expected_results.json``, and the rules
are those of ``workflow-audit-and-input-selection.md``, section 6.4, with the
conventions of ``reference-and-fixture.md``, section 5.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import Any

from .reference import (
    BASIS_CANONICAL,
    BASIS_ISOFORM,
    CLASS_AMBIGUOUS_SECONDARY,
    CLASS_AMBIGUOUS_SECONDARY_ISOFORM,
    CLASS_ISOFORM,
    CLASS_MISSING_ISOFORM,
    CLASS_NOT_IN_REFERENCE,
    CLASS_SECONDARY,
    CLASS_SECONDARY_ISOFORM,
    CLASS_UNDECLARED_ISOFORM,
    SEQUENCE_BEARING_CLASSES,
    PinnedReference,
    WindowConvention,
)

MAPPING_AGREEMENT = "sequence_agreement"
MAPPING_DISAGREEMENT = "sequence_disagreement"
MAPPING_AMBIGUOUS = "ambiguous"
MAPPING_UNRESOLVED = "unresolved"
MAPPING_NOT_EVALUATED = "not_evaluated"

WINDOW_AGREEMENT = "window_agreement"
WINDOW_DISAGREEMENT = "window_disagreement"
ANNOTATION_QUALIFYING = "qualifying_annotation"
ANNOTATION_NONE_QUALIFYING = "no_qualifying_annotation"
NOT_COMPARABLE = "not_comparable"

REASON_MULTIPLE_WINDOWS = "multiple_sequence_windows"
REASON_NOT_AGREEMENT = "mapping_not_sequence_agreement"
REASON_NO_SUPPLIED_WINDOW = "no_supplied_window"
REASON_WINDOW_DISAGREEMENT = "window_disagreement"
REASON_NO_PROJECTION = "isoform_site_without_projection"
REASON_NO_ANNOTATION = "no_annotation"
REASON_NON_QUALIFYING_ONLY = "non_qualifying_annotation_only"

BASIS_PROJECTED_CANONICAL = "projected_canonical"

TERMINUS_N = "n_terminal"
TERMINUS_C = "c_terminal"
TERMINUS_BOTH = "both"

# Accession classes that leave a row unevaluable. Unevaluable rows are never
# counted as sequence disagreement.
_UNEVALUABLE_CLASSES: Mapping[str, tuple[str, str]] = {
    CLASS_AMBIGUOUS_SECONDARY: (MAPPING_AMBIGUOUS, "ambiguous_secondary_accession"),
    CLASS_AMBIGUOUS_SECONDARY_ISOFORM: (
        MAPPING_AMBIGUOUS,
        "ambiguous_secondary_isoform",
    ),
    CLASS_SECONDARY: (MAPPING_UNRESOLVED, "secondary_accession"),
    CLASS_SECONDARY_ISOFORM: (MAPPING_UNRESOLVED, "secondary_isoform"),
    CLASS_MISSING_ISOFORM: (MAPPING_UNRESOLVED, "missing_isoform_sequence"),
    CLASS_UNDECLARED_ISOFORM: (MAPPING_UNRESOLVED, "undeclared_isoform"),
    CLASS_NOT_IN_REFERENCE: (MAPPING_UNRESOLVED, "accession_not_in_reference"),
}

FASTA_STATUS_RESOLVED = "resolved"
FASTA_STATUS_CONFLICT = "existing_sequence_conflict"
FASTA_STATUS_ACCESSION_NOT_FOUND = "accession_not_found"
FASTA_STATUS_OUT_OF_BOUNDS = "site_out_of_bounds"
FASTA_STATUS_RESIDUE_MISMATCH = "residue_mismatch"
FASTA_STATUS_INSUFFICIENT_FLANK = "insufficient_flanking_sequence"


@dataclass(frozen=True, slots=True)
class SiteObservation:
    """A site identity as one boundary of the workflow carries it."""

    accession: str
    residue: str
    position: int
    windows: tuple[str, ...]
    reverse: bool = False
    potential_contaminant: bool = False

    @property
    def identity(self) -> tuple[str, str, int]:
        return (self.accession, self.residue, self.position)


@dataclass(frozen=True, slots=True)
class SiteComparison:
    observation: SiteObservation
    reference: dict[str, Any]
    benchmark: dict[str, Any]


def compare_site(
    reference: PinnedReference,
    observation: SiteObservation,
    *,
    shared_group: Mapping[str, Any] | None = None,
) -> SiteComparison:
    """Derive the reference facts for a site and classify it against them."""

    reference_block = describe_reference(reference, observation)
    benchmark_block = classify_site(observation, reference_block)
    if shared_group is not None:
        benchmark_block["shared_group"] = dict(shared_group)
    return SiteComparison(
        observation=observation,
        reference=reference_block,
        benchmark=benchmark_block,
    )


def reference_window(sequence: str, position: int, convention: WindowConvention) -> str:
    """The padded window around a one-based position of ``sequence``."""

    first = position - convention.flank
    last = position + convention.flank
    left = convention.padding * max(0, 1 - first)
    right = convention.padding * max(0, last - len(sequence))
    return left + sequence[max(first, 1) - 1 : min(last, len(sequence))] + right


def terminus_proximity(sequence_length: int, position: int, flank: int) -> str | None:
    """Which terminus lies within ``flank`` residues of the position, if any."""

    near_n = position - 1 < flank
    near_c = sequence_length - position < flank
    if near_n and near_c:
        return TERMINUS_BOTH
    if near_n:
        return TERMINUS_N
    if near_c:
        return TERMINUS_C
    return None


def describe_reference(
    reference: PinnedReference, observation: SiteObservation
) -> dict[str, Any]:
    """What the pinned reference says about the carried accession and position."""

    block: dict[str, Any] = {
        "accession": observation.accession,
        "accession_class": None,
        "sequence_id": None,
        "isoform_id": None,
        "sequence_length": None,
        "position": observation.position,
        "position_in_sequence": None,
        "reference_residue": None,
        "reference_window": None,
        "near_terminus": None,
        "canonical_projection": None,
        "annotation": None,
    }
    if observation.reverse or observation.potential_contaminant:
        return block

    accession_class = reference.classify(observation.accession)
    block["accession_class"] = accession_class
    if accession_class not in SEQUENCE_BEARING_CLASSES:
        return block

    sequence_id = reference.accessions[observation.accession].sequence_id
    assert sequence_id is not None
    sequence = reference.sequences[sequence_id]
    position = observation.position
    is_isoform = accession_class == CLASS_ISOFORM
    block["sequence_id"] = sequence_id
    block["isoform_id"] = observation.accession if is_isoform else None
    block["sequence_length"] = len(sequence)
    block["position_in_sequence"] = 1 <= position <= len(sequence)
    if not block["position_in_sequence"]:
        return block

    block["reference_residue"] = sequence[position - 1]
    block["reference_window"] = reference_window(sequence, position, reference.window)
    block["near_terminus"] = terminus_proximity(
        len(sequence), position, reference.window.flank
    )
    if not is_isoform:
        block["annotation"] = {
            "canonical": _site_annotation(
                reference, sequence_id, BASIS_CANONICAL, position
            )
        }
        return block

    projection = reference.project_to_canonical(sequence_id, position)
    projected_annotation = None
    if projection is not None:
        block["canonical_projection"] = {
            "canonical_accession": projection.canonical_accession,
            "canonical_position": projection.canonical_position,
            "canonical_residue": projection.canonical_residue,
        }
        projected_annotation = _site_annotation(
            reference,
            projection.canonical_accession,
            BASIS_CANONICAL,
            projection.canonical_position,
        )
    block["annotation"] = {
        "isoform_coordinates": _site_annotation(
            reference, sequence_id, BASIS_ISOFORM, position
        ),
        "projected_canonical": projected_annotation,
    }
    return block


def classify_site(
    observation: SiteObservation, reference_block: Mapping[str, Any]
) -> dict[str, Any]:
    """Mapping, window and annotation outcomes for one site."""

    windows = observation.windows
    distinct_windows = tuple(dict.fromkeys(windows))
    accession_class = reference_block["accession_class"]

    mapping_reason: str | None = None
    if observation.reverse:
        mapping_outcome, mapping_reason = MAPPING_NOT_EVALUATED, "reverse"
    elif observation.potential_contaminant:
        mapping_outcome, mapping_reason = MAPPING_NOT_EVALUATED, "potential_contaminant"
    elif len(distinct_windows) > 1:
        mapping_outcome, mapping_reason = MAPPING_AMBIGUOUS, REASON_MULTIPLE_WINDOWS
    elif accession_class in _UNEVALUABLE_CLASSES:
        mapping_outcome, mapping_reason = _UNEVALUABLE_CLASSES[accession_class]
    elif reference_block["position_in_sequence"] is False:
        mapping_outcome, mapping_reason = MAPPING_DISAGREEMENT, "position_out_of_bounds"
    elif reference_block["reference_residue"] != observation.residue:
        mapping_outcome, mapping_reason = MAPPING_DISAGREEMENT, "residue_mismatch"
    else:
        mapping_outcome = MAPPING_AGREEMENT

    window_reason: str | None = None
    if mapping_outcome != MAPPING_AGREEMENT:
        window_outcome = NOT_COMPARABLE
        window_reason = (
            REASON_MULTIPLE_WINDOWS
            if mapping_reason == REASON_MULTIPLE_WINDOWS
            else REASON_NOT_AGREEMENT
        )
    elif not distinct_windows:
        window_outcome, window_reason = NOT_COMPARABLE, REASON_NO_SUPPLIED_WINDOW
    elif distinct_windows[0] == reference_block["reference_window"]:
        window_outcome = WINDOW_AGREEMENT
    else:
        window_outcome = WINDOW_DISAGREEMENT

    if mapping_outcome != MAPPING_AGREEMENT:
        annotation = (NOT_COMPARABLE, REASON_NOT_AGREEMENT, None)
    elif window_outcome == WINDOW_DISAGREEMENT:
        annotation = (NOT_COMPARABLE, REASON_WINDOW_DISAGREEMENT, None)
    elif accession_class == CLASS_ISOFORM:
        annotation = _classify_isoform_annotation(reference_block)
    else:
        annotation = _classify_canonical_annotation(reference_block)
    annotation_outcome, annotation_reason, annotation_basis = annotation

    matching_window: int | None = None
    if reference_block["reference_window"] is not None:
        for index, window in enumerate(windows, start=1):
            if window == reference_block["reference_window"]:
                matching_window = index
                break

    return {
        "mapping_outcome": mapping_outcome,
        "mapping_reason": mapping_reason,
        "window_outcome": window_outcome,
        "window_reason": window_reason,
        "annotation_outcome": annotation_outcome,
        "annotation_reason": annotation_reason,
        "annotation_basis": annotation_basis,
        "sequence_consistent": (
            mapping_outcome == MAPPING_AGREEMENT
            and window_outcome != WINDOW_DISAGREEMENT
        ),
        "supplied_window_matching_reference": matching_window,
    }


def expected_fasta_stage_status(
    reference: PinnedReference,
    *,
    accession: str,
    residue: str,
    position: int,
    supplied_window: str | None,
) -> str:
    """The status PhosPy's FASTA stage should give a row, recomputed here.

    The checks run in the order the stage applies them. The lookup uses the
    FASTA records only, as the stage does, so a displayed isoform ID or a
    secondary accession is not found although the reference classifies it.
    """

    sequence = reference.sequences.get(accession)
    if sequence is None:
        return FASTA_STATUS_ACCESSION_NOT_FOUND
    if position > len(sequence):
        return FASTA_STATUS_OUT_OF_BOUNDS
    if sequence[position - 1] != residue:
        return FASTA_STATUS_RESIDUE_MISMATCH
    flank = reference.window.flank
    if supplied_window is None and (
        position - flank < 1 or position + flank > len(sequence)
    ):
        return FASTA_STATUS_INSUFFICIENT_FLANK
    derived = reference_window(sequence, position, reference.window)
    if supplied_window is None or supplied_window == derived:
        return FASTA_STATUS_RESOLVED
    return FASTA_STATUS_CONFLICT


def _site_annotation(
    reference: PinnedReference, sequence_id: str, basis: str, position: int
) -> dict[str, Any] | None:
    """Several annotations at one position are one site."""

    found = reference.comparable_annotations(sequence_id, basis, position)
    if not found:
        return None
    return {
        "sequence_id": sequence_id,
        "position": position,
        "annotation_count": len(found),
        "modifications": _unique(annotation.modification for annotation in found),
        "qualifying": any(annotation.qualifying for annotation in found),
        "qualifying_evidence": _unique(
            evidence
            for annotation in found
            if annotation.qualifying
            for evidence in annotation.qualifying_evidence
        ),
    }


def _classify_canonical_annotation(
    reference_block: Mapping[str, Any],
) -> tuple[str, str | None, str | None]:
    found = reference_block["annotation"]["canonical"]
    if found is not None and found["qualifying"]:
        return (ANNOTATION_QUALIFYING, None, BASIS_CANONICAL)
    reason = REASON_NO_ANNOTATION if found is None else REASON_NON_QUALIFYING_ONLY
    return (ANNOTATION_NONE_QUALIFYING, reason, BASIS_CANONICAL)


def _classify_isoform_annotation(
    reference_block: Mapping[str, Any],
) -> tuple[str, str | None, str | None]:
    own = reference_block["annotation"]["isoform_coordinates"]
    projected = reference_block["annotation"]["projected_canonical"]
    has_projection = reference_block["canonical_projection"] is not None
    if own is not None and own["qualifying"]:
        return (ANNOTATION_QUALIFYING, None, BASIS_ISOFORM)
    if projected is not None and projected["qualifying"]:
        return (ANNOTATION_QUALIFYING, None, BASIS_PROJECTED_CANONICAL)
    if own is None and not has_projection:
        # Neither coordinate system reaches the annotation set: the site is
        # outside the coverage denominator, not an unannotated site.
        return (NOT_COMPARABLE, REASON_NO_PROJECTION, None)
    reason = (
        REASON_NO_ANNOTATION
        if own is None and projected is None
        else REASON_NON_QUALIFYING_ONLY
    )
    basis = BASIS_PROJECTED_CANONICAL if has_projection else BASIS_ISOFORM
    return (ANNOTATION_NONE_QUALIFYING, reason, basis)


def _unique(values: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(values))
