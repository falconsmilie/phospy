"""Run the selected public PhosPy workflow and record what it exposes.

The request objects are those of ``workflow-audit-and-input-selection.md``,
section 8. The importer class is reached through the owner-internal module
``phospy.io.readers``, because no supported aggregate exports a concrete
importer. The request handoff, the result object, the builder and its
configuration are public.

PhosPy is fail-closed: one rejected row fails a whole import or build, and the
rejection is observable only as an exception. The exception class and message
are therefore the evidence for the check that rejected the input.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from phospy.api import (
    AnalysisReadyDatasetBuilder,
    AnalysisReadyPhosphoDataset,
    DatasetBuildRequest,
    DatasetLocalisationConfig,
    DatasetPreprocessingConfig,
    Organism,
    PhosphositeImportResult,
    PhosPyError,
    PhosPyInputError,
    PhosPyReferenceError,
    PhosPyValidationError,
    UnsupportedInputFormatError,
)
from phospy.api.advanced import DatasetSiteSequenceResolutionConfig
from phospy.io.readers import (
    MaxQuantColumnMapping,
    MaxQuantPhosphositeImporter,
    MaxQuantPhosphositeImportRequest,
)

from .staged_table import TABLE_READING

HUMAN_TAXONOMY_ID = 9606

COLUMN_MAPPING: Mapping[str, str] = {
    "protein_accession": "Protein",
    "site_position": "Position",
    "amino_acid": "Amino acid",
    "peptide_sequence": "Phospho (STY) Probabilities",
    "row_id": "id",
    "unique_feature_id": "id",
    "gene_symbol": "Gene names",
    "localisation_confidence": "Localization prob",
    "site_sequence": "Sequence window",
    "potential_contaminant": "Potential contaminant",
    "reverse": "Reverse",
}
INTENSITY_COLUMNS = (
    "Intensity A1.1",
    "Intensity A1.2",
    "Intensity B1.1",
    "Intensity B1.2",
    "Intensity C1.1",
    "Intensity C1.2",
    "Intensity D1.1",
    "Intensity D1.2",
)
CONTAMINANT_POLICY = "remove"
REVERSE_POLICY = "remove"
LOCALISATION_SCALE = "probability"
LOCALISATION_MODE = "require_threshold"
LOCALISATION_THRESHOLD = 0.75
LOCALISATION_COLUMN = "localisation_confidence"
SITE_MATRIX_POLICY = "as_input"
FASTA_STAGE_MODE = "validate_existing_and_fill_missing"
INPUT_INTENSITY_SCALE = "linear"

MODE_WITHOUT_FASTA = "without_fasta"
MODE_WITH_FASTA = "with_fasta"
FASTA_MODES = (MODE_WITHOUT_FASTA, MODE_WITH_FASTA)

IMPORT_SUCCEEDS = "import_succeeds"
IMPORT_FAILS = "import_fails"
BUILT = "built"
BUILD_FAILS = "build_fails"
NOT_RUN = "not_run"

STAGE_IMPORT = "import"
STAGE_BUILD = "build"
REASON_UNCLASSIFIED = "unclassified"

ROUTE_HANDOFF = "PhosphositeImportResult.to_dataset_build_request"
ROUTE_FILTERED_CANDIDATES = "DatasetBuildRequest from the filtered candidate tables"

FASTA_STAGE_NAME = "site_sequence_resolution"

# (stage, public exception class, text the message contains, reason). PhosPy
# gives its failures no machine-readable code, so the message text is matched.
# An unmatched failure is reported as unclassified with its full message.
_FAILURE_PATTERNS: tuple[tuple[str, type[PhosPyError], str, str], ...] = (
    (
        STAGE_IMPORT,
        PhosPyInputError,
        "Gene names must contain non-empty values",
        "blank_gene_name",
    ),
    (
        STAGE_BUILD,
        PhosPyValidationError,
        "site_sequence central residue must agree with site/residue metadata",
        "window_centre_residue_mismatch",
    ),
    (
        STAGE_BUILD,
        PhosPyValidationError,
        "site_sequence must be plausible amino-acid context strings",
        "site_sequence_invalid_characters",
    ),
    (
        STAGE_BUILD,
        UnsupportedInputFormatError,
        "site_metadata.site_sequence must contain non-empty string values",
        "missing_site_sequence",
    ),
    (
        STAGE_BUILD,
        PhosPyInputError,
        "site_sequence is missing, blank, or invalid after builder enrichment",
        "site_sequence_unresolved",
    ),
    (
        STAGE_BUILD,
        PhosPyInputError,
        "site_metadata.site_key must be unique",
        "duplicate_site_key",
    ),
    (
        STAGE_BUILD,
        PhosPyInputError,
        "localisation policy mode=require_threshold requires",
        "localisation_below_threshold",
    ),
)
# Text of the FASTA-stage reason PhosPy quotes when a missing window cannot be
# derived, and the stage status it belongs to.
_FASTA_REASON_PHRASES: tuple[tuple[str, str], ...] = (
    ("does not have sufficient flanking sequence", "insufficient_flanking_sequence"),
    ("exceeds protein length", "site_out_of_bounds"),
    ("expected residue", "residue_mismatch"),
    ("accession not found in FASTA source", "accession_not_found"),
    ("accession lookup did not return a sequence record", "accession_not_found"),
)
_PUBLIC_ERROR_TYPES: tuple[type[PhosPyError], ...] = (
    UnsupportedInputFormatError,
    PhosPyInputError,
    PhosPyValidationError,
    PhosPyReferenceError,
    PhosPyError,
)


@dataclass(frozen=True, slots=True)
class WorkflowFailure:
    """A rejection by PhosPy, with the check it was attributed to."""

    stage: str
    outcome: str
    reason: str
    error_type: str
    public_error_types: tuple[str, ...]
    message: str
    fasta_stage_status: str | None

    def names_site(self, accession: str, residue: str, position: int) -> bool:
        """Whether the message names this site as an offending row."""

        return (
            f"protein_identifier={accession}|residue={residue}|position={position}'"
            in self.message
        )

    def to_payload(self) -> dict[str, Any]:
        return {
            "stage": self.stage,
            "outcome": self.outcome,
            "reason": self.reason,
            "fasta_stage_status": self.fasta_stage_status,
            "error_type": self.error_type,
            "public_error_types": list(self.public_error_types),
            "message": self.message,
            "classified_from": "exception class and message text",
        }


@dataclass(frozen=True, slots=True)
class ImportObservation:
    outcome: str
    failure: WorkflowFailure | None
    result: PhosphositeImportResult | None
    candidates: pd.DataFrame | None
    report: dict[str, Any]


@dataclass(frozen=True, slots=True)
class BuildObservation:
    mode: str
    outcome: str
    not_run_reason: str | None
    failure: WorkflowFailure | None
    request_route: str | None
    site_metadata: pd.DataFrame | None
    report: dict[str, Any]
    fasta_stage: dict[str, Any] | None


def describe_configuration(*, flank: int) -> dict[str, Any]:
    """The settings every run uses, in the terms of the fixture's own record."""

    return {
        "source": (
            "benchmarks/uniprot_phosphosite_mapping/"
            "workflow-audit-and-input-selection.md, section 8"
        ),
        "table_reading": TABLE_READING,
        "importer": "MaxQuantPhosphositeImporter with an explicit MaxQuantColumnMapping",
        "import_routes": {
            "importer_class": (
                "phospy.io.readers (owner-internal module; no supported aggregate "
                "exports a concrete importer)"
            ),
            "import_result": "phospy.api.PhosphositeImportResult (public)",
            "builder": "phospy.api.AnalysisReadyDatasetBuilder (public)",
            "fasta_stage_configuration": (
                "phospy.api.advanced.DatasetSiteSequenceResolutionConfig "
                "(supported advanced)"
            ),
        },
        "column_mapping": {
            **COLUMN_MAPPING,
            "intensity_columns": list(INTENSITY_COLUMNS),
        },
        "contaminant_policy": CONTAMINANT_POLICY,
        "reverse_policy": REVERSE_POLICY,
        "localisation_confidence_scale": LOCALISATION_SCALE,
        "builder": "AnalysisReadyDatasetBuilder, site-level lane, organism human",
        "organism": "human",
        "input_intensity_scale": INPUT_INTENSITY_SCALE,
        "localisation": {
            "mode": LOCALISATION_MODE,
            "min_confidence": LOCALISATION_THRESHOLD,
        },
        "site_matrix": SITE_MATRIX_POLICY,
        "fasta_stage": {
            "fasta": "sequences.fasta of the reference directory",
            "mode": FASTA_STAGE_MODE,
            "flank_size": flank,
        },
        "fasta_modes": list(FASTA_MODES),
        "benchmark_owned_exclusions": [
            "before import: blank gene name on a row that is neither reverse nor "
            "contaminant",
            "before build: candidate whose window contains ';'",
            "before build: candidate with localisation below 0.75",
        ],
    }


def run_import(table: pd.DataFrame) -> ImportObservation:
    """Run the public importer on the rows handed to it."""

    request = MaxQuantPhosphositeImportRequest(
        source=table,
        column_mapping=MaxQuantColumnMapping(
            protein_accession=COLUMN_MAPPING["protein_accession"],
            site_position=COLUMN_MAPPING["site_position"],
            amino_acid=COLUMN_MAPPING["amino_acid"],
            peptide_sequence=COLUMN_MAPPING["peptide_sequence"],
            row_id=COLUMN_MAPPING["row_id"],
            unique_feature_id=COLUMN_MAPPING["unique_feature_id"],
            gene_symbol=COLUMN_MAPPING["gene_symbol"],
            localisation_confidence=COLUMN_MAPPING["localisation_confidence"],
            site_sequence=COLUMN_MAPPING["site_sequence"],
            potential_contaminant=COLUMN_MAPPING["potential_contaminant"],
            reverse=COLUMN_MAPPING["reverse"],
            intensity_columns=list(INTENSITY_COLUMNS),
        ),
        contaminant_policy=CONTAMINANT_POLICY,
        reverse_policy=REVERSE_POLICY,
        localisation_confidence_scale=LOCALISATION_SCALE,
    )
    try:
        result = MaxQuantPhosphositeImporter().run(request)
    except PhosPyError as error:
        return ImportObservation(
            outcome=IMPORT_FAILS,
            failure=classify_failure(STAGE_IMPORT, error),
            result=None,
            candidates=None,
            report={},
        )

    candidates = result.site_metadata_candidate
    candidates.index = candidates.index.map(str)
    quality = result.quality_report
    adaptation = _nested_mapping(result.diagnostics, "maxquant", "adaptation")
    report = {
        "rows_read": quality.rows_read,
        "rows_retained": quality.rows_retained,
        "rows_dropped": quality.rows_dropped,
        "flagged_rows": {
            "reverse": quality.flagged_rows.reverse.count,
            "potential_contaminant": quality.flagged_rows.contaminant.count,
        },
        "duplicate_site_candidate_rows": (
            quality.duplicate_keys.duplicate_site_candidate_rows
        ),
        "localisation_confidence": {
            "row_count": quality.localisation_confidence.row_count,
            "missing_count": quality.localisation_confidence.missing_count,
            "invalid_count": quality.localisation_confidence.invalid_count,
        },
        "missing_intensity_values": quality.missing_intensity.total_missing_values,
        "protein_group_rows_collapsed_to_first_accession": adaptation.get(
            "protein_group_rows_collapsed_to_first_accession"
        ),
        "gene_group_rows_collapsed_to_first_symbol": adaptation.get(
            "gene_group_rows_collapsed_to_first_symbol"
        ),
        "multi_site_rows": adaptation.get("multi_site_rows"),
        "warnings": list(result.warnings),
    }
    return ImportObservation(
        outcome=IMPORT_SUCCEEDS,
        failure=None,
        result=result,
        candidates=candidates,
        report=report,
    )


def run_build(
    import_result: PhosphositeImportResult,
    *,
    mode: str,
    reference_fasta: Path,
    flank: int,
    keep_row_ids: Sequence[str] | None,
) -> BuildObservation:
    """Run the public builder once, with or without the reference FASTA.

    ``keep_row_ids`` is ``None`` when the benchmark excludes nothing before the
    build. The public handoff method is used then. Otherwise the same request
    fields are set on the filtered candidate tables.
    """

    preprocessing_config = _preprocessing_config(
        reference_fasta if mode == MODE_WITH_FASTA else None, flank=flank
    )
    route = ROUTE_HANDOFF if keep_row_ids is None else ROUTE_FILTERED_CANDIDATES
    try:
        if keep_row_ids is None:
            request = import_result.to_dataset_build_request(
                organism=Organism.HUMAN,
                input_intensity_scale=INPUT_INTENSITY_SCALE,
                preprocessing_config=preprocessing_config,
            )
        else:
            kept = set(keep_row_ids)
            site_metadata = import_result.site_metadata_candidate
            phospho = import_result.phospho_matrix_candidate
            labels = [label for label in site_metadata.index if str(label) in kept]
            request = DatasetBuildRequest(
                phospho=phospho.loc[labels],
                site_metadata=site_metadata.loc[labels],
                organism=Organism.HUMAN,
                input_intensity_scale=INPUT_INTENSITY_SCALE,
                preprocessing_config=preprocessing_config,
            )
        dataset = AnalysisReadyDatasetBuilder().run(request)
    except PhosPyError as error:
        return BuildObservation(
            mode=mode,
            outcome=BUILD_FAILS,
            not_run_reason=None,
            failure=classify_failure(STAGE_BUILD, error),
            request_route=route,
            site_metadata=None,
            report={},
            fasta_stage=None,
        )

    return BuildObservation(
        mode=mode,
        outcome=BUILT,
        not_run_reason=None,
        failure=None,
        request_route=route,
        site_metadata=dataset.site_metadata,
        report=_build_report(dataset),
        fasta_stage=_fasta_stage_diagnostics(dataset),
    )


def build_not_run(mode: str, reason: str) -> BuildObservation:
    return BuildObservation(
        mode=mode,
        outcome=NOT_RUN,
        not_run_reason=reason,
        failure=None,
        request_route=None,
        site_metadata=None,
        report={},
        fasta_stage=None,
    )


def classify_failure(stage: str, error: PhosPyError) -> WorkflowFailure:
    """Attribute a PhosPy rejection to the check that raised it."""

    message = str(error)
    reason = REASON_UNCLASSIFIED
    for pattern_stage, error_class, text, pattern_reason in _FAILURE_PATTERNS:
        if (
            pattern_stage == stage
            and isinstance(error, error_class)
            and text in message
        ):
            reason = pattern_reason
            break
    fasta_stage_status: str | None = None
    if reason == "site_sequence_unresolved":
        for phrase, status in _FASTA_REASON_PHRASES:
            if phrase in message:
                fasta_stage_status = status
                break
    return WorkflowFailure(
        stage=stage,
        outcome=IMPORT_FAILS if stage == STAGE_IMPORT else BUILD_FAILS,
        reason=reason,
        error_type=type(error).__name__,
        public_error_types=tuple(
            error_class.__name__
            for error_class in _PUBLIC_ERROR_TYPES
            if isinstance(error, error_class)
        ),
        message=message,
        fasta_stage_status=fasta_stage_status,
    )


def _preprocessing_config(
    reference_fasta: Path | None, *, flank: int
) -> DatasetPreprocessingConfig:
    localisation = DatasetLocalisationConfig(
        mode=LOCALISATION_MODE,
        min_confidence=LOCALISATION_THRESHOLD,
        confidence_column=LOCALISATION_COLUMN,
    )
    if reference_fasta is None:
        return DatasetPreprocessingConfig(localisation=localisation)
    return DatasetPreprocessingConfig(
        localisation=localisation,
        site_sequence_resolution=DatasetSiteSequenceResolutionConfig(
            fasta_path=str(reference_fasta),
            mode=FASTA_STAGE_MODE,
            flank_size=flank,
        ),
    )


def _build_report(dataset: AnalysisReadyPhosphoDataset) -> dict[str, Any]:
    """Counts PhosPy itself reports for the build. Unit: dataset rows."""

    preprocessing = dataset.preprocessing_report
    if preprocessing is None:
        return {}
    attrition = preprocessing.site_attrition_summary()
    sequences = preprocessing.site_sequence_resolution_summary()
    stage_rows = [
        {
            "stage": str(row["stage"]),
            "input_rows": int(row["input_rows"]),
            "output_rows": int(row["output_rows"]),
            "dropped_rows": int(row["dropped_rows"]),
        }
        for row in preprocessing.row_counts.to_dict(orient="records")
    ]
    return {
        "stage_row_counts": stage_rows,
        "site_attrition_summary": {
            "input_rows": attrition.input_rows,
            "output_rows": attrition.output_rows,
            "rows_removed_during_preprocessing": (
                attrition.rows_removed_during_preprocessing
            ),
            "rows_removed_invalid_or_missing_site_identifiers": (
                attrition.rows_removed_invalid_or_missing_site_identifiers
            ),
            "duplicate_sites_merged_or_resolved": (
                attrition.duplicate_sites_merged_or_resolved
            ),
        },
        "row_audit_rows": _frame_rows(preprocessing.row_audit),
        "duplicate_site_resolution_rows": _frame_rows(
            preprocessing.duplicate_site_resolution
        ),
        "metadata_conflict_rows": _frame_rows(preprocessing.metadata_conflicts),
        "site_sequence_resolution_summary": (
            None
            if sequences is None
            else {
                "total_sites": sequences.total_sites,
                "provided_by_input": sequences.provided_by_input,
                "resolved_from_fasta": sequences.resolved_from_fasta,
                "resolved_from_reference": sequences.resolved_from_reference,
                "unresolved": sequences.unresolved,
                "conflicts": sequences.conflicts,
                "conflict_policy": sequences.conflict_policy,
                "final_sequence_complete_sites": (
                    sequences.final_sequence_complete_sites
                ),
            }
        ),
    }


def _frame_rows(frame: pd.DataFrame | None) -> int | None:
    return None if frame is None else int(frame.shape[0])


def _fasta_stage_diagnostics(
    dataset: AnalysisReadyPhosphoDataset,
) -> dict[str, Any] | None:
    """Per-row FASTA-stage statuses from the provenance diagnostics.

    The layout of this payload is not described in the user documentation, so
    it is read defensively. A missing piece is reported as unavailable, never
    filled in.
    """

    provenance = dataset.provenance
    if provenance is None:
        return None
    for stage in provenance.preprocessing_stages:
        if stage.stage != FASTA_STAGE_NAME:
            continue
        diagnostics = stage.diagnostics
        if not isinstance(diagnostics, Mapping):
            return {"available": False, "row_status": None}
        return {
            "available": True,
            "fasta_sha256": diagnostics.get("fasta_sha256"),
            "resolver_version": diagnostics.get("resolver_version"),
            "flank_size": diagnostics.get("flank_size"),
            "mode": diagnostics.get("mode"),
            "conflict_policy": diagnostics.get("conflict_policy"),
            "reported_counts": {
                key: diagnostics.get(key)
                for key in (
                    "resolved_site_count",
                    "unresolved_site_count",
                    "existing_sequence_conflict_count",
                    "filled_missing_count",
                    "replaced_existing_count",
                    "preserved_existing_count",
                )
            },
            "row_status": _row_statuses(diagnostics.get("row_diagnostics")),
        }
    return None


def _row_statuses(rows: object) -> dict[str, dict[str, Any]] | None:
    """One status per dataset row, or ``None`` when the layout is not as read."""

    if not isinstance(rows, Sequence) or isinstance(rows, str | bytes):
        return None
    statuses: dict[str, dict[str, Any]] = {}
    for row in rows:
        if not isinstance(row, Mapping) or "row_id" not in row or "status" not in row:
            return None
        statuses[str(row["row_id"])] = {
            "status": str(row["status"]),
            "action": row.get("action"),
            "fasta_site_sequence": row.get("fasta_site_sequence"),
        }
    return statuses


def _nested_mapping(container: object, *keys: str) -> Mapping[str, Any]:
    current: object = container
    for key in keys:
        if not isinstance(current, Mapping):
            return {}
        current = current.get(key)
    return current if isinstance(current, Mapping) else {}
