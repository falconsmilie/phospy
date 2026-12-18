"""MaxQuant phosphosite table importer."""

from __future__ import annotations

import math
import re
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from os import PathLike
from typing import Literal, cast

import pandas as pd

from phospy.core.errors.input import PhosPyInputError
from phospy.core.evidence.multi_site import parse_phospho_site_tokens
from phospy.core.evidence.quantification_depth import (
    QUANTIFICATION_DEPTH_COLUMN,
    QUANTIFICATION_DEPTH_INTEGER_TOLERANCE,
    SUPPORTED_QUANTIFICATION_DEPTH_KINDS,
    QuantificationDepthKind,
)
from phospy.io.importers.contracts import (
    IMPORTER_QUALITY_STATUS_NOT_APPLICABLE,
    IMPORTER_QUALITY_STATUS_REPORTED,
    ImporterFlaggedRowSummary,
    ImporterQualityCount,
    ImporterQualityReport,
    PhosphositeImportRequest,
    PhosphositeImportResult,
)
from phospy.io.importers.maxquant_validation import (
    MAXQUANT_FLAG_POLICY_ERROR,
    MAXQUANT_FLAG_POLICY_FLAG,
    MAXQUANT_FLAG_POLICY_REMOVE,
    validate_maxquant_blank_gene_policy,
    validate_maxquant_flag_policy,
    validate_optional_maxquant_column_name,
)
from phospy.io.readers._table_parsing import (
    build_row_ids,
    build_unique_feature_ids,
    find_column,
    first_list_token,
    is_missing,
    multi_value_count,
    normalise_intensity_column_prefixes,
    optional_text,
    raise_for_forbidden_flags,
    require_non_empty_unique_columns,
    required_text,
    resolve_column,
    resolve_flag_series,
    resolve_intensity_columns,
    resolve_required_column,
    split_multi_value,
)
from phospy.io.readers.importers import (
    MappedPhosphositeTableImporter,
    _read_upstream_table,
)

_ADAPTED_ROW_ID_COLUMN = "__phospy_maxquant_row_id"
_ADAPTED_PROTEIN_ACCESSION_COLUMN = "__phospy_maxquant_protein_accession"
_ADAPTED_PROTEIN_ID_COLUMN = "__phospy_maxquant_protein_id"
_ADAPTED_GENE_SYMBOL_COLUMN = "__phospy_maxquant_gene_symbol"
_ADAPTED_SITE_COLUMN = "__phospy_maxquant_site"
_ADAPTED_SITE_SEQUENCE_COLUMN = "__phospy_maxquant_site_sequence"
_ADAPTED_LOCALISATION_COLUMN = "__phospy_maxquant_localisation_confidence"
_ADAPTED_UNIQUE_FEATURE_ID_COLUMN = "__phospy_maxquant_feature_id"
_ADAPTED_PEPTIDE_SEQUENCE_COLUMN = "__phospy_maxquant_peptide_sequence"
_ADAPTED_MODIFIED_PEPTIDE_SEQUENCE_COLUMN = (
    "__phospy_maxquant_modified_peptide_sequence"
)
_ADAPTED_PEPTIDE_SITE_STRING_COLUMN = "__phospy_maxquant_peptide_site_string"
_ADAPTED_QUANTIFICATION_DEPTH_COLUMN = "__phospy_maxquant_quantification_depth"
_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN = "maxquant_potential_contaminant"
_MAXQUANT_REVERSE_OUTPUT_COLUMN = "maxquant_reverse"
_DEFAULT_INTENSITY_PREFIXES = (
    "Intensity ",
    "LFQ intensity ",
    "Reporter intensity corrected ",
)
_MULTIPLICITY_SUFFIX = re.compile(r"___\d+\Z")
_PROTEIN_ACCESSION_CANDIDATES = (
    "Leading proteins",
    "Leading protein",
    "Proteins",
    "Protein",
    "Protein IDs",
    "Majority protein IDs",
)
_GENE_SYMBOL_CANDIDATES = (
    "Gene names",
    "Gene name",
    "Genes",
    "Gene",
)
_FASTA_HEADERS_COLUMN = "Fasta headers"
_FASTA_HEADER_PATTERN = re.compile(r"[^\s|]+\|(?P<accession>[^\s|]+)\|[^\s|]+\s+")
_FASTA_GENE_PATTERN = re.compile(r"(?<!\S)GN=([^\s|=]+)(?=\s|$)")
_SITE_CANDIDATES = (
    "Modified site",
    "Phosphosite",
    "Phospho site",
    "Site",
)
_AMINO_ACID_CANDIDATES = (
    "Amino acid",
    "Amino acids",
    "Modified amino acid",
)
_POSITION_CANDIDATES = (
    "Positions within proteins",
    "Position within protein",
    "Position",
    "Positions",
)
_LOCALISATION_CANDIDATES = (
    "Localization prob",
    "Localization probability",
    "Localisation prob",
    "Localisation probability",
    "Phospho (STY) Probabilities",
)
_PEPTIDE_SEQUENCE_CANDIDATES = (
    "Sequence",
    "Peptide sequence",
)
_MODIFIED_PEPTIDE_SEQUENCE_CANDIDATES = (
    "Modified sequence",
    "Modified peptide sequence",
)
_SITE_SEQUENCE_CANDIDATES = (
    "Sequence window",
    "Sequence Window",
    "Window sequence",
)
_UNIQUE_FEATURE_CANDIDATES = (
    "id",
    "ID",
    "Phospho (STY) site IDs",
    "Site IDs",
    "Evidence IDs",
)
_POTENTIAL_CONTAMINANT_CANDIDATES = (
    "Potential contaminant",
    "Potential contaminant?",
)
_REVERSE_CANDIDATES = (
    "Reverse",
    "Reverse?",
)
_LOCALISATION_PROBABILITY_TOKEN_PATTERN = re.compile(
    r"[STYsty]\s*\(\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*\)"
)
_PEPTIDE_RESIDUE_PATTERN = re.compile(r"[A-Za-z](?:\s*\([^()]*\))?")
_POSITION_IN_PEPTIDE_COLUMN = "Position in peptide"
_ACCESSION_PATTERN = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.|:-]*")
_SITE_POSITION_PATTERN = re.compile(r"[0-9]+(?:\.0+)?")
_IDENTITY_LIST_SEPARATOR = re.compile(r"[;,]")
_InputLayout = Literal["auto", "site_table", "peptide_evidence"]
_IdentitySource = Literal["scalar_pair", "protein_group", "peptide_sites"]


@dataclass(frozen=True, slots=True)
class MaxQuantColumnMapping:
    """Optional source-column overrides for MaxQuant phosphosite imports."""

    protein_accession: str | None = None
    gene_symbol: str | None = None
    modified_site: str | None = None
    amino_acid: str | None = None
    site_position: str | None = None
    localisation_confidence: str | None = None
    peptide_sequence: str | None = None
    modified_peptide_sequence: str | None = None
    intensity_columns: Mapping[str, str] | Sequence[str] | None = None
    potential_contaminant: str | None = None
    reverse: str | None = None
    row_id: str | None = None
    unique_feature_id: str | None = None
    site_sequence: str | None = None
    quantification_depth: str | None = None
    quantification_depth_kind: QuantificationDepthKind | None = None
    group_proteins: str | None = None
    group_positions: str | None = None
    leading_proteins: str | None = None


@dataclass(frozen=True, slots=True)
class MaxQuantPhosphositeImportRequest:
    """Request for importing MaxQuant-style phosphosite output.

    Localisation confidence is emitted as ``localisation_confidence`` on the
    common importer result. Values are normalised by the shared importer to
    probabilities in ``[0.0, 1.0]`` according to
    ``localisation_confidence_scale``.

    Set ``input_layout="site_table"`` for reduced site exports that lack the
    full MaxQuant identity headers.

    Set ``blank_gene_policy="remove"`` to drop rows with blank gene names
    after applying the contaminant and reverse policies. The default is
    ``"error"``.
    """

    source: object
    column_mapping: MaxQuantColumnMapping = field(default_factory=MaxQuantColumnMapping)
    contaminant_policy: str = MAXQUANT_FLAG_POLICY_REMOVE
    reverse_policy: str = MAXQUANT_FLAG_POLICY_REMOVE
    localisation_confidence_scale: str = "probability"
    intensity_column_prefixes: Sequence[str] = _DEFAULT_INTENSITY_PREFIXES
    source_name: str = "maxquant"
    input_layout: _InputLayout = "auto"
    blank_gene_policy: str = "error"


@dataclass(frozen=True, slots=True)
class _ResolvedMaxQuantIdentity:
    source: _IdentitySource
    protein_accession: str
    site_position: str | None
    group_proteins: str | None = None
    leading_proteins: str | None = None


@dataclass(frozen=True, slots=True)
class _ResolvedMaxQuantColumns:
    identity: _ResolvedMaxQuantIdentity
    gene_symbol: str
    modified_site: str | None
    amino_acid: str | None
    localisation_confidence: str
    peptide_sequence: str | None
    modified_peptide_sequence: str | None
    intensity_columns: dict[str, str]
    excluded_multiplicity_columns: int
    potential_contaminant: str | None
    reverse: str | None
    row_id: str | None
    unique_feature_id: str | None
    site_sequence: str | None
    quantification_depth: str | None
    quantification_depth_kind: QuantificationDepthKind | None


class MaxQuantPhosphositeImporter:
    """Import MaxQuant-style phosphosite output into common PhosPy candidates."""

    def __init__(
        self,
        *,
        mapped_importer: MappedPhosphositeTableImporter | None = None,
    ) -> None:
        self._mapped_importer = mapped_importer or MappedPhosphositeTableImporter()

    def run(
        self,
        request: MaxQuantPhosphositeImportRequest,
    ) -> PhosphositeImportResult:
        if not isinstance(request, MaxQuantPhosphositeImportRequest):
            raise PhosPyInputError(
                "MaxQuant importer input must be a MaxQuantPhosphositeImportRequest"
            )
        contaminant_policy = validate_maxquant_flag_policy(
            request.contaminant_policy,
            field_name="maxquant import request contaminant_policy",
        )
        reverse_policy = validate_maxquant_flag_policy(
            request.reverse_policy,
            field_name="maxquant import request reverse_policy",
        )
        blank_gene_policy = validate_maxquant_blank_gene_policy(
            request.blank_gene_policy,
            field_name="maxquant import request blank_gene_policy",
        )
        source = _read_upstream_table(request.source)
        _require_non_empty_unique_columns(source)
        resolved = _resolve_maxquant_columns(
            source,
            request.column_mapping,
            input_layout=request.input_layout,
            intensity_column_prefixes=request.intensity_column_prefixes,
        )
        filtered, flags, gene_groups, filter_diagnostics, filter_warnings = (
            _filter_maxquant_rows(
                source,
                resolved=resolved,
                contaminant_policy=contaminant_policy,
                reverse_policy=reverse_policy,
                blank_gene_policy=blank_gene_policy,
            )
        )
        adapted, adapter_diagnostics, adapter_warnings = _adapt_maxquant_source(
            filtered,
            resolved=resolved,
            flags=flags,
            gene_groups=gene_groups,
        )
        has_peptide_evidence = resolved.peptide_sequence is not None
        mapped_result = self._mapped_importer.run(
            PhosphositeImportRequest(
                source=adapted,
                sample_intensity_columns=resolved.intensity_columns,
                gene_symbol_column=_ADAPTED_GENE_SYMBOL_COLUMN,
                site_column=_ADAPTED_SITE_COLUMN,
                row_id_column=_ADAPTED_ROW_ID_COLUMN,
                protein_id_column=_ADAPTED_PROTEIN_ID_COLUMN,
                protein_accession_column=_ADAPTED_PROTEIN_ACCESSION_COLUMN,
                site_sequence_column=(
                    _ADAPTED_SITE_SEQUENCE_COLUMN
                    if _ADAPTED_SITE_SEQUENCE_COLUMN in adapted.columns
                    else None
                ),
                localisation_confidence_column=_ADAPTED_LOCALISATION_COLUMN,
                localisation_confidence_scale=request.localisation_confidence_scale,
                unique_feature_id_column=(
                    _ADAPTED_UNIQUE_FEATURE_ID_COLUMN if has_peptide_evidence else None
                ),
                peptide_sequence_column=(
                    _ADAPTED_PEPTIDE_SEQUENCE_COLUMN if has_peptide_evidence else None
                ),
                modified_peptide_sequence_column=(
                    _ADAPTED_MODIFIED_PEPTIDE_SEQUENCE_COLUMN
                    if has_peptide_evidence
                    else None
                ),
                peptide_site_string_column=(
                    _ADAPTED_PEPTIDE_SITE_STRING_COLUMN
                    if has_peptide_evidence
                    else None
                ),
                source_name=request.source_name,
            )
        )
        return _augment_mapped_result(
            mapped_result,
            adapted=adapted,
            flags=flags,
            contaminant_policy=contaminant_policy,
            reverse_policy=reverse_policy,
            resolved=resolved,
            filter_diagnostics=filter_diagnostics,
            adapter_diagnostics=adapter_diagnostics,
            warnings=filter_warnings + adapter_warnings,
        )


def import_maxquant_site_table(
    source: pd.DataFrame | str | PathLike[str],
    *,
    column_mapping: Mapping[str, str] | None = None,
    intensity_columns: Mapping[str, str] | Sequence[str] | None = None,
    contaminant_policy: str = MAXQUANT_FLAG_POLICY_REMOVE,
    reverse_policy: str = MAXQUANT_FLAG_POLICY_REMOVE,
    blank_gene_policy: str = "error",
    localisation_confidence_scale: str = "probability",
    source_name: str = "maxquant",
) -> PhosphositeImportResult:
    """Import a MaxQuant phosphosite table for the site-level dataset builder.

    Standard MaxQuant headers are inferred. Default sample inference requires one unambiguous
    intensity family. Pass explicit intensity columns for reporter-ion tables.
    Override source headers by role,
    for example with ``{"protein_accession": "Protein", "site_position":
    "Position"}``. Pass intensity headers as a sequence or as a mapping from
    headers to PhosPy sample IDs. The result carries site candidates and the
    import quality report.

    Reverse and contaminant policies also match the case-sensitive carried
    accession prefixes ``REV__`` and ``CON__`` before row identity validation.
    After the flag policies, ``blank_gene_policy="error"`` rejects rows with
    blank gene names. Use ``"remove"`` to drop those rows and report the count.
    """
    if column_mapping is not None and not isinstance(column_mapping, Mapping):
        raise PhosPyInputError("MaxQuant site-table column_mapping must be a mapping")
    overrides = {} if column_mapping is None else dict(column_mapping)
    mapping = MaxQuantColumnMapping(
        protein_accession=overrides.pop("protein_accession", None),
        site_position=overrides.pop("site_position", None),
        group_proteins=overrides.pop("group_proteins", None),
        group_positions=overrides.pop("group_positions", None),
        leading_proteins=overrides.pop("leading_proteins", None),
        amino_acid=overrides.pop("amino_acid", None),
        modified_site=overrides.pop("modified_site", None),
        gene_symbol=overrides.pop("gene_symbol", None),
        localisation_confidence=overrides.pop("localisation_confidence", None),
        site_sequence=overrides.pop("site_sequence", None),
        row_id=overrides.pop("row_id", None),
        potential_contaminant=overrides.pop("potential_contaminant", None),
        reverse=overrides.pop("reverse", None),
        intensity_columns=intensity_columns,
    )
    if overrides:
        names = ", ".join(sorted(repr(name) for name in overrides))
        raise PhosPyInputError(f"Unsupported MaxQuant site-table column roles: {names}")
    request = MaxQuantPhosphositeImportRequest(
        source=source,
        column_mapping=mapping,
        contaminant_policy=contaminant_policy,
        reverse_policy=reverse_policy,
        blank_gene_policy=blank_gene_policy,
        localisation_confidence_scale=localisation_confidence_scale,
        source_name=source_name,
        input_layout="site_table",
    )
    return MaxQuantPhosphositeImporter().run(request)


def _resolve_maxquant_columns(
    source: pd.DataFrame,
    mapping: MaxQuantColumnMapping,
    *,
    input_layout: _InputLayout,
    intensity_column_prefixes: Sequence[str],
) -> _ResolvedMaxQuantColumns:
    if not isinstance(mapping, MaxQuantColumnMapping):
        raise PhosPyInputError(
            "maxquant import request column_mapping must be a MaxQuantColumnMapping"
        )
    columns = pd.Index(source.columns.astype(str).tolist())
    identity = _resolve_identity_columns(columns, mapping, input_layout=input_layout)
    gene_symbol = _resolve_required_column(
        columns,
        explicit=mapping.gene_symbol,
        candidates=_GENE_SYMBOL_CANDIDATES,
        field_name="maxquant column_mapping.gene_symbol",
    )
    modified_site = _resolve_column(
        columns,
        explicit=mapping.modified_site,
        candidates=_SITE_CANDIDATES if identity.source == "peptide_sites" else (),
        field_name="maxquant column_mapping.modified_site",
        required=False,
    )
    amino_acid = _resolve_column(
        columns,
        explicit=mapping.amino_acid,
        candidates=_AMINO_ACID_CANDIDATES,
        field_name="maxquant column_mapping.amino_acid",
        required=False,
    )
    if identity.source != "peptide_sites" and amino_acid is None:
        raise PhosPyInputError(
            "MaxQuant site-table import requires an Amino acid column"
        )
    if modified_site is None and (amino_acid is None or identity.site_position is None):
        raise PhosPyInputError(
            "MaxQuant importer requires either a modified_site column containing "
            "tokens like 'S123' or both amino_acid and site_position columns"
        )
    localisation_confidence = _resolve_required_column(
        columns,
        explicit=mapping.localisation_confidence,
        candidates=_LOCALISATION_CANDIDATES,
        field_name="maxquant column_mapping.localisation_confidence",
    )
    unique_feature_id = peptide_sequence = modified_peptide_sequence = None
    if identity.source == "peptide_sites":
        peptide_sequence = _resolve_required_column(
            columns,
            explicit=mapping.peptide_sequence,
            candidates=_PEPTIDE_SEQUENCE_CANDIDATES,
            field_name="maxquant column_mapping.peptide_sequence",
        )
        modified_peptide_sequence = _resolve_column(
            columns,
            explicit=mapping.modified_peptide_sequence,
            candidates=_MODIFIED_PEPTIDE_SEQUENCE_CANDIDATES,
            field_name="maxquant column_mapping.modified_peptide_sequence",
            required=False,
        )
        unique_feature_id = _resolve_column(
            columns,
            explicit=mapping.unique_feature_id,
            candidates=_UNIQUE_FEATURE_CANDIDATES,
            field_name="maxquant column_mapping.unique_feature_id",
            required=False,
        )
    elif (
        mapping.peptide_sequence is not None
        or mapping.modified_peptide_sequence is not None
        or mapping.unique_feature_id is not None
    ):
        raise PhosPyInputError(
            "MaxQuant site-table import does not accept peptide-evidence column "
            "mappings (peptide_sequence, modified_peptide_sequence, or unique_feature_id)"
        )
    intensity_columns, excluded_multiplicity_columns = _resolve_intensity_columns(
        source,
        mapping.intensity_columns,
        intensity_column_prefixes=intensity_column_prefixes,
    )
    quantification_depth = _resolve_column(
        columns,
        explicit=mapping.quantification_depth,
        candidates=(),
        field_name="maxquant column_mapping.quantification_depth",
        required=False,
    )
    quantification_depth_kind = _resolve_quantification_depth_kind(
        mapping.quantification_depth_kind,
        source_column=quantification_depth,
    )
    return _ResolvedMaxQuantColumns(
        identity=identity,
        gene_symbol=gene_symbol,
        modified_site=modified_site,
        amino_acid=amino_acid,
        localisation_confidence=localisation_confidence,
        peptide_sequence=peptide_sequence,
        modified_peptide_sequence=modified_peptide_sequence,
        intensity_columns=intensity_columns,
        excluded_multiplicity_columns=excluded_multiplicity_columns,
        potential_contaminant=_resolve_column(
            columns,
            explicit=mapping.potential_contaminant,
            candidates=_POTENTIAL_CONTAMINANT_CANDIDATES,
            field_name="maxquant column_mapping.potential_contaminant",
            required=False,
        ),
        reverse=_resolve_column(
            columns,
            explicit=mapping.reverse,
            candidates=_REVERSE_CANDIDATES,
            field_name="maxquant column_mapping.reverse",
            required=False,
        ),
        row_id=_resolve_column(
            columns,
            explicit=mapping.row_id,
            candidates=() if identity.source == "peptide_sites" else ("id", "ID"),
            field_name="maxquant column_mapping.row_id",
            required=False,
        ),
        unique_feature_id=unique_feature_id,
        site_sequence=_resolve_column(
            columns,
            explicit=mapping.site_sequence,
            candidates=_SITE_SEQUENCE_CANDIDATES,
            field_name="maxquant column_mapping.site_sequence",
            required=False,
        ),
        quantification_depth=quantification_depth,
        quantification_depth_kind=quantification_depth_kind,
    )


def _resolve_identity_columns(
    columns: pd.Index,
    mapping: MaxQuantColumnMapping,
    *,
    input_layout: _InputLayout,
) -> _ResolvedMaxQuantIdentity:
    if input_layout not in ("auto", "site_table", "peptide_evidence"):
        raise PhosPyInputError(
            "MaxQuant input_layout must be 'auto', 'site_table', or 'peptide_evidence'"
        )
    (
        scalar_protein,
        scalar_position,
        group_proteins,
        group_positions,
        leading,
        residue,
    ) = (
        find_column(columns, name, importer_label="MaxQuant")
        for name in (
            "Protein",
            "Position",
            "Proteins",
            "Positions within proteins",
            "Leading proteins",
            "Amino acid",
        )
    )
    mapped_group = (
        mapping.group_proteins is not None or mapping.group_positions is not None
    )
    has_peptide_evidence = input_layout == "auto" and (
        mapping.peptide_sequence is not None
        or mapping.modified_peptide_sequence is not None
        or mapping.unique_feature_id is not None
        or any(
            find_column(columns, name, importer_label="MaxQuant") is not None
            for name in _PEPTIDE_SEQUENCE_CANDIDATES
        )
    )
    site_table = input_layout == "site_table" or (
        input_layout == "auto"
        and not has_peptide_evidence
        and (
            mapped_group
            or (
                (residue is not None or mapping.amino_acid is not None)
                and (
                    any((scalar_protein, scalar_position))
                    or all((group_proteins, group_positions, leading))
                )
            )
        )
    )
    if not site_table:
        return _ResolvedMaxQuantIdentity(
            source="peptide_sites",
            protein_accession=_resolve_required_column(
                columns,
                explicit=mapping.protein_accession,
                candidates=_PROTEIN_ACCESSION_CANDIDATES,
                field_name="maxquant column_mapping.protein_accession",
            ),
            site_position=_resolve_column(
                columns,
                explicit=mapping.site_position,
                candidates=_POSITION_CANDIDATES,
                field_name="maxquant column_mapping.site_position",
                required=False,
            ),
        )

    mapped_scalar = (
        mapping.protein_accession is not None or mapping.site_position is not None
    )
    if mapped_group and mapped_scalar:
        raise PhosPyInputError(
            "MaxQuant site-table import requires one identity pair; "
            "map either protein_accession and site_position or group_proteins and group_positions"
        )
    if not mapped_group and (
        mapped_scalar or scalar_protein is not None or scalar_position is not None
    ):
        if (mapping.protein_accession is None and scalar_protein is None) or (
            mapping.site_position is None and scalar_position is None
        ):
            raise PhosPyInputError(
                "MaxQuant site-table import requires both scalar identity columns "
                "'Protein' and 'Position' (or their mappings)"
            )
        protein = _resolve_required_column(
            columns,
            explicit=mapping.protein_accession,
            candidates=("Protein",),
            field_name="maxquant column_mapping.protein_accession",
        )
        position = _resolve_required_column(
            columns,
            explicit=mapping.site_position,
            candidates=("Position",),
            field_name="maxquant column_mapping.site_position",
        )
        if (
            protein in (position, group_proteins, leading)
            or position == group_positions
        ):
            raise PhosPyInputError(
                f"MaxQuant scalar identity columns {protein!r} and {position!r} "
                "must describe one protein and position; use group_proteins and "
                "group_positions to select aligned group columns"
            )
        return _ResolvedMaxQuantIdentity(
            "scalar_pair", protein, position, group_proteins
        )

    if (mapping.group_proteins is None and group_proteins is None) or (
        mapping.group_positions is None and group_positions is None
    ):
        raise PhosPyInputError(
            "MaxQuant site-table import requires both group identity columns "
            "'Proteins' and 'Positions within proteins' (or their mappings)"
        )
    group_proteins = _resolve_required_column(
        columns,
        explicit=mapping.group_proteins,
        candidates=("Proteins",),
        field_name="maxquant column_mapping.group_proteins",
    )
    group_positions = _resolve_required_column(
        columns,
        explicit=mapping.group_positions,
        candidates=("Positions within proteins",),
        field_name="maxquant column_mapping.group_positions",
    )
    if group_proteins == group_positions:
        raise PhosPyInputError(
            "MaxQuant site-table import requires distinct group columns for "
            f"accessions and positions; both resolve to {group_proteins!r}"
        )
    leading = _resolve_column(
        columns,
        explicit=mapping.leading_proteins,
        candidates=("Leading proteins",),
        field_name="maxquant column_mapping.leading_proteins",
        required=False,
    )
    return _ResolvedMaxQuantIdentity(
        "protein_group", group_proteins, group_positions, group_proteins, leading
    )


def _filter_maxquant_rows(
    source: pd.DataFrame,
    *,
    resolved: _ResolvedMaxQuantColumns,
    contaminant_policy: str,
    reverse_policy: str,
    blank_gene_policy: str,
) -> tuple[
    pd.DataFrame, pd.DataFrame, list[list[str]], dict[str, object], tuple[str, ...]
]:
    identity = resolved.identity
    proteins = source[identity.protein_accession]
    if identity.source == "protein_group":
        # A leading accession takes precedence even when the group is malformed.
        if identity.leading_proteins is not None:
            leading = source[identity.leading_proteins]
            proteins = leading.where(leading.map(optional_text).notna(), proteins)
        carried = proteins.map(lambda value: (_identity_list(value) or [""])[0].strip())
    elif identity.source == "scalar_pair":
        carried = proteins.map(optional_text)
    else:
        carried = proteins.map(lambda value: (split_multi_value(value) or [""])[0])

    flags = pd.DataFrame(index=source.index.copy())
    source_counts: dict[str, int] = {}
    prefix_messages = []
    for name, column, prefix, output_column in (
        (
            "potential_contaminant",
            resolved.potential_contaminant,
            "CON__",
            _MAXQUANT_CONTAMINANT_OUTPUT_COLUMN,
        ),
        ("reverse", resolved.reverse, "REV__", _MAXQUANT_REVERSE_OUTPUT_COLUMN),
    ):
        explicit = resolve_flag_series(
            source, column=column, field_name=f"MaxQuant {name.replace('_', ' ')} flag"
        )
        if explicit is None:
            explicit = pd.Series(False, index=source.index, dtype=bool)
        prefix_only = carried.str.startswith(prefix, na=False) & ~explicit
        flags[output_column] = explicit | prefix_only
        source_counts[f"{name}_flag_rows"] = int(explicit.sum())
        count = int(prefix_only.sum())
        source_counts[f"{name}_prefix_rows"] = count
        if count:
            examples = _format_row_examples(
                source, resolved.row_id, prefix_only.to_numpy().nonzero()[0].tolist()
            )
            prefix_messages.append(
                f"{name.replace('_', ' ')} {prefix}: {count} row(s) ({examples})"
            )

    _raise_for_forbidden_flags(
        flags[_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN],
        policy=contaminant_policy,
        label="potential contaminant",
    )
    _raise_for_forbidden_flags(
        flags[_MAXQUANT_REVERSE_OUTPUT_COLUMN],
        policy=reverse_policy,
        label="reverse",
    )
    keep_mask = pd.Series(True, index=source.index.copy(), dtype=bool)
    if contaminant_policy == MAXQUANT_FLAG_POLICY_REMOVE:
        keep_mask &= ~flags[_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN].astype(bool)
    if reverse_policy == MAXQUANT_FLAG_POLICY_REMOVE:
        keep_mask &= ~flags[_MAXQUANT_REVERSE_OUTPUT_COLUMN].astype(bool)

    filtered = source.loc[keep_mask, :]
    filtered_flags = flags.loc[keep_mask, :]
    if filtered.empty:
        raise PhosPyInputError(
            "MaxQuant importer removed all rows after contaminant/reverse filtering"
        )

    gene_groups = [
        split_multi_value(value) for value in filtered.loc[:, resolved.gene_symbol]
    ]
    blank_genes = [position for position, genes in enumerate(gene_groups) if not genes]
    if blank_genes and blank_gene_policy == "error":
        raise PhosPyInputError(
            f"MaxQuant {resolved.gene_symbol} must contain non-empty values; "
            f"{len(blank_genes)} retained row(s) have blank gene names "
            f"in column {resolved.gene_symbol!r}; examples: "
            f"{_format_row_examples(filtered, resolved.row_id, blank_genes)}"
        )
    blank_flags = filtered_flags.take(blank_genes)
    blank_contaminants = int(blank_flags[_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN].sum())
    blank_reverse = int(blank_flags[_MAXQUANT_REVERSE_OUTPUT_COLUMN].sum())
    if blank_genes:
        has_gene = [bool(genes) for genes in gene_groups]
        filtered = filtered.iloc[has_gene]
        filtered_flags = filtered_flags.iloc[has_gene]
        gene_groups = [genes for genes in gene_groups if genes]
        if filtered.empty:
            raise PhosPyInputError(
                f"MaxQuant importer removed all {len(blank_genes)} remaining row(s) "
                f"because gene names in column {resolved.gene_symbol!r} were blank"
            )

    diagnostics: dict[str, object] = {
        **source_counts,
        "input_row_count": int(source.shape[0]),
        "potential_contaminant_column": resolved.potential_contaminant,
        "reverse_column": resolved.reverse,
        "potential_contaminant_policy": contaminant_policy,
        "reverse_policy": reverse_policy,
        "potential_contaminant_rows": int(
            flags[_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN].astype(bool).sum()
        ),
        "reverse_rows": int(flags[_MAXQUANT_REVERSE_OUTPUT_COLUMN].astype(bool).sum()),
        "removed_rows": len(source) - len(filtered),
        "retained_row_count": len(filtered),
    }
    warnings: list[str] = []
    if prefix_messages:
        warnings.append(
            "MaxQuant applied flag policies from carried accession prefixes: "
            + ", ".join(prefix_messages)
        )
    for label, column in (
        ("potential contaminant", resolved.potential_contaminant),
        ("reverse", resolved.reverse),
    ):
        if column is None:
            warnings.append(
                f"MaxQuant {label} column was not found; only prefix-derived handling was applied."
            )
    if blank_gene_policy == "remove":
        diagnostics.update(
            blank_gene_policy=blank_gene_policy,
            blank_gene_column=resolved.gene_symbol,
            blank_gene_rows_removed=len(blank_genes),
            blank_gene_contaminant_rows_removed=blank_contaminants,
            blank_gene_reverse_rows_removed=blank_reverse,
        )
    if blank_genes:
        row_label = "row" if len(blank_genes) == 1 else "rows"
        overlap = ", ".join(
            f"{count} {flag}"
            for count, flag in (
                (blank_contaminants, "potential contaminant"),
                (blank_reverse, "reverse"),
            )
            if count
        )
        warnings.append(
            f"MaxQuant removed {len(blank_genes)} {row_label} with blank gene names "
            f"in column {resolved.gene_symbol!r}."
            + (f" Flags on those rows: {overlap}." if overlap else "")
        )
    return filtered, filtered_flags, gene_groups, diagnostics, tuple(warnings)


def _adapt_maxquant_source(
    source: pd.DataFrame,
    *,
    resolved: _ResolvedMaxQuantColumns,
    flags: pd.DataFrame,
    gene_groups: list[list[str]],
) -> tuple[pd.DataFrame, dict[str, object], tuple[str, ...]]:
    adapted = source.copy(deep=True)
    source_row_numbers = [position + 1 for position in range(int(source.shape[0]))]
    site_table = resolved.identity.source != "peptide_sites"
    if site_table:
        gene_groups = [list(dict.fromkeys(genes)) for genes in gene_groups]
    gene_group_rows = sum(len(genes) > 1 for genes in gene_groups)
    identities = _resolve_row_identities(source, resolved=resolved, flags=flags)
    protein_values = [protein for protein, _ in identities]
    site_values = [",".join(sites) for _, sites in identities]
    protein_group_column = resolved.identity.group_proteins
    if resolved.identity.source == "peptide_sites":
        protein_group_column = resolved.identity.protein_accession
    protein_group_rows = (
        sum(
            multi_value_count(value) > 1
            for value in source.loc[:, protein_group_column]
        )
        if protein_group_column is not None
        else 0
    )

    adapted[_ADAPTED_ROW_ID_COLUMN] = _build_row_ids(
        source=source,
        resolved=resolved,
        protein_values=protein_values,
        site_values=site_values,
        source_row_numbers=source_row_numbers,
    )
    adapted[_ADAPTED_PROTEIN_ACCESSION_COLUMN] = protein_values
    adapted[_ADAPTED_PROTEIN_ID_COLUMN] = protein_values
    gene_symbols = [genes[0] for genes in gene_groups]
    gene_rows_selected_from_header = 0
    gene_rows_changed_from_first = 0
    header_column = (
        find_column(source.columns, _FASTA_HEADERS_COLUMN, importer_label="MaxQuant")
        if site_table and gene_group_rows
        else None
    )
    if header_column is not None:
        for position, (protein, genes, headers) in enumerate(
            zip(protein_values, gene_groups, source[header_column], strict=True)
        ):
            if len(genes) > 1:
                gene = _fasta_header_gene(headers, accession=protein, genes=genes)
                if gene is not None:
                    gene_symbols[position] = gene
                    gene_rows_selected_from_header += 1
                    gene_rows_changed_from_first += int(gene != genes[0])
    adapted[_ADAPTED_GENE_SYMBOL_COLUMN] = gene_symbols
    adapted[_ADAPTED_SITE_COLUMN] = site_values
    localisation_values, localisation_diagnostics = (
        _normalise_localisation_source_values(
            source,
            resolved=resolved,
        )
    )
    adapted[_ADAPTED_LOCALISATION_COLUMN] = pd.Series(
        localisation_values, index=adapted.index, dtype=object
    )
    if resolved.peptide_sequence is not None:
        adapted[_ADAPTED_UNIQUE_FEATURE_ID_COLUMN] = _build_unique_feature_ids(
            source=source,
            resolved=resolved,
            source_row_numbers=source_row_numbers,
        )
        peptides = _required_peptide_sequences(source, resolved.peptide_sequence)
        adapted[_ADAPTED_PEPTIDE_SEQUENCE_COLUMN] = peptides
        adapted[_ADAPTED_MODIFIED_PEPTIDE_SEQUENCE_COLUMN] = (
            peptides
            if resolved.modified_peptide_sequence is None
            else _required_peptide_sequences(source, resolved.modified_peptide_sequence)
        )
        adapted[_ADAPTED_PEPTIDE_SITE_STRING_COLUMN] = [
            ";".join(sites) for _, sites in identities
        ]
    multi_window_rows = 0
    if resolved.site_sequence is not None:
        windows = [
            str(value) if optional_text(value) is not None else None
            for value in source.loc[:, resolved.site_sequence].tolist()
        ]
        adapted[_ADAPTED_SITE_SEQUENCE_COLUMN] = windows
        multi_window_rows = sum(
            len({part.strip() for part in window.split(";") if part.strip()}) > 1
            for window in windows
            if window is not None
        )
    quantification_depth_diagnostics = _adapt_quantification_depth(
        adapted=adapted,
        source=source,
        resolved=resolved,
    )

    diagnostics = {
        "resolved_columns": _resolved_columns_payload(resolved),
        "localisation_confidence": localisation_diagnostics,
        "quantification_depth": quantification_depth_diagnostics,
        "identity_source": resolved.identity.source,
        "protein_group_rows": protein_group_rows,
        "gene_group_rows_collapsed_to_first_symbol": gene_group_rows,
        "multi_site_rows": sum(len(sites) > 1 for _, sites in identities),
        "multi_window_rows": multi_window_rows,
    }
    warnings: list[str] = []
    if (
        resolved.peptide_sequence is not None
        and resolved.modified_peptide_sequence is None
    ):
        warnings.append(
            "MaxQuant modified peptide sequence column was not found; peptide "
            "sequence was reused as modified_peptide_sequence"
        )
    if resolved.identity.source == "peptide_sites":
        diagnostics["protein_group_rows_collapsed_to_first_accession"] = (
            protein_group_rows
        )
    if protein_group_rows and resolved.identity.source == "peptide_sites":
        warnings.append(
            "MaxQuant protein-group rows were represented by the first listed "
            "protein accession for protein-scoped identity"
        )
    if site_table:
        unconfirmed_gene_rows = gene_group_rows - gene_rows_selected_from_header
        diagnostics["gene_group_rows_selected_from_header"] = (
            gene_rows_selected_from_header
        )
        diagnostics["gene_group_rows_unconfirmed"] = unconfirmed_gene_rows
        diagnostics["gene_group_rows_changed_from_first_symbol"] = (
            gene_rows_changed_from_first
        )
        if unconfirmed_gene_rows:
            warnings.append(
                f"MaxQuant retained the first listed gene symbol for "
                f"{unconfirmed_gene_rows} row(s) with unconfirmed gene labels. "
                "The label may belong to another member of the protein group "
                "and is used in display_id."
            )
    elif gene_group_rows:
        warnings.append(
            "MaxQuant gene-name group rows were represented by the first listed "
            "gene symbol, which is used in display_id."
        )
    return adapted, diagnostics, tuple(warnings)


def _fasta_header_gene(
    value: object, *, accession: str, genes: Sequence[str]
) -> str | None:
    headers = optional_text(value)
    if headers is None:
        return None
    entries = headers.split(";")
    for index, header in enumerate(entries):
        header = header.strip()
        prefix = _FASTA_HEADER_PATTERN.match(header)
        if prefix is not None and prefix["accession"] == accession:
            gene = _FASTA_GENE_PATTERN.search(header, prefix.end())
            if gene is not None and gene[1] in genes:
                # The last field in the cell may be a truncated gene symbol.
                if index == len(entries) - 1 and gene.end() == len(header):
                    return None
                return gene[1]
    return None


def _format_row_examples(
    source: pd.DataFrame, row_id_column: str | None, positions: Sequence[int]
) -> str:
    examples = []
    for position in positions[:5]:
        row_id = (
            optional_text(source[row_id_column].iloc[position])
            if row_id_column is not None
            else None
        )
        examples.append(
            f"{row_id_column}={row_id!r}"
            if row_id is not None
            else f"row_index={source.index[position]!r}"
        )
    return ", ".join(examples)


def _resolve_row_identities(
    source: pd.DataFrame, *, resolved: _ResolvedMaxQuantColumns, flags: pd.DataFrame
) -> list[tuple[str, tuple[str, ...]]]:
    identity = resolved.identity
    columns = tuple(
        dict.fromkeys(
            column
            for column in (
                identity.protein_accession,
                identity.site_position,
                identity.leading_proteins,
                resolved.amino_acid,
                resolved.modified_site,
            )
            if column is not None
        )
    )
    identities = []
    invalid_positions = []
    reasons = []
    for position, values in enumerate(
        source.loc[:, list(columns)].itertuples(index=False, name=None)
    ):
        row: dict[str, object] = dict(zip(columns, values, strict=True))
        try:
            if identity.source == "peptide_sites":
                protein = first_list_token(
                    row[identity.protein_accession],
                    field_name=f"MaxQuant {identity.protein_accession}",
                    row_position=position,
                )
                sites = _resolve_row_site_tokens(
                    row, resolved=resolved, row_position=position
                )
            else:
                protein, sites = _resolve_site_table_row(
                    row, resolved=resolved, row_position=position
                )
            identities.append((protein, sites))
        except PhosPyInputError as error:
            invalid_positions.append(position)
            if len(reasons) < 5:
                reasons.append(str(error))
    if invalid_positions:
        message = (
            f"MaxQuant invalid identity in {len(invalid_positions)} retained row(s) "
            f"using columns {', '.join(map(repr, columns))}; examples: "
            f"{_format_row_examples(source, resolved.row_id, invalid_positions)}; "
            + "; ".join(reasons)
        )
        failing_flags = flags.take(invalid_positions)
        reverse = int(failing_flags[_MAXQUANT_REVERSE_OUTPUT_COLUMN].sum())
        contaminant = int(failing_flags[_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN].sum())
        if reverse or contaminant:
            message += (
                f'. Among the failing rows, reverse_policy="flag" kept {reverse} '
                f'and contaminant_policy="flag" kept {contaminant}, and switching '
                'the corresponding policy to "remove" drops those rows.'
            )
        raise PhosPyInputError(message)
    return identities


def _resolve_site_table_row(
    row: Mapping[str, object],
    *,
    resolved: _ResolvedMaxQuantColumns,
    row_position: int,
) -> tuple[str, tuple[str, ...]]:
    identity = resolved.identity
    assert identity.site_position is not None and resolved.amino_acid is not None
    protein_cell = row[identity.protein_accession]
    position_cell = row[identity.site_position]
    residue = _normalise_residue(row[resolved.amino_acid], row_position=row_position)
    if identity.source == "scalar_pair":
        protein = _site_accession(protein_cell)
        position = _site_position(position_cell)
    else:
        proteins = [_site_accession(value) for value in _identity_list(protein_cell)]
        if not proteins:
            raise PhosPyInputError("protein group must contain a protein accession")
        positions = [_site_position(value) for value in _identity_list(position_cell)]
        if len(proteins) != len(positions):
            raise PhosPyInputError("protein and position lists must have equal lengths")
        leading = (
            [
                _site_accession(value)
                for value in _identity_list(row[identity.leading_proteins])
            ]
            if identity.leading_proteins is not None
            else []
        )
        protein = leading[0] if leading else proteins[0]
        matches = {
            coordinate
            for member, coordinate in zip(proteins, positions, strict=True)
            if member == protein
        }
        if not matches:
            raise PhosPyInputError(
                f"selected accession {protein!r} has no match in the protein group"
            )
        if len(matches) > 1:
            raise PhosPyInputError(
                f"selected accession {protein!r} has conflicting group positions"
            )
        position = matches.pop()
    sites = (f"{residue}{position}",)
    if (
        resolved.modified_site is not None
        and _parse_site_tokens(
            row[resolved.modified_site],
            field_name=f"MaxQuant {resolved.modified_site}",
            row_position=row_position,
        )
        != sites
    ):
        raise PhosPyInputError(
            f"mapped modified site in {resolved.modified_site!r} must agree with {sites[0]}"
        )
    return protein, sites


def _identity_list(value: object) -> list[str]:
    text = optional_text(value)
    return [] if text is None else _IDENTITY_LIST_SEPARATOR.split(text)


def _site_accession(value: object) -> str:
    text = optional_text(value)
    if text is None or _ACCESSION_PATTERN.fullmatch(text) is None:
        raise PhosPyInputError(f"expected one protein accession, got {value!r}")
    return text


def _site_position(value: object) -> int:
    text = optional_text(value)
    if text is not None and _SITE_POSITION_PATTERN.fullmatch(text) is not None:
        try:
            position = int(text.partition(".")[0])
        except ValueError as error:
            raise PhosPyInputError(
                f"invalid positive one-based position {value!r}"
            ) from error
        if position > 0:
            return position
    raise PhosPyInputError(f"expected a positive one-based position, got {value!r}")


def _augment_mapped_result(
    mapped_result: PhosphositeImportResult,
    *,
    adapted: pd.DataFrame,
    flags: pd.DataFrame,
    contaminant_policy: str,
    reverse_policy: str,
    resolved: _ResolvedMaxQuantColumns,
    filter_diagnostics: dict[str, object],
    adapter_diagnostics: dict[str, object],
    warnings: tuple[str, ...],
) -> PhosphositeImportResult:
    site_metadata = mapped_result.site_metadata_candidate
    peptide_evidence = mapped_result.peptide_evidence
    flag_values = flags.copy(deep=True)
    flag_values.index = pd.Index(
        adapted.loc[:, _ADAPTED_ROW_ID_COLUMN].astype(str).tolist(),
        name=_ADAPTED_ROW_ID_COLUMN,
    )
    if resolved.site_sequence is not None and resolved.peptide_sequence is None:
        # The shared importer trims optional text. Keep the original site window
        # cell so callers can inspect the complete source representation.
        windows = adapted[_ADAPTED_SITE_SEQUENCE_COLUMN].set_axis(flag_values.index)
        site_metadata["site_sequence"] = windows.loc[site_metadata.index].tolist()
    if contaminant_policy == MAXQUANT_FLAG_POLICY_FLAG:
        site_metadata[_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN] = (
            flag_values.loc[site_metadata.index, _MAXQUANT_CONTAMINANT_OUTPUT_COLUMN]
            .astype(bool)
            .tolist()
        )
        if peptide_evidence is not None:
            peptide_evidence[_MAXQUANT_CONTAMINANT_OUTPUT_COLUMN] = (
                flag_values.loc[
                    peptide_evidence.index, _MAXQUANT_CONTAMINANT_OUTPUT_COLUMN
                ]
                .astype(bool)
                .tolist()
            )
    if reverse_policy == MAXQUANT_FLAG_POLICY_FLAG:
        site_metadata[_MAXQUANT_REVERSE_OUTPUT_COLUMN] = (
            flag_values.loc[site_metadata.index, _MAXQUANT_REVERSE_OUTPUT_COLUMN]
            .astype(bool)
            .tolist()
        )
        if peptide_evidence is not None:
            peptide_evidence[_MAXQUANT_REVERSE_OUTPUT_COLUMN] = (
                flag_values.loc[peptide_evidence.index, _MAXQUANT_REVERSE_OUTPUT_COLUMN]
                .astype(bool)
                .tolist()
            )
    if resolved.quantification_depth is not None:
        depth_values = pd.Series(
            adapted.loc[:, _ADAPTED_QUANTIFICATION_DEPTH_COLUMN].to_numpy(
                dtype=float,
                copy=True,
            ),
            index=pd.Index(
                adapted.loc[:, _ADAPTED_ROW_ID_COLUMN].astype(str).tolist(),
                name=_ADAPTED_ROW_ID_COLUMN,
            ),
            name=QUANTIFICATION_DEPTH_COLUMN,
            dtype=float,
        )
        site_metadata.loc[:, QUANTIFICATION_DEPTH_COLUMN] = depth_values.loc[
            site_metadata.index
        ].to_numpy(dtype=float, copy=True)
        if peptide_evidence is not None:
            peptide_evidence.loc[:, QUANTIFICATION_DEPTH_COLUMN] = depth_values.loc[
                peptide_evidence.index
            ].to_numpy(dtype=float, copy=True)

    diagnostics = dict(mapped_result.diagnostics)
    diagnostics["maxquant"] = {
        "source_type": "maxquant_phosphosite",
        "resolved_columns": _resolved_columns_payload(resolved),
        "excluded_multiplicity_columns": resolved.excluded_multiplicity_columns,
        "filtering": filter_diagnostics,
        "adaptation": adapter_diagnostics,
    }
    combined_warnings = tuple(dict.fromkeys((*mapped_result.warnings, *warnings)))
    quality_report = _augment_quality_report(
        mapped_result.quality_report,
        resolved=resolved,
        filter_diagnostics=filter_diagnostics,
        adapter_diagnostics=adapter_diagnostics,
        contaminant_policy=contaminant_policy,
        reverse_policy=reverse_policy,
        warnings=combined_warnings,
    )
    return PhosphositeImportResult._from_owned(
        phospho_matrix_candidate=mapped_result.phospho_matrix_candidate,
        site_metadata_candidate=site_metadata,
        peptide_evidence=peptide_evidence,
        sample_column_mapping=mapped_result.sample_column_mapping,
        localisation_confidence_column=mapped_result.localisation_confidence_column,
        warnings=combined_warnings,
        diagnostics=diagnostics,
        source_name=mapped_result.source_name,
        quality_report=quality_report,
    )


def _augment_quality_report(
    mapped_report: ImporterQualityReport,
    *,
    resolved: _ResolvedMaxQuantColumns,
    filter_diagnostics: dict[str, object],
    adapter_diagnostics: dict[str, object],
    contaminant_policy: str,
    reverse_policy: str,
    warnings: tuple[str, ...],
) -> ImporterQualityReport:
    format_specific = dict(mapped_report.format_specific)
    format_specific["maxquant"] = {
        "resolved_columns": _resolved_columns_payload(resolved),
        "excluded_multiplicity_columns": resolved.excluded_multiplicity_columns,
        "filtering": dict(filter_diagnostics),
        "adaptation": dict(adapter_diagnostics),
    }
    accession_column = (
        resolved.identity.leading_proteins or resolved.identity.protein_accession
    )
    return replace(
        mapped_report,
        rows_read=_diagnostic_int(filter_diagnostics, "input_row_count"),
        rows_retained=_diagnostic_int(filter_diagnostics, "retained_row_count"),
        rows_dropped=_diagnostic_int(filter_diagnostics, "removed_rows"),
        localisation_confidence=replace(
            mapped_report.localisation_confidence,
            source_column=resolved.localisation_confidence,
        ),
        flagged_rows=ImporterFlaggedRowSummary(
            contaminant=_maxquant_flag_quality_count(
                filter_diagnostics,
                flag="potential_contaminant",
                flag_column=resolved.potential_contaminant,
                accession_column=accession_column,
                policy=contaminant_policy,
            ),
            reverse=_maxquant_flag_quality_count(
                filter_diagnostics,
                flag="reverse",
                flag_column=resolved.reverse,
                accession_column=accession_column,
                policy=reverse_policy,
            ),
            decoy=ImporterQualityCount(
                status=IMPORTER_QUALITY_STATUS_NOT_APPLICABLE,
                reason="MaxQuant importer does not parse a separate decoy flag",
            ),
        ),
        format_specific=format_specific,
        warnings=warnings,
    )


def _maxquant_flag_quality_count(
    diagnostics: dict[str, object],
    *,
    flag: str,
    flag_column: str | None,
    accession_column: str,
    policy: str,
) -> ImporterQualityCount:
    label = flag.replace("_", " ")
    reason = None
    if flag_column is None:
        reason = (
            f"MaxQuant {label} column was not found. "
            "Count derived from carried accession prefixes"
        )
    elif _diagnostic_int(diagnostics, f"{flag}_prefix_rows"):
        reason = f"{label} count includes carried accession prefix matches"
    return ImporterQualityCount(
        status=IMPORTER_QUALITY_STATUS_REPORTED,
        count=_diagnostic_int(diagnostics, f"{flag}_rows"),
        source_column=flag_column or accession_column,
        policy=policy,
        reason=reason,
    )


def _diagnostic_int(payload: dict[str, object], field_name: str) -> int:
    value = payload[field_name]
    if isinstance(value, bool) or not isinstance(value, int):
        raise PhosPyInputError(f"MaxQuant diagnostic {field_name} must be an int")
    return int(value)


def _resolve_required_column(
    columns: pd.Index,
    *,
    explicit: str | None,
    candidates: tuple[str, ...],
    field_name: str,
) -> str:
    return resolve_required_column(
        columns,
        explicit=explicit,
        candidates=candidates,
        field_name=field_name,
        importer_label="MaxQuant",
        validate_column_name=validate_optional_maxquant_column_name,
    )


def _resolve_column(
    columns: pd.Index,
    *,
    explicit: str | None,
    candidates: tuple[str, ...],
    field_name: str,
    required: bool,
) -> str | None:
    return resolve_column(
        columns,
        explicit=explicit,
        candidates=candidates,
        field_name=field_name,
        importer_label="MaxQuant",
        required=required,
        validate_column_name=validate_optional_maxquant_column_name,
    )


def _resolve_intensity_columns(
    source: pd.DataFrame,
    value: Mapping[str, str] | Sequence[str] | None,
    *,
    intensity_column_prefixes: Sequence[str],
) -> tuple[dict[str, str], int]:
    excluded = 0
    families: Counter[str] = Counter()
    if value is None:
        prefixes = normalise_intensity_column_prefixes(
            intensity_column_prefixes, request_label="maxquant"
        )
        candidates: list[str] = []
        unpaired: Counter[str] = Counter()
        for column in source.columns.astype(str):
            prefix = next((p for p in prefixes if column.startswith(p)), None)
            if prefix is None:
                continue
            suffix = _MULTIPLICITY_SUFFIX.search(column)
            if suffix is None:
                candidates.append(column)
                families[prefix] += 1
            elif column[: suffix.start()] in source.columns:
                excluded += 1
            else:
                unpaired[prefix] += 1
        if unpaired:
            raise PhosPyInputError(
                "MaxQuant multiplicity columns lack unsuffixed counterparts "
                f"({_format_prefix_counts(unpaired)}). Pass intensity_columns."
            )
        if not candidates:
            raise PhosPyInputError(
                "MaxQuant importer could not infer intensity columns. Pass intensity_columns."
            )
        source = pd.DataFrame(columns=pd.Index(candidates))
    mapping = resolve_intensity_columns(
        source,
        value,
        intensity_column_prefixes=intensity_column_prefixes,
        importer_label="MaxQuant",
        request_label="maxquant",
        mapping_class_name="MaxQuantColumnMapping",
        reject_duplicate_inferred_sample_ids=True,
    )
    if value is None:
        if len(families) > 1:
            raise PhosPyInputError(
                "MaxQuant matched multiple intensity prefixes "
                f"({_format_prefix_counts(families)}). Pass intensity_columns."
            )
        _check_nested_sample_names(set(mapping.values()))
    return mapping, excluded


def _format_prefix_counts(counts: Counter[str]) -> str:
    return ", ".join(f"{prefix!r}: {count}" for prefix, count in counts.items())


def _check_nested_sample_names(names: set[str]) -> None:
    nested = sum(
        any(
            name[: boundary.start()] in names or name[boundary.end() :] in names
            for boundary in re.finditer(r"\s+", name)
        )
        for name in names
    )
    if nested:
        raise PhosPyInputError(
            "MaxQuant sample names nest at whitespace boundaries "
            f"(nested: {nested}, non-nested: {len(names) - nested}). "
            "MaxQuant also uses this pattern for label totals and label-resolved "
            "columns. Pass intensity_columns."
        )


def _resolve_quantification_depth_kind(
    value: object,
    *,
    source_column: str | None,
) -> QuantificationDepthKind | None:
    if source_column is None:
        if value is None:
            return None
        raise PhosPyInputError(
            "maxquant column_mapping.quantification_depth_kind requires "
            "column_mapping.quantification_depth"
        )
    if not isinstance(value, str) or value.strip() not in (
        SUPPORTED_QUANTIFICATION_DEPTH_KINDS
    ):
        supported = ", ".join(
            repr(item) for item in SUPPORTED_QUANTIFICATION_DEPTH_KINDS
        )
        raise PhosPyInputError(
            "maxquant column_mapping.quantification_depth_kind must be one of "
            f"{supported} when column_mapping.quantification_depth is provided"
        )
    return cast(QuantificationDepthKind, value.strip())


def _raise_for_forbidden_flags(
    values: pd.Series,
    *,
    policy: str,
    label: str,
) -> None:
    raise_for_forbidden_flags(
        values,
        policy=policy,
        error_policy=MAXQUANT_FLAG_POLICY_ERROR,
        importer_label="MaxQuant",
        label=label,
    )


def _resolve_row_site_tokens(
    row: Mapping[str, object],
    *,
    resolved: _ResolvedMaxQuantColumns,
    row_position: int,
) -> tuple[str, ...]:
    if resolved.modified_site is not None:
        return _parse_site_tokens(
            row[resolved.modified_site],
            field_name=f"MaxQuant {resolved.modified_site}",
            row_position=row_position,
        )
    site_position = resolved.identity.site_position
    if resolved.amino_acid is None or site_position is None:
        raise PhosPyInputError(
            "MaxQuant importer requires modified_site or amino_acid/site_position"
        )
    residue_tokens = split_multi_value(row[resolved.amino_acid])
    position_tokens = split_multi_value(row[site_position])
    if not residue_tokens or len(residue_tokens) != len(position_tokens):
        raise PhosPyInputError(
            "MaxQuant amino_acid and site_position columns must describe the same "
            f"number of site tokens; row_position={row_position}, "
            f"amino_acid={row[resolved.amino_acid]!r}, "
            f"site_position={row[site_position]!r}"
        )
    raw_site = ";".join(
        f"{_normalise_residue(residue, row_position=row_position)}"
        f"{_normalise_position(position, row_position=row_position)}"
        for residue, position in zip(residue_tokens, position_tokens, strict=True)
    )
    return _parse_site_tokens(
        raw_site,
        field_name="MaxQuant amino_acid/site_position",
        row_position=row_position,
    )


def _parse_site_tokens(
    value: object,
    *,
    field_name: str,
    row_position: int,
) -> tuple[str, ...]:
    return tuple(
        token.token
        for token in parse_phospho_site_tokens(
            value,
            field_name=f"{field_name} row_position={row_position}",
        )
    )


def _normalise_residue(value: object, *, row_position: int) -> str:
    token = required_text(
        value,
        field_name="MaxQuant amino_acid",
        row_position=row_position,
    ).upper()
    if token not in {"S", "T", "Y"}:
        raise PhosPyInputError(
            "MaxQuant amino_acid values must be one of 'S', 'T', or 'Y'; "
            f"row_position={row_position}, value={value!r}"
        )
    return token


def _normalise_position(
    value: object, *, row_position: int, field_name: str = "MaxQuant site_position"
) -> int:
    token = required_text(
        value,
        field_name=field_name,
        row_position=row_position,
    )
    try:
        position_value = float(token)
    except ValueError as exc:
        raise PhosPyInputError(
            f"{field_name} values must be positive integers; "
            f"row_position={row_position}, value={value!r}"
        ) from exc
    if not math.isfinite(position_value) or not position_value.is_integer():
        raise PhosPyInputError(
            f"{field_name} values must be positive integers; "
            f"row_position={row_position}, value={value!r}"
        )
    position = int(position_value)
    if position < 1:
        raise PhosPyInputError(
            f"{field_name} values must be positive integers; "
            f"row_position={row_position}, value={value!r}"
        )
    return int(position)


def _site_probability_at_position(
    value: str, peptide_position: object, row_residue: str, row_position: int
) -> object:
    position = _normalise_position(
        peptide_position,
        row_position=row_position,
        field_name=f"MaxQuant {_POSITION_IN_PEPTIDE_COLUMN}",
    )
    residues = _PEPTIDE_RESIDUE_PATTERN.findall(value)
    if position > len(residues):
        raise PhosPyInputError(
            f"position {position} exceeds peptide length {len(residues)}"
        )
    residue = residues[position - 1]
    if residue[0].upper() != row_residue:
        raise PhosPyInputError(
            f"position {position} points to {residue[0].upper()!r}, expected {row_residue!r}"
        )
    token = _LOCALISATION_PROBABILITY_TOKEN_PATTERN.fullmatch(residue)
    if token is None:
        return None
    probability = float(token.group(1))
    return probability if 0 <= probability <= 1 else value


def _normalise_localisation_source_values(
    source: pd.DataFrame, *, resolved: _ResolvedMaxQuantColumns
) -> tuple[list[object], dict[str, object]]:
    source_column = resolved.localisation_confidence
    site_table = resolved.identity.source != "peptide_sites"
    peptide_position_column = (
        find_column(
            source.columns, _POSITION_IN_PEPTIDE_COLUMN, importer_label="MaxQuant"
        )
        if site_table
        else None
    )
    normalised: list[object] = []
    rules: set[str] = set()
    invalid_positions: list[int] = []
    reasons: list[str] = []
    for row_position, value in enumerate(source.loc[:, source_column].tolist()):
        if (
            site_table
            and isinstance(value, str)
            and (_LOCALISATION_PROBABILITY_TOKEN_PATTERN.search(value) is not None)
        ):
            if peptide_position_column is None:
                raise PhosPyInputError(
                    f"MaxQuant site-table localisation from {source_column!r} "
                    f"probability strings requires {_POSITION_IN_PEPTIDE_COLUMN!r}"
                )
            assert resolved.amino_acid is not None
            try:
                probability = _site_probability_at_position(
                    value,
                    source[peptide_position_column].iloc[row_position],
                    str(source[resolved.amino_acid].iloc[row_position]).strip().upper(),
                    row_position,
                )
            except PhosPyInputError as error:
                invalid_positions.append(row_position)
                if len(reasons) < 5:
                    reasons.append(str(error))
                continue
            normalised.append(probability)
            rules.add("probability_at_position_in_peptide")
            continue
        parsed_probability_string = _parse_maxquant_probability_tokens(value)
        if parsed_probability_string is None:
            normalised.append(value)
            rules.add("direct")
        else:
            normalised.append(parsed_probability_string)
            rules.add("minimum_candidate_probability")
    if invalid_positions:
        raise PhosPyInputError(
            f"MaxQuant invalid localisation in {len(invalid_positions)} retained row(s) "
            f"using columns {peptide_position_column!r}, {source_column!r}, "
            f"{resolved.amino_acid!r}; examples: "
            f"{_format_row_examples(source, resolved.row_id, invalid_positions)}; "
            + "; ".join(reasons)
        )
    diagnostics = {"source_column": source_column, "rules": sorted(rules)}
    return normalised, diagnostics


def _parse_maxquant_probability_tokens(value: object) -> float | None:
    if not isinstance(value, str):
        return None
    matches = _LOCALISATION_PROBABILITY_TOKEN_PATTERN.findall(value)
    if not matches:
        return None
    probabilities: list[float] = []
    for match in matches:
        try:
            numeric = float(match)
        except ValueError:
            return None
        if not math.isfinite(numeric) or numeric < 0.0 or numeric > 1.0:
            return None
        probabilities.append(numeric)
    if not probabilities:
        return None
    return float(min(probabilities))


def _required_peptide_sequences(source: pd.DataFrame, column: str) -> list[str]:
    return [
        required_text(
            value,
            field_name=f"MaxQuant {column}",
            row_position=position,
        )
        for position, value in enumerate(source.loc[:, column])
    ]


def _adapt_quantification_depth(
    *,
    adapted: pd.DataFrame,
    source: pd.DataFrame,
    resolved: _ResolvedMaxQuantColumns,
) -> dict[str, object]:
    if resolved.quantification_depth is None:
        return {
            "status": "not_mapped",
            "source_column": None,
            "output_column": QUANTIFICATION_DEPTH_COLUMN,
            "quantification_depth_kind": None,
        }
    values = _normalise_quantification_depth_source_values(
        source.loc[:, resolved.quantification_depth],
        source_column=resolved.quantification_depth,
    )
    adapted.loc[:, _ADAPTED_QUANTIFICATION_DEPTH_COLUMN] = pd.Series(
        values,
        index=adapted.index.copy(),
        dtype=float,
    )
    return {
        "status": "reported",
        "source_column": resolved.quantification_depth,
        "adapted_column": _ADAPTED_QUANTIFICATION_DEPTH_COLUMN,
        "output_column": QUANTIFICATION_DEPTH_COLUMN,
        "quantification_depth_kind": resolved.quantification_depth_kind,
        "row_count": int(len(values)),
        "missing_count": 0,
        "minimum_count": float(min(values)),
        "maximum_count": float(max(values)),
    }


def _normalise_quantification_depth_source_values(
    series: pd.Series,
    *,
    source_column: str,
) -> list[float]:
    return [
        _normalise_quantification_depth_value(
            value,
            source_column=source_column,
            row_position=position,
        )
        for position, value in enumerate(series.tolist())
    ]


def _normalise_quantification_depth_value(
    value: object,
    *,
    source_column: str,
    row_position: int,
) -> float:
    field_name = f"MaxQuant {source_column} quantification_depth"
    if _is_missing_quantification_depth_value(value):
        raise PhosPyInputError(
            f"{field_name} must not contain missing values; row_position={row_position}"
        )
    if isinstance(value, bool) or type(value).__name__ == "bool_":
        raise PhosPyInputError(
            f"{field_name} must contain numeric count values, not booleans; "
            f"row_position={row_position}, offending_value={value!r}"
        )
    try:
        numeric = float(str(value).strip())
    except (TypeError, ValueError) as exc:
        raise PhosPyInputError(
            f"{field_name} must contain numeric count values; "
            f"row_position={row_position}, offending_value={value!r}"
        ) from exc
    if not math.isfinite(numeric):
        raise PhosPyInputError(
            f"{field_name} must contain finite numeric count values; "
            f"row_position={row_position}, offending_value={value!r}"
        )
    if numeric < 1.0:
        raise PhosPyInputError(
            f"{field_name} values must be >= 1; "
            f"row_position={row_position}, offending_value={value!r}"
        )
    if not math.isclose(
        numeric,
        round(numeric),
        rel_tol=0.0,
        abs_tol=QUANTIFICATION_DEPTH_INTEGER_TOLERANCE,
    ):
        raise PhosPyInputError(
            f"{field_name} count values must be integer-valued within tolerance "
            f"{QUANTIFICATION_DEPTH_INTEGER_TOLERANCE:g}; "
            f"row_position={row_position}, offending_value={value!r}"
        )
    return float(round(numeric))


def _is_missing_quantification_depth_value(value: object) -> bool:
    if is_missing(value):
        return True
    if isinstance(value, str):
        return value.strip().lower() in {"", "na", "n/a", "nan", "null"}
    return False


def _build_row_ids(
    *,
    source: pd.DataFrame,
    resolved: _ResolvedMaxQuantColumns,
    protein_values: list[str],
    site_values: list[str],
    source_row_numbers: list[int],
) -> list[str]:
    return build_row_ids(
        source=source,
        explicit_column=resolved.row_id,
        protein_values=protein_values,
        site_values=site_values,
        source_row_numbers=source_row_numbers,
        importer_label="MaxQuant",
        generated_prefix="maxquant",
    )


def _build_unique_feature_ids(
    *,
    source: pd.DataFrame,
    resolved: _ResolvedMaxQuantColumns,
    source_row_numbers: list[int],
) -> list[str]:
    return build_unique_feature_ids(
        source=source,
        explicit_column=resolved.unique_feature_id,
        source_row_numbers=source_row_numbers,
        importer_label="MaxQuant",
        generated_prefix="maxquant",
    )


def _resolved_columns_payload(resolved: _ResolvedMaxQuantColumns) -> dict[str, object]:
    return {
        "protein_accession": resolved.identity.protein_accession,
        "gene_symbol": resolved.gene_symbol,
        "modified_site": resolved.modified_site,
        "amino_acid": resolved.amino_acid,
        "site_position": resolved.identity.site_position,
        "group_proteins": resolved.identity.group_proteins,
        "leading_proteins": resolved.identity.leading_proteins,
        "localisation_confidence": resolved.localisation_confidence,
        "peptide_sequence": resolved.peptide_sequence,
        "modified_peptide_sequence": resolved.modified_peptide_sequence,
        "intensity_columns": dict(resolved.intensity_columns),
        "potential_contaminant": resolved.potential_contaminant,
        "reverse": resolved.reverse,
        "row_id": resolved.row_id,
        "unique_feature_id": resolved.unique_feature_id,
        "site_sequence": resolved.site_sequence,
        "quantification_depth": resolved.quantification_depth,
        "quantification_depth_kind": resolved.quantification_depth_kind,
    }


def _require_non_empty_unique_columns(source: pd.DataFrame) -> None:
    require_non_empty_unique_columns(source, importer_label="MaxQuant")


__all__ = [
    "MaxQuantColumnMapping",
    "MaxQuantPhosphositeImportRequest",
    "MaxQuantPhosphositeImporter",
    "import_maxquant_site_table",
]
