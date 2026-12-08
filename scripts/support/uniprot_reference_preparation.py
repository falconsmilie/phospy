#!/usr/bin/env python3
"""Build a pinned UniProtKB/Swiss-Prot phosphosite reference from release files.

Standard library only. Nothing in this module imports PhosPy, so every value it
derives is independent of the code the mapping benchmark tests.

The module reads three members of a Swiss-Prot release archive:

- ``uniprot_sprot.dat.gz``: entries in flat-file format;
- ``uniprot_sprot.fasta.gz``: canonical sequences;
- ``uniprot_sprot_varsplic.fasta.gz``: isoform sequences.

It writes one reference directory with four data files:

- ``sequences.fasta``: canonical and isoform records, copied line for line;
- ``accessions.tsv``: every accession and isoform ID the reference can classify;
- ``phospho_annotations.tsv``: phosphoserine, phosphothreonine and
  phosphotyrosine ``MOD_RES`` annotations with their evidence;
- ``isoform_projection.tsv``: stretches an isoform shares with its canonical
  sequence, built from ``VAR_SEQ`` features.

Rules are documented in
``benchmarks/uniprot_phosphosite_mapping/reference-and-fixture.md``.
"""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from typing import TextIO

REFERENCE_SCHEMA_VERSION = "uniprot-phosphosite-reference-v1"

SEQUENCES_FILENAME = "sequences.fasta"
ACCESSIONS_FILENAME = "accessions.tsv"
ANNOTATIONS_FILENAME = "phospho_annotations.tsv"
PROJECTION_FILENAME = "isoform_projection.tsv"
REFERENCE_MANIFEST_FILENAME = "reference_manifest.json"

PHOSPHO_MODIFICATIONS: Mapping[str, str] = {
    "Phosphoserine": "S",
    "Phosphothreonine": "T",
    "Phosphotyrosine": "Y",
}
_MICROBIAL_INFECTION_PREFIX = "(Microbial infection) "
_PHOSPHO_MODIFICATION_WORD = re.compile(
    "|".join(rf"\b{re.escape(name)}\b" for name in PHOSPHO_MODIFICATIONS),
    re.IGNORECASE,
)
QUALIFYING_EVIDENCE_CODES: tuple[str, ...] = ("ECO:0000269", "ECO:0007744")

ACCESSION_CLASS_CANONICAL = "canonical"
ACCESSION_CLASS_ISOFORM = "isoform"
ACCESSION_CLASS_DISPLAYED_ISOFORM = "displayed_isoform"
ACCESSION_CLASS_SECONDARY_ISOFORM = "secondary_isoform"
ACCESSION_CLASS_AMBIGUOUS_SECONDARY_ISOFORM = "ambiguous_secondary_isoform"
ACCESSION_CLASS_MISSING_ISOFORM = "missing_isoform"
ACCESSION_CLASS_SECONDARY = "secondary"
ACCESSION_CLASS_AMBIGUOUS_SECONDARY = "ambiguous_secondary"

COORDINATE_BASIS_CANONICAL = "canonical"
COORDINATE_BASIS_ISOFORM = "isoform"

PROJECTION_VERIFIED = "vsp_reconstruction_verified"
PROJECTION_FAILED = "vsp_reconstruction_failed"

ISOFORM_SOURCE_DISPLAYED = "Displayed"
ISOFORM_SOURCE_EXTERNAL = "External"
ISOFORM_SOURCE_NOT_DESCRIBED = "Not described"

ACCESSION_COLUMNS: tuple[str, ...] = (
    "accession",
    "accession_class",
    "entry_accessions",
    "entry_names",
    "sequence_id",
    "sequence_length",
    "isoform_sequence_source",
    "isoform_projection",
    "primary_isoform_ids",
)
ANNOTATION_COLUMNS: tuple[str, ...] = (
    "entry_accession",
    "sequence_id",
    "coordinate_basis",
    "position",
    "modification",
    "annotated_residue",
    "sequence_residue",
    "comparable",
    "qualifying",
    "qualifying_evidence",
    "other_evidence",
    "note",
)
PROJECTION_COLUMNS: tuple[str, ...] = (
    "isoform_id",
    "canonical_accession",
    "isoform_start",
    "isoform_end",
    "canonical_start",
    "canonical_end",
)

_FEATURE_KEYS = frozenset({"MOD_RES", "VAR_SEQ"})
_QUALIFIER_START = re.compile(r"^/(note|evidence|id)=")
_TAXONOMY_ID = re.compile(r"NCBI_TaxID=(\d+)")
_SEQUENCE_VERSION = re.compile(r"sequence version (\d+)\.")
_ENTRY_VERSION = re.compile(r"entry version (\d+)\.")
_ISOFORM_IDS = re.compile(r"IsoId=([^;]+);")
_ISOFORM_SOURCE = re.compile(r"Sequence=([^;]+);")
_ISOFORM_NAME = re.compile(r"Name=([^;{]+)")
_MOD_RES_LOCATION = re.compile(
    r"^(?:(?P<isoform>[A-Z0-9]+-[0-9]+):)?(?P<position>[0-9]+)$"
)
_VAR_SEQ_LOCATION = re.compile(r"^(?P<start>[0-9]+)(?:\.\.(?P<end>[0-9]+))?$")
_VAR_SEQ_MISSING = re.compile(r"^Missing(?: \(|$)")
_VAR_SEQ_REPLACEMENT = re.compile(
    r"^(?P<original>[A-Z ]+?) -> (?P<replacement>[A-Z ]+?)(?: \(|$)"
)
_EVIDENCE_TAG = re.compile(r"^(?P<code>ECO:[0-9]{7})(?:\|(?P<source>\S.*))?$")
_FASTA_ORGANISM = re.compile(r" OX=(\d+)(?: |$)")
_VSP_ID = re.compile(r"^VSP_[0-9]+$")


class ReferencePreparationError(Exception):
    """The release files do not have the structure the reference rules assume."""


@dataclass(frozen=True)
class FlatFileFeature:
    """One ``FT`` feature of an entry, with qualifier text unwrapped."""

    key: str
    location: str
    qualifiers: Mapping[str, str]


@dataclass(frozen=True)
class IsoformDeclaration:
    """One isoform from an entry's ``ALTERNATIVE PRODUCTS`` comment."""

    name: str
    isoform_ids: tuple[str, ...]
    sequence_source: str

    @property
    def variant_ids(self) -> tuple[str, ...]:
        parts = tuple(part.strip() for part in self.sequence_source.split(","))
        if all(_VSP_ID.match(part) for part in parts):
            return parts
        return ()


@dataclass(frozen=True)
class FlatFileEntry:
    """The parts of one flat-file entry the reference needs."""

    entry_name: str
    accessions: tuple[str, ...]
    taxonomy_id: int | None
    sequence_version: int | None
    entry_version: int | None
    entry_date: str | None
    isoforms: tuple[IsoformDeclaration, ...]
    features: tuple[FlatFileFeature, ...]
    sequence: str

    @property
    def primary_accession(self) -> str:
        return self.accessions[0]


@dataclass(frozen=True)
class FastaRecord:
    """One FASTA record with its sequence lines kept exactly as read."""

    header: str
    sequence_lines: tuple[str, ...]

    @property
    def accession(self) -> str:
        parts = self.header.split("|")
        if len(parts) < 3:
            raise ReferencePreparationError(
                f"FASTA header is not in UniProt form: {self.header!r}"
            )
        return parts[1]

    @property
    def sequence(self) -> str:
        return "".join(self.sequence_lines)

    @property
    def taxonomy_id(self) -> int | None:
        match = _FASTA_ORGANISM.search(self.header)
        return int(match.group(1)) if match else None


@dataclass(frozen=True)
class AccessionRow:
    """One row of ``accessions.tsv``: how the reference classifies an identifier.

    ``sequence_id`` names the FASTA record to evaluate on and is empty for
    classes without a sequence. ``entry_accessions`` names every owning entry.
    """

    accession: str
    accession_class: str
    entry_accessions: tuple[str, ...]
    entry_names: tuple[str, ...]
    sequence_id: str
    sequence_length: int | None
    isoform_sequence_source: str
    isoform_projection: str
    primary_isoform_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class AnnotationRow:
    """One row of ``phospho_annotations.tsv``: one phospho ``MOD_RES`` feature.

    ``position`` indexes the sequence named by ``sequence_id``.
    ``coordinate_basis`` says whether that is the canonical sequence or an
    isoform.
    """

    entry_accession: str
    sequence_id: str
    coordinate_basis: str
    position: int
    modification: str
    annotated_residue: str
    sequence_residue: str
    comparable: bool
    qualifying: bool
    qualifying_evidence: tuple[str, ...]
    other_evidence: tuple[str, ...]
    note: str


@dataclass(frozen=True)
class ProjectionRow:
    """One row of ``isoform_projection.tsv``: an unchanged stretch.

    Coordinates are one-based and inclusive. The residues are identical on the
    isoform and on the canonical sequence.
    """

    isoform_id: str
    canonical_accession: str
    isoform_start: int
    isoform_end: int
    canonical_start: int
    canonical_end: int


@dataclass(frozen=True)
class PhosphositeReference:
    """A prepared reference: sequences, accession classes and annotations."""

    taxonomy_id: int
    entry_accessions: tuple[str, ...]
    fasta_records: tuple[FastaRecord, ...]
    accession_rows: tuple[AccessionRow, ...]
    annotation_rows: tuple[AnnotationRow, ...]
    projection_rows: tuple[ProjectionRow, ...]
    excluded_phospho_like_by_entry: Mapping[str, int]
    checks: Mapping[str, int] = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Flat-file parsing
# ---------------------------------------------------------------------------


def iter_flatfile_entry_lines(handle: TextIO) -> Iterator[list[str]]:
    """Yield the lines of each entry, without the terminating ``//`` line."""

    block: list[str] = []
    for raw_line in handle:
        line = raw_line.rstrip("\r\n")
        if line == "//":
            if block:
                yield block
            block = []
        else:
            block.append(line)
    if block:
        raise ReferencePreparationError(
            "flat file ends inside an entry: the last entry has no '//' terminator"
        )


def entry_lines_taxonomy_id(lines: Sequence[str]) -> int | None:
    """Return the NCBI taxonomy ID on the entry's ``OX`` line."""

    for line in lines:
        if line.startswith("OX   "):
            match = _TAXONOMY_ID.search(line)
            if match:
                return int(match.group(1))
    return None


def entry_lines_accessions(lines: Sequence[str]) -> tuple[str, ...]:
    """Return every accession on the entry's ``AC`` lines, primary first."""

    text = " ".join(line[5:] for line in lines if line.startswith("AC   "))
    return tuple(part.strip() for part in text.split(";") if part.strip())


def parse_flatfile_entry(lines: Sequence[str]) -> FlatFileEntry:
    """Parse the fields of one entry that the reference rules use."""

    entry_name = ""
    sequence_version: int | None = None
    entry_version: int | None = None
    entry_date: str | None = None
    alternative_products: list[str] = []
    in_alternative_products = False
    features: list[FlatFileFeature] = []
    feature_key: str | None = None
    feature_location = ""
    feature_text: list[str] = []
    sequence_parts: list[str] = []
    in_sequence = False

    def close_feature() -> None:
        nonlocal feature_key, feature_location, feature_text
        if feature_key is not None:
            features.append(
                FlatFileFeature(
                    key=feature_key,
                    location=feature_location,
                    qualifiers=_parse_qualifiers(feature_text),
                )
            )
        feature_key = None
        feature_location = ""
        feature_text = []

    for line in lines:
        if in_sequence:
            sequence_parts.append(line.replace(" ", ""))
            continue
        code = line[:2]
        if code == "ID":
            fields = line.split()
            if len(fields) < 2:
                raise ReferencePreparationError(f"malformed ID line: {line!r}")
            entry_name = fields[1]
        elif code == "DT":
            sequence_match = _SEQUENCE_VERSION.search(line)
            entry_match = _ENTRY_VERSION.search(line)
            if sequence_match:
                sequence_version = int(sequence_match.group(1))
            if entry_match:
                entry_version = int(entry_match.group(1))
                entry_date = line[5:16]
        elif code == "CC":
            body = line[5:]
            if body.startswith("-!- "):
                in_alternative_products = body.startswith("-!- ALTERNATIVE PRODUCTS:")
            elif body.startswith("---"):
                in_alternative_products = False
            elif in_alternative_products:
                alternative_products.append(body)
        elif code == "FT":
            in_alternative_products = False
            if line[5:6] not in ("", " "):
                close_feature()
                key, _, location = line[5:].partition(" ")
                if key in _FEATURE_KEYS:
                    feature_key = key
                    feature_location = location.strip()
            elif feature_key is not None:
                feature_text.append(line[21:])
        elif code == "SQ":
            close_feature()
            in_sequence = True
        else:
            in_alternative_products = False
    close_feature()

    accessions = entry_lines_accessions(lines)
    if not entry_name or not accessions:
        raise ReferencePreparationError(
            f"entry without ID or AC line near {lines[:1]!r}"
        )
    return FlatFileEntry(
        entry_name=entry_name,
        accessions=accessions,
        taxonomy_id=entry_lines_taxonomy_id(lines),
        sequence_version=sequence_version,
        entry_version=entry_version,
        entry_date=entry_date,
        isoforms=_parse_isoform_declarations(alternative_products, entry_name),
        features=tuple(features),
        sequence="".join(sequence_parts),
    )


def _parse_qualifiers(text_lines: Sequence[str]) -> dict[str, str]:
    """Unwrap ``/note``, ``/evidence`` and ``/id`` qualifiers of one feature."""

    qualifiers: dict[str, str] = {}
    current: str | None = None
    for text in text_lines:
        start = _QUALIFIER_START.match(text)
        if start:
            name = str(start.group(1))
            if name in qualifiers:
                raise ReferencePreparationError(
                    f"feature repeats qualifier /{name}: {text_lines!r}"
                )
            qualifiers[name] = text[start.end() :]
            current = name
        elif current is not None:
            qualifiers[current] += " " + text.strip()
    return {key: _strip_quotes(value) for key, value in qualifiers.items()}


def _strip_quotes(value: str) -> str:
    stripped = value.strip()
    if len(stripped) >= 2 and stripped.startswith('"') and stripped.endswith('"'):
        return stripped[1:-1]
    return stripped


def _parse_isoform_declarations(
    body_lines: Sequence[str],
    entry_name: str,
) -> tuple[IsoformDeclaration, ...]:
    """Parse ``Name=``, ``IsoId=`` and ``Sequence=`` of each declared isoform."""

    blocks: list[list[str]] = []
    for body in body_lines:
        if body.startswith("    Name="):
            blocks.append([body.strip()])
        elif blocks:
            blocks[-1].append(body.strip())
    declarations: list[IsoformDeclaration] = []
    for block in blocks:
        text = " ".join(block)
        ids_match = _ISOFORM_IDS.search(text)
        source_match = _ISOFORM_SOURCE.search(text)
        name_match = _ISOFORM_NAME.search(text)
        if ids_match is None or source_match is None or name_match is None:
            raise ReferencePreparationError(
                f"{entry_name}: isoform block without Name, IsoId or Sequence: {text!r}"
            )
        declarations.append(
            IsoformDeclaration(
                name=name_match.group(1).strip(),
                isoform_ids=tuple(
                    part.strip() for part in ids_match.group(1).split(",")
                ),
                sequence_source=" ".join(source_match.group(1).split()),
            )
        )
    return tuple(declarations)


def read_fasta_records(handle: TextIO) -> Iterator[FastaRecord]:
    """Yield FASTA records, keeping header text and sequence lines unchanged."""

    header: str | None = None
    sequence_lines: list[str] = []
    for raw_line in handle:
        line = raw_line.rstrip("\r\n")
        if line.startswith(">"):
            if header is not None:
                yield FastaRecord(header=header, sequence_lines=tuple(sequence_lines))
            header = line[1:]
            sequence_lines = []
        elif line:
            if header is None:
                raise ReferencePreparationError("FASTA text starts without a header")
            sequence_lines.append(line)
    if header is not None:
        yield FastaRecord(header=header, sequence_lines=tuple(sequence_lines))


# ---------------------------------------------------------------------------
# Evidence and annotation rules
# ---------------------------------------------------------------------------


def split_evidence_tags(evidence: str) -> tuple[str, ...]:
    """Split an ``/evidence`` value into ``ECO:code`` or ``ECO:code|source`` tags."""

    tags = tuple(part.strip() for part in evidence.split(",") if part.strip())
    for tag in tags:
        if _EVIDENCE_TAG.match(tag) is None:
            raise ReferencePreparationError(f"unrecognised evidence tag: {tag!r}")
    return tags


def evidence_tag_code(tag: str) -> str:
    """Return the ECO code of one evidence tag."""

    return tag.split("|", maxsplit=1)[0]


def phospho_modification(note: str) -> str | None:
    """Return the phospho modification a ``MOD_RES`` note names, if any.

    Match the text before the first semicolon after removing the optional
    microbial infection qualifier.
    """

    modification = note.split(";", maxsplit=1)[0].strip()
    modification = modification.removeprefix(_MICROBIAL_INFECTION_PREFIX)
    return modification if modification in PHOSPHO_MODIFICATIONS else None


# ---------------------------------------------------------------------------
# Isoform projection
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SequenceEdit:
    """One ``VAR_SEQ`` edit: canonical residues ``start`` to ``end`` are replaced.

    ``replacement`` is empty for a deletion. ``original`` is the replaced text
    the feature states, when it states one.
    """

    start: int
    end: int
    replacement: str
    original: str | None


def _var_seq_edit(feature: FlatFileFeature, entry_name: str) -> SequenceEdit:
    location = _VAR_SEQ_LOCATION.match(feature.location)
    if location is None:
        raise ReferencePreparationError(
            f"{entry_name}: VAR_SEQ location not understood: {feature.location!r}"
        )
    start = int(location.group("start"))
    end = int(location.group("end") or start)
    note = feature.qualifiers.get("note", "")
    if _VAR_SEQ_MISSING.match(note):
        return SequenceEdit(start=start, end=end, replacement="", original=None)
    replacement = _VAR_SEQ_REPLACEMENT.match(note)
    if replacement is None:
        raise ReferencePreparationError(
            f"{entry_name}: VAR_SEQ note not understood: {note!r}"
        )
    return SequenceEdit(
        start=start,
        end=end,
        replacement=replacement.group("replacement").replace(" ", ""),
        original=replacement.group("original").replace(" ", ""),
    )


def project_isoform(
    canonical_sequence: str,
    edits: Sequence[SequenceEdit],
) -> tuple[str, tuple[tuple[int, int, int, int], ...]] | None:
    """Apply ``VAR_SEQ`` edits to a canonical sequence.

    Returns the isoform sequence and the unchanged stretches as
    ``(isoform_start, isoform_end, canonical_start, canonical_end)`` with
    one-based inclusive coordinates. Returns ``None`` when the edits overlap,
    leave the sequence, or contradict the canonical residues they replace.
    Residues inside a replacement are never reported as shared, even when the
    replacement repeats part of the original.
    """

    parts: list[str] = []
    segments: list[tuple[int, int, int, int]] = []
    canonical_next = 1
    isoform_next = 1
    for edit in sorted(edits, key=lambda item: (item.start, item.end)):
        if edit.start < canonical_next or edit.end > len(canonical_sequence):
            return None
        if edit.start > edit.end:
            return None
        original = canonical_sequence[edit.start - 1 : edit.end]
        if edit.original is not None and edit.original != original:
            return None
        if edit.start > canonical_next:
            shared = canonical_sequence[canonical_next - 1 : edit.start - 1]
            parts.append(shared)
            segments.append(
                (
                    isoform_next,
                    isoform_next + len(shared) - 1,
                    canonical_next,
                    edit.start - 1,
                )
            )
            isoform_next += len(shared)
        parts.append(edit.replacement)
        isoform_next += len(edit.replacement)
        canonical_next = edit.end + 1
    if canonical_next <= len(canonical_sequence):
        shared = canonical_sequence[canonical_next - 1 :]
        parts.append(shared)
        segments.append(
            (
                isoform_next,
                isoform_next + len(shared) - 1,
                canonical_next,
                len(canonical_sequence),
            )
        )
    return "".join(parts), tuple(segments)


# ---------------------------------------------------------------------------
# Reference assembly
# ---------------------------------------------------------------------------


def build_reference(
    *,
    entries: Sequence[FlatFileEntry],
    canonical_records: Sequence[FastaRecord],
    isoform_records: Sequence[FastaRecord],
    taxonomy_id: int,
) -> PhosphositeReference:
    """Assemble the reference for every entry of one organism.

    ``entries`` and both record lists must already be restricted to the
    organism. Release order is preserved, so identical inputs give identical
    output files.
    """

    primary: dict[str, FlatFileEntry] = {}
    for entry in entries:
        if entry.taxonomy_id != taxonomy_id:
            raise ReferencePreparationError(
                f"{entry.entry_name} has taxonomy ID {entry.taxonomy_id}, "
                f"expected {taxonomy_id}"
            )
        if entry.primary_accession in primary:
            raise ReferencePreparationError(
                f"primary accession {entry.primary_accession} occurs twice"
            )
        primary[entry.primary_accession] = entry

    canonical_by_accession = _records_by_accession(canonical_records, "canonical FASTA")
    isoform_by_accession = _records_by_accession(isoform_records, "isoform FASTA")
    if set(canonical_by_accession) != set(primary):
        missing = sorted(set(primary) - set(canonical_by_accession))[:5]
        extra = sorted(set(canonical_by_accession) - set(primary))[:5]
        raise ReferencePreparationError(
            "canonical FASTA accessions differ from flat-file primary accessions: "
            f"missing={missing} extra={extra}"
        )
    for accession, entry in primary.items():
        if canonical_by_accession[accession].sequence != entry.sequence:
            raise ReferencePreparationError(
                f"{accession}: canonical FASTA sequence differs from the SQ block"
            )
    overlap = set(canonical_by_accession) & set(isoform_by_accession)
    if overlap:
        raise ReferencePreparationError(
            f"accessions in both FASTA files: {sorted(overlap)[:5]}"
        )

    declarations = _isoform_declarations(entries)
    undeclared = sorted(set(isoform_by_accession) - set(declarations))
    if undeclared:
        raise ReferencePreparationError(
            f"isoform FASTA records without a declaration: {undeclared[:5]}"
        )

    projection_rows: list[ProjectionRow] = []
    projection_status: dict[str, str] = {}
    for isoform_id, record in isoform_by_accession.items():
        owners = [
            (entry, declaration)
            for entry, declaration in declarations[isoform_id]
            if declaration.variant_ids and declaration.isoform_ids[0] == isoform_id
        ]
        segments = None
        owner_accession = ""
        if len(owners) == 1:
            entry, declaration = owners[0]
            owner_accession = entry.primary_accession
            segments = _verified_projection(entry, declaration, record.sequence)
        if segments is None:
            projection_status[isoform_id] = PROJECTION_FAILED
            continue
        projection_status[isoform_id] = PROJECTION_VERIFIED
        projection_rows.extend(
            ProjectionRow(
                isoform_id=isoform_id,
                canonical_accession=owner_accession,
                isoform_start=segment[0],
                isoform_end=segment[1],
                canonical_start=segment[2],
                canonical_end=segment[3],
            )
            for segment in segments
        )

    sequences: dict[str, str] = {
        accession: record.sequence
        for accession, record in canonical_by_accession.items()
    }
    sequences.update(
        (accession, record.sequence)
        for accession, record in isoform_by_accession.items()
    )

    accession_rows = _accession_rows(
        entries=entries,
        primary=primary,
        declarations=declarations,
        sequences=sequences,
        isoform_ids_with_sequence=frozenset(isoform_by_accession),
        projection_status=projection_status,
    )
    displayed_isoform_ids = frozenset(
        row.accession
        for row in accession_rows
        if row.accession_class == ACCESSION_CLASS_DISPLAYED_ISOFORM
    )
    annotation_rows, excluded_phospho_like_by_entry = _annotation_rows(
        entries=entries,
        sequences=sequences,
        displayed_isoform_ids=displayed_isoform_ids,
    )

    checks = {
        "canonical_sequences_equal_to_flat_file": len(primary),
        "isoform_sequences_reconstructed_from_var_seq": sum(
            1 for status in projection_status.values() if status == PROJECTION_VERIFIED
        ),
        "isoform_sequences_not_reconstructed": sum(
            1 for status in projection_status.values() if status == PROJECTION_FAILED
        ),
    }
    return PhosphositeReference(
        taxonomy_id=taxonomy_id,
        entry_accessions=tuple(primary),
        fasta_records=(*canonical_records, *isoform_records),
        accession_rows=accession_rows,
        annotation_rows=annotation_rows,
        projection_rows=tuple(projection_rows),
        excluded_phospho_like_by_entry=excluded_phospho_like_by_entry,
        checks=checks,
    )


def _records_by_accession(
    records: Iterable[FastaRecord],
    label: str,
) -> dict[str, FastaRecord]:
    by_accession: dict[str, FastaRecord] = {}
    for record in records:
        if record.accession in by_accession:
            raise ReferencePreparationError(
                f"{label} repeats accession {record.accession}"
            )
        by_accession[record.accession] = record
    return by_accession


def _isoform_declarations(
    entries: Sequence[FlatFileEntry],
) -> dict[str, list[tuple[FlatFileEntry, IsoformDeclaration]]]:
    declarations: dict[str, list[tuple[FlatFileEntry, IsoformDeclaration]]] = {}
    for entry in entries:
        for declaration in entry.isoforms:
            for isoform_id in declaration.isoform_ids:
                declarations.setdefault(isoform_id, []).append((entry, declaration))
    return declarations


def _verified_projection(
    entry: FlatFileEntry,
    declaration: IsoformDeclaration,
    isoform_sequence: str,
) -> tuple[tuple[int, int, int, int], ...] | None:
    """Return shared segments only if the edits rebuild the isoform exactly."""

    features_by_id: dict[str, FlatFileFeature] = {}
    for feature in entry.features:
        if feature.key == "VAR_SEQ":
            features_by_id[feature.qualifiers.get("id", "")] = feature
    edits: list[SequenceEdit] = []
    for variant_id in declaration.variant_ids:
        feature = features_by_id.get(variant_id)
        if feature is None:
            return None
        edits.append(_var_seq_edit(feature, entry.entry_name))
    projected = project_isoform(entry.sequence, edits)
    if projected is None or projected[0] != isoform_sequence:
        return None
    return projected[1]


def _accession_rows(
    *,
    entries: Sequence[FlatFileEntry],
    primary: Mapping[str, FlatFileEntry],
    declarations: Mapping[str, list[tuple[FlatFileEntry, IsoformDeclaration]]],
    sequences: Mapping[str, str],
    isoform_ids_with_sequence: frozenset[str],
    projection_status: Mapping[str, str],
) -> tuple[AccessionRow, ...]:
    rows: dict[str, AccessionRow] = {}

    for accession, entry in primary.items():
        rows[accession] = AccessionRow(
            accession=accession,
            accession_class=ACCESSION_CLASS_CANONICAL,
            entry_accessions=(accession,),
            entry_names=(entry.entry_name,),
            sequence_id=accession,
            sequence_length=len(entry.sequence),
            isoform_sequence_source="",
            isoform_projection="",
        )

    for isoform_id, owners in declarations.items():
        if isoform_id in rows:
            raise ReferencePreparationError(
                f"isoform ID {isoform_id} is also a primary accession"
            )
        rows[isoform_id] = _isoform_accession_row(
            isoform_id=isoform_id,
            owners=owners,
            sequences=sequences,
            isoform_ids_with_sequence=isoform_ids_with_sequence,
            projection_status=projection_status,
        )

    secondary: dict[str, list[FlatFileEntry]] = {}
    for entry in entries:
        for accession in entry.accessions[1:]:
            secondary.setdefault(accession, []).append(entry)
    for accession, owners_list in secondary.items():
        if accession in rows:
            raise ReferencePreparationError(
                f"secondary accession {accession} is also a primary accession "
                "or an isoform ID"
            )
        rows[accession] = AccessionRow(
            accession=accession,
            accession_class=(
                ACCESSION_CLASS_SECONDARY
                if len(owners_list) == 1
                else ACCESSION_CLASS_AMBIGUOUS_SECONDARY
            ),
            entry_accessions=tuple(entry.primary_accession for entry in owners_list),
            entry_names=tuple(entry.entry_name for entry in owners_list),
            sequence_id="",
            sequence_length=None,
            isoform_sequence_source="",
            isoform_projection="",
        )
    return tuple(rows[accession] for accession in sorted(rows))


def _isoform_accession_row(
    *,
    isoform_id: str,
    owners: Sequence[tuple[FlatFileEntry, IsoformDeclaration]],
    sequences: Mapping[str, str],
    isoform_ids_with_sequence: frozenset[str],
    projection_status: Mapping[str, str],
) -> AccessionRow:
    """Classify one isoform ID from every declaration that names it.

    An isoform ID can be declared by several entries, for example with a
    sequence in one and as ``External`` in another. A declaration can also list
    several IDs: the first is the isoform's own ID and the rest are secondary
    isoform IDs. The class follows the first rule that applies.
    """

    owner_entries = {entry.primary_accession: entry for entry, _ in owners}
    sources = tuple(
        dict.fromkeys(declaration.sequence_source for _, declaration in owners)
    )
    displayed_by = [
        entry
        for entry, declaration in owners
        if declaration.sequence_source == ISOFORM_SOURCE_DISPLAYED
        and declaration.isoform_ids[0] == isoform_id
    ]
    aliased = tuple(
        dict.fromkeys(
            declaration.isoform_ids[0]
            for _, declaration in owners
            if declaration.isoform_ids[0] != isoform_id
            and (
                declaration.variant_ids
                or declaration.sequence_source == ISOFORM_SOURCE_DISPLAYED
            )
        )
    )
    sequence_id = ""
    projection = ""
    primary_isoform_ids: tuple[str, ...] = ()
    if len(displayed_by) > 1:
        raise ReferencePreparationError(
            f"isoform ID {isoform_id} is the displayed isoform of several entries"
        )
    if isoform_id in isoform_ids_with_sequence:
        accession_class = ACCESSION_CLASS_ISOFORM
        sequence_id = isoform_id
        projection = projection_status[isoform_id]
    elif displayed_by:
        accession_class = ACCESSION_CLASS_DISPLAYED_ISOFORM
        sequence_id = displayed_by[0].primary_accession
    elif aliased:
        accession_class = (
            ACCESSION_CLASS_SECONDARY_ISOFORM
            if len(aliased) == 1
            else ACCESSION_CLASS_AMBIGUOUS_SECONDARY_ISOFORM
        )
        primary_isoform_ids = aliased
    else:
        accession_class = ACCESSION_CLASS_MISSING_ISOFORM
    return AccessionRow(
        accession=isoform_id,
        accession_class=accession_class,
        entry_accessions=tuple(owner_entries),
        entry_names=tuple(entry.entry_name for entry in owner_entries.values()),
        sequence_id=sequence_id,
        sequence_length=len(sequences[sequence_id]) if sequence_id else None,
        isoform_sequence_source=" | ".join(sources),
        isoform_projection=projection,
        primary_isoform_ids=primary_isoform_ids,
    )


def _annotation_rows(
    *,
    entries: Sequence[FlatFileEntry],
    sequences: Mapping[str, str],
    displayed_isoform_ids: frozenset[str],
) -> tuple[tuple[AnnotationRow, ...], Mapping[str, int]]:
    rows: list[AnnotationRow] = []
    excluded_phospho_like_by_entry: Counter[str] = Counter()
    for entry in entries:
        for feature in entry.features:
            if feature.key != "MOD_RES":
                continue
            note = feature.qualifiers.get("note", "")
            modification = phospho_modification(note)
            if modification is None:
                if _PHOSPHO_MODIFICATION_WORD.search(note):
                    excluded_phospho_like_by_entry[entry.primary_accession] += 1
                continue
            location = _MOD_RES_LOCATION.match(feature.location)
            if location is None:
                raise ReferencePreparationError(
                    f"{entry.entry_name}: MOD_RES location not understood: "
                    f"{feature.location!r}"
                )
            position = int(location.group("position"))
            isoform_id = location.group("isoform")
            if isoform_id in displayed_isoform_ids:
                raise ReferencePreparationError(
                    f"{entry.entry_name}: phospho MOD_RES at {feature.location} "
                    "uses unsupported displayed isoform coordinates"
                )
            if isoform_id is None:
                sequence_id = entry.primary_accession
                basis = COORDINATE_BASIS_CANONICAL
            else:
                sequence_id = isoform_id
                basis = COORDINATE_BASIS_ISOFORM
            sequence = sequences.get(sequence_id, "")
            sequence_residue = (
                sequence[position - 1] if 1 <= position <= len(sequence) else ""
            )
            annotated_residue = PHOSPHO_MODIFICATIONS[modification]
            tags = split_evidence_tags(feature.qualifiers.get("evidence", ""))
            qualifying = tuple(
                tag
                for tag in tags
                if evidence_tag_code(tag) in QUALIFYING_EVIDENCE_CODES
            )
            rows.append(
                AnnotationRow(
                    entry_accession=entry.primary_accession,
                    sequence_id=sequence_id,
                    coordinate_basis=basis,
                    position=position,
                    modification=modification,
                    annotated_residue=annotated_residue,
                    sequence_residue=sequence_residue,
                    comparable=sequence_residue == annotated_residue,
                    qualifying=bool(qualifying),
                    qualifying_evidence=qualifying,
                    other_evidence=tuple(tag for tag in tags if tag not in qualifying),
                    note=note,
                )
            )
    return tuple(rows), excluded_phospho_like_by_entry


# ---------------------------------------------------------------------------
# Subset selection
# ---------------------------------------------------------------------------


def select_entries(
    reference: PhosphositeReference,
    entry_accessions: Sequence[str],
) -> PhosphositeReference:
    """Restrict a reference to the given entries.

    Accession classes keep the values computed over the whole organism. A
    secondary accession shared with an entry outside the subset therefore stays
    ambiguous, and its ``entry_accessions`` still names every owning entry.
    """

    available = set(reference.entry_accessions)
    unknown = [
        accession for accession in entry_accessions if accession not in available
    ]
    if unknown:
        raise ReferencePreparationError(
            f"entries not in the organism reference: {unknown}"
        )
    selected = set(entry_accessions)
    accession_rows = tuple(
        row
        for row in reference.accession_rows
        if selected.intersection(row.entry_accessions)
    )
    for row in accession_rows:
        outside = [
            accession for accession in row.entry_accessions if accession not in selected
        ]
        if row.sequence_id and outside:
            raise ReferencePreparationError(
                f"{row.accession} has a sequence and is also declared by "
                f"{outside}; add those entries to the selection"
            )
    sequence_ids = {
        row.accession
        for row in accession_rows
        if row.accession_class in (ACCESSION_CLASS_CANONICAL, ACCESSION_CLASS_ISOFORM)
    }
    return PhosphositeReference(
        taxonomy_id=reference.taxonomy_id,
        entry_accessions=tuple(
            accession
            for accession in reference.entry_accessions
            if accession in selected
        ),
        fasta_records=tuple(
            record
            for record in reference.fasta_records
            if record.accession in sequence_ids
        ),
        accession_rows=accession_rows,
        annotation_rows=tuple(
            row for row in reference.annotation_rows if row.entry_accession in selected
        ),
        projection_rows=tuple(
            row for row in reference.projection_rows if row.isoform_id in sequence_ids
        ),
        excluded_phospho_like_by_entry={
            accession: count
            for accession, count in reference.excluded_phospho_like_by_entry.items()
            if accession in selected
        },
        checks=dict(reference.checks),
    )


# ---------------------------------------------------------------------------
# Serialisation
# ---------------------------------------------------------------------------


def render_fasta(records: Sequence[FastaRecord]) -> bytes:
    """Render FASTA records with LF line endings and unchanged line content."""

    lines: list[str] = []
    for record in records:
        lines.append(">" + record.header)
        lines.extend(record.sequence_lines)
    return _lines_to_bytes(lines)


def render_accessions(rows: Sequence[AccessionRow]) -> bytes:
    lines = ["\t".join(ACCESSION_COLUMNS)]
    for row in rows:
        lines.append(
            _tsv_line(
                (
                    row.accession,
                    row.accession_class,
                    ";".join(row.entry_accessions),
                    ";".join(row.entry_names),
                    row.sequence_id,
                    "" if row.sequence_length is None else str(row.sequence_length),
                    row.isoform_sequence_source,
                    row.isoform_projection,
                    ";".join(row.primary_isoform_ids),
                )
            )
        )
    return _lines_to_bytes(lines)


def render_annotations(rows: Sequence[AnnotationRow]) -> bytes:
    lines = ["\t".join(ANNOTATION_COLUMNS)]
    for row in rows:
        lines.append(
            _tsv_line(
                (
                    row.entry_accession,
                    row.sequence_id,
                    row.coordinate_basis,
                    str(row.position),
                    row.modification,
                    row.annotated_residue,
                    row.sequence_residue,
                    _bool_text(row.comparable),
                    _bool_text(row.qualifying),
                    ";".join(row.qualifying_evidence),
                    ";".join(row.other_evidence),
                    row.note,
                )
            )
        )
    return _lines_to_bytes(lines)


def render_projection(rows: Sequence[ProjectionRow]) -> bytes:
    lines = ["\t".join(PROJECTION_COLUMNS)]
    for row in rows:
        lines.append(
            _tsv_line(
                (
                    row.isoform_id,
                    row.canonical_accession,
                    str(row.isoform_start),
                    str(row.isoform_end),
                    str(row.canonical_start),
                    str(row.canonical_end),
                )
            )
        )
    return _lines_to_bytes(lines)


def _bool_text(value: bool) -> str:
    return "true" if value else "false"


def _tsv_line(values: Sequence[str]) -> str:
    for value in values:
        if "\t" in value or "\n" in value or "\r" in value:
            raise ReferencePreparationError(
                f"value cannot be written to a TSV cell: {value!r}"
            )
    return "\t".join(values)


def _lines_to_bytes(lines: Sequence[str]) -> bytes:
    return ("\n".join(lines) + "\n").encode("utf-8")


# ---------------------------------------------------------------------------
# Coverage summary
# ---------------------------------------------------------------------------


def coverage_summary(reference: PhosphositeReference) -> dict[str, object]:
    """Count what the reference contains, for the manifest."""

    class_counts = Counter(row.accession_class for row in reference.accession_rows)
    missing_sources = Counter(
        row.isoform_sequence_source
        for row in reference.accession_rows
        if row.accession_class == ACCESSION_CLASS_MISSING_ISOFORM
    )
    projection_counts = Counter(
        row.isoform_projection
        for row in reference.accession_rows
        if row.accession_class == ACCESSION_CLASS_ISOFORM
    )
    annotations = reference.annotation_rows
    qualifying = [row for row in annotations if row.qualifying]
    comparable_qualifying = [row for row in qualifying if row.comparable]
    return {
        "entries": len(reference.entry_accessions),
        "sequence_records": len(reference.fasta_records),
        "accession_classes": dict(sorted(class_counts.items())),
        "missing_isoform_sequence_sources": dict(sorted(missing_sources.items())),
        "isoform_projection": dict(sorted(projection_counts.items())),
        "isoform_projection_segments": len(reference.projection_rows),
        "phospho_annotations": len(annotations),
        "excluded_phospho_like_features": sum(
            reference.excluded_phospho_like_by_entry.values()
        ),
        "phospho_annotations_by_coordinate_basis": dict(
            sorted(Counter(row.coordinate_basis for row in annotations).items())
        ),
        "phospho_annotations_not_comparable": sum(
            1 for row in annotations if not row.comparable
        ),
        "qualifying_annotations": len(qualifying),
        "qualifying_annotations_by_modification": dict(
            sorted(Counter(row.modification for row in qualifying).items())
        ),
        "qualifying_annotations_by_coordinate_basis": dict(
            sorted(Counter(row.coordinate_basis for row in qualifying).items())
        ),
        "qualifying_annotations_comparable": len(comparable_qualifying),
        "qualifying_sites": len(
            {(row.sequence_id, row.position) for row in comparable_qualifying}
        ),
        "entries_with_qualifying_annotation": len(
            {row.entry_accession for row in qualifying}
        ),
        "non_qualifying_annotations": len(annotations) - len(qualifying),
    }
