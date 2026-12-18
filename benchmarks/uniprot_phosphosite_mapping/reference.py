"""Read a pinned UniProtKB phosphosite reference directory.

The directory layout is the one described in ``reference-and-fixture.md``,
section 2.2. The fixture subset and the staged whole-organism reference share
it, so one loader serves both. Standard library only: nothing is imported from
the preparation scripts, and no file is read that the manifest does not pin by
size and SHA-256.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

MANIFEST_FILE_NAME = "reference_manifest.json"
MANIFEST_SCHEMA_VERSION = "uniprot-phosphosite-reference-v1"
SEQUENCES_FILE_NAME = "sequences.fasta"
ACCESSIONS_FILE_NAME = "accessions.tsv"
ANNOTATIONS_FILE_NAME = "phospho_annotations.tsv"
PROJECTION_FILE_NAME = "isoform_projection.tsv"
REFERENCE_DATA_FILES = (
    SEQUENCES_FILE_NAME,
    ACCESSIONS_FILE_NAME,
    ANNOTATIONS_FILE_NAME,
    PROJECTION_FILE_NAME,
)

SCOPE_ORGANISM = "organism"
SCOPE_ENTRY_SUBSET = "entry_subset"

CLASS_CANONICAL = "canonical"
CLASS_ISOFORM = "isoform"
CLASS_DISPLAYED_ISOFORM = "displayed_isoform"
CLASS_SECONDARY_ISOFORM = "secondary_isoform"
CLASS_AMBIGUOUS_SECONDARY_ISOFORM = "ambiguous_secondary_isoform"
CLASS_MISSING_ISOFORM = "missing_isoform"
CLASS_SECONDARY = "secondary"
CLASS_AMBIGUOUS_SECONDARY = "ambiguous_secondary"
# The two classes below concern identifiers the reference does not list. They
# are decided here, at comparison time.
CLASS_UNDECLARED_ISOFORM = "undeclared_isoform"
CLASS_NOT_IN_REFERENCE = "not_in_reference"

LISTED_ACCESSION_CLASSES = frozenset(
    {
        CLASS_CANONICAL,
        CLASS_ISOFORM,
        CLASS_DISPLAYED_ISOFORM,
        CLASS_SECONDARY_ISOFORM,
        CLASS_AMBIGUOUS_SECONDARY_ISOFORM,
        CLASS_MISSING_ISOFORM,
        CLASS_SECONDARY,
        CLASS_AMBIGUOUS_SECONDARY,
    }
)
# Classes whose accession resolves to exactly one pinned sequence.
SEQUENCE_BEARING_CLASSES = frozenset(
    {CLASS_CANONICAL, CLASS_ISOFORM, CLASS_DISPLAYED_ISOFORM}
)

BASIS_CANONICAL = "canonical"
BASIS_ISOFORM = "isoform"

_ACCESSION_COLUMNS = (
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
_ANNOTATION_COLUMNS = (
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
_PROJECTION_COLUMNS = (
    "isoform_id",
    "canonical_accession",
    "isoform_start",
    "isoform_end",
    "canonical_start",
    "canonical_end",
)
_ISOFORM_STYLE_ID = re.compile(r"(?P<base>[A-Z0-9]+)-(?P<number>[0-9]+)")


class PinnedReferenceError(Exception):
    """The reference directory is missing, altered or internally inconsistent."""


class ReferenceScopeError(PinnedReferenceError):
    """An accession cannot be classified within the scope the manifest states."""


@dataclass(frozen=True, slots=True)
class AccessionRecord:
    accession: str
    accession_class: str
    entry_accessions: tuple[str, ...]
    sequence_id: str | None
    sequence_length: int | None


@dataclass(frozen=True, slots=True)
class PhosphoAnnotation:
    entry_accession: str
    sequence_id: str
    coordinate_basis: str
    position: int
    modification: str
    comparable: bool
    qualifying: bool
    qualifying_evidence: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class ProjectionSegment:
    canonical_accession: str
    isoform_start: int
    isoform_end: int
    canonical_start: int
    canonical_end: int


@dataclass(frozen=True, slots=True)
class CanonicalProjection:
    canonical_accession: str
    canonical_position: int
    canonical_residue: str


@dataclass(frozen=True, slots=True)
class WindowConvention:
    flank: int
    width: int
    padding: str


@dataclass(frozen=True, slots=True)
class PinnedReference:
    """A verified reference directory, indexed for per-site lookups."""

    manifest: Mapping[str, Any]
    manifest_sha256: str
    file_identities: tuple[Mapping[str, Any], ...]
    sequences: Mapping[str, str]
    accessions: Mapping[str, AccessionRecord]
    annotations: Mapping[tuple[str, str, int], tuple[PhosphoAnnotation, ...]]
    projections: Mapping[str, tuple[ProjectionSegment, ...]]
    scope_kind: str
    declared_absent_accessions: frozenset[str]
    window: WindowConvention
    taxonomy_id: int

    def classify(self, accession: str) -> str:
        """Return the accession class, deciding the two unlisted classes here.

        A whole-organism reference can call any accession it does not list
        absent. A subset is complete for its own entries only, so an unknown
        accession is absent only when the manifest declares it so. Any other
        unknown accession stops the run: classifying it would be a guess.
        """

        record = self.accessions.get(accession)
        if record is not None:
            return record.accession_class
        if (
            self.scope_kind == SCOPE_ENTRY_SUBSET
            and accession not in self.declared_absent_accessions
        ):
            raise ReferenceScopeError(
                f"accession {accession!r} is not listed in {ACCESSIONS_FILE_NAME} and "
                "is not declared absent by the subset reference manifest; a subset "
                "reference cannot tell whether it belongs to the organism reference"
            )
        match = _ISOFORM_STYLE_ID.fullmatch(accession)
        if match is not None:
            base = self.accessions.get(match["base"])
            if base is not None and base.accession_class == CLASS_CANONICAL:
                return CLASS_UNDECLARED_ISOFORM
        return CLASS_NOT_IN_REFERENCE

    def project_to_canonical(
        self, isoform_id: str, position: int
    ) -> CanonicalProjection | None:
        """Map an isoform position to its canonical position, when evidenced.

        The position must lie inside a shared segment of
        ``isoform_projection.tsv``. Equal position numbers or equal windows are
        never used as evidence.
        """

        for segment in self.projections.get(isoform_id, ()):
            if segment.isoform_start <= position <= segment.isoform_end:
                canonical_position = segment.canonical_start + (
                    position - segment.isoform_start
                )
                canonical_sequence = self.sequences[segment.canonical_accession]
                canonical_residue = canonical_sequence[canonical_position - 1]
                isoform_residue = self.sequences[isoform_id][position - 1]
                if canonical_residue != isoform_residue:
                    raise PinnedReferenceError(
                        f"projection segment of {isoform_id} maps position "
                        f"{position} ({isoform_residue}) to "
                        f"{segment.canonical_accession} position "
                        f"{canonical_position} ({canonical_residue}); a shared "
                        "segment must carry the same residue"
                    )
                return CanonicalProjection(
                    canonical_accession=segment.canonical_accession,
                    canonical_position=canonical_position,
                    canonical_residue=canonical_residue,
                )
        return None

    def comparable_annotations(
        self, sequence_id: str, coordinate_basis: str, position: int
    ) -> tuple[PhosphoAnnotation, ...]:
        """Annotations at one position whose annotated residue is on the sequence."""

        found = self.annotations.get((sequence_id, coordinate_basis, position), ())
        return tuple(annotation for annotation in found if annotation.comparable)

    def identity(self) -> dict[str, Any]:
        """Describe the reference for the report, without local paths."""

        source = _mapping(self.manifest, "source")
        scope = _mapping(self.manifest, "scope")
        return {
            "reference_id": self.manifest.get("reference_id"),
            "manifest_schema_version": self.manifest.get("manifest_schema_version"),
            "manifest_sha256": self.manifest_sha256,
            "database": source.get("database"),
            "release": source.get("release"),
            "release_date": source.get("release_date"),
            "licence": _mapping(source, "licence").get("name"),
            "attribution": source.get("attribution"),
            "organism": dict(_mapping(self.manifest, "organism")),
            "scope": {
                "kind": self.scope_kind,
                "entry_count": scope.get("entry_count"),
                "declared_absent_accessions": sorted(self.declared_absent_accessions),
            },
            "files": [dict(identity) for identity in self.file_identities],
        }


def load_reference(
    directory: Path, *, expected_manifest_path: Path | None = None
) -> PinnedReference:
    """Verify and index a reference directory, optionally against a manifest pin."""

    if not directory.is_dir():
        raise PinnedReferenceError(f"reference directory not found: {directory}")
    manifest_path = directory / MANIFEST_FILE_NAME
    if not manifest_path.is_file():
        raise PinnedReferenceError(f"reference manifest not found: {manifest_path}")
    manifest, manifest_bytes = _read_manifest(manifest_path)
    if expected_manifest_path is not None:
        try:
            expected = expected_manifest_path.resolve()
            same_manifest = (
                expected.is_relative_to(directory.resolve())
                or expected == manifest_path.resolve()
                or (expected.exists() and manifest_path.samefile(expected))
            )
        except (OSError, RuntimeError) as error:
            raise PinnedReferenceError(
                f"cannot resolve reference manifest {expected_manifest_path}: {error}"
            ) from error
        if same_manifest:
            raise PinnedReferenceError(
                "--expected-reference-manifest must be a distinct file outside "
                f"the reference directory: {expected}"
            )
        _require_matching_manifest(manifest, expected)
    if manifest.get("manifest_schema_version") != MANIFEST_SCHEMA_VERSION:
        raise PinnedReferenceError(
            "unsupported reference manifest schema: "
            f"{manifest.get('manifest_schema_version')!r}"
        )

    texts: dict[str, str] = {}
    identities: list[Mapping[str, Any]] = []
    declared = {entry["relative_path"]: entry for entry in manifest["files"]}
    for name in REFERENCE_DATA_FILES:
        if name not in declared:
            raise PinnedReferenceError(f"reference manifest does not list {name}")
        text, identity = _read_pinned_file(directory / name, declared[name])
        texts[name] = text
        identities.append(identity)

    sequences = _parse_fasta(texts[SEQUENCES_FILE_NAME])
    accessions = _parse_accessions(texts[ACCESSIONS_FILE_NAME], sequences)
    annotations = _parse_annotations(texts[ANNOTATIONS_FILE_NAME], sequences)
    projections = _parse_projections(texts[PROJECTION_FILE_NAME], sequences)

    scope = _mapping(manifest, "scope")
    scope_kind = scope.get("kind")
    if scope_kind not in (SCOPE_ORGANISM, SCOPE_ENTRY_SUBSET):
        raise PinnedReferenceError(f"unsupported reference scope: {scope_kind!r}")
    declared_absent: frozenset[str] = frozenset(
        entry["accession"]
        for entry in scope.get("declared_absent_accessions", ())
        if entry.get("absent_from_organism_reference", True) is True
    )
    listed_and_absent = sorted(declared_absent & accessions.keys())
    if listed_and_absent:
        raise PinnedReferenceError(
            "accessions are both listed and declared absent: "
            + ", ".join(listed_and_absent)
        )

    return PinnedReference(
        manifest=manifest,
        manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(),
        file_identities=tuple(identities),
        sequences=sequences,
        accessions=accessions,
        annotations=annotations,
        projections=projections,
        scope_kind=scope_kind,
        declared_absent_accessions=declared_absent,
        window=_window_convention(manifest),
        taxonomy_id=int(_mapping(manifest, "organism")["taxonomy_id"]),
    )


def _read_manifest(path: Path) -> tuple[dict[str, Any], bytes]:
    try:
        data = path.read_bytes()
        manifest = json.loads(data.decode("utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise PinnedReferenceError(
            f"cannot read reference manifest {path}: {error}"
        ) from error
    if not isinstance(manifest, dict):
        raise PinnedReferenceError(
            f"reference manifest {path} must contain a JSON object"
        )
    return manifest, data


def _require_matching_manifest(
    manifest: Mapping[str, Any], expected_manifest_path: Path
) -> None:
    expected, _ = _read_manifest(expected_manifest_path)
    if manifest == expected:
        return
    missing = object()
    differing = sorted(
        key
        for key in manifest.keys() | expected.keys()
        if manifest.get(key, missing) != expected.get(key, missing)
    )
    raise PinnedReferenceError(
        f"reference manifest differs from {expected_manifest_path} "
        f"in {', '.join(differing)}"
    )


def _read_pinned_file(
    path: Path, declared: Mapping[str, Any]
) -> tuple[str, Mapping[str, Any]]:
    if not path.is_file():
        raise PinnedReferenceError(f"reference file not found: {path}")
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if len(data) != declared["size_bytes"] or digest != declared["sha256"]:
        raise PinnedReferenceError(
            f"{path.name} does not match the reference manifest: size {len(data)} "
            f"and sha256 {digest}, expected size {declared['size_bytes']} and "
            f"sha256 {declared['sha256']}"
        )
    identity = {
        "relative_path": path.name,
        "size_bytes": len(data),
        "sha256": digest,
        "record_count": declared.get("record_count"),
    }
    return data.decode("utf-8"), identity


def _parse_fasta(text: str) -> dict[str, str]:
    sequences: dict[str, str] = {}
    accession: str | None = None
    parts: list[str] = []

    def close_record() -> None:
        if accession is not None:
            sequences[accession] = "".join(parts)

    for line in text.splitlines():
        if line.startswith(">"):
            close_record()
            fields = line[1:].split("|")
            if len(fields) < 3 or not fields[1]:
                raise PinnedReferenceError(f"unsupported FASTA header: {line!r}")
            accession = fields[1]
            if accession in sequences:
                raise PinnedReferenceError(
                    f"{SEQUENCES_FILE_NAME} has more than one record for {accession}"
                )
            parts = []
        elif line:
            if accession is None:
                raise PinnedReferenceError(
                    f"{SEQUENCES_FILE_NAME} has sequence text before the first header"
                )
            parts.append(line)
    close_record()
    return sequences


def _read_table(
    text: str, *, name: str, columns: tuple[str, ...]
) -> list[dict[str, str]]:
    reader = csv.reader(io.StringIO(text), delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader, None)
    if header is None or tuple(header) != columns:
        raise PinnedReferenceError(
            f"{name} has columns {header!r}, expected {list(columns)!r}"
        )
    rows: list[dict[str, str]] = []
    for number, cells in enumerate(reader, start=2):
        if len(cells) != len(columns):
            raise PinnedReferenceError(
                f"{name} line {number} has {len(cells)} cells, expected {len(columns)}"
            )
        rows.append(dict(zip(columns, cells, strict=True)))
    return rows


def _parse_accessions(
    text: str, sequences: Mapping[str, str]
) -> dict[str, AccessionRecord]:
    records: dict[str, AccessionRecord] = {}
    for row in _read_table(text, name=ACCESSIONS_FILE_NAME, columns=_ACCESSION_COLUMNS):
        accession = row["accession"]
        accession_class = row["accession_class"]
        if accession in records:
            raise PinnedReferenceError(
                f"{ACCESSIONS_FILE_NAME} lists {accession} more than once"
            )
        if accession_class not in LISTED_ACCESSION_CLASSES:
            raise PinnedReferenceError(
                f"{ACCESSIONS_FILE_NAME} gives {accession} the unknown class "
                f"{accession_class!r}"
            )
        sequence_id = row["sequence_id"] or None
        sequence_length = int(row["sequence_length"]) if sequence_id else None
        if (sequence_id is not None) != (accession_class in SEQUENCE_BEARING_CLASSES):
            raise PinnedReferenceError(
                f"{ACCESSIONS_FILE_NAME} gives {accession} class {accession_class} "
                f"with sequence_id {row['sequence_id']!r}"
            )
        if sequence_id is not None:
            sequence = sequences.get(sequence_id)
            if sequence is None or len(sequence) != sequence_length:
                raise PinnedReferenceError(
                    f"{accession} names sequence {sequence_id} of length "
                    f"{sequence_length}, which {SEQUENCES_FILE_NAME} does not hold"
                )
        records[accession] = AccessionRecord(
            accession=accession,
            accession_class=accession_class,
            entry_accessions=_split_list(row["entry_accessions"]),
            sequence_id=sequence_id,
            sequence_length=sequence_length,
        )
    return records


def _parse_annotations(
    text: str, sequences: Mapping[str, str]
) -> dict[tuple[str, str, int], tuple[PhosphoAnnotation, ...]]:
    grouped: dict[tuple[str, str, int], list[PhosphoAnnotation]] = {}
    for row in _read_table(
        text, name=ANNOTATIONS_FILE_NAME, columns=_ANNOTATION_COLUMNS
    ):
        basis = row["coordinate_basis"]
        if basis not in (BASIS_CANONICAL, BASIS_ISOFORM):
            raise PinnedReferenceError(
                f"{ANNOTATIONS_FILE_NAME} has the unknown coordinate basis {basis!r}"
            )
        sequence_id = row["sequence_id"]
        if sequence_id not in sequences:
            raise PinnedReferenceError(
                f"{ANNOTATIONS_FILE_NAME} annotates {sequence_id}, which "
                f"{SEQUENCES_FILE_NAME} does not hold"
            )
        annotation = PhosphoAnnotation(
            entry_accession=row["entry_accession"],
            sequence_id=sequence_id,
            coordinate_basis=basis,
            position=int(row["position"]),
            modification=row["modification"],
            comparable=_parse_flag(row["comparable"], column="comparable"),
            qualifying=_parse_flag(row["qualifying"], column="qualifying"),
            qualifying_evidence=_split_list(row["qualifying_evidence"]),
        )
        key = (sequence_id, basis, annotation.position)
        grouped.setdefault(key, []).append(annotation)
    return {key: tuple(found) for key, found in grouped.items()}


def _parse_projections(
    text: str, sequences: Mapping[str, str]
) -> dict[str, tuple[ProjectionSegment, ...]]:
    grouped: dict[str, list[ProjectionSegment]] = {}
    for row in _read_table(
        text, name=PROJECTION_FILE_NAME, columns=_PROJECTION_COLUMNS
    ):
        isoform_id = row["isoform_id"]
        segment = ProjectionSegment(
            canonical_accession=row["canonical_accession"],
            isoform_start=int(row["isoform_start"]),
            isoform_end=int(row["isoform_end"]),
            canonical_start=int(row["canonical_start"]),
            canonical_end=int(row["canonical_end"]),
        )
        isoform = sequences.get(isoform_id)
        canonical = sequences.get(segment.canonical_accession)
        consistent = (
            isoform is not None
            and canonical is not None
            and 1 <= segment.isoform_start <= segment.isoform_end <= len(isoform)
            and 1 <= segment.canonical_start <= segment.canonical_end <= len(canonical)
            and segment.isoform_end - segment.isoform_start
            == segment.canonical_end - segment.canonical_start
        )
        if not consistent:
            raise PinnedReferenceError(
                f"{PROJECTION_FILE_NAME} has a segment of {isoform_id} that does not "
                "fit the pinned sequences"
            )
        grouped.setdefault(isoform_id, []).append(segment)
    return {isoform_id: tuple(found) for isoform_id, found in grouped.items()}


def _window_convention(manifest: Mapping[str, Any]) -> WindowConvention:
    declared = _mapping(_mapping(manifest, "conventions"), "sequence_window")
    convention = WindowConvention(
        flank=int(declared["flank"]),
        width=int(declared["width"]),
        padding=str(declared["terminal_padding"]),
    )
    if convention.width != 2 * convention.flank + 1 or len(convention.padding) != 1:
        raise PinnedReferenceError(
            "reference manifest states an inconsistent sequence-window convention"
        )
    return convention


def _mapping(container: Mapping[str, Any], key: str) -> Mapping[str, Any]:
    value = container.get(key)
    if not isinstance(value, Mapping):
        raise PinnedReferenceError(f"reference manifest has no {key!r} block")
    return value


def _split_list(cell: str) -> tuple[str, ...]:
    return tuple(item for item in cell.split(";") if item)


def _parse_flag(cell: str, *, column: str) -> bool:
    if cell == "true":
        return True
    if cell == "false":
        return False
    raise PinnedReferenceError(
        f"{ANNOTATIONS_FILE_NAME} has {cell!r} in column {column}, expected "
        "'true' or 'false'"
    )
