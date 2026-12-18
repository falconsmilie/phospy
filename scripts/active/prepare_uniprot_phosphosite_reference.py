#!/usr/bin/env python3
"""Prepare the pinned UniProtKB reference for the phosphosite mapping benchmark.

Reads three members of a staged UniProtKB/Swiss-Prot release archive, verifies
them against the release descriptor, and writes a reference directory:
sequences, accession classes, phosphorylation annotations with evidence, and
the isoform-to-canonical projection.

Two scopes are supported. Without ``--selection`` the reference covers every
entry of the organism and is staged outside the repository for the real-data
comparison. With ``--selection`` it covers the listed entries only, which is
how the committed fixture subset under
``tests/fixtures/uniprot_phosphosite_mapping/reference`` is produced.

The script never contacts the network and never imports PhosPy.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import sys
import zlib
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path
from types import ModuleType
from typing import Any, TextIO, TypeVar

ROOT = Path(__file__).resolve().parents[2]
SUPPORT_MODULE_PATH = ROOT / "scripts" / "support" / "uniprot_reference_preparation.py"
BENCHMARK_DIR = ROOT / "benchmarks" / "uniprot_phosphosite_mapping"
DEFAULT_RELEASE_DESCRIPTOR = BENCHMARK_DIR / "uniprot-release-2026_03.json"
ORGANISM_REFERENCE_MANIFEST = BENCHMARK_DIR / "human-reference-manifest.json"
FIXTURE_REFERENCE_DIR = (
    ROOT / "tests" / "fixtures" / "uniprot_phosphosite_mapping" / "reference"
)
FIXTURE_SELECTION = FIXTURE_REFERENCE_DIR / "selection.json"
GENERATOR_LABEL = "scripts/active/prepare_uniprot_phosphosite_reference.py"
BYTE_POLICY = "utf-8 LF with final newline"
DEFAULT_TAXONOMY_ID = 9606
DEFAULT_ORGANISM_NAME = "Homo sapiens"
COVERAGE_COUNTS = (
    "entries",
    "sequence_records",
    "phospho_annotations",
    "qualifying_annotations",
    "isoform_projection_segments",
)
EXCLUDED_PHOSPHO_LIKE_COUNT = "excluded_phospho_like_features"
_Field = TypeVar("_Field")

MEMBER_ROLES: Mapping[str, str] = {
    "flat_file": "uniprot_sprot.dat.gz",
    "canonical_fasta": "uniprot_sprot.fasta.gz",
    "isoform_fasta": "uniprot_sprot_varsplic.fasta.gz",
}

CONVENTIONS: Mapping[str, Any] = {
    "site_identity": (
        "accession, residue and one-based position; the accession is compared as "
        "an exact, case-sensitive string"
    ),
    "coordinate_basis": (
        "one-based positions on the full sequence stored in the release, counting "
        "the initiator methionine as position 1; a position is meaningful only "
        "with the sequence_id whose sequence it indexes"
    ),
    "annotation_coordinates": {
        "canonical": (
            "MOD_RES location is a plain integer; the position indexes the "
            "canonical sequence of the entry"
        ),
        "isoform": (
            "MOD_RES location is ISOFORM_ID:integer; the position indexes that "
            "isoform sequence only"
        ),
    },
    "sequence_window": {
        "width": 31,
        "flank": 15,
        "site_index_one_based": 16,
        "terminal_padding": "_",
        "rule": (
            "positions p-15 to p+15 of the same sequence; positions before "
            "residue 1 or after the last residue are written as '_'"
        ),
        "comparison": "exact string equality without case folding or trimming",
    },
    "residue_alphabet": (
        "upper-case one-letter codes exactly as in the release, including U and X"
    ),
}

ACCESSION_AND_ISOFORM_POLICY: Mapping[str, str] = {
    "canonical": ("primary accession of an entry; evaluated on the canonical sequence"),
    "isoform": (
        "isoform ID with a record in the isoform FASTA; evaluated on the isoform "
        "sequence"
    ),
    "displayed_isoform": (
        "isoform ID declared Sequence=Displayed; evaluated on the canonical "
        "sequence named by sequence_id"
    ),
    "secondary_isoform": (
        "secondary isoform ID of exactly one isoform, named by "
        "primary_isoform_ids; reported as its own class and not evaluated for "
        "the primary metrics"
    ),
    "ambiguous_secondary_isoform": (
        "secondary isoform ID of more than one isoform of the organism; "
        "ambiguous and not evaluable"
    ),
    "missing_isoform": (
        "isoform ID that no entry of the organism gives a sequence, for example "
        "one declared Not described; not evaluable"
    ),
    "undeclared_isoform": (
        "an isoform-style ID absent from accessions.tsv whose base is a canonical "
        "accession; not evaluable; decided by the comparison, not listed here"
    ),
    "secondary": (
        "secondary accession of exactly one entry; reported as its own class and "
        "not evaluated for the primary metrics"
    ),
    "ambiguous_secondary": (
        "secondary accession of more than one entry of the organism; ambiguous "
        "and not evaluable"
    ),
    "not_in_reference": (
        "any other accession, including TrEMBL, obsolete and other-organism "
        "accessions; not evaluable"
    ),
    "several_declarations": (
        "an isoform ID declared by several entries takes the first class that "
        "applies: isoform, displayed_isoform, secondary_isoform, missing_isoform; "
        "an ID declared External in one entry is therefore evaluable when "
        "another entry of the organism gives it a sequence"
    ),
    "isoform_to_canonical": (
        "an isoform position is treated as a canonical position only inside a "
        "segment listed in isoform_projection.tsv; segments exist only for "
        "isoforms whose VAR_SEQ edits rebuild the isoform FASTA sequence exactly; "
        "residues inside a replaced stretch are never projected"
    ),
}

EVIDENCE_RULES: Mapping[str, Any] = {
    "feature": "FT MOD_RES",
    "modifications": ["Phosphoserine", "Phosphothreonine", "Phosphotyrosine"],
    "modification_rule": (
        "the /note text before the first semicolon, after removing a leading "
        "(Microbial infection) qualifier, must exactly match a listed modification; "
        "the full note is retained"
    ),
    "excluded_phospho_like_rule": (
        "each excluded MOD_RES feature whose note contains a listed modification "
        "as a whole word (case-insensitive) is counted; a non-zero count is reported "
        "and preparation continues"
    ),
    "qualifying_evidence_codes": {
        "ECO:0000269": "experimental evidence used in manual assertion",
        "ECO:0007744": (
            "combinatorial computational and experimental evidence used in "
            "manual assertion"
        ),
    },
    "qualifying_rule": (
        "an annotation qualifies when at least one evidence tag carries a "
        "qualifying code; every tag with a qualifying code is recorded with its "
        "source"
    ),
    "non_qualifying_examples": [
        "ECO:0000250",
        "ECO:0000255",
        "ECO:0000303",
        "ECO:0000305",
    ],
    "comparable_rule": (
        "an annotation is comparable only when the pinned sequence has the "
        "annotated residue at the annotated position"
    ),
    "repeated_positions": (
        "several annotations at one sequence_id and position count as one site, "
        "which qualifies when any of them does"
    ),
}

ANNOTATION_EVALUATION_SCOPE: Mapping[str, Any] = {
    "complete_for": (
        "every MOD_RES annotation matching the modification rule for entries "
        "in scope, in canonical and in supported isoform coordinates"
    ),
    "canonical_site": (
        "compare with annotations whose sequence_id is the accession and whose "
        "coordinate_basis is canonical"
    ),
    "displayed_isoform_site": (
        "compare as a canonical site of the accession named by sequence_id"
    ),
    "isoform_site": (
        "the site's annotations are those in the isoform's own coordinates "
        "together with, when the position lies in a projected segment, those at "
        "the projected canonical position; a site with neither an own-coordinate "
        "annotation nor a projection is not comparable"
    ),
    "not_evaluable": [
        "accessions absent from accessions.tsv",
        "secondary and ambiguous secondary accessions and isoform IDs",
        "missing isoforms",
        "sites whose residue or position disagrees with the pinned sequence",
    ],
    "site_without_qualifying_annotation": (
        "a sequence-consistent site on an evaluable sequence without a "
        "qualifying annotation has unknown phosphorylation status in this "
        "reference; it stays in the coverage denominator"
    ),
}

FILE_ROLES: Mapping[str, str] = {
    "sequences.fasta": (
        "canonical then isoform FASTA records of the entries in scope, copied "
        "line for line from the release"
    ),
    "accessions.tsv": "one row per accession or isoform ID the reference classifies",
    "phospho_annotations.tsv": (
        "one row per phospho MOD_RES annotation with its coordinate basis and evidence"
    ),
    "isoform_projection.tsv": (
        "one row per stretch an isoform shares with its canonical sequence"
    ),
}


class PreparationFailure(Exception):
    """A staged input or a prepared file does not match what is pinned."""


def _repository_path(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Prepare or verify the pinned UniProtKB/Swiss-Prot reference used by "
            "the phosphosite mapping benchmark."
        )
    )
    parser.add_argument(
        "--release-dir",
        type=Path,
        default=None,
        help=(
            "Directory holding uniprot_sprot.dat.gz, uniprot_sprot.fasta.gz and "
            "uniprot_sprot_varsplic.fasta.gz extracted from the release archive."
        ),
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        required=True,
        help="Reference directory to write or check with --check-only.",
    )
    parser.add_argument(
        "--selection",
        type=Path,
        default=None,
        help=(
            "JSON file listing the entries of a subset reference. Omit it to "
            "prepare the whole organism. The committed fixture subset uses "
            f"{_repository_path(FIXTURE_SELECTION)} and is written to "
            f"{_repository_path(FIXTURE_REFERENCE_DIR)}."
        ),
    )
    parser.add_argument(
        "--release-descriptor",
        type=Path,
        default=DEFAULT_RELEASE_DESCRIPTOR,
        help="JSON file naming the release, its source locations and checksums.",
    )
    parser.add_argument(
        "--archive",
        type=Path,
        default=None,
        help="Optional path of the release archive, verified by size and digest.",
    )
    parser.add_argument(
        "--expect-manifest",
        type=Path,
        default=None,
        help=(
            "Compare against a distinct manifest outside --outdir and report its "
            "path and SHA-256 on success. A copy also matches. For an authoritative "
            "whole-organism check, use the repository pin in "
            f"{_repository_path(ORGANISM_REFERENCE_MANIFEST)}."
        ),
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help=(
            "Check the files in --outdir against the manifest stored there and "
            "check release members when --release-dir is given. A successful "
            "check reports reference_status=self_consistent without a pin or "
            "reference_status=verified with a matching --expect-manifest."
        ),
    )
    parser.add_argument("--taxonomy-id", type=int, default=DEFAULT_TAXONOMY_ID)
    parser.add_argument("--organism-name", default=DEFAULT_ORGANISM_NAME)
    return parser.parse_args(argv)


def load_support_module() -> ModuleType:
    """Load the standard-library preparation module by path."""

    name = "_phospy_uniprot_reference_preparation"
    cached = sys.modules.get(name)
    if cached is not None:
        return cached
    spec = importlib.util.spec_from_file_location(name, SUPPORT_MODULE_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {SUPPORT_MODULE_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return module


def file_digest(path: Path, algorithm: str = "sha256") -> str:
    digest = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_json(path: Path) -> dict[str, Any]:
    return read_json_bytes(path)[0]


def read_json_bytes(path: Path) -> tuple[dict[str, Any], bytes]:
    try:
        data = path.read_bytes()
        payload = json.loads(data.decode("utf-8"))
    except OSError as error:
        raise PreparationFailure(
            f"{path}: cannot read JSON: {error.strerror}"
        ) from error
    except UnicodeDecodeError as error:
        raise PreparationFailure(f"{path}: invalid UTF-8: {error}") from error
    except json.JSONDecodeError as error:
        raise PreparationFailure(f"{path}: malformed JSON: {error}") from error
    if not isinstance(payload, dict):
        raise PreparationFailure(f"{path}: expected a JSON object")
    return payload, data


def required_field(
    payload: object, key: str, expected_type: type[_Field], location: Path | str
) -> _Field:
    if not isinstance(payload, dict):
        raise PreparationFailure(f"{location}: expected a JSON object")
    if key not in payload:
        raise PreparationFailure(f"{location}: missing required key {key!r}")
    value = payload[key]
    if not isinstance(value, expected_type):
        raise PreparationFailure(
            f"{location}: {key!r} must be of type {expected_type.__name__}"
        )
    return value


def json_bytes(payload: Mapping[str, Any]) -> bytes:
    return (json.dumps(payload, indent=2) + "\n").encode("utf-8")


def verify_release_members(
    release_dir: Path,
    descriptor: Mapping[str, Any],
    location: Path | str,
) -> dict[str, Path]:
    """Check each staged member against the descriptor and return its path."""

    members = {}
    for index, member in enumerate(
        required_field(descriptor, "members", list, location)
    ):
        member_location = f"{location} (members[{index}])"
        name = required_field(member, "name", str, member_location)
        size = required_field(member, "size_bytes", int, member_location)
        digest = required_field(member, "sha256", str, member_location)
        members[name] = (size, digest)
    paths: dict[str, Path] = {}
    for role, name in MEMBER_ROLES.items():
        if name not in members:
            raise PreparationFailure(
                f"{location}: release descriptor does not list {name}"
            )
        path = release_dir / name
        if not path.is_file():
            raise PreparationFailure(f"staged release member not found: {path}")
        expected_size, expected_digest = members[name]
        size = path.stat().st_size
        if size != expected_size:
            raise PreparationFailure(
                f"{name}: size {size} differs from pinned {expected_size}"
            )
        actual = file_digest(path)
        if actual != expected_digest:
            raise PreparationFailure(
                f"{name}: sha256 {actual} differs from pinned {expected_digest}"
            )
        paths[role] = path
    return paths


def verify_archive(
    archive: Path, descriptor: Mapping[str, Any], location: Path | str
) -> None:
    expected = required_field(descriptor, "archive", dict, location)
    archive_location = f"{location} (archive)"
    expected_size = required_field(expected, "size_bytes", int, archive_location)
    size = archive.stat().st_size
    if size != expected_size:
        raise PreparationFailure(
            f"{archive.name}: size {size} differs from pinned {expected_size}"
        )
    for algorithm, key in (("md5", "md5_published"), ("sha256", "sha256")):
        expected_digest = required_field(expected, key, str, archive_location)
        actual = file_digest(archive, algorithm)
        if actual != expected_digest:
            raise PreparationFailure(
                f"{archive.name}: {algorithm} {actual} differs from pinned "
                f"{expected_digest}"
            )


@contextmanager
def release_input(location: Path, support: ModuleType) -> Iterator[None]:
    try:
        yield
    except support.ReferencePreparationError as error:
        raise PreparationFailure(f"{location}: {error}") from error


@contextmanager
def open_release_member(path: Path) -> Iterator[TextIO]:
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            yield handle
    except (OSError, EOFError, UnicodeDecodeError, zlib.error) as error:
        raise PreparationFailure(
            f"{path}: cannot read release member: {error}"
        ) from error


def read_release(
    support: ModuleType,
    paths: Mapping[str, Path],
    *,
    taxonomy_id: int,
    watched_accessions: Sequence[str],
) -> dict[str, Any]:
    """Read the organism's entries and FASTA records from the staged members."""

    entries = []
    release_entry_count = 0
    watched = set(watched_accessions)
    seen_in_release: set[str] = set()
    flat_file = paths["flat_file"]
    with release_input(flat_file, support), open_release_member(flat_file) as handle:
        for lines in support.iter_flatfile_entry_lines(handle):
            release_entry_count += 1
            if watched:
                seen_in_release.update(
                    watched.intersection(support.entry_lines_accessions(lines))
                )
            if support.entry_lines_taxonomy_id(lines) == taxonomy_id:
                entries.append(support.parse_flatfile_entry(lines))

    def organism_records(path: Path) -> tuple[list[Any], int]:
        selected = []
        total = 0
        with release_input(path, support), open_release_member(path) as handle:
            for record in support.read_fasta_records(handle):
                total += 1
                if record.taxonomy_id == taxonomy_id:
                    selected.append(record)
        return selected, total

    canonical_records, canonical_total = organism_records(paths["canonical_fasta"])
    isoform_records, isoform_total = organism_records(paths["isoform_fasta"])
    entry_dates = sorted(
        {entry.entry_date for entry in entries if entry.entry_date},
        key=lambda text: _entry_date_key(text, flat_file),
    )
    return {
        "entries": entries,
        "canonical_records": canonical_records,
        "isoform_records": isoform_records,
        "release_counts": {
            "flat_file_entries": release_entry_count,
            "canonical_fasta_records": canonical_total,
            "isoform_fasta_records": isoform_total,
            "organism_entries": len(entries),
            "organism_canonical_fasta_records": len(canonical_records),
            "organism_isoform_fasta_records": len(isoform_records),
            "latest_organism_entry_version_date": (
                entry_dates[-1] if entry_dates else None
            ),
        },
        "watched_accessions_in_release": seen_in_release,
    }


_MONTHS = (
    "JAN",
    "FEB",
    "MAR",
    "APR",
    "MAY",
    "JUN",
    "JUL",
    "AUG",
    "SEP",
    "OCT",
    "NOV",
    "DEC",
)


def _entry_date_key(text: str, path: Path) -> tuple[int, int, int]:
    try:
        day, month, year = text.split("-")
        return int(year), _MONTHS.index(month) + 1, int(day)
    except ValueError as error:
        raise PreparationFailure(
            f"{path}: invalid entry version date {text!r}"
        ) from error


def load_selection(path: Path) -> dict[str, Any]:
    selection = read_json(path)
    entries = selection.get("entries")
    if not isinstance(entries, list) or not entries:
        raise PreparationFailure(f"{path}: 'entries' must be a non-empty list")
    accessions = [
        required_field(item, "accession", str, f"{path} (entries[{index}])")
        for index, item in enumerate(entries)
    ]
    if len(set(accessions)) != len(accessions):
        raise PreparationFailure(f"{path}: 'entries' repeats an accession")
    absent = selection.get("declared_absent_accessions", [])
    if not isinstance(absent, list):
        raise PreparationFailure(f"{path}: 'declared_absent_accessions' must be a list")
    for index, item in enumerate(absent):
        location = f"{path} (declared_absent_accessions[{index}])"
        required_field(item, "accession", str, location)
        scope = item.get("absence_scope", "release")
        if scope not in ("release", "organism"):
            raise PreparationFailure(
                f"{location}: invalid absence_scope {scope!r}, expected 'release' or 'organism'"
            )
    return selection


def build_manifest(
    *,
    support: ModuleType,
    descriptor: Mapping[str, Any],
    taxonomy_id: int,
    organism_name: str,
    reference: Any,
    organism_reference: Any,
    selection: Mapping[str, Any] | None,
    release_counts: Mapping[str, Any],
    watched_in_release: set[str],
    rendered: Mapping[str, bytes],
) -> dict[str, Any]:
    organism_accessions = {row.accession for row in organism_reference.accession_rows}
    if selection is None:
        scope: dict[str, Any] = {
            "kind": "organism",
            "description": (
                f"every UniProtKB/Swiss-Prot entry of taxon {taxonomy_id} in the "
                "pinned release"
            ),
            "entry_count": len(reference.entry_accessions),
            "absence_rule": (
                "an accession absent from accessions.tsv is not in the reference"
            ),
        }
    else:
        declared_absent = []
        for item in selection.get("declared_absent_accessions", []):
            accession = str(item["accession"])
            in_organism = accession in organism_accessions
            in_release = accession in watched_in_release
            if in_organism or in_release:
                raise PreparationFailure(
                    f"{accession} is declared absent but occurs in the release "
                    f"(organism reference: {in_organism}, any entry: {in_release})"
                )
            absence = {**item, "absent_from_organism_reference": True}
            if item.get("absence_scope") != "organism":
                absence["absent_from_release_accession_lines"] = True
            declared_absent.append(absence)
        scope = {
            "kind": "entry_subset",
            "selection_id": selection.get("selection_id"),
            "description": selection.get("description"),
            "entry_count": len(reference.entry_accessions),
            "organism_entry_count": len(organism_reference.entry_accessions),
            "entries": selection["entries"],
            "declared_absent_accessions": declared_absent,
            "absence_rule": (
                "the subset is complete for its entries only; an accession absent "
                "from accessions.tsv is known to be outside the organism "
                "reference only when it is listed in declared_absent_accessions"
            ),
            "accession_class_basis": (
                "accession classes, including ambiguous_secondary, were computed "
                "over the whole organism and entry_accessions names every owning "
                "entry, inside or outside the subset"
            ),
        }

    row_counts = {
        support.SEQUENCES_FILENAME: len(reference.fasta_records),
        support.ACCESSIONS_FILENAME: len(reference.accession_rows),
        support.ANNOTATIONS_FILENAME: len(reference.annotation_rows),
        support.PROJECTION_FILENAME: len(reference.projection_rows),
    }
    columns = {
        support.ACCESSIONS_FILENAME: list(support.ACCESSION_COLUMNS),
        support.ANNOTATIONS_FILENAME: list(support.ANNOTATION_COLUMNS),
        support.PROJECTION_FILENAME: list(support.PROJECTION_COLUMNS),
    }
    files = []
    for name, payload in rendered.items():
        entry: dict[str, Any] = {
            "relative_path": name,
            "role": FILE_ROLES[name],
            "sha256": hashlib.sha256(payload).hexdigest(),
            "size_bytes": len(payload),
            "record_count": row_counts[name],
        }
        if name in columns:
            entry["columns"] = columns[name]
        files.append(entry)

    manifest: dict[str, Any] = {
        "manifest_schema_version": support.REFERENCE_SCHEMA_VERSION,
        "reference_id": (
            f"uniprotkb-swissprot-{descriptor['release']}-taxon-{taxonomy_id}"
            + ("" if selection is None else f"-{selection.get('selection_id')}")
        ),
        "scope": scope,
        "organism": {"scientific_name": organism_name, "taxonomy_id": taxonomy_id},
        "source": dict(descriptor),
        "release_counts": dict(release_counts),
        "conventions": CONVENTIONS,
        "accession_and_isoform_policy": ACCESSION_AND_ISOFORM_POLICY,
        "evidence_rules": EVIDENCE_RULES,
        "annotation_evaluation_scope": ANNOTATION_EVALUATION_SCOPE,
        "coverage": support.coverage_summary(reference),
        "integrity_checks": dict(organism_reference.checks),
        "files": files,
        "generator": GENERATOR_LABEL,
        "generator_support_module": "scripts/support/uniprot_reference_preparation.py",
        "byte_policy": BYTE_POLICY,
    }
    if selection is not None:
        manifest["organism_coverage"] = support.coverage_summary(organism_reference)
    return manifest


def check_reference_directory(manifest_path: Path) -> dict[str, Any]:
    """Verify the files of a reference directory against its own manifest."""

    manifest = read_json(manifest_path)
    files = required_field(manifest, "files", list, manifest_path)
    required_field(manifest, "reference_id", str, manifest_path)
    for section, keys, expected_type in (
        ("source", ("release",), str),
        ("scope", ("kind",), str),
        ("coverage", COVERAGE_COUNTS, int),
    ):
        payload = required_field(manifest, section, dict, manifest_path)
        for key in keys:
            required_field(payload, key, expected_type, f"{manifest_path} ({section})")
    coverage = manifest["coverage"]
    if EXCLUDED_PHOSPHO_LIKE_COUNT in coverage:
        required_field(
            coverage, EXCLUDED_PHOSPHO_LIKE_COUNT, int, f"{manifest_path} (coverage)"
        )

    seen = set()
    for index, entry in enumerate(files):
        location = f"{manifest_path} (files[{index}])"
        name = required_field(entry, "relative_path", str, location)
        expected_size = required_field(entry, "size_bytes", int, location)
        expected_digest = required_field(entry, "sha256", str, location)
        if name in seen:
            raise PreparationFailure(f"{location}: duplicate reference file {name}")
        seen.add(name)
        path = manifest_path.parent / name
        if not path.is_file():
            raise PreparationFailure(f"reference file not found: {path}")
        size = path.stat().st_size
        if size != expected_size:
            raise PreparationFailure(
                f"{path.name}: size {size} differs from manifest {expected_size}"
            )
        actual = file_digest(path)
        if actual != expected_digest:
            raise PreparationFailure(
                f"{path.name}: sha256 {actual} differs from manifest {expected_digest}"
            )
    missing = FILE_ROLES.keys() - seen
    if missing:
        raise PreparationFailure(
            f"{manifest_path}: missing reference files: {', '.join(sorted(missing))}"
        )
    return manifest


def compare_with_expected(manifest: Mapping[str, Any], expected_path: Path) -> str:
    expected, data = read_json_bytes(expected_path)
    if manifest == expected:
        return hashlib.sha256(data).hexdigest()
    differing = sorted(
        key
        for key in set(manifest) | set(expected)
        if manifest.get(key) != expected.get(key)
    )
    raise PreparationFailure(
        f"reference manifest differs from {expected_path} in: {', '.join(differing)}"
    )


def prepare(args: argparse.Namespace) -> tuple[dict[str, Any], str | None]:
    support = load_support_module()
    descriptor = read_json(args.release_descriptor)
    if args.release_dir is None:
        raise PreparationFailure("--release-dir is required unless --check-only is set")
    required_field(descriptor, "release", str, args.release_descriptor)
    paths = verify_release_members(
        args.release_dir, descriptor, args.release_descriptor
    )
    if args.archive is not None:
        verify_archive(args.archive, descriptor, args.release_descriptor)
    selection = load_selection(args.selection) if args.selection else None
    watched = (
        [str(item["accession"]) for item in selection["declared_absent_accessions"]]
        if selection and selection.get("declared_absent_accessions")
        else []
    )
    release = read_release(
        support,
        paths,
        taxonomy_id=args.taxonomy_id,
        watched_accessions=watched,
    )
    with release_input(paths["flat_file"], support):
        organism_reference = support.build_reference(
            entries=release["entries"],
            canonical_records=release["canonical_records"],
            isoform_records=release["isoform_records"],
            taxonomy_id=args.taxonomy_id,
        )
    reference = organism_reference
    if selection is not None:
        with release_input(args.selection, support):
            reference = support.select_entries(
                organism_reference,
                [item["accession"] for item in selection["entries"]],
            )
    with release_input(paths["flat_file"], support):
        rendered = {
            support.SEQUENCES_FILENAME: support.render_fasta(reference.fasta_records),
            support.ACCESSIONS_FILENAME: support.render_accessions(
                reference.accession_rows
            ),
            support.ANNOTATIONS_FILENAME: support.render_annotations(
                reference.annotation_rows
            ),
            support.PROJECTION_FILENAME: support.render_projection(
                reference.projection_rows
            ),
        }
    manifest = build_manifest(
        support=support,
        descriptor=descriptor,
        taxonomy_id=args.taxonomy_id,
        organism_name=args.organism_name,
        reference=reference,
        organism_reference=organism_reference,
        selection=selection,
        release_counts=release["release_counts"],
        watched_in_release=release["watched_accessions_in_release"],
        rendered=rendered,
    )
    pin_digest = None
    if args.expect_manifest is not None:
        pin_digest = compare_with_expected(manifest, args.expect_manifest)
    args.outdir.mkdir(parents=True, exist_ok=True)
    for name, payload in rendered.items():
        (args.outdir / name).write_bytes(payload)
    (args.outdir / support.REFERENCE_MANIFEST_FILENAME).write_bytes(
        json_bytes(manifest)
    )
    return manifest, pin_digest


def check(args: argparse.Namespace) -> tuple[dict[str, Any], str | None]:
    manifest_path = args.outdir / load_support_module().REFERENCE_MANIFEST_FILENAME
    manifest = check_reference_directory(manifest_path)
    source_location = f"{manifest_path} (source)"
    if args.release_dir is not None:
        verify_release_members(args.release_dir, manifest["source"], source_location)
    if args.archive is not None:
        verify_archive(args.archive, manifest["source"], source_location)
    pin_digest = None
    if args.expect_manifest is not None:
        pin_digest = compare_with_expected(manifest, args.expect_manifest)
    return manifest, pin_digest


def distinct_pin_path(path: Path, outdir: Path) -> Path:
    staged = outdir / load_support_module().REFERENCE_MANIFEST_FILENAME
    try:
        expected = path.resolve()
        if (
            expected.is_relative_to(outdir.resolve())
            or expected == staged.resolve()
            or (staged.exists() and expected.exists() and staged.samefile(expected))
        ):
            raise PreparationFailure(
                f"--expect-manifest must be a distinct file outside --outdir: {expected}"
            )
    except RuntimeError as error:
        raise PreparationFailure(
            f"cannot resolve reference manifest {path}: {error}"
        ) from error
    return expected


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        if args.expect_manifest is not None:
            args.expect_manifest = distinct_pin_path(args.expect_manifest, args.outdir)
        manifest, pin_digest = check(args) if args.check_only else prepare(args)
    except (PreparationFailure, OSError) as error:
        reason = " ".join(str(error).splitlines())
        print(f"reference_status=failed reason={reason}", file=sys.stderr)
        return 1
    coverage = manifest["coverage"]
    status = "self_consistent" if args.check_only else "prepared"
    if pin_digest is not None:
        status = "verified"
    print(f"reference_status={status}")
    if pin_digest is not None:
        print(f"expected_manifest_path={args.expect_manifest}")
        print(f"expected_manifest_sha256={pin_digest}")
    if status == "self_consistent":
        print("Reference was not compared with a pin.")
    print(f"reference_id={manifest['reference_id']}")
    print(f"release={manifest['source']['release']}")
    print(f"scope={manifest['scope']['kind']}")
    for key in COVERAGE_COUNTS:
        print(f"{key}={coverage[key]}")
    print(
        f"{EXCLUDED_PHOSPHO_LIKE_COUNT}="
        f"{coverage.get(EXCLUDED_PHOSPHO_LIKE_COUNT, 'not_recorded')}"
    )
    for entry in manifest["files"]:
        print(f"sha256[{entry['relative_path']}]={entry['sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
