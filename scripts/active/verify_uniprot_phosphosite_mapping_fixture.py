#!/usr/bin/env python3
"""Verify the frozen UniProtKB phosphosite mapping fixture offline.

The verifier re-derives every expected value from the pinned sequences and
tables under ``tests/fixtures/uniprot_phosphosite_mapping/reference`` and
compares the result with ``expected/expected_results.json``. It shares no code
with the generator, does not import PhosPy, reads local files only, and refuses
network access for the whole run.

Checks, in order:

1. every file is listed in ``MANIFEST.json`` with a matching SHA-256 and
   canonical bytes;
2. the reference subset is internally consistent: sequences, accession
   classes, annotation flags and projection segments agree with one another;
3. each input row equals the ``input`` block of its case;
4. each case's reference, benchmark and workflow expectations are reproduced;
5. the cases cover every scenario the fixture is required to hold.

Use ``--explain CASE_ID`` to print how one case is derived.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import json
import re
import socket
import sys
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_FIXTURE_DIR = ROOT / "tests" / "fixtures" / "uniprot_phosphosite_mapping"

FLANK = 15
PAD = "_"
LOCALISATION_THRESHOLD = 0.75
QUALIFYING_CODES = ("ECO:0000269", "ECO:0007744")
MODIFICATION_RESIDUES = {
    "Phosphoserine": "S",
    "Phosphothreonine": "T",
    "Phosphotyrosine": "Y",
}
INTENSITY_COLUMNS = [
    f"Intensity {group}1.{replicate}" for group in "ABCD" for replicate in (1, 2)
]
TABLE_COLUMNS = [
    "Proteins",
    "Positions within proteins",
    "Leading proteins",
    "Protein",
    "Gene names",
    "Localization prob",
    "Amino acid",
    "Sequence window",
    "Phospho (STY) Probabilities",
    *INTENSITY_COLUMNS,
    "Reverse",
    "Potential contaminant",
    "id",
    "Position",
]
BUILDER_WINDOW_CHARACTERS = set("ACDEFGHIKLMNPQRSTVWYX_-")
SEQUENCE_CLASSES = {"canonical", "isoform", "displayed_isoform"}
BOM = b"\xef\xbb\xbf"

# Scenario -> predicate over a case. Every scenario needs at least one case.
REQUIRED_SCENARIOS: tuple[str, ...] = (
    "valid canonical phosphoserine",
    "valid canonical phosphothreonine",
    "valid canonical phosphotyrosine",
    "isoform coordinate that differs from the canonical coordinate",
    "shared protein group",
    "ambiguously mapped row",
    "valid N-terminal site with a padded window",
    "valid C-terminal site with a padded window",
    "deliberate residue error carried through by PhosPy",
    "deliberate residue error rejected by PhosPy",
    "deliberate coordinate error found by residue or bounds",
    "deliberate coordinate error found by the sequence window only",
    "evaluable site without a qualifying annotation",
    "unevaluable mapping",
    "sequence-consistent site that is not comparable with annotations",
    "window derived by PhosPy",
    "group composition single_member",
    "group composition shared_same_position",
    "group composition shared_differing_positions",
    "group composition unreadable",
)


class NetworkAccessError(RuntimeError):
    """Raised when anything tries to open a socket during verification."""


@contextlib.contextmanager
def network_blocked() -> Iterator[None]:
    """Make every attempt to create or resolve a network connection fail."""

    def refuse(*_args: object, **_kwargs: object) -> None:
        raise NetworkAccessError("network access is disabled during verification")

    class RefusingSocket(socket.socket):
        def __init__(self, *_args: object, **_kwargs: object) -> None:
            refuse()

    saved = {
        name: getattr(socket, name)
        for name in ("socket", "create_connection", "getaddrinfo")
    }
    socket.socket = RefusingSocket  # type: ignore[misc]
    socket.create_connection = refuse  # type: ignore[assignment]
    socket.getaddrinfo = refuse  # type: ignore[assignment]
    try:
        yield
    finally:
        for name, value in saved.items():
            setattr(socket, name, value)


@dataclass
class Report:
    problems: list[str] = field(default_factory=list)
    counts: dict[str, int] = field(default_factory=dict)
    scenarios: dict[str, list[str]] = field(default_factory=dict)

    def problem(self, message: str) -> None:
        self.problems.append(message)

    @property
    def ok(self) -> bool:
        return not self.problems


@dataclass(frozen=True)
class PinnedReference:
    sequences: Mapping[str, str]
    headers: Mapping[str, str]
    accessions: Mapping[str, Mapping[str, str]]
    annotations: Sequence[Mapping[str, str]]
    segments: Sequence[Mapping[str, str]]
    declared_absent: frozenset[str]
    manifest: Mapping[str, Any]


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------


def _json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def read_reference(reference_dir: Path, report: Report) -> PinnedReference:
    sequences: dict[str, str] = {}
    headers: dict[str, str] = {}
    accession = ""
    with (reference_dir / "sequences.fasta").open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line[:1] == ">":
                accession = line.split("|")[1]
                if accession in sequences:
                    report.problem(f"sequences.fasta repeats accession {accession}")
                sequences[accession] = ""
                headers[accession] = line[1:]
            else:
                sequences[accession] += line
    manifest = _json(reference_dir / "reference_manifest.json")
    return PinnedReference(
        sequences=sequences,
        headers=headers,
        accessions={
            row["accession"]: row for row in _tsv(reference_dir / "accessions.tsv")
        },
        annotations=_tsv(reference_dir / "phospho_annotations.tsv"),
        segments=_tsv(reference_dir / "isoform_projection.tsv"),
        declared_absent=frozenset(
            item["accession"]
            for item in manifest["scope"].get("declared_absent_accessions", [])
        ),
        manifest=manifest,
    )


def read_table(path: Path, report: Report) -> list[dict[str, str]]:
    payload = path.read_bytes()
    if not payload.startswith(BOM):
        report.problem(f"{path.name}: input table must start with a UTF-8 BOM")
    text = payload.decode("utf-8-sig")
    lines = text.split("\n")
    header = lines[0].split("\t")
    if header != TABLE_COLUMNS:
        report.problem(f"{path.name}: unexpected column layout {header}")
    rows = []
    for line in lines[1:]:
        if line == "":
            continue
        cells = line.split("\t")
        if len(cells) != len(header):
            report.problem(f"{path.name}: row with {len(cells)} cells: {line!r}")
            continue
        rows.append(dict(zip(header, cells, strict=True)))
    ids = [row["id"] for row in rows]
    if ids != [str(number) for number in range(len(rows))]:
        report.problem(f"{path.name}: id column must count rows from 0, got {ids}")
    return rows


# ---------------------------------------------------------------------------
# 1. Manifest and bytes
# ---------------------------------------------------------------------------


def check_manifest(fixture_dir: Path, report: Report) -> None:
    manifest = _json(fixture_dir / "MANIFEST.json")
    listed = {entry["relative_path"]: entry["sha256"] for entry in manifest["files"]}
    present = {
        path.relative_to(fixture_dir).as_posix()
        for path in fixture_dir.rglob("*")
        if path.is_file()
    }
    for missing in sorted(set(listed) - present):
        report.problem(f"MANIFEST.json lists a missing file: {missing}")
    for extra in sorted(present - set(listed) - {"MANIFEST.json"}):
        report.problem(f"file not listed in MANIFEST.json: {extra}")
    for relative_path in sorted(present):
        payload = (fixture_dir / relative_path).read_bytes()
        if b"\r" in payload:
            report.problem(f"{relative_path}: carriage return in a fixture file")
        if not payload.endswith(b"\n"):
            report.problem(f"{relative_path}: missing final newline")
        try:
            payload.decode("utf-8")
        except UnicodeDecodeError:
            report.problem(f"{relative_path}: not valid UTF-8")
        expected = listed.get(relative_path)
        if expected is not None and hashlib.sha256(payload).hexdigest() != expected:
            report.problem(f"{relative_path}: SHA-256 differs from MANIFEST.json")
    report.counts["manifest_files"] = len(listed)

    reference_dir = fixture_dir / "reference"
    reference_manifest = _json(reference_dir / "reference_manifest.json")
    for entry in reference_manifest["files"]:
        path = reference_dir / entry["relative_path"]
        if not path.is_file():
            report.problem(f"reference manifest lists a missing file: {path.name}")
            continue
        payload = path.read_bytes()
        if hashlib.sha256(payload).hexdigest() != entry["sha256"]:
            report.problem(f"{path.name}: SHA-256 differs from the reference manifest")
        if len(payload) != entry["size_bytes"]:
            report.problem(f"{path.name}: size differs from the reference manifest")
    if manifest["reference"]["release"] != reference_manifest["source"]["release"]:
        report.problem("MANIFEST.json and the reference manifest name two releases")

    generator = ROOT / manifest["generator"]
    if generator.is_file():
        actual = hashlib.sha256(generator.read_bytes()).hexdigest()
        if actual != manifest["generator_sha256"]:
            report.problem(
                "generator_sha256 in MANIFEST.json differs from "
                f"{manifest['generator']}; regenerate the fixture"
            )


# ---------------------------------------------------------------------------
# 2. Reference subset consistency
# ---------------------------------------------------------------------------


def check_reference(reference: PinnedReference, report: Report) -> None:
    selected = [item["accession"] for item in reference.manifest["scope"]["entries"]]
    for accession in selected:
        row = reference.accessions.get(accession)
        if row is None or row["accession_class"] != "canonical":
            report.problem(f"selected entry {accession} is not a canonical accession")
    for accession in reference.declared_absent:
        if accession in reference.accessions or accession in reference.sequences:
            report.problem(f"{accession} is declared absent but is in the subset")

    for accession, row in reference.accessions.items():
        cls = row["accession_class"]
        sequence_id = row["sequence_id"]
        if cls in SEQUENCE_CLASSES:
            sequence = reference.sequences.get(sequence_id)
            if sequence is None:
                report.problem(f"{accession}: sequence {sequence_id} is not pinned")
            elif str(len(sequence)) != row["sequence_length"]:
                report.problem(f"{accession}: sequence_length disagrees with the FASTA")
            if cls != "displayed_isoform" and sequence_id != accession:
                report.problem(f"{accession}: sequence_id must be the accession")
            if cls == "displayed_isoform" and (
                reference.accessions.get(sequence_id, {}).get("accession_class")
                != "canonical"
            ):
                report.problem(f"{accession}: displayed isoform without canonical")
        elif sequence_id or row["sequence_length"]:
            report.problem(f"{accession}: class {cls} must not name a sequence")
        owners = row["entry_accessions"].split(";")
        if cls == "ambiguous_secondary" and len(owners) < 2:
            report.problem(f"{accession}: ambiguous secondary with one owner")
        if cls == "secondary" and len(owners) != 1:
            report.problem(f"{accession}: secondary accession with several owners")
    for accession in reference.sequences:
        cls = reference.accessions.get(accession, {}).get("accession_class")
        if cls not in ("canonical", "isoform"):
            report.problem(f"FASTA record {accession} has no canonical or isoform row")

    for row in reference.annotations:
        label = f"annotation {row['sequence_id']}:{row['position']}"
        position = int(row["position"])
        residue = MODIFICATION_RESIDUES.get(row["modification"])
        if residue is None or residue != row["annotated_residue"]:
            report.problem(f"{label}: modification and annotated residue disagree")
        if not row["note"].startswith(row["modification"]):
            report.problem(f"{label}: note does not start with the modification")
        basis = (
            "canonical" if row["sequence_id"] == row["entry_accession"] else "isoform"
        )
        if basis != row["coordinate_basis"]:
            report.problem(f"{label}: coordinate_basis disagrees with sequence_id")
        target = reference.accessions.get(row["sequence_id"], {}).get("sequence_id", "")
        sequence = reference.sequences.get(target, "")
        actual = sequence[position - 1] if 1 <= position <= len(sequence) else ""
        if actual != row["sequence_residue"]:
            report.problem(f"{label}: sequence_residue disagrees with the FASTA")
        if (row["comparable"] == "true") != (actual == row["annotated_residue"]):
            report.problem(f"{label}: comparable flag is wrong")
        tags = [tag for tag in row["qualifying_evidence"].split(";") if tag]
        others = [tag for tag in row["other_evidence"].split(";") if tag]
        if any(tag.split("|")[0] not in QUALIFYING_CODES for tag in tags):
            report.problem(f"{label}: non-qualifying code among qualifying evidence")
        if any(tag.split("|")[0] in QUALIFYING_CODES for tag in others):
            report.problem(f"{label}: qualifying code among other evidence")
        if (row["qualifying"] == "true") != bool(tags):
            report.problem(f"{label}: qualifying flag disagrees with the evidence")

    previous: dict[str, tuple[int, int]] = {}
    for segment in reference.segments:
        isoform_id = segment["isoform_id"]
        canonical = segment["canonical_accession"]
        iso_start, iso_end = int(segment["isoform_start"]), int(segment["isoform_end"])
        can_start = int(segment["canonical_start"])
        can_end = int(segment["canonical_end"])
        isoform_sequence = reference.sequences.get(isoform_id, "")
        canonical_sequence = reference.sequences.get(canonical, "")
        label = f"projection {isoform_id} {iso_start}-{iso_end}"
        if iso_end - iso_start != can_end - can_start or iso_start > iso_end:
            report.problem(f"{label}: segment lengths disagree")
        if not (
            1 <= iso_start
            and iso_end <= len(isoform_sequence)
            and 1 <= can_start
            and can_end <= len(canonical_sequence)
        ):
            report.problem(f"{label}: segment leaves a sequence")
        elif (
            isoform_sequence[iso_start - 1 : iso_end]
            != canonical_sequence[can_start - 1 : can_end]
        ):
            report.problem(f"{label}: isoform and canonical residues differ")
        last = previous.get(isoform_id)
        if last is not None and (iso_start <= last[0] or can_start <= last[1]):
            report.problem(f"{label}: segments overlap or are out of order")
        previous[isoform_id] = (iso_end, can_end)
    report.counts["reference_sequences"] = len(reference.sequences)
    report.counts["reference_annotations"] = len(reference.annotations)
    report.counts["reference_projection_segments"] = len(reference.segments)


# ---------------------------------------------------------------------------
# Independent derivation
# ---------------------------------------------------------------------------


def window_at(sequence: str, position: int) -> str:
    """Walk from 15 residues before the site to 15 after, padding outside."""

    characters = []
    for offset in range(-FLANK, FLANK + 1):
        index = position + offset
        characters.append(sequence[index - 1] if 1 <= index <= len(sequence) else PAD)
    return "".join(characters)


def classify_accession(reference: PinnedReference, accession: str) -> str:
    row = reference.accessions.get(accession)
    if row is not None:
        return row["accession_class"]
    match = re.fullmatch(r"([A-Z0-9]+)-([0-9]+)", accession)
    if match:
        base = reference.accessions.get(match.group(1))
        if base is not None and base["accession_class"] == "canonical":
            return "undeclared_isoform"
    return "not_in_reference"


def annotation_at(
    reference: PinnedReference,
    sequence_id: str,
    position: int,
) -> dict[str, Any] | None:
    rows = [
        row
        for row in reference.annotations
        if row["sequence_id"] == sequence_id
        and int(row["position"]) == position
        and row["comparable"] == "true"
    ]
    if not rows:
        return None
    evidence = [
        tag
        for row in rows
        if row["qualifying"] == "true"
        for tag in row["qualifying_evidence"].split(";")
    ]
    return {
        "sequence_id": sequence_id,
        "position": position,
        "annotation_count": len(rows),
        "modifications": sorted({row["modification"] for row in rows}),
        "qualifying": bool(evidence),
        "qualifying_evidence": evidence,
    }


def canonical_position(
    reference: PinnedReference,
    isoform_id: str,
    position: int,
) -> dict[str, Any] | None:
    for segment in reference.segments:
        if segment["isoform_id"] != isoform_id:
            continue
        if int(segment["isoform_start"]) <= position <= int(segment["isoform_end"]):
            shift = int(segment["canonical_start"]) - int(segment["isoform_start"])
            accession = segment["canonical_accession"]
            return {
                "canonical_accession": accession,
                "canonical_position": position + shift,
                "canonical_residue": reference.sequences[accession][
                    position + shift - 1
                ],
            }
    return None


def derive_reference(
    reference: PinnedReference, row_input: Mapping[str, Any]
) -> dict[str, Any]:
    accession = row_input["protein"]
    position = row_input["position"]
    result: dict[str, Any] = {
        "accession": accession,
        "accession_class": None,
        "sequence_id": None,
        "isoform_id": None,
        "sequence_length": None,
        "position": position,
        "position_in_sequence": None,
        "reference_residue": None,
        "reference_window": None,
        "near_terminus": None,
        "canonical_projection": None,
        "annotation": None,
    }
    if row_input["reverse"] or row_input["potential_contaminant"]:
        return result
    cls = classify_accession(reference, accession)
    result["accession_class"] = cls
    if cls not in SEQUENCE_CLASSES:
        return result
    sequence_id = reference.accessions[accession]["sequence_id"]
    sequence = reference.sequences[sequence_id]
    result["sequence_id"] = sequence_id
    result["isoform_id"] = accession if cls == "isoform" else None
    result["sequence_length"] = len(sequence)
    result["position_in_sequence"] = 0 < position <= len(sequence)
    if not result["position_in_sequence"]:
        return result
    result["reference_residue"] = sequence[position - 1]
    result["reference_window"] = window_at(sequence, position)
    missing_left = position - FLANK < 1
    missing_right = position + FLANK > len(sequence)
    if missing_left and missing_right:
        result["near_terminus"] = "both"
    elif missing_left:
        result["near_terminus"] = "n_terminal"
    elif missing_right:
        result["near_terminus"] = "c_terminal"
    if cls == "isoform":
        projected = canonical_position(reference, sequence_id, position)
        result["canonical_projection"] = projected
        result["annotation"] = {
            "isoform_coordinates": annotation_at(reference, sequence_id, position),
            "projected_canonical": (
                None
                if projected is None
                else annotation_at(
                    reference,
                    projected["canonical_accession"],
                    projected["canonical_position"],
                )
            ),
        }
    else:
        result["annotation"] = {
            "canonical": annotation_at(reference, sequence_id, position)
        }
    return result


def derive_benchmark(
    row_input: Mapping[str, Any], derived: Mapping[str, Any]
) -> dict[str, Any]:
    windows = list(row_input["sequence_windows"])
    distinct = sorted(set(windows), key=windows.index)
    cls = derived["accession_class"]
    reason: str | None = None
    if row_input["reverse"]:
        outcome, reason = "not_evaluated", "reverse"
    elif row_input["potential_contaminant"]:
        outcome, reason = "not_evaluated", "potential_contaminant"
    elif cls == "ambiguous_secondary":
        outcome, reason = "ambiguous", "ambiguous_secondary_accession"
    elif cls == "ambiguous_secondary_isoform":
        outcome, reason = "ambiguous", "ambiguous_secondary_isoform"
    elif cls == "secondary":
        outcome, reason = "unresolved", "secondary_accession"
    elif cls == "secondary_isoform":
        outcome, reason = "unresolved", "secondary_isoform"
    elif cls == "missing_isoform":
        outcome, reason = "unresolved", "missing_isoform_sequence"
    elif cls == "undeclared_isoform":
        outcome, reason = "unresolved", "undeclared_isoform"
    elif cls == "not_in_reference":
        outcome, reason = "unresolved", "accession_not_in_reference"
    elif len(distinct) > 1:
        outcome, reason = "ambiguous", "multiple_sequence_windows"
    elif derived["position_in_sequence"] is False:
        outcome, reason = "sequence_disagreement", "position_out_of_bounds"
    elif derived["reference_residue"] != row_input["amino_acid"]:
        outcome, reason = "sequence_disagreement", "residue_mismatch"
    else:
        outcome = "sequence_agreement"

    window_reason: str | None = None
    if outcome != "sequence_agreement":
        window_outcome = "not_comparable"
        window_reason = (
            "multiple_sequence_windows"
            if reason == "multiple_sequence_windows"
            else "mapping_not_sequence_agreement"
        )
    elif not distinct:
        window_outcome, window_reason = "not_comparable", "no_supplied_window"
    elif distinct == [derived["reference_window"]]:
        window_outcome = "window_agreement"
    else:
        window_outcome = "window_disagreement"

    basis: str | None = None
    annotation_reason: str | None = None
    if outcome != "sequence_agreement":
        annotation = "not_comparable"
        annotation_reason = "mapping_not_sequence_agreement"
    elif window_outcome == "window_disagreement":
        annotation, annotation_reason = "not_comparable", "window_disagreement"
    elif cls == "isoform":
        own = derived["annotation"]["isoform_coordinates"]
        projected = derived["annotation"]["projected_canonical"]
        projection = derived["canonical_projection"]
        if own and own["qualifying"]:
            annotation, basis = "qualifying_annotation", "isoform"
        elif projected and projected["qualifying"]:
            annotation, basis = "qualifying_annotation", "projected_canonical"
        elif own is None and projection is None:
            annotation = "not_comparable"
            annotation_reason = "isoform_site_without_projection"
        else:
            annotation = "no_qualifying_annotation"
            basis = "isoform" if projection is None else "projected_canonical"
            annotation_reason = (
                "no_annotation"
                if own is None and projected is None
                else "non_qualifying_annotation_only"
            )
    else:
        found = derived["annotation"]["canonical"]
        basis = "canonical"
        if found and found["qualifying"]:
            annotation = "qualifying_annotation"
        else:
            annotation = "no_qualifying_annotation"
            annotation_reason = (
                "no_annotation" if found is None else "non_qualifying_annotation_only"
            )

    positions = row_input["positions_within_proteins"]
    members = len(row_input["proteins"])
    positions_differ = len(set(positions)) > 1
    composition = "unreadable"
    if members and members == len(positions):
        if members == 1:
            composition = "single_member"
        else:
            composition = (
                "shared_differing_positions"
                if positions_differ
                else "shared_same_position"
            )
    matching = None
    for index, window in enumerate(windows, start=1):
        if window == derived["reference_window"]:
            matching = index
            break
    return {
        "mapping_outcome": outcome,
        "mapping_reason": reason,
        "window_outcome": window_outcome,
        "window_reason": window_reason,
        "annotation_outcome": annotation,
        "annotation_reason": annotation_reason,
        "annotation_basis": basis,
        "sequence_consistent": (
            outcome == "sequence_agreement" and window_outcome != "window_disagreement"
        ),
        "shared_group": {
            "member_count": members,
            "positions_differ": positions_differ,
            "window_count": len(windows),
            "composition": composition,
        },
        "supplied_window_matching_reference": matching,
    }


def fasta_status(
    reference: PinnedReference,
    accession: str,
    residue: str,
    position: int,
    supplied: str,
) -> str:
    """The FASTA-stage status the audit documents, tested in PhosPy's order."""

    if accession not in reference.sequences:
        return "accession_not_found"
    sequence = reference.sequences[accession]
    if position > len(sequence):
        return "site_out_of_bounds"
    if sequence[position - 1] != residue:
        return "residue_mismatch"
    if not supplied and (position <= FLANK or position > len(sequence) - FLANK):
        return "insufficient_flanking_sequence"
    if supplied and supplied != window_at(sequence, position):
        return "existing_sequence_conflict"
    return "resolved"


def window_rejection(residue: str, window: str) -> str | None:
    """Why the builder's documented window checks would refuse a window."""

    if window == "":
        return "missing_site_sequence"
    if len(window) < 3 or set(window) - BUILDER_WINDOW_CHARACTERS:
        return "site_sequence_invalid_characters"
    unpadded = PAD not in window and "-" not in window
    if unpadded and len(window) % 2 == 1 and window[(len(window) - 1) // 2] != residue:
        return "window_centre_residue_mismatch"
    return None


def derive_table_outcome(
    reference: PinnedReference,
    rows: Sequence[Mapping[str, str]],
) -> dict[str, tuple[str, str | None]]:
    """Outcome of building one isolated table alone, with and without FASTA."""

    rejections = [
        window_rejection(row["Amino acid"], row["Sequence window"]) for row in rows
    ]
    statuses = [
        fasta_status(
            reference,
            row["Protein"],
            row["Amino acid"],
            int(row["Position"]),
            row["Sequence window"],
        )
        for row in rows
    ]
    keys = {(row["Protein"], row["Amino acid"], row["Position"]) for row in rows}
    if "window_centre_residue_mismatch" in rejections:
        failure = ("build_fails", "window_centre_residue_mismatch")
        return {"without_fasta": failure, "with_fasta": failure}
    if len(keys) < len(rows):
        failure = ("build_fails", "duplicate_site_key")
        return {"without_fasta": failure, "with_fasta": failure}
    if "missing_site_sequence" in rejections:
        filled = all(status == "resolved" for status in statuses)
        return {
            "without_fasta": ("build_fails", "missing_site_sequence"),
            "with_fasta": (
                ("built", None)
                if filled
                else ("build_fails", "site_sequence_unresolved")
            ),
        }
    return {"without_fasta": ("built", None), "with_fasta": ("built", None)}


def derive_workflow(
    reference: PinnedReference,
    row: Mapping[str, str],
    *,
    main_table: bool,
    table_outcome: Mapping[str, tuple[str, str | None]] | None,
) -> dict[str, Any]:
    accession = row["Protein"]
    residue = row["Amino acid"]
    position = int(row["Position"])
    window = row["Sequence window"]
    site = f"{residue}{position}"
    flagged = row["Reverse"] == "+" or row["Potential contaminant"] == "+"
    not_passed = {"without_fasta": "not_passed", "with_fasta": "not_passed"}
    candidate = {
        "row_id": row["id"],
        "protein_accession": accession,
        "site": site,
        "site_sequence": window,
        "localisation_confidence": row["Localization prob"],
    }
    result: dict[str, Any] = {
        "benchmark_exclusion": None,
        "importer_outcome": "retained",
        "candidate": candidate,
        "builder_outcome": {"without_fasta": "built", "with_fasta": "built"},
        "build_failure": None,
        "fasta_stage_status": None,
        "expected_output": None,
        "outcome_if_not_excluded": None,
    }
    if main_table:
        if row["Gene names"] == "" and not flagged:
            result["benchmark_exclusion"] = {
                "stage": "before_import",
                "reason": "blank_gene_name",
            }
            result["importer_outcome"] = "not_passed"
            result["candidate"] = None
            result["builder_outcome"] = not_passed
            result["outcome_if_not_excluded"] = {
                "stage": "import",
                "outcome": "import_fails",
                "reason": "blank_gene_name",
            }
            return result
        if flagged or accession.startswith(("REV__", "CON__")):
            result["importer_outcome"] = (
                "removed_reverse" if row["Reverse"] == "+" else "removed_contaminant"
            )
            if not flagged:
                result["importer_outcome"] = (
                    "removed_reverse_prefix"
                    if accession.startswith("REV__")
                    else "removed_contaminant_prefix"
                )
            result["candidate"] = None
            result["builder_outcome"] = not_passed
            return result
        excluded: tuple[str, str] | None = None
        if ";" in window:
            excluded = ("multiple_sequence_windows", "site_sequence_invalid_characters")
        elif float(row["Localization prob"]) < LOCALISATION_THRESHOLD:
            excluded = ("localisation_below_threshold", "localisation_below_threshold")
        if excluded is not None:
            result["benchmark_exclusion"] = {
                "stage": "before_build",
                "reason": excluded[0],
            }
            result["builder_outcome"] = not_passed
            result["outcome_if_not_excluded"] = {
                "stage": "build",
                "outcome": "build_fails",
                "reason": excluded[1],
            }
            return result
        result["fasta_stage_status"] = fasta_status(
            reference, accession, residue, position, window
        )
        result["expected_output"] = {
            "protein_accession": accession,
            "site": site,
            "site_sequence": window,
            "site_sequence_origin": "supplied",
            "value_handling": "preserved",
        }
        return result

    assert table_outcome is not None
    status = fasta_status(reference, accession, residue, position, window)
    result["builder_outcome"] = {
        label: table_outcome[label][0] for label in ("without_fasta", "with_fasta")
    }
    failures: dict[str, Any] = {}
    for label in ("without_fasta", "with_fasta"):
        outcome, reason = table_outcome[label]
        if outcome == "build_fails":
            failures[label] = {"reason": reason}
            if reason == "site_sequence_unresolved":
                failures[label]["fasta_stage_status"] = status
    result["build_failure"] = failures or None
    if table_outcome["with_fasta"][0] == "built":
        result["fasta_stage_status"] = status
        result["expected_output"] = {
            "protein_accession": accession,
            "site": site,
            "site_sequence": window_at(reference.sequences[accession], position),
            "site_sequence_origin": "supplied" if window else "derived_by_phospy",
            "value_handling": "preserved" if window else "derived",
            "applies_to": "with_fasta",
        }
    return result


def derive_counts(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    exclusions: dict[str, int] = {}
    statuses: dict[str, int] = {}
    tally = {
        "before_import": 0,
        "before_build": 0,
        "reverse_prefix": 0,
        "contaminant_prefix": 0,
        "reverse": 0,
        "contaminant": 0,
        "retained": 0,
        "passed": 0,
        "built_with": 0,
        "built_without": 0,
    }
    for case in cases:
        workflow = case["workflow_expectation"]
        exclusion = workflow["benchmark_exclusion"]
        if exclusion:
            tally[exclusion["stage"]] += 1
            key = f"{exclusion['stage']}:{exclusion['reason']}"
            exclusions[key] = exclusions.get(key, 0) + 1
        tally["reverse"] += workflow["importer_outcome"] == "removed_reverse"
        tally["contaminant"] += workflow["importer_outcome"] == "removed_contaminant"
        for reason in ("reverse_prefix", "contaminant_prefix"):
            tally[reason] += workflow["importer_outcome"] == f"removed_{reason}"
        tally["retained"] += workflow["importer_outcome"] == "retained"
        with_fasta = workflow["builder_outcome"]["with_fasta"]
        tally["passed"] += with_fasta != "not_passed"
        tally["built_with"] += with_fasta == "built"
        tally["built_without"] += (
            workflow["builder_outcome"]["without_fasta"] == "built"
        )
        if with_fasta == "built" and workflow["fasta_stage_status"]:
            status = workflow["fasta_stage_status"]
            statuses[status] = statuses.get(status, 0) + 1
    return {
        "counting_unit": "table row",
        "rows": len(cases),
        "excluded_before_import": tally["before_import"],
        "passed_to_importer": len(cases) - tally["before_import"],
        "removed_by_importer": {
            "reverse_prefix": tally["reverse_prefix"],
            "contaminant_prefix": tally["contaminant_prefix"],
            "reverse": tally["reverse"],
            "potential_contaminant": tally["contaminant"],
        },
        "importer_candidates": tally["retained"],
        "excluded_before_build": tally["before_build"],
        "benchmark_exclusions_by_reason": dict(sorted(exclusions.items())),
        "passed_to_builder": tally["passed"],
        "built_with_fasta": tally["built_with"],
        "built_without_fasta": tally["built_without"],
        "fasta_stage_status_of_built_rows": dict(sorted(statuses.items())),
    }


# ---------------------------------------------------------------------------
# 3-5. Cases
# ---------------------------------------------------------------------------


def _differences(expected: Any, derived: Any, path: str = "") -> list[str]:
    if isinstance(expected, dict) and isinstance(derived, dict):
        found = []
        for key in sorted(set(expected) | set(derived)):
            if key not in expected or key not in derived:
                found.append(f"{path}{key}: present on one side only")
            else:
                found.extend(_differences(expected[key], derived[key], f"{path}{key}."))
        return found
    if expected != derived:
        return [f"{path.rstrip('.')}: expected {expected!r}, derived {derived!r}"]
    return []


def _row_input(row: Mapping[str, str]) -> dict[str, Any]:
    tokens = [
        p.strip() for p in row["Positions within proteins"].split(";") if p.strip()
    ]
    try:
        positions = [int(p) for p in tokens if p.isascii() and p.isdecimal()]
    except ValueError:
        positions = []
    if len(positions) != len(tokens) or any(p < 1 for p in positions):
        positions = []
    return {
        "protein": row["Protein"],
        "position": int(row["Position"]),
        "amino_acid": row["Amino acid"],
        "sequence_windows": [w for w in row["Sequence window"].split(";") if w],
        "proteins": [p for p in row["Proteins"].split(";") if p.strip()],
        "positions_within_proteins": positions,
        "leading_proteins": row["Leading proteins"],
        "gene_names": row["Gene names"],
        "localization_prob": row["Localization prob"],
        "reverse": row["Reverse"] == "+",
        "potential_contaminant": row["Potential contaminant"] == "+",
    }


def scenarios_of(case: Mapping[str, Any]) -> list[str]:
    """Name the required scenarios a case satisfies, from its derived facts."""

    reference = case["reference_expectation"]
    benchmark = case["benchmark_expectation"]
    workflow = case["workflow_expectation"]
    row_input = case["input"]
    covers = set(case["covers"])
    window = reference["reference_window"] or ""
    valid = (
        benchmark["mapping_outcome"] == "sequence_agreement"
        and benchmark["window_outcome"] == "window_agreement"
    )
    built = workflow["builder_outcome"]["with_fasta"] == "built"
    rejected = workflow["builder_outcome"]["with_fasta"] == "build_fails"
    projection = reference["canonical_projection"]
    found = []
    for residue, name in (("S", "serine"), ("T", "threonine"), ("Y", "tyrosine")):
        if (
            valid
            and reference["accession_class"] == "canonical"
            and row_input["amino_acid"] == residue
            and benchmark["annotation_outcome"] == "qualifying_annotation"
        ):
            found.append(f"valid canonical phospho{name}")
    if (
        valid
        and projection
        and projection["canonical_position"] != reference["position"]
    ):
        found.append("isoform coordinate that differs from the canonical coordinate")
    if benchmark["shared_group"]["member_count"] > 1:
        found.append("shared protein group")
    found.append(f"group composition {benchmark['shared_group']['composition']}")
    if benchmark["mapping_outcome"] == "ambiguous":
        found.append("ambiguously mapped row")
    if valid and window.startswith(PAD):
        found.append("valid N-terminal site with a padded window")
    if valid and window.endswith(PAD):
        found.append("valid C-terminal site with a padded window")
    if benchmark["mapping_reason"] == "residue_mismatch" and "residue_error" in covers:
        found.append(
            "deliberate residue error carried through by PhosPy"
            if built
            else "deliberate residue error rejected by PhosPy"
            if rejected
            else "deliberate residue error not passed to the builder"
        )
    if "coordinate_error" in covers and built:
        if benchmark["mapping_outcome"] == "sequence_disagreement":
            found.append("deliberate coordinate error found by residue or bounds")
        if benchmark["window_outcome"] == "window_disagreement":
            found.append(
                "deliberate coordinate error found by the sequence window only"
            )
    if benchmark["annotation_outcome"] == "no_qualifying_annotation":
        found.append("evaluable site without a qualifying annotation")
    if benchmark["mapping_outcome"] == "unresolved":
        found.append("unevaluable mapping")
    if (
        benchmark["sequence_consistent"]
        and benchmark["annotation_outcome"] == "not_comparable"
    ):
        found.append("sequence-consistent site that is not comparable with annotations")
    output = workflow["expected_output"] or {}
    if output.get("site_sequence_origin") == "derived_by_phospy":
        found.append("window derived by PhosPy")
    return found


def check_cases(fixture_dir: Path, reference: PinnedReference, report: Report) -> None:
    expected = _json(fixture_dir / "expected" / "expected_results.json")
    configuration = expected["workflow_configuration"]
    column_mapping = configuration["column_mapping"]
    if (
        configuration.get("input_layout") != "site_table"
        or configuration.get("import_routes", {}).get("importer")
        != "phospy.api.import_maxquant_site_table"
        or column_mapping.get("protein_accession") != "Protein"
        or column_mapping.get("site_position") != "Position"
        or column_mapping.get("amino_acid") != "Amino acid"
        or {"peptide_sequence", "modified_peptide_sequence", "unique_feature_id"}
        & column_mapping.keys()
    ):
        report.problem(
            "workflow_configuration: expected the MaxQuant scalar site-table route"
        )
    tables: dict[str, list[dict[str, str]]] = {}
    for table in expected["input_tables"]:
        rows = read_table(fixture_dir / table["relative_path"], report)
        tables[table["table_id"]] = rows
        if len(rows) != table["row_count"]:
            report.problem(f"{table['table_id']}: row_count disagrees with the table")

    case_ids = [case["case_id"] for case in expected["cases"]]
    if len(set(case_ids)) != len(case_ids):
        report.problem("case IDs are not unique")
    used: set[tuple[str, str]] = set()
    table_outcomes = {
        table_id: derive_table_outcome(reference, rows)
        for table_id, rows in tables.items()
        if table_id != "main"
    }
    for case in expected["cases"]:
        case_id = case["case_id"]
        rows = tables.get(case["table_id"], [])
        row: dict[str, str] | None = next(
            (item for item in rows if item["id"] == case["row_id"]), None
        )
        if row is None:
            report.problem(f"{case_id}: no row {case['row_id']} in {case['table_id']}")
            continue
        if (case["table_id"], case["row_id"]) in used:
            report.problem(f"{case_id}: its row is claimed by another case")
        used.add((case["table_id"], case["row_id"]))
        row_input = _row_input(row)
        derived_reference = derive_reference(reference, row_input)
        derived_benchmark = derive_benchmark(row_input, derived_reference)
        derived = {
            "input": row_input,
            "reference_expectation": derived_reference,
            "benchmark_expectation": derived_benchmark,
            "workflow_expectation": derive_workflow(
                reference,
                row,
                main_table=case["table_id"] == "main",
                table_outcome=table_outcomes.get(case["table_id"]),
            ),
        }
        for block, value in derived.items():
            for difference in _differences(case[block], value):
                report.problem(f"{case_id}: {block}: {difference}")
        accession = row_input["protein"]
        if (
            not (row_input["reverse"] or row_input["potential_contaminant"])
            and accession not in reference.accessions
            and accession not in reference.declared_absent
        ):
            report.problem(
                f"{case_id}: {accession} is outside the subset and not declared absent"
            )
        group = (
            zip(
                row_input["proteins"],
                row_input["positions_within_proteins"],
                strict=True,
            )
            if derived_benchmark["shared_group"]["composition"] != "unreadable"
            else ()
        )
        for member, position in group:
            sequence = reference.sequences.get(member)
            if sequence is None or member == accession:
                continue
            if not (
                0 < position <= len(sequence)
                and sequence[position - 1] == row_input["amino_acid"]
            ):
                report.problem(f"{case_id}: group member {member} disagrees")
        for cross_check in case["cross_checks"]:
            if cross_check["sequence_window"] != derived_reference["reference_window"]:
                report.problem(f"{case_id}: cross-check window differs from reference")
        for scenario in scenarios_of(case):
            report.scenarios.setdefault(scenario, []).append(case_id)

    for table_id, rows in tables.items():
        if len([key for key in used if key[0] == table_id]) != len(rows):
            report.problem(f"{table_id}: some rows have no case")
    for table in expected["input_tables"]:
        rows = tables[table["table_id"]]
        retained = [
            row
            for row in rows
            if row["Reverse"] != "+"
            and row["Potential contaminant"] != "+"
            and not row["Protein"].startswith(("REV__", "CON__"))
            and (table["table_id"] != "main" or row["Gene names"].strip())
        ]
        passed = [
            row
            for row in rows
            if table["table_id"] != "main"
            or row["Gene names"].strip()
            or row["Reverse"] == "+"
            or row["Potential contaminant"] == "+"
        ]
        derived_diagnostics = {
            "prefix_derived_rows": {
                "reverse": sum(
                    row["Protein"].startswith("REV__") and row["Reverse"] != "+"
                    for row in passed
                ),
                "potential_contaminant": sum(
                    row["Protein"].startswith("CON__")
                    and row["Potential contaminant"] != "+"
                    for row in passed
                ),
            },
            "identity_source": "scalar_pair",
            "protein_group_rows": sum(";" in row["Proteins"] for row in retained),
            "multi_window_rows": sum(
                len(
                    {
                        window.strip()
                        for window in row["Sequence window"].split(";")
                        if window.strip()
                    }
                )
                > 1
                for row in retained
            ),
            "multi_site_rows": 0,
            "peptide_evidence_rows": 0,
        }
        for difference in _differences(
            table["expected_importer_diagnostics"], derived_diagnostics
        ):
            report.problem(
                f"{table['table_id']}: expected_importer_diagnostics: {difference}"
            )
        table_cases = [
            case for case in expected["cases"] if case["table_id"] == table["table_id"]
        ]
        if table["table_id"] == "main":
            for difference in _differences(
                table["expected_counts"], derive_counts(table_cases)
            ):
                report.problem(f"main: expected_counts: {difference}")
            keys = [
                (case["input"]["protein"], case["workflow_expectation"]["candidate"])
                for case in table_cases
            ]
            sites = [
                (protein, candidate["site"]) for protein, candidate in keys if candidate
            ]
            if len(set(sites)) != len(sites):
                report.problem("main: two candidates share an accession and site")
        else:
            outcome = table_outcomes[table["table_id"]]
            declared = table["expected_run_outcome"]
            for label in ("without_fasta", "with_fasta"):
                block = declared[f"builder_{label}"]
                if (block["outcome"], block["reason"]) != outcome[label]:
                    report.problem(
                        f"{table['table_id']}: builder_{label} disagrees with the "
                        f"documented rules: {outcome[label]}"
                    )
            if declared["importer_candidates"] != len(table_cases):
                report.problem(f"{table['table_id']}: importer_candidates is wrong")

    main_cases = [case for case in expected["cases"] if case["table_id"] == "main"]
    for key, declared_counts in expected["expected_outcome_counts"].items():
        tally: dict[str, int] = {}
        for case in main_cases:
            value = case["benchmark_expectation"][key]
            tally[value] = tally.get(value, 0) + 1
        if dict(sorted(tally.items())) != declared_counts:
            report.problem(f"expected_outcome_counts.{key} disagrees with the cases")
    for scenario in REQUIRED_SCENARIOS:
        if not report.scenarios.get(scenario):
            report.problem(f"no case covers the required scenario: {scenario}")
    report.counts["cases"] = len(expected["cases"])
    report.counts["input_tables"] = len(tables)
    report.counts["input_rows"] = sum(len(rows) for rows in tables.values())


def verify_fixture(fixture_dir: Path) -> Report:
    """Run every check and return the collected problems."""

    report = Report()
    check_manifest(fixture_dir, report)
    reference = read_reference(fixture_dir / "reference", report)
    check_reference(reference, report)
    check_cases(fixture_dir, reference, report)
    return report


def explain(fixture_dir: Path, case_id: str) -> str:
    """Describe, step by step, how one case's reference values are derived."""

    report = Report()
    reference = read_reference(fixture_dir / "reference", report)
    expected = _json(fixture_dir / "expected" / "expected_results.json")
    case = next((c for c in expected["cases"] if c["case_id"] == case_id), None)
    if case is None:
        known = ", ".join(c["case_id"] for c in expected["cases"])
        return f"unknown case {case_id!r}. Known cases: {known}"
    table = next(
        t for t in expected["input_tables"] if t["table_id"] == case["table_id"]
    )
    row = next(
        r
        for r in read_table(fixture_dir / table["relative_path"], report)
        if r["id"] == case["row_id"]
    )
    row_input = _row_input(row)
    derived = derive_reference(reference, row_input)
    benchmark = derive_benchmark(row_input, derived)
    lines = [
        f"case            {case_id}",
        f"input           {table['relative_path']} row id {row['id']}",
        f"reported        {row['Protein']} {row['Amino acid']}{row['Position']}",
        f"supplied window {row['Sequence window'] or '(blank)'}",
        f"accession class {derived['accession_class']}",
    ]
    sequence_id = derived["sequence_id"]
    if sequence_id is None:
        lines.append("sequence        none: the accession cannot be evaluated")
    else:
        sequence = reference.sequences[sequence_id]
        lines.append(f"sequence        >{reference.headers[sequence_id]}")
        lines.append(f"length          {len(sequence)}")
        if derived["position_in_sequence"]:
            position = row_input["position"]
            first = max(1, position - FLANK)
            last = min(len(sequence), position + FLANK)
            lines.append(
                f"residue         position {position} is {derived['reference_residue']}"
            )
            lines.append(
                f"window          residues {first}-{last}, padded to "
                f"{2 * FLANK + 1}: {derived['reference_window']}"
            )
        else:
            lines.append(f"residue         position {row_input['position']} is outside")
    if derived["canonical_projection"]:
        projection = derived["canonical_projection"]
        lines.append(
            "projection      "
            f"{projection['canonical_accession']} position "
            f"{projection['canonical_position']} "
            f"({projection['canonical_residue']})"
        )
    lines.append(f"annotation      {json.dumps(derived['annotation'])}")
    lines.append(
        f"mapping         {benchmark['mapping_outcome']} "
        f"({benchmark['mapping_reason']})"
    )
    lines.append(
        f"window check    {benchmark['window_outcome']} ({benchmark['window_reason']})"
    )
    lines.append(
        f"annotation      {benchmark['annotation_outcome']} "
        f"({benchmark['annotation_reason']}, basis {benchmark['annotation_basis']})"
    )
    matches = (
        derived == case["reference_expectation"]
        and benchmark == case["benchmark_expectation"]
    )
    lines.append(f"frozen values   {'reproduced' if matches else 'DIFFER'}")
    return "\n".join(lines)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Verify the frozen UniProtKB phosphosite mapping fixture from local "
            "files, with network access disabled."
        )
    )
    parser.add_argument("--fixture-dir", type=Path, default=DEFAULT_FIXTURE_DIR)
    parser.add_argument(
        "--explain",
        metavar="CASE_ID",
        default=None,
        help="Print the derivation of one case instead of verifying everything.",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    with network_blocked():
        if args.explain is not None:
            print(explain(args.fixture_dir, args.explain))
            return 0
        report = verify_fixture(args.fixture_dir)
    for key, value in report.counts.items():
        print(f"{key}={value}")
    print(f"required_scenarios={len(REQUIRED_SCENARIOS)}")
    print("network_access=blocked")
    for message in report.problems:
        print(f"problem={message}", file=sys.stderr)
    print(f"fixture_status={'verified' if report.ok else 'failed'}")
    return 0 if report.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
