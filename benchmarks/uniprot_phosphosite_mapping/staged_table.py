"""Read the staged MaxQuant site table as the benchmark sees it before import.

The table is read with every cell as text and no missing-value inference, as
``workflow-audit-and-input-selection.md``, section 8, requires. Protein-group
membership, the positions of the other members and the full list of sequence
windows are observable only here: the importer reduces them.
"""

from __future__ import annotations

import csv
from collections.abc import Sequence
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from typing import Any

import pandas as pd

from .comparison import SiteObservation

COLUMN_ROW_ID = "id"
COLUMN_PROTEINS = "Proteins"
COLUMN_GROUP_POSITIONS = "Positions within proteins"
COLUMN_LEADING_PROTEINS = "Leading proteins"
COLUMN_PROTEIN = "Protein"
COLUMN_POSITION = "Position"
COLUMN_AMINO_ACID = "Amino acid"
COLUMN_GENE_NAMES = "Gene names"
COLUMN_LOCALISATION = "Localization prob"
COLUMN_WINDOW = "Sequence window"
COLUMN_REVERSE = "Reverse"
COLUMN_CONTAMINANT = "Potential contaminant"

# The PXD063667 export and the frozen fixture use the same sample headers.
PXD063667_INTENSITY_COLUMNS = (
    "Intensity A1.1",
    "Intensity A1.2",
    "Intensity B1.1",
    "Intensity B1.2",
    "Intensity C1.1",
    "Intensity C1.2",
    "Intensity D1.1",
    "Intensity D1.2",
)

# Columns the benchmark reads itself. The importer checks its own columns.
BENCHMARK_COLUMNS = (
    COLUMN_ROW_ID,
    COLUMN_PROTEINS,
    COLUMN_GROUP_POSITIONS,
    COLUMN_LEADING_PROTEINS,
    COLUMN_PROTEIN,
    COLUMN_POSITION,
    COLUMN_AMINO_ACID,
    COLUMN_GENE_NAMES,
    COLUMN_LOCALISATION,
    COLUMN_WINDOW,
    COLUMN_REVERSE,
    COLUMN_CONTAMINANT,
)
LIST_SEPARATOR = ";"
FLAG_VALUE = "+"
TABLE_READING = (
    "every column as text, no missing-value inference, UTF-8 with a byte-order mark"
)


class BenchmarkInputError(Exception):
    """The staged table cannot be read the way the benchmark requires."""


class GroupComposition(StrEnum):
    SINGLE_MEMBER = "single_member"
    SHARED_SAME_POSITION = "shared_same_position"
    SHARED_DIFFERING_POSITIONS = "shared_differing_positions"
    UNREADABLE = "unreadable"


@dataclass(frozen=True, slots=True)
class StagedRow:
    """One row of the site table: one modified residue within one protein group."""

    row_id: str
    protein: str
    position: int
    amino_acid: str
    sequence_windows: tuple[str, ...]
    proteins: tuple[str, ...]
    positions_within_proteins: tuple[int, ...]
    group_composition: GroupComposition
    leading_proteins: str
    gene_names: str
    localization_prob: str
    reverse: bool
    potential_contaminant: bool

    @property
    def flagged(self) -> bool:
        return self.reverse or self.potential_contaminant

    @property
    def has_blank_gene_name(self) -> bool:
        return self.gene_names.strip() == ""

    @property
    def localisation_probability(self) -> float | None:
        try:
            return float(self.localization_prob)
        except ValueError:
            return None

    def observation(self) -> SiteObservation:
        return SiteObservation(
            accession=self.protein,
            residue=self.amino_acid,
            position=self.position,
            windows=self.sequence_windows,
            reverse=self.reverse,
            potential_contaminant=self.potential_contaminant,
        )

    def shared_group(self) -> dict[str, Any]:
        """Group facts that are reported, not judged."""

        return {
            "member_count": len(self.proteins),
            "positions_differ": len(set(self.positions_within_proteins)) > 1,
            "window_count": len(self.sequence_windows),
            "composition": self.group_composition.value,
        }

    def input_block(self) -> dict[str, Any]:
        return {
            "protein": self.protein,
            "position": self.position,
            "amino_acid": self.amino_acid,
            "sequence_windows": list(self.sequence_windows),
            "proteins": list(self.proteins),
            "positions_within_proteins": list(self.positions_within_proteins),
            "leading_proteins": self.leading_proteins,
            "gene_names": self.gene_names,
            "localization_prob": self.localization_prob,
            "reverse": self.reverse,
            "potential_contaminant": self.potential_contaminant,
        }


def read_staged_table(
    path: Path, *, intensity_columns: Sequence[str] = ()
) -> pd.DataFrame:
    """Read the table as text. Nothing is converted, dropped or inferred."""

    if not path.is_file():
        raise BenchmarkInputError(f"staged input table not found: {path}")
    table = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        na_filter=False,
        quoting=csv.QUOTE_NONE,
        encoding="utf-8-sig",
    )
    required = (*BENCHMARK_COLUMNS, *intensity_columns)
    missing = [column for column in required if column not in table.columns]
    if missing:
        raise BenchmarkInputError(
            "staged input table lacks the columns " + ", ".join(missing)
        )
    return table


def parse_staged_rows(table: pd.DataFrame) -> list[StagedRow]:
    """Describe every table row. Row order is kept."""

    columns = [table[column].tolist() for column in BENCHMARK_COLUMNS]
    rows: list[StagedRow] = []
    seen: set[str] = set()
    for cells in zip(*columns, strict=True):
        values = dict(zip(BENCHMARK_COLUMNS, cells, strict=True))
        row_id = values[COLUMN_ROW_ID]
        if row_id.strip() == "" or row_id in seen:
            raise BenchmarkInputError(
                f"staged input table needs a unique, non-blank {COLUMN_ROW_ID!r} "
                f"value in every row for lineage; offending value: {row_id!r}"
            )
        seen.add(row_id)
        proteins = _split_group_cell(values[COLUMN_PROTEINS])
        positions = _parse_group_positions(values[COLUMN_GROUP_POSITIONS], row_id)
        rows.append(
            StagedRow(
                row_id=row_id,
                protein=values[COLUMN_PROTEIN],
                position=_parse_position(values[COLUMN_POSITION], row_id=row_id),
                amino_acid=values[COLUMN_AMINO_ACID],
                sequence_windows=_split_cell(values[COLUMN_WINDOW]),
                proteins=proteins,
                positions_within_proteins=positions,
                group_composition=_group_composition(proteins, positions),
                leading_proteins=values[COLUMN_LEADING_PROTEINS],
                gene_names=values[COLUMN_GENE_NAMES],
                localization_prob=values[COLUMN_LOCALISATION],
                reverse=_parse_flag(
                    values[COLUMN_REVERSE], column=COLUMN_REVERSE, row_id=row_id
                ),
                potential_contaminant=_parse_flag(
                    values[COLUMN_CONTAMINANT],
                    column=COLUMN_CONTAMINANT,
                    row_id=row_id,
                ),
            )
        )
    return rows


def _split_group_cell(cell: str) -> tuple[str, ...]:
    return tuple(token for token in cell.split(LIST_SEPARATOR) if token.strip())


def _parse_group_positions(cell: str, row_id: str) -> tuple[int, ...]:
    try:
        return tuple(
            _parse_position(token, row_id=row_id) for token in _split_group_cell(cell)
        )
    except (BenchmarkInputError, ValueError):
        return ()


def _group_composition(
    proteins: tuple[str, ...], positions: tuple[int, ...]
) -> GroupComposition:
    if not proteins or len(proteins) != len(positions):
        return GroupComposition.UNREADABLE
    if len(proteins) == 1:
        return GroupComposition.SINGLE_MEMBER
    if len(set(positions)) == 1:
        return GroupComposition.SHARED_SAME_POSITION
    return GroupComposition.SHARED_DIFFERING_POSITIONS


def _split_cell(cell: str) -> tuple[str, ...]:
    """Split a ``;``-separated cell. Tokens are compared exactly, so not trimmed."""

    if cell.strip() == "":
        return ()
    return tuple(token for token in cell.split(LIST_SEPARATOR) if token != "")


def _parse_position(token: str, *, row_id: str) -> int:
    text = token.strip()
    if not text.isascii() or not text.isdigit() or int(text) < 1:
        raise BenchmarkInputError(
            f"staged input row {row_id!r} has the position {token!r}; a one-based "
            "integer is required"
        )
    return int(text)


def _parse_flag(cell: str, *, column: str, row_id: str) -> bool:
    text = cell.strip()
    if text == "":
        return False
    if text == FLAG_VALUE:
        return True
    raise BenchmarkInputError(
        f"staged input row {row_id!r} has {cell!r} in column {column!r}; the "
        f"benchmark reads only blank or {FLAG_VALUE!r}"
    )
