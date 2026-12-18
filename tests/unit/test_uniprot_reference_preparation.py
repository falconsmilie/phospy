from __future__ import annotations

import gzip
import hashlib
import importlib.util
import io
import json
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SUPPORT_PATH = REPO_ROOT / "scripts" / "support" / "uniprot_reference_preparation.py"
PREPARE_PATH = (
    REPO_ROOT / "scripts" / "active" / "prepare_uniprot_phosphosite_reference.py"
)

CANONICAL_A = "MKTAYSAEDLSSGGTPQRSLEEYAANKPGHDVWIACEFMN"
CANONICAL_B = "MSTAAAAAAAAAAAAAAAAAY"
CANONICAL_D = "MGSSHHHHHHSS"
CANONICAL_E = "MGTTHHHHHHTT"
CANONICAL_MOUSE = "MKTAYSAEDL"
ISOFORM_A2 = CANONICAL_A[:5] + CANONICAL_A[10:]
ISOFORM_A3 = CANONICAL_A[:18] + "SGGGGSGGGGS" + CANONICAL_A[19:]

FLAT_FILE = """\
ID   TEST1_HUMAN             Reviewed;          40 AA.
AC   P11111; Q11111;
AC   Q33333;
DT   01-JAN-2000, integrated into UniProtKB/Swiss-Prot.
DT   01-JAN-2001, sequence version 2.
DT   02-SEP-2026, entry version 7.
OS   Homo sapiens (Human).
OX   NCBI_TaxID=9606 {ECO:0000305};
CC   -!- FUNCTION: Example entry. Name=not an isoform; IsoId=none.
CC   -!- ALTERNATIVE PRODUCTS:
CC       Event=Alternative splicing; Named isoforms=5;
CC       Name=1; Synonyms=Long {ECO:0000303|PubMed:1}, long
CC       {ECO:0000303|PubMed:2};
CC         IsoId=P11111-1; Sequence=Displayed;
CC       Name=2;
CC         IsoId=P11111-2, Q99999-1; Sequence=VSP_000001;
CC       Name=3;
CC         IsoId=P11111-3; Sequence=VSP_000002;
CC       Name=4;
CC         IsoId=P11111-4; Sequence=Not described;
CC       Name=5;
CC         IsoId=P22222-1; Sequence=External;
CC   -!- SIMILARITY: Belongs to the example family.
CC   ---------------------------------------------------------------------------
CC   Copyrighted by the UniProt Consortium, see https://www.uniprot.org/terms
CC   ---------------------------------------------------------------------------
FT   CHAIN           1..40
FT                   /note="Example protein"
FT                   /id="PRO_0000000001"
FT   MOD_RES         2
FT                   /note="N6-acetyllysine"
FT                   /evidence="ECO:0007744|PubMed:9"
FT   MOD_RES         12
FT                   /note="Phosphoserine"
FT                   /evidence="ECO:0000269|PubMed:1,
FT                   ECO:0007744|PubMed:2, ECO:0000250|UniProtKB:P00000"
FT   MOD_RES         15
FT                   /note="Phosphothreonine; by PKA"
FT                   /evidence="ECO:0000250|UniProtKB:P00000"
FT   MOD_RES         30
FT                   /note="Phosphoserine; in variant Ser-30"
FT                   /evidence="ECO:0007744|PubMed:4"
FT   MOD_RES         P11111-2:5
FT                   /note="Phosphotyrosine"
FT                   /evidence="ECO:0007744|PubMed:3"
FT   VAR_SEQ         6..10
FT                   /note="Missing (in isoform 2)"
FT                   /evidence="ECO:0000303|PubMed:5"
FT                   /id="VSP_000001"
FT   VAR_SEQ         19
FT                   /note="S -> SGGGGS
FT                   GGGGS (in isoform 3)"
FT                   /evidence="ECO:0000303|Ref.3"
FT                   /id="VSP_000002"
FT   VARIANT         30
FT                   /note="H -> S (in dbSNP:rs1)"
FT                   /id="VAR_000001"
SQ   SEQUENCE   40 AA;  4000 MW;  0000000000000000 CRC64;
     MKTAYSAEDL SSGGTPQRSL EEYAANKPGH DVWIACEFMN
//
ID   TEST2_HUMAN             Reviewed;          21 AA.
AC   P22222; Q33333;
DT   01-JAN-2000, integrated into UniProtKB/Swiss-Prot.
DT   01-JAN-2000, sequence version 1.
DT   01-JAN-2026, entry version 3.
OX   NCBI_TaxID=9606;
CC   -!- ALTERNATIVE PRODUCTS:
CC       Event=Alternative splicing; Named isoforms=1;
CC       Name=1;
CC         IsoId=P22222-1; Sequence=Displayed;
SQ   SEQUENCE   21 AA;  2000 MW;  0000000000000000 CRC64;
     MSTAAAAAAA AAAAAAAAAA Y
//
ID   TEST3_MOUSE             Reviewed;          10 AA.
AC   P33333;
DT   01-JAN-2026, entry version 1.
OX   NCBI_TaxID=10090;
FT   MOD_RES         6
FT                   /note="Phosphoserine"
FT                   /evidence="ECO:0000269|PubMed:8"
SQ   SEQUENCE   10 AA;  1000 MW;  0000000000000000 CRC64;
     MKTAYSAEDL
//
ID   TEST4_HUMAN             Reviewed;          12 AA.
AC   P44444; Q55555;
DT   01-JAN-2026, entry version 1.
OX   NCBI_TaxID=9606;
FT   MOD_RES         3
FT                   /note="Phosphoserine; alternate"
FT                   /evidence="ECO:0000250|UniProtKB:P00000"
FT   MOD_RES         3
FT                   /note="Phosphoserine; alternate"
FT                   /evidence="ECO:0000269|PDB:1ABC"
SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;
     MGSSHHHHHH SS
//
ID   TEST5_HUMAN             Reviewed;          12 AA.
AC   P55555; Q55555;
DT   01-JAN-2026, entry version 1.
OX   NCBI_TaxID=9606;
SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;
     MGTTHHHHHH TT
//
"""

CANONICAL_FASTA = f"""\
>sp|P11111|TEST1_HUMAN Example protein OS=Homo sapiens OX=9606 GN=TEST1 PE=1 SV=2
{CANONICAL_A[:30]}
{CANONICAL_A[30:]}
>sp|P22222|TEST2_HUMAN Second OS=Homo sapiens OX=9606 GN=TEST2 PE=1 SV=1
{CANONICAL_B}
>sp|P33333|TEST3_MOUSE Third OS=Mus musculus OX=10090 GN=Test3 PE=1 SV=1
{CANONICAL_MOUSE}
>sp|P44444|TEST4_HUMAN Fourth OS=Homo sapiens OX=9606 GN=TEST4 PE=1 SV=1
{CANONICAL_D}
>sp|P55555|TEST5_HUMAN Fifth OS=Homo sapiens OX=9606 GN=TEST5 PE=1 SV=1
{CANONICAL_E}
"""

ISOFORM_FASTA = f"""\
>sp|P11111-2|TEST1_HUMAN Isoform 2 of Example protein OS=Homo sapiens OX=9606 GN=TEST1
{ISOFORM_A2}
>sp|P11111-3|TEST1_HUMAN Isoform 3 of Example protein OS=Homo sapiens OX=9606 GN=TEST1
{ISOFORM_A3}
"""


def _load(path: Path, name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def support() -> ModuleType:
    return _load(SUPPORT_PATH, "test_uniprot_reference_preparation_support")


@pytest.fixture(scope="module")
def prepare_script() -> ModuleType:
    return _load(PREPARE_PATH, "test_uniprot_reference_preparation_script")


@pytest.fixture(scope="module")
def reference(support: ModuleType) -> Any:
    entries = [
        support.parse_flatfile_entry(lines)
        for lines in support.iter_flatfile_entry_lines(io.StringIO(FLAT_FILE))
        if support.entry_lines_taxonomy_id(lines) == 9606
    ]
    canonical = [
        record
        for record in support.read_fasta_records(io.StringIO(CANONICAL_FASTA))
        if record.taxonomy_id == 9606
    ]
    isoforms = list(support.read_fasta_records(io.StringIO(ISOFORM_FASTA)))
    return support.build_reference(
        entries=entries,
        canonical_records=canonical,
        isoform_records=isoforms,
        taxonomy_id=9606,
    )


def test_flat_file_entry_fields_are_parsed(support: ModuleType) -> None:
    blocks = list(support.iter_flatfile_entry_lines(io.StringIO(FLAT_FILE)))
    assert [support.entry_lines_taxonomy_id(block) for block in blocks] == [
        9606,
        9606,
        10090,
        9606,
        9606,
    ]

    entry = support.parse_flatfile_entry(blocks[0])

    assert entry.entry_name == "TEST1_HUMAN"
    assert entry.accessions == ("P11111", "Q11111", "Q33333")
    assert entry.primary_accession == "P11111"
    assert (entry.sequence_version, entry.entry_version) == (2, 7)
    assert entry.entry_date == "02-SEP-2026"
    assert entry.sequence == CANONICAL_A
    assert [
        (isoform.name, isoform.isoform_ids, isoform.sequence_source)
        for isoform in entry.isoforms
    ] == [
        ("1", ("P11111-1",), "Displayed"),
        ("2", ("P11111-2", "Q99999-1"), "VSP_000001"),
        ("3", ("P11111-3",), "VSP_000002"),
        ("4", ("P11111-4",), "Not described"),
        ("5", ("P22222-1",), "External"),
    ]
    assert [feature.key for feature in entry.features] == [
        "MOD_RES",
        "MOD_RES",
        "MOD_RES",
        "MOD_RES",
        "MOD_RES",
        "VAR_SEQ",
        "VAR_SEQ",
    ]
    wrapped = entry.features[1]
    assert wrapped.location == "12"
    assert wrapped.qualifiers == {
        "note": "Phosphoserine",
        "evidence": (
            "ECO:0000269|PubMed:1, ECO:0007744|PubMed:2, ECO:0000250|UniProtKB:P00000"
        ),
    }


def test_flat_file_without_terminator_is_rejected(support: ModuleType) -> None:
    with pytest.raises(support.ReferencePreparationError, match="terminator"):
        list(support.iter_flatfile_entry_lines(io.StringIO("ID   X_HUMAN\n")))


def test_accession_classes_follow_the_documented_policy(reference: Any) -> None:
    rows = {row.accession: row for row in reference.accession_rows}

    assert {accession: row.accession_class for accession, row in rows.items()} == {
        "P11111": "canonical",
        "P11111-1": "displayed_isoform",
        "P11111-2": "isoform",
        "P11111-3": "isoform",
        "P11111-4": "missing_isoform",
        "P22222": "canonical",
        "P22222-1": "displayed_isoform",
        "P44444": "canonical",
        "P55555": "canonical",
        "Q11111": "secondary",
        "Q33333": "ambiguous_secondary",
        "Q55555": "ambiguous_secondary",
        "Q99999-1": "secondary_isoform",
    }
    assert rows["P11111-1"].sequence_id == "P11111"
    assert rows["P11111-2"].sequence_length == len(ISOFORM_A2)
    assert rows["P11111-4"].sequence_id == ""
    assert rows["P11111-4"].isoform_sequence_source == "Not described"
    # Declared External by one entry and Displayed by another: evaluable.
    assert rows["P22222-1"].entry_accessions == ("P11111", "P22222")
    assert rows["P22222-1"].sequence_id == "P22222"
    assert rows["P22222-1"].isoform_sequence_source == "External | Displayed"
    assert rows["Q33333"].entry_accessions == ("P11111", "P22222")
    assert rows["Q99999-1"].primary_isoform_ids == ("P11111-2",)
    assert rows["Q11111"].sequence_id == ""


def test_phospho_annotations_keep_coordinate_basis_and_evidence(
    reference: Any,
) -> None:
    rows = {
        (row.sequence_id, row.position, row.qualifying): row
        for row in reference.annotation_rows
    }

    assert len(reference.annotation_rows) == 6
    serine = rows[("P11111", 12, True)]
    assert serine.coordinate_basis == "canonical"
    assert serine.qualifying_evidence == (
        "ECO:0000269|PubMed:1",
        "ECO:0007744|PubMed:2",
    )
    assert serine.other_evidence == ("ECO:0000250|UniProtKB:P00000",)
    assert (serine.annotated_residue, serine.sequence_residue) == ("S", "S")
    assert serine.comparable is True

    similarity_only = rows[("P11111", 15, False)]
    assert similarity_only.modification == "Phosphothreonine"
    assert similarity_only.note == "Phosphothreonine; by PKA"
    assert similarity_only.qualifying_evidence == ()

    variant_residue = rows[("P11111", 30, True)]
    assert (variant_residue.annotated_residue, variant_residue.sequence_residue) == (
        "S",
        "H",
    )
    assert variant_residue.comparable is False

    isoform_site = rows[("P11111-2", 5, True)]
    assert isoform_site.entry_accession == "P11111"
    assert isoform_site.coordinate_basis == "isoform"
    assert isoform_site.sequence_residue == "Y"

    assert rows[("P44444", 3, False)].note == "Phosphoserine; alternate"
    assert rows[("P44444", 3, True)].qualifying_evidence == ("ECO:0000269|PDB:1ABC",)


def test_isoform_projection_lists_only_shared_stretches(reference: Any) -> None:
    segments = [
        (
            row.isoform_id,
            row.canonical_accession,
            row.isoform_start,
            row.isoform_end,
            row.canonical_start,
            row.canonical_end,
        )
        for row in reference.projection_rows
    ]

    assert segments == [
        ("P11111-2", "P11111", 1, 5, 1, 5),
        ("P11111-2", "P11111", 6, 35, 11, 40),
        ("P11111-3", "P11111", 1, 18, 1, 18),
        ("P11111-3", "P11111", 30, 50, 20, 40),
    ]
    assert reference.checks == {
        "canonical_sequences_equal_to_flat_file": 4,
        "isoform_sequences_reconstructed_from_var_seq": 2,
        "isoform_sequences_not_reconstructed": 0,
    }
    for isoform_id, canonical, iso_start, iso_end, can_start, can_end in segments:
        isoform = ISOFORM_A2 if isoform_id == "P11111-2" else ISOFORM_A3
        assert canonical == "P11111"
        assert isoform[iso_start - 1 : iso_end] == CANONICAL_A[can_start - 1 : can_end]


def test_projection_refuses_edits_that_do_not_fit_the_sequence(
    support: ModuleType,
) -> None:
    edit = support.SequenceEdit

    assert support.project_isoform(
        "ABCDEFGH", [edit(start=3, end=4, replacement="", original=None)]
    ) == ("ABEFGH", ((1, 2, 1, 2), (3, 6, 5, 8)))
    overlapping = [
        edit(start=2, end=4, replacement="", original=None),
        edit(start=4, end=5, replacement="", original=None),
    ]
    assert support.project_isoform("ABCDEFGH", overlapping) is None
    assert (
        support.project_isoform(
            "ABCDEFGH", [edit(start=2, end=2, replacement="XY", original="Q")]
        )
        is None
    )
    assert (
        support.project_isoform(
            "ABCDEFGH", [edit(start=8, end=9, replacement="", original=None)]
        )
        is None
    )


def test_isoform_that_cannot_be_rebuilt_gets_no_projection(support: ModuleType) -> None:
    entries = [
        support.parse_flatfile_entry(lines)
        for lines in support.iter_flatfile_entry_lines(io.StringIO(FLAT_FILE))
        if support.entry_lines_taxonomy_id(lines) == 9606
    ]
    canonical = [
        record
        for record in support.read_fasta_records(io.StringIO(CANONICAL_FASTA))
        if record.taxonomy_id == 9606
    ]
    altered = ISOFORM_FASTA.replace(ISOFORM_A2, ISOFORM_A2[:-1] + "W")
    isoforms = list(support.read_fasta_records(io.StringIO(altered)))

    built = support.build_reference(
        entries=entries,
        canonical_records=canonical,
        isoform_records=isoforms,
        taxonomy_id=9606,
    )

    rows = {row.accession: row for row in built.accession_rows}
    assert rows["P11111-2"].accession_class == "isoform"
    assert rows["P11111-2"].isoform_projection == "vsp_reconstruction_failed"
    assert rows["P11111-3"].isoform_projection == "vsp_reconstruction_verified"
    assert {row.isoform_id for row in built.projection_rows} == {"P11111-3"}
    assert built.checks["isoform_sequences_not_reconstructed"] == 1


def test_evidence_tags_must_be_well_formed(support: ModuleType) -> None:
    assert support.split_evidence_tags("") == ()
    assert support.split_evidence_tags("ECO:0000305, ECO:0000269|Ref.5") == (
        "ECO:0000305",
        "ECO:0000269|Ref.5",
    )
    assert support.phospho_modification("Phosphoserine; by PKA") == "Phosphoserine"
    assert support.phospho_modification("Phosphohistidine") is None
    with pytest.raises(support.ReferencePreparationError, match="evidence tag"):
        support.split_evidence_tags("ECO:0000269|PubMed:1 extra, PubMed:2")


def test_subset_keeps_organism_wide_accession_classes(
    support: ModuleType,
    reference: Any,
) -> None:
    subset = support.select_entries(reference, ["P44444"])

    rows = {row.accession: row for row in subset.accession_rows}
    assert subset.entry_accessions == ("P44444",)
    assert [record.accession for record in subset.fasta_records] == ["P44444"]
    assert set(rows) == {"P44444", "Q55555"}
    assert rows["Q55555"].accession_class == "ambiguous_secondary"
    assert rows["Q55555"].entry_accessions == ("P44444", "P55555")
    assert {row.entry_accession for row in subset.annotation_rows} == {"P44444"}
    assert subset.projection_rows == ()


def test_subset_must_include_every_entry_that_declares_a_sequence(
    support: ModuleType,
    reference: Any,
) -> None:
    with pytest.raises(support.ReferencePreparationError, match="P22222"):
        support.select_entries(reference, ["P11111"])
    with pytest.raises(support.ReferencePreparationError, match="not in the organism"):
        support.select_entries(reference, ["P99999"])

    both = support.select_entries(reference, ["P22222", "P11111"])

    assert both.entry_accessions == ("P11111", "P22222")
    assert [record.accession for record in both.fasta_records] == [
        "P11111",
        "P22222",
        "P11111-2",
        "P11111-3",
    ]


def test_rendered_files_are_lf_tables_with_documented_columns(
    support: ModuleType,
    reference: Any,
) -> None:
    fasta = support.render_fasta(reference.fasta_records)
    accessions = support.render_accessions(reference.accession_rows)
    annotations = support.render_annotations(reference.annotation_rows)
    projection = support.render_projection(reference.projection_rows)

    for payload in (fasta, accessions, annotations, projection):
        assert b"\r" not in payload
        assert payload.endswith(b"\n")
    assert fasta.decode("utf-8").splitlines()[:3] == [
        ">sp|P11111|TEST1_HUMAN Example protein OS=Homo sapiens OX=9606 "
        "GN=TEST1 PE=1 SV=2",
        CANONICAL_A[:30],
        CANONICAL_A[30:],
    ]
    assert accessions.decode("utf-8").splitlines()[0].split("\t") == list(
        support.ACCESSION_COLUMNS
    )
    annotation_lines = annotations.decode("utf-8").splitlines()
    assert annotation_lines[0].split("\t") == list(support.ANNOTATION_COLUMNS)
    assert annotation_lines[1].split("\t") == [
        "P11111",
        "P11111",
        "canonical",
        "12",
        "Phosphoserine",
        "S",
        "S",
        "true",
        "true",
        "ECO:0000269|PubMed:1;ECO:0007744|PubMed:2",
        "ECO:0000250|UniProtKB:P00000",
        "Phosphoserine",
    ]
    assert projection.decode("utf-8").splitlines()[1] == "P11111-2\tP11111\t1\t5\t1\t5"

    summary = support.coverage_summary(reference)
    assert summary["entries"] == 4
    assert summary["phospho_annotations"] == 6
    assert summary["excluded_phospho_like_features"] == 0
    assert summary["qualifying_annotations"] == 4
    assert summary["phospho_annotations_not_comparable"] == 1
    assert summary["qualifying_sites"] == 3
    assert summary["missing_isoform_sequence_sources"] == {"Not described": 1}


def _stage_release(directory: Path, *, flat_file: str = FLAT_FILE) -> dict[str, Any]:
    directory.mkdir()
    members = []
    for name, text in (
        ("uniprot_sprot.dat.gz", flat_file),
        ("uniprot_sprot.fasta.gz", CANONICAL_FASTA),
        ("uniprot_sprot_varsplic.fasta.gz", ISOFORM_FASTA),
    ):
        payload = gzip.compress(text.encode("utf-8"), mtime=0)
        (directory / name).write_bytes(payload)
        members.append(
            {
                "name": name,
                "size_bytes": len(payload),
                "sha256": hashlib.sha256(payload).hexdigest(),
            }
        )
    return {
        "database": "UniProtKB/Swiss-Prot",
        "release": "test_01",
        "release_date": "2026-09-02",
        "licence": {"name": "CC BY 4.0", "url": "https://example.invalid/licence"},
        "attribution": "synthetic test release",
        "archive": {"name": "none"},
        "members": members,
    }


@pytest.mark.parametrize(
    ("original", "replacement", "reason"),
    [
        ("ECO:0007744|PubMed:3", "invalid-evidence", "unrecognised evidence tag"),
        (
            "Missing (in isoform 2)",
            "Unknown (in isoform 2)",
            "VAR_SEQ note not understood",
        ),
        (
            "FT   MOD_RES         P11111-2:5",
            "FT   MOD_RES         P11111-1:5",
            "phospho MOD_RES at P11111-1:5 uses unsupported displayed isoform coordinates",
        ),
    ],
    ids=["evidence-tag", "var-seq-note", "displayed-isoform-mod-res"],
)
def test_prepare_script_reports_release_errors(
    prepare_script: ModuleType,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    original: str,
    replacement: str,
    reason: str,
) -> None:
    flat_file = FLAT_FILE.replace(original, replacement)
    release_dir = tmp_path / "release"
    descriptor = tmp_path / "descriptor.json"
    descriptor.write_text(
        json.dumps(_stage_release(release_dir, flat_file=flat_file)), "utf-8"
    )
    outdir = tmp_path / "reference"
    assert (
        prepare_script.main(
            [
                "--release-dir",
                str(release_dir),
                "--release-descriptor",
                str(descriptor),
                "--outdir",
                str(outdir),
            ]
        )
        == 1
    )
    _assert_failure(capsys, release_dir / "uniprot_sprot.dat.gz", reason)
    assert not outdir.exists()


def _assert_failure(
    capsys: pytest.CaptureFixture[str], prefix: Path | str, reason: str
) -> None:
    captured = capsys.readouterr()
    assert captured.out == ""
    (line,) = captured.err.splitlines()
    assert line.startswith(f"reference_status=failed reason={prefix}")
    assert reason in line


@pytest.mark.parametrize(
    ("payload", "reason"),
    [
        (None, "cannot read JSON"),
        (b"\xff", "invalid UTF-8"),
        (b"{", "malformed JSON"),
        (b"[]", "expected a JSON object"),
    ],
    ids=["unreadable", "invalid-encoding", "malformed-json", "non-object"],
)
def test_prepare_script_reports_json_input_errors(
    prepare_script: ModuleType,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    payload: bytes | None,
    reason: str,
) -> None:
    path = tmp_path / "descriptor.json"
    if payload is not None:
        path.write_bytes(payload)

    assert (
        prepare_script.main(
            ["--outdir", str(tmp_path / "reference"), "--release-descriptor", str(path)]
        )
        == 1
    )
    _assert_failure(capsys, path, reason)


@pytest.mark.parametrize(
    "keys",
    [("files",), ("files", 0, "sha256"), ("coverage",), ("coverage", "entries")],
)
def test_check_script_reports_missing_manifest_keys(
    prepare_script: ModuleType,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    keys: tuple[str | int, ...],
) -> None:
    path = tmp_path / "reference_manifest.json"
    frozen = prepare_script.FIXTURE_REFERENCE_DIR / path.name
    manifest = json.loads(frozen.read_bytes())
    parent = manifest
    for key in keys[:-1]:
        parent = parent[key]
    del parent[keys[-1]]
    path.write_text(json.dumps(manifest), "utf-8")

    assert prepare_script.main(["--check-only", "--outdir", str(tmp_path)]) == 1
    _assert_failure(capsys, path, f"missing required key {keys[-1]!r}")


def test_prepare_script_writes_verifies_and_pins_a_reference(
    prepare_script: ModuleType,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    release_dir = tmp_path / "release"
    descriptor_path = tmp_path / "descriptor.json"
    extra_features = """\
FT   MOD_RES         4
FT                   /note="(Microbial infection) Phosphoserine"
FT                   /evidence="ECO:0000269|PubMed:1"
FT   MOD_RES         11
FT                   /note="(Microbial infection) Phosphoserine;
FT                   by a kinase"
FT                   /evidence="ECO:0007744|PubMed:2"
FT   MOD_RES         5
FT                   /note="(Microbial infection) Phosphohistidine"
FT                   /evidence="ECO:0000269|PubMed:3"
FT   MOD_RES         12
FT                   /note="(Microbial infection) Diphosphoserine"
FT                   /evidence="ECO:0000269|PubMed:4"
FT   MOD_RES         12
FT                   /note="Unresolved; possible phosphoserine or Phosphothreonine"
FT                   /evidence="ECO:0000269|PubMed:5"
"""
    fourth_sequence = (
        "SQ   SEQUENCE   12 AA;  1200 MW;  0000000000000000 CRC64;\n     MGSSHHHHHH SS"
    )
    flat_file = FLAT_FILE.replace(
        fourth_sequence, extra_features + fourth_sequence
    ).replace("N6-acetyllysine", "(Unrecognised qualifier) Phosphotyrosine")
    descriptor_path.write_text(
        json.dumps(_stage_release(release_dir, flat_file=flat_file)), "utf-8"
    )
    selection_path = tmp_path / "selection.json"
    selection_path.write_text(
        json.dumps(
            {
                "selection_id": "unit",
                "description": "unit test subset",
                "entries": [{"accession": "P44444", "role": "example"}],
                "declared_absent_accessions": [
                    {"accession": "A0A000TEST0", "role": "not in the release"},
                    {"accession": "A0A000TEST1", "absence_scope": "release"},
                    {"accession": "REV__P44444", "absence_scope": "organism"},
                ],
            }
        ),
        "utf-8",
    )
    outdir = tmp_path / "reference"
    common = [
        "--release-dir",
        str(release_dir),
        "--release-descriptor",
        str(descriptor_path),
        "--outdir",
        str(outdir),
    ]

    assert prepare_script.main([*common, "--selection", str(selection_path)]) == 0

    output = capsys.readouterr().out.splitlines()
    assert "reference_status=prepared" in output
    assert "scope=entry_subset" in output
    assert "excluded_phospho_like_features=1" in output
    manifest = json.loads((outdir / "reference_manifest.json").read_text("utf-8"))
    assert manifest["source"]["release"] == "test_01"
    assert manifest["organism"] == {
        "scientific_name": "Homo sapiens",
        "taxonomy_id": 9606,
    }
    assert manifest["scope"]["entry_count"] == 1
    assert manifest["scope"]["organism_entry_count"] == 4
    assert manifest["scope"]["declared_absent_accessions"] == [
        {
            "accession": "A0A000TEST0",
            "role": "not in the release",
            "absent_from_organism_reference": True,
            "absent_from_release_accession_lines": True,
        },
        {
            "accession": "A0A000TEST1",
            "absence_scope": "release",
            "absent_from_organism_reference": True,
            "absent_from_release_accession_lines": True,
        },
        {
            "accession": "REV__P44444",
            "absence_scope": "organism",
            "absent_from_organism_reference": True,
        },
    ]
    assert manifest["release_counts"]["flat_file_entries"] == 5
    assert manifest["release_counts"]["organism_entries"] == 4
    assert manifest["release_counts"]["latest_organism_entry_version_date"] == (
        "02-SEP-2026"
    )
    assert manifest["coverage"]["entries"] == 1
    assert manifest["coverage"]["phospho_annotations"] == 4
    assert manifest["coverage"]["qualifying_annotations"] == 3
    assert manifest["coverage"]["excluded_phospho_like_features"] == 1
    assert manifest["organism_coverage"]["entries"] == 4
    assert manifest["organism_coverage"]["excluded_phospho_like_features"] == 2
    annotations = (outdir / "phospho_annotations.tsv").read_text("utf-8").splitlines()
    assert annotations[-2:] == [
        "P44444\tP44444\tcanonical\t4\tPhosphoserine\tS\tS\ttrue\ttrue\t"
        "ECO:0000269|PubMed:1\t\t(Microbial infection) Phosphoserine",
        "P44444\tP44444\tcanonical\t11\tPhosphoserine\tS\tS\ttrue\ttrue\t"
        "ECO:0007744|PubMed:2\t\t(Microbial infection) Phosphoserine; by a kinase",
    ]
    for entry in manifest["files"]:
        payload = (outdir / entry["relative_path"]).read_bytes()
        assert hashlib.sha256(payload).hexdigest() == entry["sha256"]
        assert len(payload) == entry["size_bytes"]

    pinned = tmp_path / "pinned.json"
    pinned.write_text(json.dumps(manifest), encoding="utf-8")
    verified = [
        "reference_status=verified",
        f"expected_manifest_path={pinned.resolve()}",
        f"expected_manifest_sha256={hashlib.sha256(pinned.read_bytes()).hexdigest()}",
    ]
    check = ["--check-only", "--outdir", str(outdir)]
    assert prepare_script.main(check) == 0
    assert capsys.readouterr().out.splitlines()[:2] == [
        "reference_status=self_consistent",
        "Reference was not compared with a pin.",
    ]

    check += ["--expect-manifest", str(pinned)]
    assert prepare_script.main([*check, "--release-dir", str(release_dir)]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[:3] == verified
    assert "excluded_phospho_like_features=1" in lines
    assert "Reference was not compared with a pin." not in lines

    # A second build from the same inputs reproduces the pinned manifest.
    rebuilt = [*common, "--selection", str(selection_path)]
    assert prepare_script.main([*rebuilt, "--expect-manifest", str(pinned)]) == 0
    assert capsys.readouterr().out.splitlines()[:3] == verified

    (outdir / "accessions.tsv").write_bytes(b"accession\n")
    assert prepare_script.main(check) == 1
    _assert_failure(capsys, "accessions.tsv:", "differs from manifest")


@pytest.mark.parametrize("alias", ["direct", "hardlink", "symlink", "local-copy"])
@pytest.mark.parametrize("mode", [[], ["--check-only"]], ids=["prepare", "check"])
def test_prepare_script_refuses_local_manifest_as_pin(
    prepare_script: ModuleType,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    alias: str,
    mode: list[str],
) -> None:
    directory = tmp_path / "reference"
    directory.mkdir()
    staged = directory / "reference_manifest.json"
    staged.write_text("{}", encoding="utf-8")
    pin = staged
    if alias == "local-copy":
        pin = directory / "copy.json"
        pin.write_bytes(staged.read_bytes())
    elif alias != "direct":
        pin = tmp_path / "link.json"
        try:
            if alias == "hardlink":
                pin.hardlink_to(staged)
            else:
                pin.symlink_to(staged)
        except OSError as error:
            pytest.skip(f"{alias} unavailable: {error}")
    assert (
        prepare_script.main(
            [*mode, "--outdir", str(directory), "--expect-manifest", str(pin)]
        )
        == 1
    )
    _assert_failure(capsys, "--expect-manifest", "distinct file outside --outdir")


@pytest.mark.parametrize(
    "scope", ["organsim", 7, None, []], ids=["typo", "int", "null", "list"]
)
def test_prepare_script_rejects_invalid_absence_scope(
    prepare_script: ModuleType,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    scope: object,
) -> None:
    release_dir = tmp_path / "release"
    descriptor = tmp_path / "descriptor.json"
    descriptor.write_text(json.dumps(_stage_release(release_dir)), "utf-8")
    selection = tmp_path / "selection.json"
    selection.write_text(
        json.dumps(
            {
                "entries": [{"accession": "P44444"}],
                "declared_absent_accessions": [
                    {"accession": "A0A000TEST0"},
                    {"accession": "REV__P44444", "absence_scope": scope},
                ],
            }
        ),
        "utf-8",
    )
    assert (
        prepare_script.main(
            [
                "--release-dir",
                str(release_dir),
                "--release-descriptor",
                str(descriptor),
                "--selection",
                str(selection),
                "--outdir",
                str(tmp_path / "reference"),
            ]
        )
        == 1
    )
    _assert_failure(
        capsys,
        selection,
        f"(declared_absent_accessions[1]): invalid absence_scope {scope!r}, expected 'release' or 'organism'",
    )


def test_prepare_script_rejects_unpinned_inputs(
    prepare_script: ModuleType,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    release_dir = tmp_path / "release"
    descriptor = _stage_release(release_dir)
    descriptor_path = tmp_path / "descriptor.json"
    descriptor_path.write_text(json.dumps(descriptor), "utf-8")
    arguments = [
        "--release-dir",
        str(release_dir),
        "--release-descriptor",
        str(descriptor_path),
        "--outdir",
        str(tmp_path / "reference"),
    ]

    absent_but_present = tmp_path / "selection.json"
    absent_but_present.write_text(
        json.dumps(
            {
                "selection_id": "unit",
                "entries": [{"accession": "P44444"}],
                "declared_absent_accessions": [
                    {"accession": "P33333", "absence_scope": "organism"}
                ],
            }
        ),
        "utf-8",
    )
    assert (
        prepare_script.main([*arguments, "--selection", str(absent_but_present)]) == 1
    )
    _assert_failure(capsys, "P33333", "is declared absent")

    other_manifest = tmp_path / "other.json"
    other_manifest.write_text(json.dumps({"reference_id": "other"}), "utf-8")
    assert (
        prepare_script.main([*arguments, "--expect-manifest", str(other_manifest)]) == 1
    )
    _assert_failure(capsys, "reference manifest differs from", str(other_manifest))
    assert not (tmp_path / "reference").exists()

    tampered = gzip.compress(FLAT_FILE.replace("TEST5", "TEST6").encode(), mtime=0)
    (release_dir / "uniprot_sprot.dat.gz").write_bytes(tampered)
    assert prepare_script.main(arguments) == 1
    _assert_failure(capsys, "uniprot_sprot.dat.gz:", "differs from pinned")
