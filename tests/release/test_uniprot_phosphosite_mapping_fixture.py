from __future__ import annotations

import ast
import importlib.util
import json
import shutil
import socket
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

pytestmark = [pytest.mark.release_gate, pytest.mark.reproducibility]

ROOT = Path(__file__).resolve().parents[2]
FIXTURE_DIR = ROOT / "tests" / "fixtures" / "uniprot_phosphosite_mapping"
FIXTURE_LABEL = "tests/fixtures/uniprot_phosphosite_mapping"
BENCHMARK_DIR = ROOT / "benchmarks" / "uniprot_phosphosite_mapping"
GENERATOR = (
    ROOT / "scripts" / "active" / "generate_uniprot_phosphosite_mapping_fixture.py"
)
VERIFIER = ROOT / "scripts" / "active" / "verify_uniprot_phosphosite_mapping_fixture.py"
PREPARATION = ROOT / "scripts" / "active" / "prepare_uniprot_phosphosite_reference.py"
PREPARATION_SUPPORT = ROOT / "scripts" / "support" / "uniprot_reference_preparation.py"

# Case IDs are part of the fixture contract. Changing one is a deliberate edit
# here as well as in the generator.
STABLE_CASE_IDS = (
    "canonical-phosphoserine",
    "canonical-phosphothreonine",
    "canonical-phosphotyrosine",
    "n-terminal-site-without-annotation",
    "n-terminal-isoform-site-annotated-in-isoform-coordinates",
    "c-terminal-phosphotyrosine",
    "c-terminal-last-residue-without-annotation",
    "isoform-coordinate-differs-from-canonical",
    "isoform-specific-sequence",
    "isoform-site-projected-without-annotation",
    "displayed-isoform-id",
    "non-qualifying-annotation-only",
    "shared-group-same-position",
    "shared-group-different-positions",
    "multiple-windows-carried-accession-first",
    "multiple-windows-carried-accession-second",
    "residue-error-padded-window",
    "coordinate-error-same-residue",
    "coordinate-error-different-residue",
    "coordinate-error-out-of-bounds",
    "isoform-coordinate-under-canonical-accession",
    "accession-not-in-reference",
    "secondary-accession",
    "ambiguous-secondary-accession",
    "missing-isoform-not-described",
    "undeclared-isoform-id",
    "reverse-hit",
    "potential-contaminant",
    "blank-gene-name",
    "localisation-below-threshold",
    "unflagged-reverse-prefix",
    "isolated-residue-error-unpadded-window",
    "isolated-interior-site-without-window",
    "isolated-terminal-site-without-window",
    "isolated-duplicate-site-first-row",
    "isolated-duplicate-site-second-row",
)


def _load(path: Path) -> ModuleType:
    name = f"uniprot_phosphosite_fixture_test_{path.stem}"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def verifier() -> ModuleType:
    return _load(VERIFIER)


@pytest.fixture(scope="module")
def generator() -> ModuleType:
    return _load(GENERATOR)


@pytest.fixture(scope="module")
def expected() -> dict[str, Any]:
    path = FIXTURE_DIR / "expected" / "expected_results.json"
    return json.loads(path.read_text(encoding="utf-8"))


@pytest.fixture()
def fixture_copy(tmp_path: Path) -> Path:
    target = tmp_path / "fixture"
    shutil.copytree(FIXTURE_DIR, target)
    return target


def _cases(expected: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {case["case_id"]: case for case in expected["cases"]}


def _tree(root: Path) -> dict[str, bytes]:
    return {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


def test_fixture_verifies_from_local_files_with_network_blocked(
    verifier: ModuleType,
) -> None:
    with verifier.network_blocked():
        with pytest.raises(verifier.NetworkAccessError):
            socket.create_connection(("192.0.2.1", 9))
        with pytest.raises(verifier.NetworkAccessError):
            socket.socket()
        report = verifier.verify_fixture(FIXTURE_DIR)

    assert report.problems == []
    assert report.counts["cases"] == len(STABLE_CASE_IDS)
    assert set(report.scenarios) >= set(verifier.REQUIRED_SCENARIOS)
    # The guard is lifted again after verification.
    socket.socket().close()


def test_verification_command_reports_success(
    verifier: ModuleType,
    capsys: pytest.CaptureFixture[str],
) -> None:
    assert verifier.main(["--fixture-dir", str(FIXTURE_DIR)]) == 0

    captured = capsys.readouterr()
    assert "fixture_status=verified" in captured.out
    assert "network_access=blocked" in captured.out
    assert captured.err == ""


def test_generator_reproduces_checked_in_bytes(
    generator: ModuleType,
    tmp_path: Path,
) -> None:
    generated_root = tmp_path / "uniprot_phosphosite_mapping"

    assert (
        generator.main(
            [
                "--outdir",
                str(generated_root),
                "--manifest-outdir-label",
                FIXTURE_LABEL,
            ]
        )
        == 0
    )

    generated = _tree(generated_root)
    checked_in = _tree(FIXTURE_DIR)
    assert sorted(generated) == sorted(checked_in)
    for relative_path, payload in checked_in.items():
        assert generated[relative_path] == payload, relative_path


def test_case_ids_are_stable_and_each_case_owns_one_row(
    expected: dict[str, Any],
) -> None:
    assert tuple(case["case_id"] for case in expected["cases"]) == STABLE_CASE_IDS

    rows = [(case["table_id"], case["row_id"]) for case in expected["cases"]]
    assert len(set(rows)) == len(rows)
    row_counts = {
        table["table_id"]: table["row_count"] for table in expected["input_tables"]
    }
    assert row_counts == {
        "main": 31,
        "isolated-residue-error-unpadded-window": 1,
        "isolated-interior-site-without-window": 1,
        "isolated-terminal-site-without-window": 1,
        "isolated-duplicate-site": 2,
    }


def test_valid_cases_carry_independent_identity_and_window(
    expected: dict[str, Any],
) -> None:
    cases = _cases(expected)

    def identity(case_id: str) -> tuple[Any, ...]:
        reference = cases[case_id]["reference_expectation"]
        return (
            reference["accession"],
            reference["isoform_id"],
            reference["position"],
            reference["reference_residue"],
            reference["reference_window"],
        )

    assert identity("canonical-phosphoserine") == (
        "Q00341",
        None,
        31,
        "S",
        "RSGLVPQQIKVATLNSEEESDPPTYKDAFPP",
    )
    assert identity("canonical-phosphothreonine") == (
        "P28482",
        None,
        185,
        "T",
        "LARVADPDHDHTGFLTEYVATRWYRAPEIML",
    )
    assert identity("canonical-phosphotyrosine") == (
        "P28482",
        None,
        187,
        "Y",
        "RVADPDHDHTGFLTEYVATRWYRAPEIMLNS",
    )
    assert identity("isoform-coordinate-differs-from-canonical") == (
        "P46379-3",
        "P46379-3",
        994,
        "S",
        "PLPEEPMEVQGAERASPEPQRENASPAPGTT",
    )
    projection = cases["isoform-coordinate-differs-from-canonical"][
        "reference_expectation"
    ]["canonical_projection"]
    assert projection == {
        "canonical_accession": "P46379",
        "canonical_position": 964,
        "canonical_residue": "S",
    }


def test_both_termini_have_padded_expected_windows(expected: dict[str, Any]) -> None:
    cases = _cases(expected)

    n_terminal = cases["n-terminal-site-without-annotation"]["reference_expectation"]
    isoform_start = cases["n-terminal-isoform-site-annotated-in-isoform-coordinates"][
        "reference_expectation"
    ]
    c_terminal = cases["c-terminal-phosphotyrosine"]["reference_expectation"]
    last_residue = cases["c-terminal-last-residue-without-annotation"][
        "reference_expectation"
    ]

    assert n_terminal["near_terminus"] == "n_terminal"
    assert n_terminal["reference_window"] == "_______MAAGGDHGSPDSYRSPLASRYASP"
    assert isoform_start["reference_window"] == "______________MSQDGASQFQEVIRQEL"
    assert c_terminal["near_terminus"] == "c_terminal"
    assert c_terminal["reference_window"] == "HDGLYQGLSTATKDTYDALHMQALPPR____"
    assert last_residue["position"] == last_residue["sequence_length"] == 360
    assert last_residue["reference_window"] == "ELIFEETARFQPGYRS" + "_" * 15
    for reference in (n_terminal, isoform_start, c_terminal, last_residue):
        assert len(reference["reference_window"]) == 31
        assert reference["reference_window"][15] == reference["reference_residue"]


def test_missing_annotation_differs_from_unevaluable_mapping(
    expected: dict[str, Any],
) -> None:
    cases = _cases(expected)

    def outcome(case_id: str) -> tuple[str, str, str | None]:
        benchmark = cases[case_id]["benchmark_expectation"]
        return (
            benchmark["mapping_outcome"],
            benchmark["annotation_outcome"],
            benchmark["annotation_reason"],
        )

    assert outcome("n-terminal-site-without-annotation") == (
        "sequence_agreement",
        "no_qualifying_annotation",
        "no_annotation",
    )
    assert outcome("non-qualifying-annotation-only") == (
        "sequence_agreement",
        "no_qualifying_annotation",
        "non_qualifying_annotation_only",
    )
    assert outcome("isoform-specific-sequence") == (
        "sequence_agreement",
        "not_comparable",
        "isoform_site_without_projection",
    )
    assert outcome("coordinate-error-same-residue") == (
        "sequence_agreement",
        "not_comparable",
        "window_disagreement",
    )
    for case_id, reason in (
        ("accession-not-in-reference", "accession_not_in_reference"),
        ("secondary-accession", "secondary_accession"),
        ("missing-isoform-not-described", "missing_isoform_sequence"),
        ("undeclared-isoform-id", "undeclared_isoform"),
    ):
        benchmark = cases[case_id]["benchmark_expectation"]
        assert benchmark["mapping_outcome"] == "unresolved"
        assert benchmark["mapping_reason"] == reason
        assert benchmark["annotation_outcome"] == "not_comparable"
    for case_id in (
        "ambiguous-secondary-accession",
        "multiple-windows-carried-accession-first",
        "multiple-windows-carried-accession-second",
    ):
        assert cases[case_id]["benchmark_expectation"]["mapping_outcome"] == "ambiguous"


def test_invalid_cases_separate_benchmark_and_workflow_outcomes(
    expected: dict[str, Any],
) -> None:
    cases = _cases(expected)

    carried = cases["residue-error-padded-window"]
    assert carried["benchmark_expectation"]["mapping_reason"] == "residue_mismatch"
    assert carried["workflow_expectation"]["builder_outcome"] == {
        "without_fasta": "built",
        "with_fasta": "built",
    }
    assert carried["workflow_expectation"]["fasta_stage_status"] == "residue_mismatch"
    output = carried["workflow_expectation"]["expected_output"]
    assert (output["site"], output["value_handling"]) == ("T12", "preserved")
    assert output["site_sequence"] == carried["input"]["sequence_windows"][0]

    rejected = cases["isolated-residue-error-unpadded-window"]
    assert rejected["benchmark_expectation"]["mapping_reason"] == "residue_mismatch"
    assert rejected["workflow_expectation"]["builder_outcome"] == {
        "without_fasta": "build_fails",
        "with_fasta": "build_fails",
    }
    assert rejected["workflow_expectation"]["build_failure"] == {
        "without_fasta": {"reason": "window_centre_residue_mismatch"},
        "with_fasta": {"reason": "window_centre_residue_mismatch"},
    }

    derived = cases["isolated-interior-site-without-window"]["workflow_expectation"]
    assert derived["builder_outcome"] == {
        "without_fasta": "build_fails",
        "with_fasta": "built",
    }
    assert derived["expected_output"]["site_sequence_origin"] == "derived_by_phospy"
    assert derived["expected_output"]["site_sequence"] == (
        "VKKSQHKYVIGPKGNSLQEILERTGVSVEIP"
    )

    main = next(
        table for table in expected["input_tables"] if table["table_id"] == "main"
    )
    assert main["expected_counts"] == {
        "counting_unit": "table row",
        "rows": 31,
        "excluded_before_import": 1,
        "passed_to_importer": 30,
        "removed_by_importer": {
            "reverse": 1,
            "potential_contaminant": 1,
            "reverse_prefix": 1,
            "contaminant_prefix": 0,
        },
        "importer_candidates": 27,
        "excluded_before_build": 3,
        "benchmark_exclusions_by_reason": {
            "before_build:localisation_below_threshold": 1,
            "before_build:multiple_sequence_windows": 2,
            "before_import:blank_gene_name": 1,
        },
        "passed_to_builder": 24,
        "built_with_fasta": 24,
        "built_without_fasta": 24,
        "fasta_stage_status_of_built_rows": {
            "accession_not_found": 6,
            "existing_sequence_conflict": 1,
            "insufficient_flanking_sequence": 4,
            "residue_mismatch": 3,
            "resolved": 9,
            "site_out_of_bounds": 1,
        },
    }


def test_manifests_record_release_rules_checksums_and_scope() -> None:
    family = json.loads((FIXTURE_DIR / "MANIFEST.json").read_text(encoding="utf-8"))
    subset = json.loads(
        (FIXTURE_DIR / "reference" / "reference_manifest.json").read_text("utf-8")
    )
    organism = json.loads(
        (BENCHMARK_DIR / "human-reference-manifest.json").read_text("utf-8")
    )
    descriptor = json.loads(
        (BENCHMARK_DIR / "uniprot-release-2026_03.json").read_text("utf-8")
    )

    assert family["fixture_family"] == "uniprot_phosphosite_mapping"
    assert family["classification"] == "regression"
    assert "not external parity" in family["source_policy"]
    assert family["reference"]["release"] == "2026_03"

    for manifest in (subset, organism):
        assert manifest["source"] == descriptor
        assert manifest["organism"] == {
            "scientific_name": "Homo sapiens",
            "taxonomy_id": 9606,
        }
        assert set(manifest["evidence_rules"]["qualifying_evidence_codes"]) == {
            "ECO:0000269",
            "ECO:0007744",
        }
        assert manifest["conventions"]["sequence_window"]["width"] == 31
        assert "one-based" in manifest["conventions"]["coordinate_basis"]
        assert manifest["annotation_evaluation_scope"]["complete_for"]
        assert manifest["accession_and_isoform_policy"]["isoform_to_canonical"]
        assert all(len(entry["sha256"]) == 64 for entry in manifest["files"])
    assert descriptor["release"] == "2026_03"
    assert descriptor["archive"]["md5_published"] == "72bde90a790a012836fb9f3227e11c92"
    assert {member["name"] for member in descriptor["members"]} == {
        "uniprot_sprot.dat.gz",
        "uniprot_sprot.fasta.gz",
        "uniprot_sprot_varsplic.fasta.gz",
    }

    assert organism["scope"]["kind"] == "organism"
    assert organism["scope"]["entry_count"] == 20431
    assert subset["scope"]["kind"] == "entry_subset"
    assert subset["scope"]["entry_count"] == 8
    assert subset["scope"]["organism_entry_count"] == 20431
    assert [
        item["accession"] for item in subset["scope"]["declared_absent_accessions"]
    ] == ["A0A024R4E5", "Q00341-3", "REV__H3BV60"]
    # The subset was cut from the same organism reference that is pinned for
    # the real-data comparison.
    assert subset["organism_coverage"] == organism["coverage"]
    assert subset["integrity_checks"] == organism["integrity_checks"]
    assert organism["integrity_checks"]["isoform_sequences_not_reconstructed"] == 0


@pytest.mark.parametrize(
    "script",
    (GENERATOR, VERIFIER, PREPARATION, PREPARATION_SUPPORT),
    ids=lambda path: path.name,
)
def test_fixture_tooling_does_not_import_phospy(script: Path) -> None:
    tree = ast.parse(script.read_text(encoding="utf-8"), filename=str(script))
    imported: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module.split(".")[0])

    assert "phospy" not in imported
    assert imported <= set(sys.stdlib_module_names)


def test_verifier_and_generator_share_no_code() -> None:
    for script in (VERIFIER, GENERATOR):
        source = script.read_text(encoding="utf-8")
        other = GENERATOR if script == VERIFIER else VERIFIER
        assert other.stem not in source
        assert "uniprot_reference_preparation" not in source


def _problems(verifier: ModuleType, fixture_dir: Path) -> list[str]:
    return verifier.verify_fixture(fixture_dir).problems


def test_verifier_detects_a_changed_expected_window(
    verifier: ModuleType,
    fixture_copy: Path,
) -> None:
    path = fixture_copy / "expected" / "expected_results.json"
    text = path.read_text(encoding="utf-8")
    assert text.count('"reference_window": "RSGLVPQQIKVATLNSEEESDPPTYKDAFPP"') >= 1
    path.write_bytes(
        text.replace(
            '"reference_window": "RSGLVPQQIKVATLNSEEESDPPTYKDAFPP"',
            '"reference_window": "RSGLVPQQIKVATLNSEEETDPPTYKDAFPP"',
            1,
        ).encode("utf-8")
    )

    problems = _problems(verifier, fixture_copy)

    assert any(
        problem.startswith(
            "canonical-phosphoserine: reference_expectation: reference_window"
        )
        for problem in problems
    )
    assert any("SHA-256 differs from MANIFEST.json" in problem for problem in problems)


def test_verifier_detects_prefix_removal_attributed_to_flag(
    verifier: ModuleType, fixture_copy: Path
) -> None:
    path = fixture_copy / "expected" / "expected_results.json"
    data = json.loads(path.read_bytes())
    case = _cases(data)["unflagged-reverse-prefix"]
    case["workflow_expectation"]["importer_outcome"] = "removed_reverse"
    path.write_bytes((json.dumps(data, indent=2) + "\n").encode("utf-8"))
    assert any(
        problem.startswith(
            "unflagged-reverse-prefix: workflow_expectation: importer_outcome"
        )
        for problem in _problems(verifier, fixture_copy)
    )


def test_verifier_detects_a_changed_group_composition(
    verifier: ModuleType,
    fixture_copy: Path,
) -> None:
    path = fixture_copy / "expected" / "expected_results.json"
    data = json.loads(path.read_bytes())
    case = _cases(data)["shared-group-same-position"]
    case["benchmark_expectation"]["shared_group"]["composition"] = (
        "shared_differing_positions"
    )
    path.write_bytes((json.dumps(data, indent=2) + "\n").encode("utf-8"))

    assert any(
        problem.startswith(
            "shared-group-same-position: benchmark_expectation: shared_group.composition"
        )
        for problem in _problems(verifier, fixture_copy)
    )


def test_verifier_detects_a_changed_input_residue(
    verifier: ModuleType,
    fixture_copy: Path,
) -> None:
    path = fixture_copy / "inputs" / "phospho_sty_sites.txt"
    lines = path.read_bytes().decode("utf-8").split("\n")
    cells = lines[1].split("\t")
    header = lines[0].lstrip(chr(0xFEFF)).split("\t")
    assert cells[header.index("Amino acid")] == "S"
    cells[header.index("Amino acid")] = "T"
    lines[1] = "\t".join(cells)
    path.write_bytes("\n".join(lines).encode("utf-8"))

    problems = _problems(verifier, fixture_copy)

    assert any(
        problem.startswith("canonical-phosphoserine: input: amino_acid")
        for problem in problems
    )
    assert any(
        problem.startswith(
            "canonical-phosphoserine: benchmark_expectation: mapping_outcome"
        )
        for problem in problems
    )


def test_verifier_detects_a_changed_pinned_sequence(
    verifier: ModuleType,
    fixture_copy: Path,
) -> None:
    path = fixture_copy / "reference" / "sequences.fasta"
    text = path.read_text(encoding="utf-8")
    assert "KVATLNSEEESDPPTYK" in text.replace("\n", "")
    path.write_bytes(text.replace("VATLNSEEES", "VATLNAEEES", 1).encode("utf-8"))

    problems = _problems(verifier, fixture_copy)

    assert any(
        "canonical-phosphoserine: reference_expectation: reference_residue" in problem
        for problem in problems
    )
    assert any(
        "annotation Q00341:31: sequence_residue disagrees with the FASTA" in problem
        for problem in problems
    )
    assert any("projection Q00341-2" in problem for problem in problems)


def test_verifier_detects_a_missing_required_scenario(
    verifier: ModuleType,
    fixture_copy: Path,
) -> None:
    path = fixture_copy / "expected" / "expected_results.json"
    payload = json.loads(path.read_text(encoding="utf-8"))
    payload["cases"] = [
        case
        for case in payload["cases"]
        if case["case_id"] != "isolated-interior-site-without-window"
    ]
    path.write_bytes((json.dumps(payload, indent=2) + "\n").encode("utf-8"))

    problems = _problems(verifier, fixture_copy)

    assert "no case covers the required scenario: window derived by PhosPy" in problems
    assert any("some rows have no case" in problem for problem in problems)


def test_verifier_detects_an_unlisted_or_carriage_return_file(
    verifier: ModuleType,
    fixture_copy: Path,
) -> None:
    (fixture_copy / "inputs" / "extra.txt").write_bytes(b"stray\r\n")

    problems = _problems(verifier, fixture_copy)

    assert "file not listed in MANIFEST.json: inputs/extra.txt" in problems
    assert "inputs/extra.txt: carriage return in a fixture file" in problems


def test_explain_shows_the_derivation_of_one_case(verifier: ModuleType) -> None:
    text = verifier.explain(FIXTURE_DIR, "c-terminal-phosphotyrosine")

    assert "reported        P20963 Y153" in text
    assert "length          164" in text
    assert "residues 138-164, padded to 31: HDGLYQGLSTATKDTYDALHMQALPPR____" in text
    assert "frozen values   reproduced" in text
    assert "unknown case" in verifier.explain(FIXTURE_DIR, "no-such-case")
