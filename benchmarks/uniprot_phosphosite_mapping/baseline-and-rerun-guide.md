# UniProtKB phosphosite mapping baselines and offline reruns

## PXD063667 baseline

The baseline uses the MaxQuant 2.6.7.0 site table from the human Ramos SILAC
experiment PXD063667 (DOI `10.6019/PXD063667`). The reference is the whole
human subset of UniProtKB/Swiss-Prot 2026_03 (taxon 9606). Both baselines were
republished on 2026-12-18 with PhosPy 1.8.1 from clean revision
`acf899fe01d96e9e6466e682c5ac3e034fdf28e9`. [PRIDE project](https://www.ebi.ac.uk/pride/archive/projects/PXD063667) · [UniProt release descriptor](uniprot-release-2026_03.json) · [Prepared reference manifest](human-reference-manifest.json)

- The report records the configuration, comparisons, attrition and digests. [Baseline JSON](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03.json)
- The compressed TSV records one classification per staged row, including excluded rows. [Per-row classifications](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03-rows.tsv.gz)
- The provenance records file IDs, URLs, sizes, checksums, runtime dependency versions and both offline comparisons. [Provenance JSON](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03-provenance.json)

Use the benchmark code at the recorded revision and the published evidence
linked above. When running from a separate checkout at that exact revision,
set `uniprot_baseline` to the evidence filename stem in the
publication checkout.

### Results

The staged unit is a MaxQuant row for a modified residue within a protein
group, identified by `id`. Each importer candidate corresponds to one staged
row. The builder emits one row per PhosPy site key. Both build modes yielded
the same scientific counts.

| Metric | Staged rows | Importer candidates | Site keys in each build |
| --- | ---: | ---: | ---: |
| Total | 7,793 | 7,680 | 5,047 |
| Rows compared | 7,702 | 7,680 | 5,047 |
| Rows not evaluated | 91 | 0 | 0 |
| Exact sequence agreement / evaluable | 4,798 / 4,822 | 4,779 / 4,803 | 3,192 / 3,204 |
| Sequence disagreement / evaluable | 24 / 4,822 | 24 / 4,803 | 12 / 3,204 |
| Ambiguous / compared | 37 / 7,702 | 37 / 7,680 | 0 / 5,047 |
| Unresolved / compared | 2,843 / 7,702 | 2,840 / 7,680 | 1,843 / 5,047 |
| Exact window agreement / window-comparable | 4,798 / 4,798 | 4,779 / 4,779 | 3,192 / 3,192 |
| Qualifying annotation / annotation-comparable | 3,039 / 4,774 | 3,033 / 4,763 | 2,543 / 3,186 |
| Unknown phosphorylation status in the reference / annotation-comparable | 1,735 / 4,774 | 1,730 / 4,763 | 643 / 3,186 |

### What the comparisons cover

- **Sequence.** Evaluable rows have a usable exact accession and a single
  source window in this dataset. Disagreement means the one-based position is
  out of bounds (16 staged, 7 retained) or the pinned residue differs
  (8 staged, 5 retained). The comparison excludes 91 flagged rows.
- **Unavailable mappings.** All 37 staged ambiguous rows had several
  distinct windows. Of those, 24 had otherwise evaluable accessions and 13
  had accessions absent from the pinned reference. The 2,843 unresolved
  rows carried accessions absent from the reference (2,839) or secondary
  accessions outside the benchmark's evaluation policy (4). The benchmark
  evaluates the carried accession and position, so an alternate member of
  a shared protein group cannot rescue that mapping. The experiment searched
  an earlier proteome with isoforms. Prior source inspection identified
  sequence drift and an unusually long search sequence for P07900. [Workflow audit, sections 7.4 and 7.5](workflow-audit-and-input-selection.md#74-join-to-the-pinned-reference)
- **Windows.** The denominator requires sequence agreement, one supplied
  window and an independently derived reference window. All comparable
  windows matched exactly, including 394 staged windows padded at a protein
  terminus (179 N-terminal and 215 C-terminal).
- **Annotations.** Coverage requires a sequence-consistent site comparable
  to the pinned annotation set. The headline includes shared groups judged
  on the carried accession and position. For strictly uniquely mapped
  sites, see the single-member row below. A site with no annotation
  or only non-qualifying evidence has unknown phosphorylation status in
  the reference and contributes to the denominator only. A sequence-consistent
  isoform site without an annotation in its own coordinates or a verified
  canonical projection has no annotation comparison (24 staged, 6 retained).
  Among staged qualifiers, 2,133 used canonical coordinates, 32 used
  isoform coordinates and 874 used verified canonical projections. [Reference evidence and coordinate policy](reference-and-fixture.md)

### Agreement and annotation coverage by protein-group composition

The benchmark reports composition from the staged `Proteins` and `Positions
within proteins` cells and follows source-row lineage into the candidate
and built populations. Of 7,793 staged rows, 1,430 had a single member,
1,426 had shared members at the same position, 4,861 had shared members at
differing positions, and 76 flagged rows had unreadable lists. All 4,798
sequence-agreement rows also agree on the sequence window. Coverage divides
the qualifying annotation count by the qualifying plus no qualifying
annotation counts. [Group composition rules](mapping-benchmark.md#55-protein-group-composition)

| Group composition of sequence-agreement rows | Rows | Qualifying annotation | No qualifying annotation | Not comparable | Coverage |
| --- | ---: | ---: | ---: | ---: | ---: |
| Single member | 1,355 | 858 | 479 | 18 | 858 / 1,337 |
| Shared, every member at the same position | 930 | 607 | 321 | 2 | 607 / 928 |
| Shared, members at differing positions | 2,513 | 1,574 | 935 | 4 | 1,574 / 2,509 |
| Total | 4,798 | 3,039 | 1,735 | 24 | 3,039 / 4,774 |

### Workflow and attrition

| Step | Count | Accounting |
| --- | ---: | --- |
| Staged table | 7,793 | 7,793 distinct carried accession and site identities |
| Passed to importer | 7,771 | The benchmark excluded 22 unflagged rows with blank gene names |
| Importer candidates | 7,680 | PhosPy removed 91 rows with flags, 76 reverse including 2 with both flags, and 15 contaminant-only |
| Passed to builder | 5,047 | The benchmark excluded 2,633 distinct candidates, 2,602 below 0.75 localisation and 37 with several windows, with 6 in both groups |
| Built with and without FASTA | 5,047 each | 5,047 distinct accession and site pairs mapped to 5,047 site keys in each build, with zero merges, zero unexplained attrition and zero keys without source lineage |

The benchmark calls `phospy.api.import_maxquant_site_table` with
`input_layout=site_table` recorded in the report. The explicit mappings use
scalar `Protein` and `Position`, `Amino acid`, source `id`, `Gene names`,
`Sequence window`, `Localization prob`, `Reverse` and `Potential contaminant`.
The intensity override uses `Intensity A1.1`, `Intensity A1.2`, `Intensity B1.1`,
`Intensity B1.2`, `Intensity C1.1`, `Intensity C1.2`, `Intensity D1.1` and
`Intensity D1.2`. The importer selects and validates the retained scalar
identities and gene names, constructs site tokens and removes flagged rows.
The benchmark owns the blank-gene, multi-window and low-localisation exclusions
in the ledger above.

The public `AnalysisReadyDatasetBuilder` uses the human site-level lane with
linear intensities, a localisation threshold of 0.75 and
`site_matrix=as_input`. The builder derives the site key from the carried
identity and rejects duplicate keys in this configuration. The benchmark
recovered every source link by accession and site, and cross-checked it by
row order because the builder has no source row ID. Both builds preserved the accession,
site, localisation score and supplied window on all 5,047 matched rows.
Gene symbol case changed on 17 rows. [Workflow settings and check attribution](mapping-benchmark.md#6-who-performs-each-check)

With the staged FASTA, PhosPy reported 2,902 resolved rows, 1,843 exact
accession lookup failures, 290 with insufficient flanks, 5 residue mismatches
and 7 out-of-bounds coordinates. The benchmark independently reproduced all
5,047 diagnostic statuses. PhosPy retained all 12 discordant rows passed to
the builder under the preserve-existing policy. The other 12 discordances
were observed only by the benchmark on rows excluded before building.
At the published revision the FASTA stage required full flanks. The independent benchmark compares
the 290 retained terminal windows using underscore padding, and performs
all annotation and ambiguity comparisons. Localisation comes from MaxQuant,
and zero intensities are carried from the source table. These observations
cover site identity and sequence context.

### Terminal-window replay

The PHOSPY-UNIPROT-22 replay used the pinned Ramos site table and prepared
2026_03 reference. Joining the replay to the published classifications by
MaxQuant `id` accounted for all 7,793 source rows. Exactly 290 FASTA statuses
changed from `insufficient_flanking_sequence` to `resolved` (121 N-terminal,
169 C-terminal). For each of these rows the built accession, site token and
window matched the source, and the supplied window matched the independently
computed padded reference. All other TSV fields matched the publication.
[Verified rows and supplied windows](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03-terminal-windows.tsv)

The replay confirmed 3,192 of 5,047 supplied windows. The remaining rows had
1,843 accession lookup failures, five residue mismatches and seven out-of-bounds
positions. To reproduce the row check, run the dataset command below with
`--per-row-records include`. Join the old TSV rows with
`fasta_stage_status=insufficient_flanking_sequence` to the new report by
`row_id` and compare `workflow.output.with_fasta` with the staged input.

### Changes from the previous publication

PHOSPY-UNIPROT-20 compared all three modes with the evidence published at
`0fec51b7`. After removing only `discordant_rows.definition` from each
table, the scientific objects matched exactly. All row TSVs matched byte for
byte. The fixture main table and the two staged datasets each had zero
unobserved discordant rows under both definitions.

| Ticket | Observed difference |
| --- | --- |
| PHOSPY-UNIPROT-20 | Revises the definition in all five fixture tables and each dataset report. A named rejection or FASTA flag takes precedence over an unobserved response. A row kept by one mode with an unobserved response in the other now counts as unobserved. |
| PHOSPY-MAXQUANT-10, PHOSPY-MAXQUANT-11, PHOSPY-UNIPROT-19 | The flag-source diagnostics, retained-decoy error messages and absence-scope validation produced identical scientific fields in these runs. |

### Changes in PHOSPY-UNIPROT-18

PHOSPY-UNIPROT-18 compared both datasets and the fixture with the evidence at
`a47e39ae`. Both staged summaries matched, including every sequence, window
and annotation denominator. The PXD063667 row TSV matched byte for byte.

| Ticket | Observed difference |
| --- | --- |
| PHOSPY-MAXQUANT-06 | Adds prefix counts, removal warnings and flag-or-prefix reconciliation. The fixture adds reverse-prefixed main row 30, an absent-accession declaration and 12 checks. Every previous fixture row retained its TSV fields. In PXD066687 the importer removes one additional row, 7035. Its removal changes the candidate population, build outcomes, lineage, preservation and FASTA diagnostics. |
| PHOSPY-MAXQUANT-08 | The new count of gene labels changed from the first listed symbol is 8 for PXD063667, 22 for PXD066687 and zero for every fixture table. |
| PHOSPY-UNIPROT-16 | Updates rejection attribution and counts unobserved responses. The previous PXD066687 report credited a batch failure on row 7035 as a rejection of 17 other rows. The new builds retain all 17 and flag them in FASTA diagnostics. |
| PHOSPY-UNIPROT-17 | Both dataset runs passed the distinct external manifest check. PHOSPY-UNIPROT-11 introduced the unpinned status `self_consistent`. |
| PHOSPY-UNIPROT-18 | Records the common clean revision, constrained dependencies, verified input identities, licence and repeat runs. Updates the installed-distribution probe to the 67 stable exports approved in ADR-0056. |

PHOSPY-UNIPROT-15 repaired tests. PHOSPY-MAXQUANT-07 and -09 had no observed
effect on these explicit site-table mappings and their selected intensity columns.

### Earlier PXD063667 publications

PHOSPY-UNIPROT-14 used PHOSPY-UNIPROT-08 evidence from `b66acbf83a0462414f4e4287241e131f44daa54a`.
All 7,793 source row IDs matched in order, and every pre-existing TSV field
matched for each row. Adding the composition field to the previous full
row records reproduced the new complete row-record digest. All staged-row
counts and denominators above were confirmed, as were the importer and
builder attrition totals and FASTA diagnostics.

| Ticket | Observed difference |
| --- | --- |
| PHOSPY-UNIPROT-09 | Adds the `group_composition` TSV column, `shared_group.composition` to each full row record, population breakdowns and their conventions and check attribution. The fixture expectations and fixture manifest were updated for these fields. |
| PHOSPY-MAXQUANT-04 | Adds two importer counters. For 201 of 222 grouped gene-label rows, the importer selected the label from the carried accession's FASTA header. The remaining 21 kept the first listed label and are counted in the revised warning. In the fixture, one row used the unconfirmed fallback. |
| PHOSPY-MAXQUANT-05 | The explicit scalar site-table route, localisation diagnostics and benchmark outcomes matched the previous evidence. |
| PHOSPY-UNIPROT-10 | Updates the human reference manifest and `phospho_annotations.tsv` identity. The table gained seven qualifying annotations, bringing the totals to 41,520 annotations and 31,132 qualifying annotations. The staged rows had no matches to the seven added coordinates. The fixture reference manifest also changed, while its reference data files matched. |
| PHOSPY-UNIPROT-11 | Adds the explicit `reference_status=verified` result for the pinned reference check used in this replay. |
| PHOSPY-UNIPROT-14 | Refreshes the run metadata and provenance with the clean revision, CI-constrained dependencies and repeat-run digests. |

### Changes from the original publication

The original evidence was published in `e7ccf4d186cbe5f0b2fe45accdd0aa7c854ecf37`
from benchmark revision `0c9ce2665e6964c1b8c412200070fe9b0dffc0fb`.
An offline run at that revision reproduced the original complete scientific
digest and TSV. Comparing the complete row records and TSVs by source `id`
accounted for all 7,793 rows.

| Population | Compared in each baseline | Ambiguous, original → corrected | Unresolved, original → corrected |
| --- | ---: | ---: | ---: |
| Staged rows | 7,702 | 24 → 37 | 2,856 → 2,843 |
| Importer candidates | 7,680 | 24 → 37 | 2,853 → 2,840 |
| Site keys in each build | 5,047 | 0 → 0 | 1,843 → 1,843 |

The changed IDs were `396`, `397`, `1028`, `1031`, `1108`, `1109`,
`1282`, `1283`, `2063`, `6778`, `6936`, `7073` and `7760`. All 13
were importer candidates with two distinct windows and an accession still
classified as `not_in_reference`. The corrected window rule changes their
mapping from `unresolved` with reason `accession_not_in_reference` to
`ambiguous` with reason `multiple_sequence_windows`. Their window
comparison stays unavailable with the new reason
`multiple_sequence_windows`. Twelve had localisation at or above 0.75
and one fell below it. All 13 were excluded before both builds in both
baselines. The sequence, window and annotation counts and denominators
in the results table, the full attrition ledger and the per-build
preservation and FASTA diagnostics match the original evidence.

In PHOSPY-UNIPROT-08, the public site-table route replaced
`phospy.io.readers.MaxQuantPhosphositeImporter` and removes the mapping of
`Phospho (STY) Probabilities` as a peptide sequence and the extra
`unique_feature_id` mapping. The source `row_id` still maps to `id`.
The importer reports `scalar_pair` identity, 6,283 retained protein-group
rows, 37 rows with multiple windows and zero peptide-evidence rows. The
former protein-group collapse counter and modified-peptide fallback warning
are absent. The duplicate-candidate and gene-group warnings still apply.
The report credits the importer with identity selection and retained-row
validation under `workflow.import.reported_by_importer` and
`workflow.import.failure`. These settings and attribution, the revised
diagnostics and the window classifications are covered by the scientific
digest. Full reference manifest verification confirmed the same input
identities in both publications. The frozen fixture pins the site-table
layout and public importer route in its independent expected configuration.

## Stage and verify PXD063667 and the pinned reference

Run the commands from the repository root in Bash (including Git Bash on
Windows) with an installed checkout and its Python environment active.
The recorded environment was Windows 11 with CPython 3.12.10, PhosPy 1.8.1,
NumPy 2.2.6, pandas 2.2.3, SciPy 1.15.2 and scikit-learn 1.6.1.
Install the recorded source revision in a fresh environment using
`constraints/ci.txt`. The command also pins the transitive versions observed
in the replay. [Environment record](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03-provenance.json)

~~~bash
PIP_BUILD_CONSTRAINT="$PWD/constraints/ci.txt" \
  python -m pip install -c constraints/ci.txt -e . \
  joblib==1.5.3 python-dateutil==4.0.0 pytz==2026.6 threadpoolctl==3.8.0 tzdata==2026.6
~~~

Set the staging and output directories. An existing staged copy can use a
different directory with the same layout.

~~~bash
set -e
uniprot_stage=.build/uniprot-baseline-replay/stage
uniprot_out=.build/uniprot-baseline-replay
uniprot_notes=benchmarks/uniprot_phosphosite_mapping
uniprot_baseline=benchmarks/evidence/uniprot-phosphosite-mapping-pxd063667-2026_03
mkdir -p "$uniprot_stage/PXD063667" "$uniprot_out"
~~~

To acquire missing files, download the three processed files from the exact
PRIDE archive directory below. The benchmark consumes `Phospho_STY_Sites.txt`.
`parameters.txt` and `summary.txt` record processing settings and experiment
assignments. The experiment's search FASTA is diagnostic material described
in the audit. [PRIDE published checksums](https://www.ebi.ac.uk/pride/ws/archive/v3/files/checksum/PXD063667) · [Search FASTA provenance](workflow-audit-and-input-selection.md#71-selection)

~~~bash
pride_source=https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/04/PXD063667
for file in Phospho_STY_Sites.txt parameters.txt summary.txt; do
  curl --fail --location --output "$uniprot_stage/PXD063667/$file" "$pride_source/$file"
done

uniprot_source=https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_03/knowledgebase
uniprot_archive="$uniprot_stage/uniprot_sprot-only2026_03.tar.gz"
curl --fail --location --output "$uniprot_archive" "$uniprot_source/uniprot_sprot-only2026_03.tar.gz"
curl --fail --location --output "$uniprot_stage/RELEASE.metalink" "$uniprot_source/RELEASE.metalink"
~~~

For archive preparation, verify SHA-256 before extraction. Preparation then
checks the archive size, MD5 and SHA-256, verifies the three members and
requires the generated manifest to match the pinned one. The release
descriptor also records the EBI mirror. [Reference preparation details](reference-and-fixture.md#3-staging-and-verification)

~~~bash
uniprot_archive="$uniprot_stage/uniprot_sprot-only2026_03.tar.gz"
printf '12e2a115784fcc5a389adada32a3fca34c87c2fec990b1ba7c9aa40e6d48bd69  %s\n' \
  "$uniprot_archive" | sha256sum --check
mkdir -p "$uniprot_stage/release"
tar -xzf "$uniprot_archive" -C "$uniprot_stage/release" \
  uniprot_sprot.dat.gz uniprot_sprot.fasta.gz uniprot_sprot_varsplic.fasta.gz
python scripts/active/prepare_uniprot_phosphosite_reference.py \
  --release-dir "$uniprot_stage/release" --archive "$uniprot_archive" \
  --outdir "$uniprot_stage/reference_human" \
  --expect-manifest "$uniprot_notes/human-reference-manifest.json"
~~~

With a prepared reference, the following offline checks need only the staged
PRIDE files, the prepared directory and this checkout. Keep the downloaded
file bytes and the generated reference bytes as staged.

| Processed file | Bytes | SHA-256 |
| --- | ---: | --- |
| `Phospho_STY_Sites.txt` | 31,329,954 | `71b9f2d82babf0ac31ee82c05d8cc00755c6b46ebefb76b10bfd01e617ac47b4` |
| `parameters.txt` | 4,413 | `38933b5e193094d9d80477d93c223d4bff27501e88c95a8fc12c4fabacf3d8bc` |
| `summary.txt` | 20,490 | `d192f00d8c34ebb2c730608aa60d47ddd9564b8a67224b3578f5dd0412a560ae` |

All three sizes, published MD5 values and SHA-256 digests matched. The
prepared reference manifest SHA-256 was
`2af041a58cec211361000660e410e6696e75802e137b85389ca70217fa01d233`.
The staged manifest matched the complete pin, and all four prepared files
matched the sizes and SHA-256 digests in that manifest. [Processed file IDs and MD5 values](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03-provenance.json) · [Prepared reference file checksums](human-reference-manifest.json)

~~~bash
python - "$uniprot_stage/PXD063667" "$uniprot_baseline-provenance.json" <<'PY'
import hashlib
import json
import sys
from pathlib import Path

dataset_dir, provenance_path = map(Path, sys.argv[1:])
provenance = json.loads(provenance_path.read_bytes())
for entry in provenance["dataset"]["staged_files"]:
    path = dataset_dir / entry["name"]
    if path.stat().st_size != entry["size_bytes"]:
        raise SystemExit(f"{path}: size mismatch")
    for algorithm, key in (("md5", "md5_published"), ("sha256", "sha256")):
        with path.open("rb") as stream:
            actual = hashlib.file_digest(stream, algorithm).hexdigest()
        if actual != entry[key]:
            raise SystemExit(f"{path}: {algorithm} mismatch")
    print(f"verified {path}")
PY

python scripts/active/prepare_uniprot_phosphosite_reference.py --check-only \
  --outdir "$uniprot_stage/reference_human" \
  --expect-manifest "$uniprot_notes/human-reference-manifest.json"
python scripts/active/verify_uniprot_phosphosite_mapping_fixture.py
~~~

With the repository pin above, successful preparation and `--check-only` runs print
`reference_status=verified`, then `expected_manifest_path` and `expected_manifest_sha256`.
Both the preparation command and the dataset benchmark require the expected manifest
to be a distinct file outside the staged directory and refuse links to the staged manifest.
A separate copy compares equal too. Use the committed pin for this replay and check
its resolved path and digest in the preparation log. Without `--expect-manifest`, `--check-only`
checks the prepared files against their local manifest and prints
`reference_status=self_consistent` followed by
`Reference was not compared with a pin.`.

## Run and compare PXD063667 offline

The benchmark blocks socket creation in both modes. The frozen fixture is
the regression assertion and covers validated, preserved, ambiguous and
deliberately corrupted rows. The real-data run records observations with
no scientific pass threshold.

~~~bash
for run in a b; do
  python benchmarks/measure_uniprot_phosphosite_mapping.py --fixture \
    --report-path "$uniprot_out/$run-fixture.json" \
    --rows-table "$uniprot_out/$run-fixture.tsv"

  python benchmarks/measure_uniprot_phosphosite_mapping.py \
    --input "$uniprot_stage/PXD063667/Phospho_STY_Sites.txt" \
    --reference-dir "$uniprot_stage/reference_human" --table-id PXD063667 \
    --expected-input-sha256 71b9f2d82babf0ac31ee82c05d8cc00755c6b46ebefb76b10bfd01e617ac47b4 \
    --expected-reference-manifest "$uniprot_notes/human-reference-manifest.json" \
    --report-path "$uniprot_out/$run-dataset.json" \
    --rows-table "$uniprot_out/$run-dataset.tsv"
done
~~~

Compare the scientific report objects and TSV bytes from the two runs.
The complete scientific digest includes full per-row records even when the
dataset JSON retains only their digest and count. The following comparison
also verifies the published replay digests and decompresses the published
classification table for a byte comparison. Timestamps, command paths and
platform metadata are outside the comparison.

~~~bash
compare_uniprot_runs() {
  python - "$@" <<'PY'
import gzip
import hashlib
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
baseline = Path(sys.argv[2]) if len(sys.argv) > 2 else None
if baseline is not None:
    published = json.loads(baseline.with_suffix(".json").read_bytes())
    provenance = json.loads(Path(f"{baseline}-provenance.json").read_bytes())
for mode in sys.argv[3:] or ("fixture", "dataset"):
    first, second = [
        json.loads((out / f"{run}-{mode}.json").read_bytes()) for run in ("a", "b")
    ]
    rows = (out / f"a-{mode}.tsv").read_bytes()
    same = (
        first["scientific_output"] == second["scientific_output"]
        and first["scientific_output_sha256"] == second["scientific_output_sha256"]
        and rows == (out / f"b-{mode}.tsv").read_bytes()
    )
    if not same:
        raise SystemExit(f"{mode}: the two replay runs differ")
    if baseline is not None:
        expected = provenance["offline_reproduction"][mode]
        if (
            first["scientific_output_sha256"] != expected["scientific_output_sha256"]
            or hashlib.sha256(rows).hexdigest() != expected["per_row_tsv_sha256"]
        ):
            raise SystemExit(f"{mode}: replay differs from the published evidence")
        if mode == "dataset" and (
            first["scientific_output"] != published["scientific_output"]
            or first["scientific_output_sha256"] != published["scientific_output_sha256"]
            or rows != gzip.decompress(Path(f"{baseline}-rows.tsv.gz").read_bytes())
        ):
            raise SystemExit("dataset: report or classifications differ from the baseline")
    print(f"{mode}: identical scientific output and classifications")
PY
}
compare_uniprot_runs "$uniprot_out" "$uniprot_baseline"
~~~

The published pairs matched in their complete scientific digests, report
objects and per-row TSV bytes. Both fixture runs passed 486 assertions
across 36 cases in five tables. The benchmark found all six corrupted fixture
inputs. PhosPy rejected one and flagged the other five in FASTA diagnostics.
Both dataset runs reproduced the totals above and all 7,793 row
classifications. The comparison command matched the published report and
decompressed TSV. [Repeat-run provenance](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03-provenance.json)

At the recorded revision, the full unit and architecture suites passed 6,122
tests with four skipped. The release suite passed 363 with one skipped.

| Mode | Artifact | SHA-256 at `a47e39ae` | SHA-256 at `a11bdb9f` | SHA-256 at `acf899fe` |
| --- | --- | --- | --- | --- |
| Frozen fixture | Scientific output | `14ad6b73249b60d7e4cbb7a55831c3b7064bc041acd2c9e8577000b94b1724a3` | `5e6b15cf8e3db8b3d2800372b2fa4a76587dd4d77d73c1fed92a89dd34e218d4` | `0ebc0b33913942d9bc40622585df9880c5fc6a8a0083ccff922ecb6b52f2e1a1` |
| Frozen fixture | Uncompressed row TSV | `cb20a6a678b66a0b8561a9aaeb79ecdd2e367abebec09cfaaf1c5b1d75c59fff` | `4fa5700ef854866ebd8f148311ce7f8c2926c2b07011de596cbb745da6f7460b` | `4fa5700ef854866ebd8f148311ce7f8c2926c2b07011de596cbb745da6f7460b` |
| PXD063667 | Scientific output | `e232270b483222473d9cccf148ecb1640b25c233c917a5c3591b5051a7ddd84c` | `ddef700d93b008542e7956cf34f9fc5fc6b69789e39a16bb6dc2b6ec1ff0da5c` | `f6b2d75d1628571820aa2448246ea7a9dab7e4dc4102f487215c477328bdd68f` |
| PXD063667 | Uncompressed row TSV | `69e138960b6b11ff889d346f8ca65390c45966cce1d0f9ee901639ee2a85d5bf` | `69e138960b6b11ff889d346f8ca65390c45966cce1d0f9ee901639ee2a85d5bf` | `69e138960b6b11ff889d346f8ca65390c45966cce1d0f9ee901639ee2a85d5bf` |
| PXD066687 | Scientific output | `0cb616436360ec48f38538e74617eba0f0d20c87be617754c3c8e0a2dd458a1c` | `a22f3d5a5a9e726ba46f3e371c93a1bec70d78f878eed3e8d9b2b23b97fc4a96` | `4b40ac058c83c6e4a0fd06bf543e144d1f087f88ae0df7c451c1e3e6766ab900` |
| PXD066687 | Uncompressed row TSV | `c3288105fef50e8c80b61854833464764ba7613c20f6c4762b0c745b6f69e39c` | `8804fc5349ffa5b12129ebb87514480797852284e39e6573552ef002928a89ef` | `8804fc5349ffa5b12129ebb87514480797852284e39e6573552ef002928a89ef` |

## PXD066687 reviewed-only baseline

The human A549 iTRAQ hours experiment used MaxQuant 2.6.7.0. Its
parameters name a reviewed human UniProtKB search FASTA dated 2025-03-25.
The search database is unpublished, so the benchmark compares the exported
coordinates with the pinned human Swiss-Prot 2026_03 reference. The reviewed-only
search gives no isoform coverage in this baseline. The hours export is the
table with the 10,529 unflagged rows identified in the audit. [PRIDE project](https://www.ebi.ac.uk/pride/archive/projects/PXD066687) · [Study](https://doi.org/10.1016/j.jprot.2026.105607)

- [Baseline JSON](../evidence/uniprot-phosphosite-mapping-pxd066687-2026_03.json)
- [Per-row classifications](../evidence/uniprot-phosphosite-mapping-pxd066687-2026_03-rows.tsv.gz)
- [Provenance JSON](../evidence/uniprot-phosphosite-mapping-pxd066687-2026_03-provenance.json)

### Inputs and offline rerun

Stage these two processed files for PRIDE accession `PXD066687`. The table
is the benchmark input and the parameters record the search settings.
The sizes match the PRIDE file inventory. The SHA-256 values pin the
downloaded bytes. [PRIDE file inventory](https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD066687/files)

| Processed file | Bytes | SHA-256 |
| --- | ---: | --- |
| [PhosphoSTY-Sites_hours.txt](https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/01/PXD066687/PhosphoSTY-Sites_hours.txt) | 13,520,590 | `e22ea225a9b30fe334c7c0a956b986da14d610bf515388a9397bffcd9d73fe58` |
| [MQ_parameters_Phospho-hours.txt](https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/01/PXD066687/MQ_parameters_Phospho-hours.txt) | 4,433 | `4b6fda2c1b08b0c5ebb8998f812903e249a7f163f9357a431924bcf06a85b8bd` |

~~~bash
pxd066687_stage="$uniprot_stage/PXD066687"
pxd066687_out=.build/uniprot-13
pxd066687_baseline=benchmarks/evidence/uniprot-phosphosite-mapping-pxd066687-2026_03
mkdir -p "$pxd066687_stage" "$pxd066687_out"
pride_source=https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/01/PXD066687
for file in PhosphoSTY-Sites_hours.txt MQ_parameters_Phospho-hours.txt; do
  curl --fail --location --output "$pxd066687_stage/$file" "$pride_source/$file"
done

site_sha=e22ea225a9b30fe334c7c0a956b986da14d610bf515388a9397bffcd9d73fe58
printf '%s  %s\n' "$site_sha" "$pxd066687_stage/PhosphoSTY-Sites_hours.txt" \
  '4b6fda2c1b08b0c5ebb8998f812903e249a7f163f9357a431924bcf06a85b8bd' \
  "$pxd066687_stage/MQ_parameters_Phospho-hours.txt" | sha256sum --check
~~~

Use the prepared reference and repository manifest from the staging section
above. The benchmark uses scalar `Protein` and `Position` and the same
site-table identity and flag mappings as PXD063667. The four selected columns are the multiplicity-1
corrected iTRAQ reporter channels
of one mixture (`Reporter intensity corrected <1..4> Rep 1 horas___1`).
Every reporter intensity column in this export has a multiplicity suffix
(`___<k>`). Of 10,680 staged rows, 5,968 (55.9%) are zero in all four
selected channels. The selection followed header order and preceded review
of mapping outcomes. The importer and builder carry these values through the
mapping workflow. The benchmark makes no quantitative comparison.

~~~bash
for run in a b; do
  python benchmarks/measure_uniprot_phosphosite_mapping.py \
    --input "$pxd066687_stage/PhosphoSTY-Sites_hours.txt" --table-id PXD066687 \
    --reference-dir "$uniprot_stage/reference_human" \
    --expected-reference-manifest "$uniprot_notes/human-reference-manifest.json" \
    --expected-input-sha256 "$site_sha" \
    --intensity-column 'Reporter intensity corrected 1 Rep 1 horas___1' \
    --intensity-column 'Reporter intensity corrected 2 Rep 1 horas___1' \
    --intensity-column 'Reporter intensity corrected 3 Rep 1 horas___1' \
    --intensity-column 'Reporter intensity corrected 4 Rep 1 horas___1' \
    --report-path "$pxd066687_out/$run-dataset.json" \
    --rows-table "$pxd066687_out/$run-dataset.tsv"
done
compare_uniprot_runs "$pxd066687_out" "$pxd066687_baseline" dataset
~~~

Both offline runs matched the published scientific object, digest and decompressed
10,680-row TSV. The digest table above records the publication history.

### Results and attrition

Each staged row represents one modified residue in a protein group and has a
unique MaxQuant `id`. Each importer candidate comes from one staged row.

| Metric | Staged rows | Importer candidate rows | Site keys in each build |
| --- | ---: | ---: | ---: |
| Rows compared / total | 10,529 / 10,680 | 10,480 / 10,480 | 5,724 / 5,724 |
| Sequence-evaluable / compared | 10,452 / 10,529 | 10,443 / 10,480 | 5,724 / 5,724 |
| Exact sequence agreement / evaluable | 10,434 / 10,452 | 10,425 / 10,443 | 5,711 / 5,724 |
| Residue mismatch / evaluable | 18 / 10,452 | 18 / 10,443 | 13 / 5,724 |
| Ambiguous / compared | 37 / 10,529 | 37 / 10,480 | 0 / 5,724 |
| Unresolved / compared | 40 / 10,529 | 0 / 10,480 | 0 / 5,724 |
| Exact window agreement / window-comparable | 10,428 / 10,434 | 10,419 / 10,425 | 5,707 / 5,711 |
| Qualifying annotation / annotation-comparable | 5,491 / 10,428 | 5,491 / 10,419 | 4,093 / 5,707 |
| Unknown phosphorylation status / annotation-comparable | 4,937 / 10,428 | 4,928 / 10,419 | 1,614 / 5,707 |

Of the 10,529 compared staged rows, 10,489 carried a canonical accession.
The benchmark classifies 37 of those as ambiguous because they had multiple
distinct windows. This accounts for the difference between the audit's 10,471
residue matches and the benchmark's 10,434 sequence agreements. All 40
unresolved rows carried accessions absent from the pinned reference. The six discordant
windows among 10,434 window-comparable staged rows were interior windows.
The 101 rows outside the staged annotation denominator comprise 95 without
sequence agreement and the six window disagreements. Coverage uses the carried
accession and position, including for shared groups. A lack of qualifying
annotation leaves the phosphorylation status unknown in the reference.

| Step | Count and counting unit | Accounting |
| --- | --- | --- |
| Passed to importer | 10,632 / 10,680 staged rows | The benchmark excluded 48 unflagged rows with blank gene names, comprising 39 unresolved rows and nine sequence-agreement rows. |
| Retained by importer | 10,480 / 10,632 handed-off staged rows | PhosPy removed 104 reverse-flagged rows, 47 contaminant-flagged rows and one additional row with a reverse-prefixed accession. |
| Passed to builder | 5,724 / 10,480 candidate rows | Of 4,756 distinct exclusions, 4,727 had localisation below 0.75 and 37 had multiple windows, with 8 in both groups. |
| Accepted by each builder mode | 5,724 / 5,724 handed-off rows | Each row mapped to one site key with zero unexplained attrition. |

Relative to `a47e39ae`, only source row `7035` changed importer outcome.
Its carried accession `REV__H3BV60` triggers the reverse policy even though
both source flags are blank. Previously its S72 window centred on W caused
both builds to fail. The other 5,724 handed-off rows now have observed build
outcomes, value handling and FASTA diagnostics in the row TSV.

Of 24 staged discordances, seven never reached the builder. Both builds
retained the other 17. FASTA diagnostics flagged 13 residue mismatches and
four window conflicts. PhosPy rejected zero discordant rows and the number
with an unobserved builder response was zero.

### Staged-row comparison

| Metric | PXD063667 | PXD066687 |
| --- | ---: | ---: |
| Rows compared / staged rows | 7,702 / 7,793 | 10,529 / 10,680 |
| Evaluable / compared | 4,822 / 7,702 (62.61%) | 10,452 / 10,529 (99.27%) |
| Exact sequence agreement / evaluable | 4,798 / 4,822 (99.50%) | 10,434 / 10,452 (99.83%) |
| Exact window agreement / window-comparable | 4,798 / 4,798 (100%) | 10,428 / 10,434 (99.94%) |
| Qualifying annotation / annotation-comparable | 3,039 / 4,774 (63.66%) | 5,491 / 10,428 (52.66%) |

## Refresh intentionally

1. Keep the old reference directory, PRIDE inputs and evidence available.
   Refresh one input at a time to attribute changes in the comparisons.
2. For a new UniProt release, use its archived Swiss-Prot download and
   `RELEASE.metalink`. Record the release, archive and member locators,
   published MD5, sizes and computed SHA-256 values in a new release
   descriptor. Run reference preparation with `--release-descriptor`
   pointing to that descriptor and output to `$uniprot_stage/reference_candidate`.
   Review the resulting manifest before pinning it with `--expect-manifest` and
   `--expected-reference-manifest`. [Reference refresh procedure](reference-and-fixture.md#7-refreshing-the-reference)
3. Check changed sequences, accessions, projection segments and annotation
   evidence using the prepared file digests and targeted diffs. The following
   commands compare staged releases. A diff exit status of 1 means the files
   differ.

   ~~~bash
   old_reference="$uniprot_stage/reference_human"
   new_reference="$uniprot_stage/reference_candidate"
   for file in sequences.fasta accessions.tsv isoform_projection.tsv phospho_annotations.tsv; do
     git diff --no-index -- "$old_reference/$file" "$new_reference/$file" || [ "$?" -eq 1 ]
   done
   ~~~

   For changed sites, inspect the exact accession or isoform, coordinate,
   residue and sequence version alongside the annotation evidence and
   projection. Keep the frozen fixture pinned for workflow regression checks.
   If deliberately moving its reference, recut it and review the independently
   derived expectations before accepting any changes.
4. For a new PRIDE export, pin the project accession and DOI, exact processed
   file names, IDs and download URLs, published checksums, local sizes and
   SHA-256 values, licence and MaxQuant settings. Verify the input schema,
   search database context and importer column mapping before changing the
   dataset arguments.
5. Run the fixture and the candidate baseline twice. Call
   `compare_uniprot_runs "$uniprot_out"` to check equality within each new
   pair. Then review changes against the previous
   baseline. Inspect population totals, denominators, ambiguity and
   disagreement reasons, attrition and annotation coverage as well as
   changes in the per-row TSV. With the same export and row order, a direct
   TSV diff identifies changes to the same `id`. Across exports, reconcile
   by carried accession, residue and coordinate, using protein-group and
   window evidence to disambiguate repeats. Classify newly added and removed
   rows separately from outcome changes on matched sites.

   ~~~bash
   gzip -dc "$uniprot_baseline-rows.tsv.gz" > "$uniprot_out/previous-dataset.tsv"
   git diff --no-index -- "$uniprot_out/previous-dataset.tsv" "$uniprot_out/a-dataset.tsv" || [ "$?" -eq 1 ]
   ~~~

6. Publish the new report, classifications and provenance together with the
   changed inputs, workflow settings, revision, dependencies and replay
   digests. Record the observed differences and their causes before treating
   the run as the new baseline.
