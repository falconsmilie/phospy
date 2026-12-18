# UniProtKB phosphosite mapping benchmark: entry point, report and assertions

Ticket PHOSPY-UNIPROT-03. Implemented on 2026-12-08 against PhosPy 1.8.1 with
Python 3.11.15 and pandas 2.2.3, on the workflow selected in
[the workflow audit](workflow-audit-and-input-selection.md) ("the audit") and
the reference and fixture of
[the reference note](reference-and-fixture.md) ("the reference note").

This note describes the benchmark commands, report, counting rules and
fixture assertions. The published PXD063667 evidence and offline replay
commands are in the baseline guide. [Baseline and rerun guide](baseline-and-rerun-guide.md)

## 1. What was added

| Path | Content |
| --- | --- |
| `benchmarks/measure_uniprot_phosphosite_mapping.py` | Entry point. Runs a staged table, or the frozen fixture with `--fixture`. |
| `benchmarks/uniprot_phosphosite_mapping/reference.py` | Reads and verifies a reference directory. Standard library only. |
| `benchmarks/uniprot_phosphosite_mapping/comparison.py` | The independent comparison of one site with the reference. Standard library only. |
| `benchmarks/uniprot_phosphosite_mapping/staged_table.py` | Reads the staged table as text and describes each row. |
| `benchmarks/uniprot_phosphosite_mapping/workflow.py` | Runs the public importer and builder and records what they expose. The only module that imports PhosPy. |
| `benchmarks/uniprot_phosphosite_mapping/table_run.py` | Runs one table through every boundary, rebuilds lineage and writes the row ledger. |
| `benchmarks/uniprot_phosphosite_mapping/summaries.py` | Summaries with a stated unit and denominator. |
| `benchmarks/uniprot_phosphosite_mapping/report.py` | Report assembly, digest and per-row table. |
| `benchmarks/uniprot_phosphosite_mapping/fixture.py` | Fixture-only runs and the comparison with `expected_results.json`. |
| `tests/unit/test_uniprot_phosphosite_mapping_benchmark_logic.py` | Unit tests of the benchmark logic on a synthetic reference. |
| `tests/release/test_uniprot_phosphosite_mapping_benchmark.py` | The frozen fixture through the public workflow, as release-gate regression tests. |

The benchmark runs independently of the fixture generator and verifier under
`scripts/active`. Expected values and the values compared with them are
computed by separate code.

## 2. Commands

Frozen fixture, from the repository root:

```bash
python benchmarks/measure_uniprot_phosphosite_mapping.py --fixture
# or: make benchmark-uniprot-phosphosite-mapping-fixture
```

A staged dataset against a prepared reference directory:

```bash
python benchmarks/measure_uniprot_phosphosite_mapping.py \
  --input "$STAGE/PXD063667/Phospho_STY_Sites.txt" \
  --reference-dir "$STAGE/reference_human" \
  --table-id PXD063667 \
  --expected-input-sha256 71b9f2d82babf0ac31ee82c05d8cc00755c6b46ebefb76b10bfd01e617ac47b4 \
  --expected-reference-manifest benchmarks/uniprot_phosphosite_mapping/human-reference-manifest.json \
  --report-path "$OUT/mapping-report.json" \
  --rows-table "$OUT/mapping-rows.tsv"
```

| Option | Meaning |
| --- | --- |
| `--fixture`, `--fixture-dir` | Run the frozen fixture and assert its expectations. The directory defaults to `tests/fixtures/uniprot_phosphosite_mapping`. |
| `--input`, `--reference-dir` | The staged site table and the reference directory. Required without `--fixture`. |
| `--table-id` | Label for the table in the report. Defaults to `staged_table`. |
| `--expected-input-sha256` | Stop unless the staged table has this SHA-256. |
| `--expected-reference-manifest` | Require the complete parsed staged reference manifest to match the given manifest before running the workflow. |
| `--report-path` | Where to write the JSON report. Defaults to `benchmarks/reports/uniprot-phosphosite-mapping-<mode>.json`, which git ignores. |
| `--no-report` | Print the metrics and write nothing. |
| `--per-row-records` | `include` or `omit` the full per-row records in the written report. Defaults to `include` with `--fixture` and `omit` otherwise. |
| `--rows-table` | Also write the per-row classifications as a tab-separated table. |

| Exit code | Meaning |
| ---: | --- |
| 0 | The run completed. With `--fixture`, every assertion passed. |
| 1 | `--fixture` only: at least one assertion failed. The report lists each under `fixture_verification.failed_checks`. |
| 2 | The input or reference could not be used because a file was missing, a checksum or manifest differed, the table was unreadable, or the subset reference could not classify an accession. The message is printed as `benchmark_error=...`. |

A dataset run exits 0 whatever it observes. It sets no pass threshold on
agreement or coverage.

The command prints `key=value` metrics. The run opens no network connection:
socket creation is replaced by a function that raises for its whole duration,
and the metrics include `network_access=blocked`. With
`--expected-reference-manifest`, all parsed JSON contents must match, including
scope and declared absent accessions, conventions, provenance, and file metadata.
Equivalent JSON formatting is accepted. A mismatch reports the differing
top-level fields and stops the run before import. Reference files are verified
against the sizes and SHA-256 digests in the staged manifest. In fixture mode
the input tables, the expected results and the reference manifest must also
match the checksums in the fixture's `MANIFEST.json`.

## 3. What a run does

The same function, `table_run.run_table`, serves the fixture and a real
dataset. For one table it:

1. Reads the staged table as text and compares every row with the reference.
2. Excludes, when exclusions apply, unflagged rows with a blank gene name.
3. Calls `phospy.api.import_maxquant_site_table` with explicit `Protein`,
   `Position`, `Amino acid`, and source `id` mappings.
   The importer validates retained identities and gene names, removes reverse
   and contaminant hits from flags or carried accession prefixes, and carries the eight explicitly mapped sample
   intensities, `Sequence window` and `Localization prob` into site candidates.
4. Excludes, when exclusions apply, candidates whose window contains `;` and
   candidates with localisation below 0.75.
5. Runs `phospy.api.AnalysisReadyDatasetBuilder` twice on the same rows, once without the
   reference FASTA and once with it at `flank_size=15`.
6. Compares the identity each boundary carries with the reference, rebuilds
   lineage, and writes the ledger and the summaries.

When nothing is excluded before the build the request comes from
`PhosphositeImportResult.to_dataset_build_request`. Otherwise the same fields
are set on the filtered candidate tables. The report says which route was
used.

`workflow_configuration.import_routes` records the public importer, result,
builder and FASTA-stage configuration. The exact column and intensity
mappings are in `workflow_configuration.column_mapping`. [Public import and builder example](../../docs/importers.md#import-maxquant-phosphosites)

The site-table import produces zero peptide-evidence rows. It retains the full
supplied window cell and reports the number of retained protein-group rows and
rows with multiple distinct nonblank windows. A malformed scalar identity in
a retained row fails import. The benchmark excludes every candidate whose
window contains a semicolon because the builder requires a single window.
The independent reference comparison records distinct supplied windows for
ambiguity classification.

A dataset run applies the three benchmark-owned exclusions. In fixture mode the
main table is run once with them, and each isolated table is run alone without
them. Fixture mode also passes each excluded row of the main table alone,
without exclusions, to observe the failure that makes the exclusion necessary.
These runs are fixture-only and are reported under `exclusion_probes`.

## 4. Report

### 4.1 Two parts

| Part | Content | Reproducible |
| --- | --- | --- |
| `scientific_output` | Input identities, configuration, conventions, and per table the ledger, workflow observations, summaries, discordant rows and per-row records. | Yes. It holds no timestamp and no local path. |
| `run_metadata` | Time, command, local paths, Python, platform, PhosPy, pandas and numpy versions, git commit and working-tree state. | No. Keep it outside any comparison of two runs. |

`scientific_output_sha256` is the SHA-256 of the canonical JSON of the complete
scientific output: sorted keys, compact separators, no NaN. It covers the
per-row records whether or not the written report keeps them, so two reports
written with different `--per-row-records` settings have the same digest.
Each table also carries `per_row_records.sha256`.

Input identity is a file name, a size and a SHA-256 for the staged table, and
the reference ID, release, organism, scope, manifest digest and the four file
digests for the reference.

### 4.2 Top level of `scientific_output`

| Key | Content |
| --- | --- |
| `inputs` | Staged table and reference identities. In fixture mode, the fixture manifest digest and every table's identity. |
| `workflow_configuration` | The request settings, the import routes and the three benchmark-owned exclusions. |
| `conventions` | The comparison and counting rules of section 5. |
| `check_attribution` | Who performs each check and where the report shows it (section 6). |
| `tables` | One entry per table run. A dataset run has one. |
| `exclusion_probes`, `fixture_verification` | Fixture mode only (section 7). |

### 4.3 One table

| Key | Content |
| --- | --- |
| `table_id`, `run` | The label, and `with_benchmark_exclusions` or `alone_without_benchmark_exclusions`. |
| `attrition.counts` | The row ledger, in table rows: `rows`, `excluded_before_import`, `passed_to_importer`, `removed_by_importer`, `importer_candidates`, `excluded_before_build`, `benchmark_exclusions_by_reason`, `rows_meeting_several_exclusion_reasons`, `passed_to_builder`, `built_without_fasta`, `built_with_fasta`, `fasta_stage_status_of_built_rows`. |
| `attrition.counting_units` | The unit at each stage (section 5.3). The ledger itself stays in table rows: `built_*` is the number of rows that reached the dataset, and the number of site keys is `reconciliation.builder.<mode>.site_keys_built`. |
| `attrition.reconciliation` | The importer's own counts beside the benchmark's reading of the flags, and per build the rows passed, the site keys built, the rows consolidated into a shared site key, the lineage routes and the builder's own attrition summary. |
| `attrition.unexplained_attrition`, `attrition.lineage_unavailable` | The residuals. Both are zero when every row is accounted for. |
| `workflow.import`, `workflow.builds.<mode>` | Outcome, failure with exception class and message, the request route, PhosPy's own reported counts, `preservation`, and with the FASTA `fasta_stage`. |
| `workflow.run_outcome` | Importer outcome, candidate count and the outcome and reason of each build. |
| `outcome_counts_all_rows` | Plain outcome counts over every row, flagged rows included. |
| `summaries` | Six populations, each with a unit and denominators (section 5.4). |
| `discordant_rows` | The corruption evidence (section 5.6). |
| `per_row_records`, `rows` | Count, digest and, when included, one record per staged row. |

A per-row record has `input`, `reference`, `benchmark` and `workflow` blocks.
The first three have the keys of the fixture's `input`,
`reference_expectation` and `benchmark_expectation` blocks and use the outcome
and reason values defined under `vocabulary` in `expected_results.json`, so the
fixture assertions on them are plain equality. `workflow` holds
`benchmark_exclusion`, `importer_outcome`, `candidate`, `builder_outcome`,
`build_failure`, `fasta_stage_status` and the per-build `output`. `stages`
holds the candidate and dataset values with the outcomes of comparing those
values with the reference.

Example, shortened, from the fixture run:

```json
{
  "row_id": "17",
  "input": {"protein": "P46379", "position": 973, "amino_acid": "S", "...": "..."},
  "reference": {"accession_class": "canonical", "reference_residue": "S",
                "reference_window": "QGAERASPEPQRENASPAPGTTAEEAMSRGP", "...": "..."},
  "benchmark": {"mapping_outcome": "sequence_agreement",
                "window_outcome": "window_disagreement",
                "annotation_outcome": "not_comparable",
                "annotation_reason": "window_disagreement",
                "sequence_consistent": false, "...": "..."},
  "workflow": {"importer_outcome": "retained",
               "builder_outcome": {"without_fasta": "built", "with_fasta": "built"},
               "fasta_stage_status": "existing_sequence_conflict",
               "fasta_stage_status_expected_by_benchmark": "existing_sequence_conflict",
               "output": {"with_fasta": {"value_handling": "preserved", "...": "..."}}}
}
```

### 4.4 Per-row table

`--rows-table` writes one line per staged row, tab-separated, UTF-8 with LF
line endings. A blank cell means no value. Columns: `table_id`, `row_id`,
`protein`, `amino_acid`, `position`, `localization_prob`, `reverse`,
`potential_contaminant`, `group_member_count`, `group_composition`, `window_count`,
`accession_class`, `sequence_id`, `mapping_outcome`, `mapping_reason`,
`window_outcome`, `window_reason`, `near_terminus`, `annotation_outcome`,
`annotation_reason`, `annotation_basis`, `sequence_consistent`,
`benchmark_exclusion_stage`, `benchmark_exclusion_reasons`,
`importer_outcome`, `builder_outcome_without_fasta`,
`value_handling_without_fasta`, `builder_outcome_with_fasta`,
`value_handling_with_fasta`, `fasta_stage_status`.

For PXD063667 the republished report without per-row records is 106 kB and the
uncompressed per-row table is 2.1 MB. A dataset run omits full per-row
records by default. The previous full report was 46 MB.

## 5. Counting rules

### 5.1 Comparison

Rules applied in this order to a row. The first that applies decides the
mapping outcome.

| Order | Condition | Outcome and reason |
| ---: | --- | --- |
| 1 | Reverse flag | `not_evaluated`, `reverse` |
| 2 | Contaminant flag | `not_evaluated`, `potential_contaminant` |
| 3 | More than one distinct sequence window | `ambiguous`, `multiple_sequence_windows` |
| 4 | Accession class without a usable sequence | `ambiguous` or `unresolved`, with the reason for the class |
| 5 | Position outside the sequence | `sequence_disagreement`, `position_out_of_bounds` |
| 6 | Reference residue differs from the reported residue | `sequence_disagreement`, `residue_mismatch` |
| 7 | Otherwise | `sequence_agreement` |

A row flagged both reverse and contaminant is reported under reverse. The
importer reconciliation counts such rows as `both_flags`.

The accession classes are read from `accessions.tsv`. `undeclared_isoform` and
`not_in_reference` are decided by the benchmark. With a whole-organism
reference any unlisted accession is one of the two. With a subset reference an
unlisted accession is classified only when the manifest lists it under
`declared_absent_accessions`. Any other stops the run with exit code 2.
The accession class remains a separate reference observation even when a row
with several windows has the mapping outcome `ambiguous`.

The window is compared only for `sequence_agreement` rows with exactly one
distinct supplied window. The annotation outcome follows reference note
sections 2.7 and 5. An annotation whose annotated residue is not on the pinned
sequence (`comparable` false) is not used.

### 5.2 Three boundaries

| Boundary | Values compared | Population name |
| --- | --- | --- |
| Before import | `Protein`, `Amino acid`, `Position` and every window of the staged row | `staged_table` and its two localisation strata |
| After import | `protein_accession`, `site` and `site_sequence` of the candidate | `importer_candidates` |
| After build | The same columns of the dataset's site metadata | `built_dataset_without_fasta`, `built_dataset_with_fasta` |

The staged-table population holds every row. Reverse and contaminant rows are
not evaluated. The rows compared include those the benchmark excludes before
import or build, as reference note section 5 fixes. Rows below 0.75 and rows
with several windows never pass through the builder, so they appear in the
first two populations only.

### 5.3 Units and attrition

| Stage | Unit |
| --- | --- |
| Staged table | Table row: one modified residue within one protein group. `id` is unique. |
| Importer candidates | Candidate row: one per table row the importer retained, indexed by the table's `id`. |
| Built dataset | Site key: one dataset row per site key. Under `site_matrix` `as_input` a duplicate key fails the build, so a candidate row and a site key are the same unit. |

Rows passed to the builder are matched to dataset rows by the pair of
`protein_accession` and `site`, because the dataset keeps no source row ID.
The row position is the second route. It is usable when the row counts are
equal, and it recovers a row whose identity the build changed, which is then
reported as changed. Grouping by the carried identity means that rows merged
into one site key are counted as `rows_consolidated_into_a_shared_site_key`,
not as lost. The selected configuration never merges, so this count is zero in
every run so far. The behaviour is unit-tested on the matching function.

`unexplained_attrition` counts rows the importer removed without a reverse or
contaminant flag or matching carried accession prefix, and rows passed to a
successful build that have no site key. The ledger attributes unflagged prefix
removals to `removed_reverse_prefix` or `removed_contaminant_prefix`. The
staged comparison continues to use the flag columns.
`lineage_unavailable` counts site keys that match no source row. A build that
PhosPy rejects is explained attrition: the ledger gives the rejecting check.

`benchmark_exclusions_by_reason` counts the rows meeting each reason, so a row
meeting two is counted under both, and `rows_meeting_several_exclusion_reasons`
counts such rows. `excluded_before_build` counts rows. A per-row record names
the first reason, in the order of audit section 8, and lists all of them.

### 5.4 Summaries and denominators

Every summary is in rows of its population and is owned by the benchmark.

| Summary | Numerator | Denominator |
| --- | --- | --- |
| `mapping.exact_sequence_agreement` | `sequence_agreement` | Evaluable rows: `sequence_agreement` plus `sequence_disagreement` |
| `mapping.sequence_disagreement` | `sequence_disagreement` | Evaluable rows |
| `mapping.unevaluable` | `ambiguous` plus `unresolved` | Rows compared |
| `window.exact_window_agreement` | `window_agreement` | Rows with sequence agreement, one supplied window and an independently derived reference window |
| `annotation.coverage` | `qualifying_annotation` | `qualifying_annotation` plus `no_qualifying_annotation` |

Unevaluable rows are never in a disagreement count. Reasons are counted beside
each outcome, and window agreement is also split by terminus proximity.
`annotation.coverage` reports the rows without a qualifying annotation and
records their status as unknown in the reference. Rows that cannot be compared
with the annotation set are counted by reason outside the denominator. A
summary with an empty denominator has `status` `unavailable` and a null
fraction. Annotation status takes no part in the mapping or window outcome or
in any workflow check.

### 5.5 Protein-group composition

The benchmark reads each staged row's semicolon-delimited `Proteins` and
`Positions within proteins` cells. It drops empty and whitespace-only
elements before checking that the lists are nonempty and have the same
length, and that each position is a positive one-based integer.

| Value | Rule |
| --- | --- |
| `single_member` | One accession. |
| `shared_same_position` | Several accessions, all at the same numeric position. |
| `shared_differing_positions` | Several accessions, with at least two distinct numeric positions. |
| `unreadable` | An empty list, unequal list lengths, or an invalid position. |

Importer candidates inherit the composition of their staged row. For built
site keys the benchmark uses the contributing rows' classifications from the
lineage join. A key with different contributing classifications is
`mixed_source_compositions`. A key with no linked source is `unreadable`.

The `by_group_composition` breakdown counts every member of each of those
populations in its group, with mapping outcomes and a count for members
without a carried identity comparison. Sequence agreement is divided by
agreement plus disagreement. The annotation counts cover sequence-consistent
members (sequence agreement with no window disagreement), including the
annotation-incomparable count. Coverage divides the qualifying count by the
sum of qualifying and no qualifying annotation. An empty denominator has an
unavailable ratio.

The headline annotation coverage includes shared groups judged on the
carried accession and position. For strictly uniquely mapped sites, use
the `single_member` row of the breakdown. [PXD063667 protein-group breakdown](baseline-and-rerun-guide.md#agreement-and-annotation-coverage-by-protein-group-composition)

### 5.6 Discordant rows

`discordant_rows` lists every row the independent comparison found discordant:
sequence disagreement, or a supplied window that differs from the reference
window. For each it gives the benchmark's finding and what PhosPy did in each
build.

| PhosPy response | Meaning |
| --- | --- |
| `rejected` | The failure names this site. `check` identifies the failed check and `row_named_in_error` is true. |
| `build_failed_response_unobserved` | The failure names another site or gives no site. `check` describes the batch failure and `row_named_in_error` is false. |
| `kept_and_flagged_in_fasta_diagnostics` | The row was built. The FASTA stage recorded `residue_mismatch`, `site_out_of_bounds` or `existing_sequence_conflict` for it. |
| `kept_without_a_flag` | The row was built and nothing PhosPy exposes marks it. |
| `not_passed` | The row never reached the builder. |

`detected_by` then lists `benchmark_reference_comparison`, and
`phospy_rejection` or `phospy_fasta_stage_diagnostics` when they apply. The summary counts each row once across both modes. A named
rejection takes precedence over a FASTA flag, then retention without a flag.
If neither mode yields a response for a row passed to the builder, it counts
toward `phospy_response_unobserved`. The `found_by_benchmark_only` subtotal
combines rows kept without a flag and rows never passed to the builder.

## 6. Who performs each check

| Check | Owner | Observed through |
| --- | --- | --- |
| Site-table identity selection and retained-row identity and gene validation | PhosPy importer | Import diagnostics or the public exception class and message |
| Reverse and contaminant rows removed | PhosPy importer | `quality_report` of the import result |
| Site token form, window alphabet, window centre against the residue, localisation threshold, duplicate site keys, missing window | PhosPy builder | Public failure class and message for the check. Row-level rejection requires the message to identify the accession, residue and position. |
| Accession, position, residue and window of each row against the supplied FASTA | PhosPy FASTA stage | `row_diagnostics` in the provenance of the `site_sequence_resolution` stage |
| FASTA-stage status recomputed from the reference FASTA | Benchmark | The reference directory |
| Accession, site token, window and localisation equal before and after the build | Benchmark | Candidates joined to the dataset |
| Rows excluded before import or build | Benchmark | The staged table and the candidates |
| Protein-group composition | Benchmark | Staged group lists and lineage to candidate rows and built keys |
| Accession class, bounds, residue, reference window including termini, shared and ambiguous mapping, isoform projection, annotation coverage | Benchmark | The pinned reference and the staged table |

PhosPy gives a failure no machine-readable code. The rejecting check is
attributed from the public exception class and a fixed piece of the message:

| Reason | Public exception class | Message contains |
| --- | --- | --- |
| `blank_gene_name` | `PhosPyInputError` | `Gene names must contain non-empty values` |
| `window_centre_residue_mismatch` | `PhosPyValidationError` | `site_sequence central residue must agree with site/residue metadata` |
| `site_sequence_invalid_characters` | `PhosPyValidationError` | `site_sequence must be plausible amino-acid context strings` |
| `missing_site_sequence` | `UnsupportedInputFormatError` | `site_metadata.site_sequence must contain non-empty string values` |
| `site_sequence_unresolved` | `PhosPyInputError` | `site_sequence is missing, blank, or invalid after builder enrichment` |
| `duplicate_site_key` | `PhosPyInputError` | `site_metadata.site_key must be unique` |
| `localisation_below_threshold` | `PhosPyInputError` | `localisation policy mode=require_threshold requires` |

Any other failure is reported as `unclassified` with its class and full
message. A reworded message would therefore surface as a failed fixture
assertion, not as a silent misattribution.

## 7. Fixture assertions

`fixture_verification` lists every assertion with its subject and owner. The
migrated fixture passed all 474 assertions in each baseline replay. The
benchmark owns 176 assertions, the importer 81, the builder 178 and the
FASTA stage 39. The independent configuration pins the site-table layout
and public importer route.

| Assertion | Per | Compared with |
| --- | --- | --- |
| `input`, `reference`, `benchmark_outcomes` | Case | `input`, `reference_expectation`, `benchmark_expectation`, by equality |
| `benchmark_exclusion`, `importer_outcome`, `importer_candidate` | Case | `workflow_expectation` |
| `builder_outcome`, `build_failure`, `fasta_stage_status` | Case | `workflow_expectation`, for both builds |
| `dataset_output_without_fasta`, `dataset_output_with_fasta` | Case | `expected_output`: accession, site, window, origin and handling |
| `outcome_if_not_excluded` | Case | The row passed alone, without exclusions |
| `corrupted_input_detected` | Corrupted case | Found by the benchmark, and rejected by PhosPy where the case says so |
| `row_ledger`, `run_outcome`, `row_count`, `one_case_per_row` | Table | `expected_counts` or `expected_run_outcome` |
| `importer_report_reconciles_with_staged_table`, `no_unexplained_attrition` | Table | The importer's counts and the residuals |
| `fasta_digest_reported_by_phospy_equals_reference_file`, `fasta_stage_statuses_equal_benchmark_recomputation` | Table built with the FASTA | The reference file digest and the benchmark's recomputation |
| `outcome_counts`, configuration, conventions, `reference_id` | Fixture | `expected_outcome_counts`, `workflow_configuration`, `conventions` |

Two differences from plain equality are deliberate. The fixture quotes the
candidate localisation as table text, and it is compared with the candidate
number. The workflow blocks may say more than the fixture expects, so every
expected key must be present and equal.

### Corruption evidence

The fixture's deliberate residue and coordinate errors are the corrupted
inputs. Observed on the committed fixture:

| Case | Benchmark finding | Without FASTA | With FASTA |
| --- | --- | --- | --- |
| `residue-error-padded-window` | `residue_mismatch` | Built unchanged | Built, FASTA stage `residue_mismatch` |
| `coordinate-error-same-residue` | `window_disagreement` | Built unchanged | Built, FASTA stage `existing_sequence_conflict` |
| `coordinate-error-different-residue` | `residue_mismatch` | Built unchanged | Built, FASTA stage `residue_mismatch` |
| `coordinate-error-out-of-bounds` | `position_out_of_bounds` | Built unchanged | Built, FASTA stage `site_out_of_bounds` |
| `isoform-coordinate-under-canonical-accession` | `residue_mismatch` | Built unchanged | Built, FASTA stage `residue_mismatch` |
| `isolated-residue-error-unpadded-window` | `residue_mismatch` | Rejected: `window_centre_residue_mismatch` | Rejected: `window_centre_residue_mismatch` |

So PhosPy rejected one of the six, on the window-centre check, and its message
names the row. It built the other five unchanged. Without the FASTA only the
benchmark's comparison shows them. With the FASTA PhosPy also records each in
its diagnostics while keeping the row.

A test also introduces an error the fixture does not hold. It moves the valid
row P28482 T185 to position 186 in a copy of the fixture. The benchmark then
reports `sequence_disagreement` with `residue_mismatch` for that row, PhosPy
builds it in both modes and records `residue_mismatch` in its FASTA
diagnostics, and the fixture command exits 1 with the failed assertions
listed. A second test changes one expected value and checks that exactly that
assertion fails.

## 8. Completion evidence

The initial PHOSPY-UNIPROT-03 checks below were recorded on 2026-12-08
on Windows 11 with the interpreter above.

| Check | Result |
| --- | --- |
| `python benchmarks/measure_uniprot_phosphosite_mapping.py --fixture` | Exit 0. `fixture_tables=5`, `fixture_cases=35`, `fixture_checks_run=474`, `fixture_checks_failed=0`, `fixture_status=verified`, `network_access=blocked`. |
| Fixture outcomes | 30 main rows: 17 sequence agreement, 4 sequence disagreement, 3 ambiguous, 4 unresolved, 2 not evaluated. Window agreement 16 of 17. Annotation coverage 11 of 15, with 4 of unknown status. Ledger 30, 29, 27, 24, 24 with nothing unexplained. |
| Corruption check | 6 corrupted inputs: all found by the benchmark, 1 rejected by PhosPy, 5 kept and flagged only in its FASTA diagnostics. |
| Reproducibility | Two fixture runs gave the same scientific output and digest. A test asserts it. |
| `python -m pytest -o addopts= tests/unit/test_uniprot_phosphosite_mapping_benchmark_logic.py` | 40 passed. |
| `python -m pytest -o addopts= tests/release/test_uniprot_phosphosite_mapping_benchmark.py` | 89 passed. |
| `python -m pytest -o addopts= tests/unit/test_benchmark_scripts_smoke.py` | Passed with the new script collected. |
| `python -m pytest -m "not parity"`, the default suite | 6,467 passed, 2 skipped, 82 deselected. |
| `python -m pytest -o addopts= tests/release tests/golden -m "release_gate or golden or reproducibility"`, the release gates | 359 passed, 1 skipped, 7 deselected. |
| `python -m ruff check .` and `python -m ruff format --check .` | Clean. |
| Pyright on the benchmark code | 0 errors. The repository's Pyright configuration covers `src/phospy` only, so this was run on the benchmark files directly. |

Missing annotations and insufficient reference information are covered by
`test_missing_annotation_and_missing_reference_entry_have_different_denominators`
(synthetic reference) and
`test_annotation_coverage_keeps_unknown_status_apart_from_unavailable_comparison`
(fixture). The first kind stays in the coverage denominator with unknown
status. The second is unevaluable, outside the denominator and never a
disagreement.

### Republished baseline verification

PHOSPY-UNIPROT-14 ran the frozen fixture and pinned PXD063667 table twice
each offline at clean revision `c37aa6dce8eea9cc8c7221fab2463920309737aa`.
The `constraints/ci.txt` installation used CPython 3.12.10 on Windows 11,
PhosPy 1.8.1, NumPy 2.2.6, pandas 2.2.3, SciPy 1.15.2 and scikit-learn
1.6.1. Each pair matched in scientific report objects, complete scientific
digests and TSV bytes. The independent fixture verifier passed, and both
fixture runs passed 474 checks across 35 cases. The main fixture table
produced 27 importer candidates and 24 site keys in each build.
[Run provenance](../evidence/uniprot-phosphosite-mapping-pxd063667-2026_03-provenance.json)

PXD063667 had 7,793 staged rows. Sequence agreement was 4,798, sequence
disagreement was 24 (16 out of bounds and 8 residue mismatches), 37 were
ambiguous, 2,843 unresolved and 91 unevaluated. All 4,798 comparable
windows agreed, and annotation coverage was 3,039 of 4,774. The importer
emitted 7,680 candidates. Each build retained 5,047 site keys with zero
unexplained attrition. All prior per-row classifications matched.
[Baseline results and comparison](baseline-and-rerun-guide.md#changes-from-the-previous-publication)

| Mode | Republished scientific SHA-256 |
| --- | --- |
| Frozen fixture | `14ad6b73249b60d7e4cbb7a55831c3b7064bc041acd2c9e8577000b94b1724a3` |
| PXD063667 | `e232270b483222473d9cccf148ecb1640b25c233c917a5c3591b5051a7ddd84c` |

## 9. Unavailable observations and inherited constraints

From the workflow:

- The built dataset keeps no source row ID. Lineage is rebuilt as section 5.3
  describes and is reported with its routes.
- The staged table supplies protein-group membership and member positions.
  Importer diagnostics count retained protein-group rows, and candidates
  carry the full supplied window cell.
- A failed build produces no dataset. Only rows whose site the failure names
  receive `phospy_rejection`. For other rows passed to that mode the
  individual response is unobserved, even when the failed check is known.
- With several failing rows in one build PhosPy reports one cause. The reason a
  row has to be excluded is therefore observable only when it is passed alone,
  which the fixture does and a dataset run does not.
- PhosPy failures have no machine-readable code. Section 6 gives the message
  matching this depends on.
- The layout of the FASTA-stage `row_diagnostics` is not documented. It is
  read defensively. If it is missing or different, `fasta_stage.available` is
  false and the fixture assertions on it fail.
- PhosPy cannot validate or derive a window within 15 residues of a terminus,
  and it looks the accession up by exact text. Terminal sites, displayed
  isoform IDs and secondary accessions are evaluable by the benchmark only.
- Missing intensities arrive as zero. The built dataset is fit for identity
  comparison only.

From the reference and the fixture:

- The benchmark is configured for human. A reference for another taxon stops
  the run.
- A subset reference is complete for its own entries only, hence the stop on
  an undeclared unknown accession.
- The fixture holds no `secondary_isoform` or `ambiguous_secondary_isoform`
  accession, no isoform whose projection failed, no window reaching a
  selenocysteine and no merged duplicate rows. The two isoform classes and the
  merge accounting are unit-tested on synthetic data. The other two are not
  exercised.
- A dataset run does not probe excluded rows, so it reports the three
  exclusions as applied, not as individually verified.

The published PXD063667 baseline includes the report and per-row table,
the exact input checksums and commands for comparing offline runs.
[Baseline and rerun guide](baseline-and-rerun-guide.md)
