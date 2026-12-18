# Benchmarks

This directory contains rewrite-native benchmark scripts that track active code paths.

## Active scripts

- `measure_kinase_scoring_runtime_alignment.py`
  - Measures kinase workflow runtime and memory for filtered motif-lane execution versus unfiltered and diagnostic-table variants.
  - Targets `phospy.workflows.kinase.executor` via `KinaseWorkflow.run`.
- `measure_profile_score_portability.py`
  - Compares the fixed sample-order profile-correlation numerator with the former BLAS matrix-multiplication reduction at the maintained 5,000-site, 100-kinase, 12-sample scale.
  - Reports the median runtime ratio and the maximum numerical difference without setting a portable performance threshold.
- `measure_signalome_prediction_hot_paths.py`
  - Measures signalome module-table, expanded-signalome, prediction-output, and adaptive-prediction hot paths.
  - Targets `phospy.signalome.science.build_signalome_module_table`, `phospy.signalome.science.build_expanded_signalome_table`, `phospy.kinase.prediction.outputs.build_prediction_outputs`, and `phospy.kinase.prediction.execution.run_adaptive_ensemble_prediction`.
- `measure_preprocessing_performance_contracts.py`
  - Measures preprocessing contract hot paths: row-median imputation, deterministic KNN imputation, median centering, and quantile normalisation.
  - Targets `phospy.science.datasets.preprocessing.stages.missing_data` and `phospy.science.datasets.preprocessing.stages.normalisation`.
- `measure_dataframe_ownership_copy_policy.py`
  - Measures internal DataFrame borrow copy counts, mutation leaks, and runtime for NumPy-backed and extension-array-backed frames.
  - Targets `phospy.core.frames.ownership._borrow_dataframe`.
- `measure_repeated_workflow_dataset_snapshot_reuse.py`
  - Measures repeated differential and kinase workflow runtime, tracemalloc peak memory, full-frame deep-copy counts, and dataset internal snapshot construction counts for the same unchanged dataset.
  - Targets `DifferentialAnalysisWorkflow.run`, `KinaseWorkflow.run`, and dataset-owned internal snapshot reuse.
- `measure_duplicate_correlation_performance.py`
  - Measures duplicate-correlation REML correlation-estimation time, consensus-based GLS time, total hot-path time, missingness-mask diversity, GLS factorisation-cache reuse, and approximate matrix memory on a bounded synthetic paired-block workload.
  - Targets `estimate_duplicate_correlation_reml_consensus` and `fit_duplicate_correlation_gls`.
- `measure_release_scale_builder_differential.py`
  - Measures the explicitly invoked 50,000-site x 48-sample public dataset-builder, preprocessing/provenance, and one-contrast differential workload.
  - Targets `AnalysisReadyDatasetBuilder.run` and `DifferentialAnalysisWorkflow.run`.
- `measure_signalome_clustering_contracts.py`
  - Measures exact clustering below the exact-tree guardrail, guard failure above `max_exact_tree_sites`, and candidate-scoring policy behavior (`full` vs `sampled`).
  - Targets `phospy.signalome.clustering.run_signalome_clustering_engine` and scale-guard policy thresholds in `phospy.signalome.clustering`.
- `measure_sps_discovery_performance.py`
  - Measures the complete validated SPS discovery workflow at a moderate 3-reference, 10,000-site x 24-sample scale and separately times the stability calculation.
  - Provides an opt-in `--scale stress` path for 3 references with 50,000 sites x 48 samples; the stress path is not part of pytest, CI, or release checks.
  - Targets `SpsDiscoveryWorkflow.run` and the reference stability calculation while retaining governed `site_key` identity, distinct row/sample orders, multiple conditions, replicates, missing conditions, consensus ranking, and provenance.
- `measure_ruv_iii_missingness_preparation.py`
  - Measures production RUV-III observation-mask materialisation, actual-versus-governed missingness validation, temporary row-median completion, complete preparation, peak process RSS, and the RUV-III kernel as separate context.
  - Provides deterministic small (1,000 x 20), representative (10,000 x 50), and explicitly selected stress (30,000 x 100) tiers across complete, actual-missing, upstream-imputed, and mixed inputs.
  - Writes machine-readable JSON when `--output` is supplied and emits the same payload as a `benchmark_result_json=<json>` metric.
  - Retained baseline/final measurements, decision-gate analysis, and the bounded peak-memory tradeoff are documented in [the 2026-09-22 evidence report](evidence/ruv-iii-missingness-preparation-2026-09-22.md).
- `measure_uniprot_phosphosite_mapping.py`
  - Measures scientific agreement, not runtime: phosphosite identity and sequence context at the staged table, the importer candidates and the built dataset, each compared with a pinned UniProtKB/Swiss-Prot reference directory.
  - Reports mapping outcomes, sequence-window agreement, annotation coverage and row attrition with their counting units and denominators, and attributes every check to PhosPy or to the benchmark.
  - Calls `phospy.api.import_maxquant_site_table` and `AnalysisReadyDatasetBuilder.run`. `--fixture` runs the frozen fixture and asserts its expected outcomes. Details are in the [UniProtKB phosphosite mapping benchmark](#uniprotkb-phosphosite-mapping-benchmark) section.

All benchmark scripts print plain `key=value` metrics for easy CI/log parsing.
The optional release-scale builder+differential benchmark and repeated workflow
snapshot reuse benchmark can also write JSON reports under
`benchmarks/reports/`; those scratch reports remain ignored by git.

Retained release-scale benchmark evidence lives separately under
`benchmarks/evidence/`. The retained 50,000 x 48 observation is
[release-scale-builder-differential-2026-08-12.json](evidence/release-scale-builder-differential-2026-08-12.json).
It records Python, selected dependency versions, machine metadata, runtime
timings, peak RSS or an explicit unavailable state, metrics, scientific-summary
digest, output fingerprints, and source provenance for the executed checkout.
This is dated machine-specific benchmark evidence only; it is not a portable
performance guarantee, a release gate, scientific validation, or external
parity evidence.

To retain a new evidence report, run the workload explicitly and provide a
dated evidence path:

```bash
python benchmarks/measure_release_scale_builder_differential.py \
  --report-path benchmarks/evidence/release-scale-builder-differential-YYYY-MM-DD.json
```

Do not commit ordinary local scratch reports from `benchmarks/reports/`.

## UniProtKB phosphosite mapping benchmark

`measure_uniprot_phosphosite_mapping.py` checks phosphosite identity and
sequence context against a pinned UniProtKB/Swiss-Prot release. It runs a staged
MaxQuant site table through `phospy.api.import_maxquant_site_table` and the
public dataset builder, offline, and compares each observable boundary with
the reference. Its supporting
modules and notes are in `uniprot_phosphosite_mapping/`.

```bash
# frozen fixture, with regression assertions (exit code 1 if any fails)
python benchmarks/measure_uniprot_phosphosite_mapping.py --fixture
# or: make benchmark-uniprot-phosphosite-mapping-fixture

# a staged dataset against a prepared reference directory
python benchmarks/measure_uniprot_phosphosite_mapping.py \
  --input /path/to/Phospho_STY_Sites.txt \
  --reference-dir /path/to/reference_human \
  --expected-reference-manifest benchmarks/uniprot_phosphosite_mapping/human-reference-manifest.json
```

The fixture run is a regression assertion. A dataset run reports site identity,
sequence context and annotation coverage. It sets no scientific pass threshold.
For another MaxQuant export, repeat `--intensity-column` for each exact
intensity header.

- PXD063667 covers isoform mapping. The reviewed-only PXD066687 baseline
  makes 10,452 of 10,529 compared staged rows sequence-evaluable and produces
  5,724 site keys in each builder mode. FASTA diagnostics flagged 17 discordant rows.
  Both baselines include reports, per-row classifications, verified input
  provenance and offline replay commands. [Baseline and rerun guide](uniprot_phosphosite_mapping/baseline-and-rerun-guide.md)
- [Mapping benchmark](uniprot_phosphosite_mapping/mapping-benchmark.md)
  records the commands, the report schema, the counting rules, the fixture
  assertions and the constraints the benchmark inherits from the workflow.

- [Workflow audit and input selection](uniprot_phosphosite_mapping/workflow-audit-and-input-selection.md)
  records the original importer and builder behaviour, the selected release and
  dataset, and the comparison conventions.
- [Pinned reference and frozen fixture](uniprot_phosphosite_mapping/reference-and-fixture.md)
  records the reference rules and coverage, how to stage and verify the
  reference offline, and the fixture cases.
- `uniprot_phosphosite_mapping/uniprot-release-2026_03.json` and
  `uniprot_phosphosite_mapping/human-reference-manifest.json` pin the release
  files and the prepared human reference by checksum. The reference files are
  staged locally and are not committed.

The frozen fixture lives under `tests/fixtures/uniprot_phosphosite_mapping/`.
`scripts/active/verify_uniprot_phosphosite_mapping_fixture.py` verifies its
expected values offline without PhosPy. The benchmark does not import that
script or the fixture generator, so the values it compares with the fixture are
computed independently.

## Drift guard

CI runs `pytest tests/unit/test_benchmark_scripts_smoke.py` to ensure benchmark scripts:

- import cleanly,
- keep rewrite-native local import targets resolvable,
- include a short module header describing what they measure,
- print at least one `key=value` metric from `main()`,
- keep default scratch reports under `benchmarks/reports/`,
- and keep the heavy release-scale workload explicitly invoked rather than
  adding it to pytest, CI, or release gates.
