# Parity to PhosR

PhosPy parity is intentionally narrow and fixture-backed. Passing a parity test
for one lane does not mean the whole PhosR package is implemented.

This page is an evidence reference for maintainers and readers evaluating
scientific fidelity. If you want to run an analysis, start with the
[workflow guides](index.md#choose-and-follow-an-analysis-path). If you want to
check whether a method is supported, use
[Scientific Coverage](scientific-coverage.md).

PhosPy does not claim global PhosR parity. Use
`docs/scientific-coverage.md` as the single maintained scope matrix for support
status labels (`parity-gated`, `validated PhosPy implementation`,
`experimental`, `open gap`, `deliberate scope difference`, `not planned`).

Scope ownership split:

- [Scientific Coverage](scientific-coverage.md) owns user-facing coverage status,
  intended parity scope, and interpretation limits.
- [Parity](parity.md) owns fixture-level comparison evidence, test locations,
  and comparison mechanics.

## What Parity Means Here

A parity claim must say:

- which input fixture was used
- which output table or metric was compared
- which tolerance or acceptance rule was used
- which PhosPy workflow or stage produced the output

Parity evidence here should be interpreted only for the exact fixture + output +
comparison rule documented by each test lane.

Evidence categories are intentionally separated:

- External parity requires an independently generated external output whose
  semantics match the compared PhosPy output.
- PhosPy-generated expected values are regression fixtures, not external parity.
- Closed-form planted fixtures are synthetic validation evidence, not empirical
  validation and not external parity.
- Real-world empirical validation must name the independent empirical dataset or
  study and the comparison result; no current PhosPy-owned fixture supplies that
  evidence category.

Parity evidence is also release-scoped. A public scientific claim should be made
only after the maintainer release checks pass for the tagged source and freshly
built artifacts. A local parity-only pass, default pytest pass, or copied result
from another commit or distribution is not sufficient release confidence.

## Active Parity Areas

Current active parity coverage includes:

- differential phosphorylation (`tests/parity/test_differential_analysis_parity.py`)
- differential parity envelope contracts (`tests/parity/test_differential_limma_parity.py`)
- large-feature differential trend parity against R/limma
  (`tests/parity/test_differential_limma_trend_large.py`)
- depth-aware differential moderation fixture against R/DEqMS
  `spectraCounteBayes`
  (`tests/parity/test_differential_deqms_depth_parity.py`)
- kinase scoring and prediction surfaces:
  `tests/parity/test_kinase_workflow_parity.py`,
  `tests/parity/test_prediction_science_parity.py`,
  `tests/parity/test_l6_prediction_parity.py`, and
  `tests/parity/test_public_predmat_parity.py`
- selected preprocessing behaviours with explicit fixtures
- fixture-scoped multi-reference SPS discovery against pinned PhosR `getSPS`
  and complete-data finite-`k` replicate-aware RUV-III matrices for the native
  SPS/RUV-style lane against pinned `ruv::RUVIII`
  (`tests/parity/test_phosr_sps_ruv_parity.py`)
- activity-stage behaviours in `tests/parity/test_activity_stage_parity.py`
- signalome workflow and clustering backend fixture lanes:
  `tests/parity/test_signalome_workflow_parity.py` and
  `tests/parity/test_signalome_clustering_backend_parity.py`

### L6 Prediction-Matrix Numerical Portability

The promoted L6 prediction matrix is a unit-interval relative-support surface
used for per-kinase ranking and candidate selection. Its absolute error budget
is derived from the fixed reference matrix and executable selection semantics,
before any candidate runtime is evaluated. Selection uses descending stable
ranking, `top_k=30`, a strict score threshold of `0.0`, and minimum inclusion of
one site. Candidate membership is fixed by the upstream scoring surface; the
prediction matrix orders those selected sites. Its narrowest adjacent selected-
site boundary is the YANG.AMPK pair `ARFIP1;S39;`/`COBL;S34;`, whose reference
scores differ by `3.036408067980112e-6`.

The maintained sensitivity model lowers the higher-ranked boundary score and
raises the next score symmetrically. It is the minimum-L1 and
minimum-L-infinity additive perturbation that can change the selected-site
ranking. The first-failure boundaries are `1.518204033990056e-6` maximum cell
drift and `1.909330357781621e-10` mean absolute drift across the fixed 589 by 27
surface. A conservative safety factor of one-half fixes the acceptance limits at
`7.59102016995028e-7` maximum absolute difference and
`9.546651788908105e-11` mean absolute difference. The factor and limits come
solely from the reference decision margin; hosted platform measurements are not
inputs.

The absolute bounds do not stand alone. Mean Pearson and Spearman correlations
must each remain at or above `0.999999`, while the existing candidate-set,
per-kinase ranking, top-k overlap, class, mask, attrition, provenance, and
diagnostic assertions remain release-blocking. The absolute checks limit score
amplitude drift; Pearson protects the prediction-surface geometry; Spearman and
the discrete ranking/overlap assertions protect the ordering that gives these
support scores their scientific meaning. Together they reject both diffuse
numeric movement and a small number of materially displaced cells without
claiming that backend-identical floating-point bytes are scientific output.

The structured sensitivity report records reference hashes, decision margins,
the perturbation rule, first-failure boundaries, safety factor, derived limits,
and positive and negative controls. At the permitted perturbation, ranking,
selected sites, candidate overlap, labels, masks, attrition, provenance, and
diagnostic identities remain unchanged. Just beyond the first-failure boundary,
the selected-site ranking changes while Pearson correlation remains above
`0.999999`, demonstrating why correlation alone is insufficient.

CI records the actual mean and maximum absolute differences in every Linux,
Windows, and macOS source/runtime lane on Python 3.11 and 3.12. Each lane uploads
structured JSON and JUnit evidence containing its test node, lane, source
commit, platform, Python runtime, and NumPy, pandas, SciPy, and scikit-learn
versions. Observed values are portability evidence only; they do not calibrate
or relax the fixed acceptance bounds.
The macOS source/runtime lanes use GitHub's native `macos-15-intel` runner to
control CPU architecture without changing the scientific implementation or its
fixed reference data.

## Non-Parity Support and Scope Differences

Some implemented PhosPy features are not PhosR parity claims. They are
validated PhosPy implementations:

- `EnrichmentWorkflow` is implemented as offline ORA over caller-supplied
  gene-set or PTM-set collections. It is not a PhosR enrichment parity lane and
  does not imply GSEA, ssGSEA, PTM-SEA, Enrichr, gseapy, or clusterProfiler
  support.
- `MappedPhosphositeTableImporter`, `MaxQuantPhosphositeImporter`, and
  `FragPipePTMProphetImporter` are input-preparation adapters that feed
  dataset-builder validation. They are not PhosR parity lanes, broad vendor
  parity, Spectronaut/DIA-NN support, or upstream statistical result import.
- `linear_residualize_batch` is limited fixed-effect residualisation under the
  dataset preprocessing `batch_correction` config group. It is not native
  SPS/RUV-style correction, not PhosR-equivalent batch correction, not ComBat,
  not limma `removeBatchEffect` parity, not `duplicateCorrelation`, and not
  mixed-effects modelling.
- `SpsRuvBatchCorrectionConfig` exposes native SPS/RUV-style preprocessing
  correction with explicit controls, protected design metadata, missingness
  policy, factor count, diagnostics, and provenance. It estimates unwanted
  factors from eligible control-site residuals after protected-design handling.
  Batch terms are resolved for validation and diagnostics, not directly
  residualized as fixed effects by the native correction. It is not
  PhosR-equivalent SPS/RUV-III parity.
- Differential fixed-effect batch covariates are ordinary model terms. They are
  not a data-cleaning batch-correction step. Differential
  `duplicate_correlation` fixtures are a separate limma-envelope lane covering
  one REML-estimated consensus compound-symmetry correlation and GLS, not a
  general mixed-effects claim.
- Release-validation fixtures under
  `tests/fixtures/release_validation_regression/` are PhosPy regression
  contracts. They cover adverse differential designs, peptide evidence
  resolution, sparse kinase support, and signalome safety behavior without
  claiming external parity.
- Synthetic validation fixtures under
  `tests/fixtures/release_validation_regression/sps_ruv_planted_unwanted_factor/`,
  `tests/fixtures/release_validation_regression/peptide_site_bias_regimes/`,
  `tests/fixtures/release_validation_regression/kinase_activity_known_membership/`,
  and
  `tests/fixtures/release_validation_regression/signalome_planted_modules/`
  are closed-form known-truth checks. They are not PhosR parity and not
  empirical validation.
- `ruv_readiness` is diagnostic/report-only metadata readiness reporting. It is
  not RUV/SPS/RUV-III correction support.

## Fixture Scope by Lane

| Lane | Main fixture/evidence scope |
| --- | --- |
| Differential | Two-condition unpaired simple contrasts and related limma-envelope checks (`tests/fixtures/rewrite_parity/differential_r_reference/`, `tests/fixtures/rewrite_parity/differential_limma_envelope/`), duplicate-correlation paired-design fixtures (`tests/fixtures/rewrite_parity/differential_duplicate_correlation/`), the large-feature trend fixture (`tests/fixtures/rewrite_parity/differential_limma_trend_large/`), and the R/DEqMS count-aware depth-moderation fixture (`tests/fixtures/rewrite_parity/differential_deqms_depth/`) |
| Release-validation regression | PhosPy-owned regression fixtures for evidence resolution, sparse kinase support, and signalome safety (`tests/fixtures/release_validation_regression/`) |
| Kinase scoring/prediction | L6 and public workflow reference lanes (`tests/fixtures/rewrite_parity/r_reference_l6/`, `tests/fixtures/public_workflow_reference/`) plus sparse-support regression fixtures under `tests/fixtures/release_validation_regression/kinase_sparse_support/` |
| Signalome | Public workflow reference and backend parity lanes (`tests/fixtures/public_workflow_reference/`) plus safety regression fixtures under `tests/fixtures/release_validation_regression/signalome_safety/` |
| Activity parity | Activity-stage parity fixtures and threshold-bearing checks in `tests/parity/test_activity_stage_parity.py` |
| Synthetic scientific validation | Planted unwanted-factor/protected-signal, peptide-to-site bias regimes, known-membership kinase activity, and planted signalome modules under `tests/fixtures/release_validation_regression/` |
| Importer edge-case regression | The index under `tests/fixtures/release_validation_regression/importer_edge_cases/` pins genuine-layout MaxQuant scalar and group-list cases, caller-shaped MaxQuant peptide cases, and FragPipe/PTMProphet fixtures |

Run the blocking parity suite with:

```bash
pytest tests/parity -m "parity and not parity_diagnostic" -s
```

Release decisions should run the maintainer release checks (`make release-check`).
Parity failures in that check are release-blocking, and
performance, release/golden/reproducibility, checked-in reference,
packaged-reference, installed wheel/sdist verification, metadata, and
threshold-bearing parity checks must all pass before a public scientific
release. Packaged reference validation blocks release when a bundled reference
is missing file hashes, fails hash verification, lacks license/organism/namespace
metadata, or declares a non-release-eligible `redistribution_status`. Installed
verification separately installs both built artifacts outside the checkout,
checks installed import origins, verifies bundled resources, and exercises
representative public workflow contracts.
`unresolved` bundled references block release, and `external_only` references
must not be shipped as bundled data. `approved` requires verified evidence in
the manifest for the exact packaged files; developers and Codex agents must not
use optimistic wording or source-lineage notes as a substitute for that
evidence.

This parity guidance is part of normal CI/build confidence. Final release
verification, including Git-backed staged-byte checks and built wheel/sdist
verification, is described in [Maintenance](maintenance.md).

Some diagnostic parity tests are informational. Release decisions should use the
threshold-bearing gates and the documented fixture expectations, not visual
inspection alone. Tests marked `parity_diagnostic` remain non-blocking unless
they are intentionally promoted into the release selector.

Release-gated parity command in the Makefile is:

```bash
pytest tests/parity -m "parity and not parity_diagnostic" -s
```

The broader CI parity smoke command is:

```bash
pytest tests/parity -m "parity and not parity_diagnostic" -s
```

Informational parity diagnostics run separately in CI with:

```bash
pytest tests/parity -m "parity_diagnostic" -s
```

## Fixture Locations

| Purpose | Location |
| --- | --- |
| Parity tests | `tests/parity/` |
| Shared parity helpers | `tests/support/` |
| Public workflow reference fixtures | `tests/fixtures/public_workflow_reference/` |
| Differential external reference fixtures | `tests/fixtures/rewrite_parity/differential_r_reference/`, `tests/fixtures/rewrite_parity/differential_limma_envelope/`, `tests/fixtures/rewrite_parity/differential_limma_trend_large/`, `tests/fixtures/rewrite_parity/differential_deqms_depth/` |
| SPS/RUV-III external reference fixtures | `tests/fixtures/rewrite_parity/phosr_ruv/` |
| PhosPy release-validation regression fixtures | `tests/fixtures/release_validation_regression/` |
| Regeneration scripts | `scripts/active/` |

## Differential Parity Envelope Notes

- Current differential analysis is not full PhosR or limma parity unless a
  specific behavior is explicitly documented by fixture-backed parity tests.
- Supported designs are limited to tested design and contrast envelopes; outside
  those envelopes, results should be treated as unsupported unless public docs
  and tests say otherwise.
- Differential parity claims are feature-scoped. Current limma-backed fixtures
  protect:
  - two-condition unpaired simple contrasts (`B_vs_A`, `A_vs_B`)
  - small-`n` moderated-statistics behavior
  - unequal-variance feature handling
  - the >1,024-feature empirical-Bayes trend branch through a 1,600-feature
    R/limma fixture with unbalanced 5/7 condition groups
  - Benjamini-Hochberg adjusted p-values for fixtures whose rows are all tested
    and contrast ordering/sign conventions
- PhosPy withholds all-constant feature rows before differential model fitting.
  Those rows are reported with `result_status="withheld_all_constant"` and
  missing `logFC`, `t`, `P.Value`, and `adj.P.Val` values.
- Withheld rows are not included in multiple-testing correction. Adjustment is
  computed per contrast over tested rows only, then withheld rows are expanded
  back into the result table with missing statistics.
- Differential parity comparisons that use fixtures containing withheld rows are
  performed only on rows with `result_status="tested"`. Withheld all-constant
  rows document a PhosPy safety policy, not a limma parity surface.
- This tested-row comparison scope does not claim that PhosPy reproduces all
  limma edge-case behavior for constant or otherwise untestable features.
- Small differential parity fixtures use explicit floating-point tolerances in
  parity tests (`rtol=1e-6`, `atol=1e-8`).
- The large trend fixture compares exact condition coefficients at
  `rtol=1e-10`, `atol=1e-10` because the fitted condition coefficients are
  scientifically equivalent ordinary least-squares quantities. Moderated
  quantities use drift-envelope checks because limma and PhosPy use different
  trend smoothers: moderated-t correlation > 0.995, negative-log10-p
  correlation > 0.98, standard-error correlation > 0.94,
  log-prior-variance correlation > 0.90, median p-value absolute difference
  < 0.015, p99 p-value absolute difference < 0.08, p99 adjusted-p-value
  absolute difference < 0.15, and p99 standard-error absolute difference
  < 0.035.
- The DEqMS depth fixture compares PhosPy's quantification-depth-aware
  empirical-Bayes moderation with R/DEqMS `spectraCounteBayes` count-aware
  outputs over a 144-feature synthetic phosphosite matrix with an unbalanced
  5/7 two-condition design. It checks exact/tight ordinary least-squares
  `logFC` agreement, prior degrees of freedom within `0.05`, log-prior-variance
  correlation > `0.998`, median log-prior-variance absolute difference <
  `0.03`, p99 log-prior-variance absolute difference < `0.07`,
  posterior-variance correlation > `0.999`, p99 log-posterior-variance
  absolute difference < `0.06`, moderated-t correlation > `0.9998`, p99
  moderated-t absolute difference < `0.05`, raw-p correlation > `0.9997`,
  median raw-p absolute difference < `0.004`, p99 raw-p absolute difference <
  `0.014`, adjusted-p correlation > `0.995`, and p99 adjusted-p absolute
  difference < `0.06`. Lower-depth and higher-depth feature subsets are checked
  separately, including posterior variance and adjusted p-values. The lower-
  and higher-depth subgroup posterior-variance checks use correlation > `0.997`
  and subgroup adjusted-p checks use correlation > `0.988` plus the same p99
  absolute-difference envelope. These subgroup-specific thresholds are lower
  than the full-fixture thresholds because each group covers only about
  one-third of the fixture and has less within-group dynamic range; adjusted
  p-values are also plateaued by Benjamini-Hochberg correction. An otherwise
  identical low/high-depth pair demonstrates that depth can change the fitted
  prior variance.
- The DEqMS depth fixture validates PhosPy as quantification-depth-aware
  empirical Bayes moderation inspired by DEqMS. It does not establish exact
  DEqMS-compatible numerical equivalence because PhosPy preserves its existing
  deterministic trend smoother while DEqMS uses R loess span 0.75.
- Missing-value handling is an intentional contract difference:
  `AnalysisReadyPhosphoDataset` requires complete matrices, so missing values
  are rejected before differential execution.
- Upstream-imputed datasets are rejected by default. The explicit
  `withhold_imputed_features` policy is a PhosPy safety contract, not a limma
  parity surface.

### Large Differential Trend Fixture Provenance

The checked-in large trend fixture was generated by:

```bash
Rscript scripts/active/generate_large_differential_limma_trend_fixture.R --outdir tests/fixtures/rewrite_parity/differential_limma_trend_large --seed 20260724 --timestamp 2026-07-24T00:00:00Z --n_features 1600
```

Its manifest records R version `4.5.2`, limma version `3.66.0`, seed
`20260724`, output file SHA-256 hashes, generator SHA-256, the explicit
`~0 + condition` design, and contrast `B_vs_A = B - A`. Only the exported
limma scientific result columns are external-reference comparison targets;
simulation diagnostics are sanity metadata.

### DEqMS Depth Fixture Provenance

The checked-in DEqMS depth fixture was generated by:

```bash
Rscript tests/fixtures/rewrite_parity/differential_deqms_depth/generate_fixture.R --outdir tests/fixtures/rewrite_parity/differential_deqms_depth --seed 20260909 --timestamp 2026-09-09T00:00:00Z --allow-unpinned-environment false
```

Its manifest records R version `4.5.2`, Bioconductor version `3.22`, limma
version `3.66.0`, DEqMS version `1.28.0`, seed `20260909`, output file SHA-256
hashes, generator SHA-256, the explicit `~0 + condition` design, contrast
`B_vs_A = B - A`, and the `spectraCounteBayes(fit.method='loess')` reference
model over `log2(fit$count)`. The generated DEqMS and limma numeric output
columns are external-reference comparison targets; synthetic feature metadata
are fixture sanity metadata.

The PhosPy-owned regression fixtures were generated by:

```bash
python scripts/active/generate_release_validation_regression_fixtures.py --outdir tests/fixtures/release_validation_regression --timestamp 2026-07-24T00:00:00Z --seed 20260724
```

Those fixtures are classified as `regression` in their manifests and are not
external parity evidence.

The additional known-truth fixture families generated by the same command are
classified as `synthetic_validation` in their manifests. They validate planted
factor recovery, protected-signal retention, peptide-to-site adverse-regime
bias, kinase activity direction/coverage sensitivity, and signalome planted
module recovery. They do not broaden PhosR equivalence claims and must not be
used as parameter-tuning targets.

The manifest-governed fixture families use project-standard text bytes: UTF-8, LF
line endings, and a final newline. Manifest hashes are raw byte hashes of the
checked-in files; parity and regression tests must not repair or normalize
line endings before hashing. Use
`tests/release/test_manifest_fixture_byte_reproducibility.py` to verify that
regeneration into a temporary directory reproduces the checked-in bytes.

## SPS and RUV-III External Reference Evidence

The fixture family at `tests/fixtures/rewrite_parity/phosr_ruv/` provides a
narrow, pinned external comparison for multi-reference SPS discovery and the
finite-`k` RUV-III kernel. It was generated by R 4.5.2, PhosR 1.13.1 at commit
`1be74902b775833c64f5833e70538eaf843cf6a5`, and `ruv` 0.9.7.1. Exact direct
package versions, the generation environment, redistribution status,
comparison tolerances, intermediate SPS scores, and corrected RUV-III matrices
are recorded with the fixture. Normal tests consume only committed files; they
do not start R, install packages, access the network, or regenerate outputs.
PhosPy has no runtime dependency on R.

The SPS evidence begins with synthetic absolute processed log2 abundance and
makes preparation explicit. Within each reference dataset and site, the mean
of two baseline replicates is subtracted from every sample. The resulting
condition-relative log2 matrix has a zero baseline-condition mean and is the
identical matrix supplied to both PhosR `getSPS` and PhosPy. Absolute abundance
is retained only as auditable source evidence; it is not passed directly to
PhosPy SPS discovery. The fixture covers three independent references,
replicated conditions, deliberately different row orders, stable and strongly
changing sites, consensus ranking, top-N selection, and ties. PhosPy's
site-key-ascending tie order remains its deterministic contract; an external
tie is compared by score and tie-group membership where package ordering is
not a scientific result.

The fixture's baseline was selected by the authored synthetic study design
before centring. Its arithmetic subtraction demonstrates alignment with the
reference implementation for this case; it is not guidance to subtract any
convenient condition. PhosR relies on caller convention for this preparation,
whereas PhosPy validates matrix-bound log2 scale and
`CONTRAST_LOG2_FOLD_CHANGE` state before ranking. That is a deliberate
input-governance difference, not a numerical SPS algorithm difference.

The RUV-III evidence consumes already selected synthetic negative controls, so
it does not rerun or depend on SPS discovery. It covers `k=0`, `k=1`, and
`k=2`, four replicate sets, two planted technical factors, retained biological
replicate-set effects, and a sample-order permutation. Corrected matrices and
rank/singular-value diagnostics are compared with documented numerical
tolerances. Latent factor coordinates are not compared directly because SVD
coordinates admit sign changes and tied subspaces admit rotations.

External numerical parity applies only to the supported overlapping input
domain. PhosPy deliberately validates that domain more strictly than the pinned
`ruv` reference in two ways:

- every replicate set must contain at least two samples; singleton replicate
  groups are rejected as unsuitable for estimating the intended RUV-III
  structure; and
- a requested `k` must be estimable from the replicate-residual latent rank.
  PhosPy rejects an excessive `k` instead of silently capping or reducing it,
  and therefore never reports different requested and effective factor counts
  for a successful fit.

These restrictions are PhosPy input-validation contracts, not failures of the
demonstrated corrected-matrix parity for supported inputs.

This evidence is fixture-scoped, not a blanket package or workflow equivalence
claim. SPS parity remains partial: PhosR `getSPS` 1.13.1 does not cleanly
support PhosPy's partial-reference contribution policy. PhosPy orders such
sites lexicographically by descending contributing-reference count, descending
within-count Fisher-style consensus score, and ascending `site_key`;
that PhosPy-only policy is synthetic-validation evidence, not external parity.
PhosR also leaves
scale/baseline preparation to caller convention where PhosPy requires governed
evidence. PhosPy's stricter boundary remains intact. Missing-value RUV-III
parity is not claimed: the low-level PhosPy kernel requires complete finite
input and `ruv::RUVIII` documents missing values as unsupported. The native
`sps_ruv_style` estimator and full PhosR `RUVphospho` workflow also remain
outside this fixture's scope.

## Open Gaps

Open gaps should be described as open gaps, not as partial equivalence. Common
examples include broader organism-specific bundled references, additional PhosR
workflow surfaces, and any method not protected by fixture-backed comparison.

The SPS and finite-`k` RUV-III comparisons above close the absence-of-evidence
gap only for their committed synthetic cases. There is still no full PhosR
`RUVphospho` corrected-output comparison, no external missing-value comparison,
and no comparison for the historical native `sps_ruv_style` estimator. SPS
references remain required to be pre-established condition-relative log2
measurements centred on a caller-chosen reference/control baseline. SPS
discovery does not infer the baseline or convert absolute-abundance matrices.
