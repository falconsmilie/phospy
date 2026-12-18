# Scientific Coverage

PhosPy implements selected PhosR-style phosphoproteomics workflows.
"PhosR-style" and "PhosR-inspired" in this repository always mean
feature-scoped, evidence-scoped comparison lanes. They do not mean full PhosR
package equivalence.

## How to Use This Page

This is a scope reference, not a beginner tutorial. Use it to check whether a
method is supported, what evidence backs it, and which conclusions are outside
that evidence.

For an analysis walkthrough, start with the [documentation home](index.md) or a
workflow guide. Within this page, the
[Scientific Scope Matrix](#scientific-scope-matrix-single-source-of-truth) is
the maintained authority for support labels. The surrounding sections explain
the terms and evidence in that matrix.

## Current Supported Public Lanes

PhosPy currently supports these public analysis lanes:

1. build an `AnalysisReadyPhosphoDataset`
2. run differential phosphorylation analysis
3. run kinase scoring and prediction
4. optionally run signalome analysis from the kinase result
5. run offline over-representation enrichment against caller-supplied gene-set
   or PTM-set collections

Public input-preparation support additionally includes generic column-mapped
phosphosite import, MaxQuant phosphosite import, and
FragPipe/Philosopher/PTMProphet phosphosite import. Importers emit
`PhosphositeImportResult` candidates and dataset-builder requests; they do not
construct analysis-ready datasets, infer differential design, or bypass builder
validation. MaxQuant regression fixtures use genuine site-table headers to
exercise authoritative scalar identity, exact leading-isoform lookup in aligned
group lists, filtering by carried accession prefix, exact-accession gene label selection from FASTA headers, the
site-level handoff, paired multiplicity exclusion, rejection of multiplicity-only
reporter channels during inference, explicit reporter selection, and rejection of
mixed prefixes and nested sample names. Caller-shaped MaxQuant fixtures cover
explicit multi-site peptide evidence. The importer fixtures also cover targeted
localisation, flagging, intensity-column and ambiguity cases.
Dedicated Spectronaut and DIA-NN semantic importers are not currently
supported. Manually mapping a compatible table through
`MappedPhosphositeTableImporter` remains generic mapped-table support, not
Spectronaut/DIA-NN support or upstream statistical result import.

The prediction science layer includes a pure Kinase Library-style motif scorer.
`KinaseWorkflow` exposes it through explicit scoring modes only; the default
kinase lane remains the PhosR-inspired rank-weighted scoring mode implemented
by PhosPy. It uses available substrate/reference evidence, profile support,
motif support when available, and rank-weighted combination under
minimum-substrate/support rules. It is not an exact PhosR implementation and is
not intended to provide numerical parity with PhosR. Kinase Library workflow
scoring is still a kinase workflow lane, not a fully independent official
Kinase Library implementation. It requires the normal workflow
reference context plus a caller-supplied `KinaseLibraryResource` with
compatible organism, residue-class lanes, score matrices, sequence-window
definition, and provenance. No official Kinase Library compatibility or parity
claim is made.

Sequence support uses a layered readiness contract. Analysis-ready sequence
evidence means `AnalysisReadyPhosphoDataset` carries a required, plausible
`site_sequence` value for each row. Workflow-specific sequence-context readiness
is validated later by sequence-aware workflows against the selected
dataset/reference sequence and active scoring contract. Every current kinase
scoring mode requires centered phosphosite context; Kinase Library
resource-backed motif modes additionally require the exact fixed centered
window, source, residue lane, and alphabet/padding policy supplied by the
caller-provided resource. Not every `site_sequence` value that passes dataset
construction is motif-ready.

Reference-context compatibility is conservative by default: kinase and signalome
workflows require known matching dataset/reference contexts. The explicit
`ReferenceContextCompatibilityPolicy.ALLOW_UNKNOWN_WITH_CAVEAT` config override
permits unknown context only with result caveats; known mismatches never pass.

Native enrichment support is offline over-representation analysis (ORA) over
caller-supplied `GeneSetCollection`, `PtmSetCollection`, or homogeneous
`EnrichmentSetCollection` inputs. The background universe is explicit and
required; the caller supplies both the selected identifiers and background, and
PhosPy does not infer either from a dataset, reference bundle, or set
collection. Enrichment ratios are descriptive, and adjusted p-values describe
statistical evidence under the ORA model rather than pathway activation,
regulation, mechanism, or biological causality. PhosPy does not bundle GO,
KEGG, Reactome, PTM-SEA, or PTMsigDB resources for this feature, and the core
workflow does not call Enrichr, gseapy, clusterProfiler, or other online
services. Those online calls are not native core workflow behavior. ORA does
not imply GSEA, ssGSEA, or PTM-SEA support.

The shared multiple-testing helper adjusts only finite p-values for supported
correction methods. Its denominator is the number of finite p-values passed to
the helper, and non-finite input positions remain missing in the adjusted
output. This is the generic multiple-testing helper contract; workflow-specific
eligibility can be stricter.

Differential analysis requires analysis-ready numeric inputs plus valid
`ExperimentalDesign` and `Contrast` metadata. It does not infer design from
sample names and does not replace upstream preprocessing requirements.
`AnalysisReadyPhosphoDataset` requires a complete matrix, but complete does not
mean fully observed when upstream imputation filled cells. By default,
`DifferentialAnalysisWorkflow` rejects datasets where
`dataset.processing_state.missing_data.imputed` is true because current
differential model fitting does not treat imputed cells as fully observed
measurements. An explicit `imputed_value_policy="withhold_imputed_features"`
path is supported only when dataset-owned imputation observation metadata is
present. That policy marks features as `tested`,
`withheld_high_imputation`, or `withheld_insufficient_observed_values`, reports
per-feature `imputed_cell_count`, `observed_cell_count`, `imputed_fraction`, and
`imputation_policy`, and fits statistics only for tested rows. It is not
observed-only fitting and does not use feature-specific residual degrees of
freedom.
Differential production inference requires at least two biological replicates
for every contrasted condition. The explicit
`reliability_profile="exploratory_single_replicate"` lane allows computable
single-biological-replicate model output, but marks it as exploratory through a
structured result caveat. Technical replicates do not count as independent
biological replicates.
Differential designs may explicitly declare fixed-effect covariates on
`ExperimentalDesign`: batch, categorical covariates, and continuous covariates.
Modelled fixed-effect covariates are included in the fitted differential design
matrix and recorded in result provenance. These terms are not inferred from
passive sample metadata. A batch fixed effect is a model covariate; it is not
batch correction and is not ComBat, RUV, `removeBatchEffect`, limma
`duplicateCorrelation`, or mixed-effects modelling.

Differential paired-design handling is explicit. `fixed_block` represents block
identity with fixed nuisance coefficients in the design matrix.
`duplicate_correlation` instead keeps the fixed-effects design free of block
columns, estimates one consensus within-block correlation by feature-wise REML,
and fits a compound-symmetry GLS model. The consensus is reused for all
contrasts from the same fit. The fixed-effects design must leave at least two
residual degrees of freedom for REML correlation estimation. Neither policy is
inferred from metadata shape, and neither policy silently substitutes for the
other.

The experimental protein-aware differential lane is selected only through
`DifferentialAnalysisConfig.protein_aware_model` with method
`protein_covariate_adjusted_moderated_linear_model_v1`. It consumes the current
dataset's `ProteinAwarePreparationResult`, fits the requested phosphosite
condition contrast conditional on the matched measured total-protein covariate,
centres but does not standardize or impute the protein covariate, and keeps
withheld rows visible in the full result index. It is not phosphosite/protein
subtraction, stoichiometry, occupancy, causal decomposition, MSstatsPTM parity,
or MSstatsPTM-style joint PTM/protein inference. Ordinary differential analysis
ignores a protein-aware sidecar when the opt-in config is absent.

Dataset preprocessing KNN imputation is deterministic. PhosPy computes
`nan_euclidean` neighbour distances for `impute_knn` and breaks exact-distance
ties by stable row identity rather than input row order. Reproducibility-marked
unit tests cover repeated output, tie-heavy input, diagnostics, and provenance
for the configured `k`, distance, and row-filtering policy.

Dataset preprocessing also supports the opt-in `impute_group_aware` policy for
aligned, explicitly named sample groups on established log2 input. PhosPy uses
observed missingness patterns to select an imputation model: partially observed
groups with sufficient measured replicates can be routed to KNN imputation. A
group that is completely unobserved while another group for the same
phosphosite is well observed can instead be routed to MinProb under a
left-censored missingness assumption. Unsupported rows are dropped. These
patterns do not let PhosPy determine whether an individual missing value is
truly MAR or MNAR. Seeded reproducibility, routing/mechanism provenance, and the
original observation mask are preserved.

PhosR's `scImpute` is not KNN; it uses within-condition site-specific
imputation for partially observed groups, and PhosR uses a separate paired-tail
strategy for asymmetric missingness. PhosPy's group-aware KNN + MinProb policy
follows the same broad principle of separating missingness patterns, but is not
a numerical reimplementation or parity claim for PhosR `scImpute`/`ptImpute`.

Separately, dataset preprocessing supports one opt-in residualisation method
under the `batch_correction` configuration group: `linear_residualize_batch`.
It is fixed-effect residualisation of batch terms. It preserves condition
effects by design: condition terms are included in the residualisation design.
Batch and condition metadata must be supplied explicitly through
`sample_metadata` and `DatasetBatchCorrectionConfig`. Confounded
batch/condition designs, rank-deficient designs, singleton batches, and designs
without residual degrees of freedom are rejected before correction. This support
is not ComBat, not RUV, not limma `removeBatchEffect` parity, and not
mixed-effects modelling.

### RUV/SPS/RUV-III Batch-Correction Posture

The complete user workflow, quantitative reference-input contract, method
distinction, and `ControlSiteSet` reuse boundary are documented in [SPS
Discovery and RUV-Style Correction](api/sps-ruv.md).

Supported today:

- `linear_residualize_batch`, a limited fixed-effect residualisation method
  under dataset preprocessing.
- Explicit multi-reference SPS discovery through `SpsDiscoveryWorkflow`. It
  requires each reference to carry an established `IntensityScaleState` proving
  condition-relative log2 fold-change meaning, a zero reference/control
  baseline, and the applicable scale and quantitative-meaning evidence, with
  both evidence records bound to that reference matrix's fingerprint. External
  callers establish this state through the supported
  `SpsReferenceDataset.from_condition_relative_log2(...)` assertion boundary.
  Unknown state, absolute abundance, linear scale, unbound or mismatched
  evidence, and missing centring evidence fail before ranking; values are never
  inspected to infer those semantics. The
  caller prepares the references and chooses the biological baseline; discovery
  neither chooses a reference condition nor transforms absolute abundance. It
  aggregates replicates by condition, ranks governed `site_key` rows by the
  maximum absolute condition-level change within each reference, and combines
  available reference ranks into a deterministic Fisher-style consensus.
  Partially missing sites require at least one finite observation in every
  condition they contribute to and at least the configured number of
  independent reference contributions. Cross-count ordering is conservative:
  descending contributing-reference count precedes descending consensus score,
  so absent evidence cannot improve a site's position relative to a site with
  more independent support. The workflow returns typed provenance,
  attrition, and an existing `ControlSiteSet`; it never derives controls
  implicitly from a correction target.
- `SpsRuvBatchCorrectionConfig`, a native SPS/RUV-style preprocessing
  correction lane with separate `sps_ruv_style` and `ruv_iii_style` methods
  that requires caller-supplied controls, protected design
  metadata, explicit control-source audit metadata or field-level
  missing-metadata rationale, explicit missingness policy, unwanted-factor
  count, diagnostics, and provenance. Recognized temporary-imputation
  policy/mechanics labels are `none` and `row_median_temporary`;
  `sps_ruv_style` rejects actual missing values at execution. `ruv_iii_style`
  can use row-median completion internally and restores actual missing positions
  afterward; analysis-ready construction still requires upstream preprocessing
  to provide a complete numeric matrix. Upstream-imputed cells remain tracked through
  observation-mask provenance and are not treated as observed evidence. It
  estimates unwanted factors from eligible control-site residuals after
  protected-design handling.
  Batch terms are resolved for validation and diagnostics, not directly
  residualized as fixed effects by the native correction. For `sps_ruv_style`,
  supplied replicate metadata remains provenance-only. For `ruv_iii_style`, it
  is required and used directly by the numerical estimator, providing
  replicate-aware RUV-III semantics. The public `sps_ruv_style` workflow
  requires a complete correction-stage matrix and rejects actual missing values
  (NaNs) before executor invocation.
- Fixture-scoped external comparison of SPS discovery against pinned PhosR
  `getSPS` and of the complete-input finite-`k` RUV-III kernel against pinned
  `ruv::RUVIII`. The committed synthetic fixtures use explicitly centred
  condition-relative log2 SPS matrices and already selected RUV controls.
  This evidence does not extend to the complete `RUVphospho` workflow, the
  historical `sps_ruv_style` estimator, or missing-value execution.
- `ruv_readiness`, when enabled, as diagnostic/report-only metadata readiness
  reporting.

Not supported today:

- no PhosR-equivalent SPS/RUV-III batch correction.
- no claim of broad native `ruv_iii_style` or `RUVphospho` workflow parity
  beyond the committed complete-input finite-`k` kernel cases.
- no treatment of linear residualisation as equivalent to SPS/RUV/RUV-III
  correction.
- no treatment of linear residualisation as equivalent to PhosR-style RUV/SPS
  correction.
- no treatment of report-only `ruv_readiness` or similar diagnostics as
  correction support.

The first two gaps are deliberately claims about **broad equivalence**, not an
absence of implementation. SPS discovery, `sps_ruv_style`, and
`ruv_iii_style` are implemented; only the external evidence scopes listed
above may be described as parity evidence.

SPS discovery and the native SPS/RUV-style lane are PhosPy implementations.
SPS parity is partial: the pinned synthetic evidence establishes fixture-scoped
agreement for complete-reference SPS ranking/selection, while the explicit
evidence-count-first partial-reference policy and
ambiguous absolute-abundance inputs remain outside the comparison. The same
fixture establishes corrected-matrix parity for the complete-input finite-`k`
RUV-III kernel only; missing-data parity with PhosR is not established. PhosPy
also rejects singleton replicate sets and rejects a requested `k` beyond the
estimable latent rank instead of silently reducing it. Those stricter
input-validation contracts limit the overlapping comparison domain; they are
not numerical parity failures for supported inputs. This evidence does not
establish general PhosR-equivalent SPS/RUV-III workflow behaviour. PhosPy's
discovery contract additionally requires governed condition-relative log2
semantics rather than relying on caller convention.

At dataset-construction boundary, PhosPy uses a protein-scoped analysis-ready
row key (`site_key`) and keeps `display_id` (for example `GENE;SITE;`) as a
human-readable label. `site_key` is required to be unique, while `display_id`
may repeat once `site_key` is the row identity. Direct analysis-ready datasets
must use `site_key` indexes and include auditable protein context metadata
(`organism`, `protein_namespace`, `protein_identifier`, and `site`); they must
not silently fall back to display-site identity. Builder input may accept legacy
display-indexed shape only when enough protein context exists to derive
`site_key`. Workflows operate on `site_key`, and site-level outputs that
materialize row identity include both `site_key` and `display_id`. `display_id`
is a human-readable label and may repeat. Rows that resolve to the same
`site_key` are a scientific ambiguity; the default duplicate-site policy fails,
and non-error policies are deliberate preprocessing choices that change which
evidence enters the analysis-ready dataset. Differential result tables and
direct public `DifferentialAnalysisResult` construction require encoded
protein-scoped `site_key` indexes plus explicit `site_key`, `display_id`,
`organism`, `protein_namespace`, `protein_identifier`, `gene_symbol`, and `site`
columns. Workflow-created differential results preserve that required protein
context and optional protein metadata such as `protein_id` when present.
Validation fails rather than repairing display-indexed, display-keyed,
arbitrary-keyed, or stat-only public result tables. Kinase references may use
display IDs only through the explicit
reference-to-dataset mapping layer; references remain reference/display
identifiers. Analysis-ready datasets may carry
`site_metadata.protein_group_id` as optional metadata, and it may be absent or
incomplete at the base dataset boundary. Signalome requires complete
`site_metadata.protein_group_id` values as algorithm-specific protein grouping
metadata for protein-level module and protein-site context summaries; legacy
`site_metadata.protein_id` is accepted only as a migration alias. The grouping
field is not core protein identity, is not the dataset row identity, and is not
encoded in `site_key`. See
[ADR-0024: Protein-Scoped Phosphosite Row Identity](adr/adr_0024_protein_scoped_phosphosite_row_identity.md).

### Differential Parity Envelope (Current Release)

Current differential analysis is not full PhosR or limma parity. Supported
designs are limited to tested design and contrast envelopes; broader limma or
PhosR behavior must not be inferred unless explicit parity tests and public docs
name that behavior.

`DifferentialAnalysisWorkflow` parity claims are currently scoped to:

- two-condition unpaired designs with biological-replicate rows
- simple condition-vs-condition contrasts with one `+1` and one `-1` term
- empirical-Bayes modes: `method="standard"` and `method="robust"` with
  optional `trend=True`
- Benjamini-Hochberg multiple-testing adjustment (`adj.P.Val`)
- one large-feature synthetic R/limma trend fixture with 1,600 features and
  unbalanced 5/7 condition groups, which exercises the PhosPy trend branch used
  above 1,024 features

Validated PhosPy fixed-effect support additionally includes execution for:

- explicit batch-as-fixed-effect covariates
- declared categorical fixed-effect covariates
- declared continuous fixed-effect covariates
- explicit `paired_design_policy="fixed_block"` designs where every block has
  complete coverage for each requested condition contrast
- explicit `paired_design_policy="duplicate_correlation"` designs with complete
  block identities, at least one repeated block, a full-rank non-block
  fixed-effects design with more than two residual degrees of freedom,
  feature-wise REML consensus-correlation estimation, and compound-symmetry GLS
  fitting
- rank and contrast-estimability validation before execution
- release-gated adverse-design regression contracts for unbalanced groups,
  continuous covariates, near-rank-deficient estimable designs,
  non-estimable contrasts rejected before numerical fitting, very small
  positive residual degrees of freedom, and the >1,024-feature trend branch

These fixed-effect covariate models are support for ordinary fixed terms in the
linear design. They are not batch-correction methods or mixed-effects
modelling.
Fixed-effect covariates are not full batch correction, and fixed-effect batch
terms are not substitutes for full batch correction or mixed-effect modelling.

Fixed-block paired designs are supported only when the caller explicitly sets
`paired_design_policy="fixed_block"` and supplies `SampleDesignRecord.block_id`
for every analysed sample. The block terms are ordinary fixed effects in the
design matrix; block terms are fixed effects, not random effects. This is not
`duplicate_correlation`, not mixed-effects modelling, and not random subject
modelling; no mixed effects are fitted. For
every requested condition contrast, every block must contain both numerator and
denominator conditions.
Incomplete or partially covered blocks are rejected before execution; PhosPy
does not drop those blocks or samples to make the design fit. Simple unpaired
workflows keep the default `paired_design_policy="reject"` behavior and are not
changed by fixed-block support.

Duplicate-correlation paired designs are supported only when the caller
explicitly sets `paired_design_policy="duplicate_correlation"` and supplies
`SampleDesignRecord.block_id` for every analysed sample. At least one block must
contain repeated observations. The fitted fixed-effects design includes
condition terms and supported fixed covariates, but never block dummy columns.
The workflow estimates one feature-wise REML consensus correlation using a 15%
trimmed mean on the Fisher-transformed scale, then fits a GLS model with a
compound-symmetry covariance structure. The returned public result type and
tables are the standard differential result objects. Provenance records the
requested and normalised policy, matrix/design/block fingerprints,
block-structure counts, consensus-correlation counts and failures, convergence
and boundary summaries, imputation participation, and GLS fit status.

Explicitly unsupported in this release:

- mixed-effect differential modelling

Contract difference vs limma/PhosR surface:

- analysis-ready inputs must be complete at boundary; missing values are
  rejected before differential execution instead of being handled inside
  differential model fitting.
- differential execution validates generated `P.Value` values are finite and
  within `[0, 1]` before Benjamini-Hochberg adjustment.
- upstream-imputed analysis-ready inputs are rejected by default. The explicit
  `withhold_imputed_features` policy can withhold rows above
  `imputed_value_max_fraction` or with insufficient originally observed samples
  in contrast conditions. Withheld rows are excluded from model fitting and
  Benjamini-Hochberg adjustment, and receive missing test statistics.

Bundled runtime references in the current release are rat-only. Human and mouse
analysis can be run by passing an explicit `ReferenceBundle` in Python. No
packaged human or mouse reference lane is committed in this release because no
approved redistributable source bundle with complete license and provenance
metadata is included. The packaged rat `l6_native` lane now has a
hash-verifiable reference manifest covering the logical bundle and all packaged
files. That manifest records a PhosR 1.20.0-derived lineage and typed
exact-file upstream-package license evidence for this exact PhosPy-packaged
snapshot. The
approval does not generalize to other upstream databases, future PhosR versions,
future PhosPy bundles, or arbitrary external datasets. Bundled release
eligibility is governed by `redistribution_status`, not by broad source-name
assumptions. The release checks reject bundled manifests that are missing
required metadata, omit packaged files, fail file hash verification, omit
typed exact-file redistribution evidence, or declare a
non-release-eligible status. Unresolved bundled references block release.
External-only references must remain caller-supplied and must not be shipped as
bundled data. Codex agents and human developers must not mark references
`approved` without verified evidence in the manifest for the exact files being
packaged.

## Roadmap Visibility and Guardrails

[ADR-0025: Competitive Phosphoproteomics Workflow Coverage Roadmap](adr/adr_0025_competitive_phosphoproteomics_workflow_coverage.md)
records intended future direction for references, kinase inference, importers,
richer differential designs, enrichment, visualisation, and possible CLI
support.

Roadmap entries are not current feature claims. A roadmap item becomes supported
only when executable implementation, public contracts, documentation, and tests
exist, and this page is updated to the correct scope category.

| Roadmap area | Current status | Direction, not current support |
| --- | --- | --- |
| References | Bundled runtime references are rat-only. The only approved packaged runtime reference is the exact rat `l6_native` snapshot with a hash-verifiable manifest and typed exact-file upstream PhosR 1.20.0 license evidence. Human and mouse workflows require an explicit caller-supplied `ReferenceBundle`. | Broader reference handling should use explicit provenance, compatibility checks, external bundle validation, and file-level hashes. New bundled data requires verified typed redistribution evidence, provenance, docs, and tests before `_BUNDLED_DEFAULTS` is updated. Packaged manifests with `unresolved` or `external_only` redistribution status block release. File hashes alone do not establish redistribution approval. |
| Kinase inference | Kinase scoring/prediction and three explicit activity methods are executable. Scores are relative support or substrate-set summaries, not calibrated causal inference. | Additional kinase inference or activity methods should be added one method at a time with stable scientific policy records and method-specific validation. |
| Importers | PhosPy supports analysis-ready tables, generic table I/O contracts, generic column-mapped phosphosite import, MaxQuant phosphosite import, and FragPipe/Philosopher/PTMProphet phosphosite import. These are input-preparation adapters that feed dataset-builder validation. They are not broad support for all vendor, search-engine, upstream statistical outputs, Spectronaut, or DIA-NN. | Additional semantic importers should produce typed tables or requests that still pass builder and workflow validation; they must not bypass site identity or provenance contracts. Spectronaut and DIA-NN remain future/demand-driven candidates, not current support. |
| Richer differential designs | Current parity-protected differential lanes include two-condition unpaired simple contrasts and explicit duplicate-correlation paired designs. Fixed-effect batch, categorical covariate, continuous covariate, and explicit complete fixed-block terms are executable as ordinary fixed covariates with completeness, rank, and estimability validation. `duplicate_correlation` is executable as a distinct compound-symmetry GLS model using one REML-estimated consensus correlation. Mixed-effect modelling and broader random-effect designs are not executable in this release. | Additional richer designs require explicit design/result contracts, provenance, validation, and parity or method-specific evidence before any support claim. |
| Batch correction | Current executable preprocessing support includes `linear_residualize_batch` fixed-effect residualisation and native SPS/RUV-style correction through `SpsRuvBatchCorrectionConfig`; `ruv_readiness` remains diagnostic/report-only metadata readiness reporting. PhosR-equivalent SPS/RUV-III batch correction is not supported today. | Additional batch-correction methods require explicit control-site, design, imputation, diagnostics, provenance, downstream eligibility, validation, and test contracts. |
| Enrichment | Native support is offline ORA over caller-supplied gene-set or PTM-set collections with explicit identifier semantics and background. No online resource access is bundled or executed. | Additional enrichment methods or curated resource integrations require explicit data provenance, redistribution approval where relevant, identifier semantics, validation, docs, and tests before support is claimed. |
| Visualisation | Core PhosPy has no first-class visualisation workflow/API. | Visualisation should consume validated result objects and must not become a hidden analysis engine or source of scientific truth. |
| CLI workflow support | Scientific workflow execution through a CLI is not currently supported; the Python API is the supported interface. | Any future CLI must be a thin wrapper over Python API requests/workflows and satisfy ADR-0022 reintroduction criteria before support is claimed. |

## Scope Categories

Every scientific scope claim in public docs must map to one category:

| Category | Meaning |
| --- | --- |
| `parity-gated` | Executable lane with active fixture-backed parity checks in release checks |
| `validated PhosPy implementation` | Executable lane validated by PhosPy contract/unit/integration tests; not a PhosR-equivalence claim by itself |
| `experimental` | Executable but intentionally provisional/approximate behavior with explicit caveats |
| `open gap` | Not currently executable in the supported public workflow lane |
| `deliberate scope difference` | Intentionally different from PhosR surface or intentionally narrowed contract |
| `not planned` | Intentionally outside supported scope |

## Scientific Validation Evidence Matrix

This matrix separates implementation regression confidence from independent
scientific validity and scale evidence. Evidence categories are strict:

- `regression`: PhosPy-owned expected values or structural contracts that catch
  implementation drift. These are not external parity.
- `parity`: comparison against an independently executed external
  implementation or fixture source whose semantics genuinely match the PhosPy
  output being compared.
- `synthetic validation`: closed-form or planted known-truth scenarios generated
  independently of the exact production code path being validated.
- `empirical validation`: comparison to independent real-world empirical
  evidence. No current row claims empirical validation unless this column names
  the external dataset/source and comparison result.
- `benchmark_evidence`: dated machine-specific runtime, memory, environment,
  and fingerprint evidence for an executed workload. This is operational scale
  evidence only, not scientific validation, external parity, or a portable
  performance guarantee.

PhosPy-generated expected outputs must not be relabelled as external parity.
Synthetic known-truth fixtures are not empirical evidence. Fixture thresholds
are validation gates, not tuning targets; implementation parameters must not be
silently optimized against these fixtures.

| Method | Estimand | Expected inputs | Known truth or external reference | Comparison method and threshold | Sensitivity analysis | Fixture provenance and evidence category | Supported interpretation |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Differential analysis | Contrast-level site log-fold change, moderated statistics, p-values, adjusted p-values, tested/withheld row status, and optional depth-aware prior/posterior variance moderation | Analysis-ready complete site matrix; explicit `ExperimentalDesign`; explicit `Contrast`; empirical-Bayes config; optional feature-level `site_metadata["quantification_depth"]` with declared depth kind | R/limma fixtures for the documented two-condition and large-trend lanes; R/DEqMS `spectraCounteBayes` fixture for count-aware depth moderation; PhosPy-owned adverse-design fixtures for unsupported/edge designs | Exact/tolerance checks for OLS coefficients where equivalent; documented drift envelopes for moderated trend quantities; explicit row-status checks for withheld rows; DEqMS depth fixture compares prior variance, prior degrees of freedom, posterior variance, moderated t, raw p-value, and adjusted p-value with explicit correlation, log-difference, and absolute-difference thresholds | Large-feature trend branch, lower- and higher-depth sites, an otherwise identical low/high-depth pair, unbalanced condition groups, fixed covariates, fixed-block completeness, non-estimable contrasts, imputation-withheld rows | R/limma and R/DEqMS manifests under `tests/fixtures/rewrite_parity/differential_*` are `parity`; adverse-design fixtures/tests are `regression`; no empirical validation claimed | Fixture-scoped limma parity for named envelopes; depth-aware moderation is validated as quantification-depth-aware empirical Bayes moderation inspired by DEqMS, not exact DEqMS-compatible numerical equivalence; broader differential designs are validated PhosPy contracts or open gaps only |
| Protein-aware differential analysis | Condition-level phosphosite log-fold change conditional on the matched measured total-protein abundance covariate | Analysis-ready established-log2 phosphosite matrix; established-log2 total-protein matrix; dataset-owned `ProteinAwarePreparationResult`; explicit `ExperimentalDesign`; explicit `Contrast`; `protein_covariate_adjusted_moderated_linear_model_v1` opt-in | Independent linear-algebra oracle and synthetic scenarios in the protein-aware differential science tests; no external MSstatsPTM or limma protein-aware parity fixture | Grouped augmented-design coefficient, residual-variance, moderation-family, multiple-testing-family, full-index status, and provenance/fingerprint assertions | Multiple protein-row groups, sample subset/reorder, fixed covariates, fixed-block terms, missing sidecar rejection, duplicate-correlation rejection, technical-aggregation rejection, covariate zero-variance and non-finite withholding | `tests/integration/workflows/differential/test_protein_aware_scientific_validation.py` is `synthetic_validation`; unit and integration protein-aware differential tests are `regression`; no external parity or empirical validation claimed | Experimental PhosPy estimator only. The reported condition effect is conditional on measured matched total protein; it is not stoichiometry, occupancy, causal decomposition, MSstatsPTM parity, or MSstatsPTM-style joint PTM/protein inference |
| Native SPS/RUV-style correction | Corrected site matrix after protected-design handling and unwanted-factor removal from eligible controls | Complete correction-stage matrix; caller-supplied control `site_key` annotations; batch metadata; protected condition metadata; explicit missingness policy; `n_unwanted_factors` | Closed-form planted unwanted factor and protected signal in `tests/fixtures/release_validation_regression/sps_ruv_planted_unwanted_factor/` | Absolute correlation between planted and estimated unwanted factor >= 0.999; corrected control-row span <= 1e-10; protected `B_minus_A` effect preserved within 1e-10 | Control-count/factor-count feasibility, protected-signal retention, observation-mask handling, rejected replicate metadata, invalid temporary-imputation labels | `synthetic_validation` for planted factor/signal recovery; existing executor/workflow tests are `regression`; no PhosR SPS/RUV-III parity or empirical validation claimed | Native PhosPy SPS/RUV-style correction can recover a planted nuisance factor while retaining a protected synthetic condition effect; this does not establish PhosR-equivalent RUV-III or broad batch-effect validity |
| SPS discovery and finite-`k` RUV-III external comparison | SPS per-reference stability, consensus ranking/top-N selection, and RUV-III corrected matrices/diagnostics | Three synthetic reference datasets explicitly prepared as baseline-centred condition-relative log2 matrices; replicated conditions; 210 shared sites; complete RUV matrix; four already selected negative controls; four replicate sets; `k=0,1,2` | Pinned R 4.5.2, PhosR 1.13.1 commit `1be74902b775833c64f5833e70538eaf843cf6a5`, and `ruv` 0.9.7.1 outputs under `tests/fixtures/rewrite_parity/phosr_ruv/` | SPS scalar intermediates within `1e-12`, exact top-N outside external tie groups, RUV corrected matrices at `atol=1e-10`/`rtol=1e-12`, diagnostics within `1e-10` | Different SPS input row orders, stable/strongly changing sites, tie group, requested top-N, RUV `k` values, two unwanted factors, retained biological effects, sample-order permutation | Manifest-governed `parity`; deterministic synthetic inputs; no external biological dataset; expected outputs serialized from pinned R packages; no empirical validation | Fixture-scoped external agreement only. Partial-reference SPS contributions, ambiguous absolute-abundance inputs, missing-value RUV execution, native `sps_ruv_style`, and the full PhosR `RUVphospho` workflow remain outside the claim |
| Peptide-to-site aggregation | Site-level sample abundance after peptide evidence allocation before differential modelling | Peptide evidence rows, sample intensity columns, explicit site mapping or site strings, multi-site policy, localisation confidence when supplied | Raw synthetic peptide-evidence fixtures, explicit mappings, declared known truth, and independently generated expected estimator output in `tests/fixtures/release_validation_regression/peptide_site_bias_regimes/`; deterministic resolver fixtures in `evidence_resolution/` | Raw fixtures are executed through `PeptideEvidenceDatasetResolver`; production output must match the independent expected site-estimate matrix within `1e-12`; signed and absolute bias against declared known truth is reported by regime; precomputed bias summary remains fixture-integrity/reporting evidence only | Duplicate concordant control, duplicate discordance, equal ambiguous splitting, unequal explicit fractions, missing value in one sample, entirely missing peptide observation, localisation-error signal transfer, row-order invariance, sequence conflicts | Peptide bias fixtures are production-path `synthetic_validation`; resolver expected outputs in `evidence_resolution/` are PhosPy-owned `regression`; no external parity or empirical validation claimed | The tested estimator is linear peptide-abundance fractional allocation followed by finite-value arithmetic mean per site/sample under explicit mapping weights; the supported sample-intensity route is auditable and adverse-regime bias is quantified; post-hoc peptide differential estimate combination remains withdrawn |
| Kinase scoring and prediction | Relative site-by-kinase support scores, ranking support, and prediction tables | Analysis-ready dataset, compatible reference bundle, substrate map, sequence context when required, scoring/prediction config | R/PhosR-style L6/public workflow parity lanes where semantics match; PhosPy sparse-support fixtures for edge behavior | Fixture-specific numeric tolerances for parity lanes; support-floor, sparse-overlap, leave-one-out, localisation-attrition, and production-threshold assertions for regression lanes | Substrate minima, sparse overlap, motif/profile support availability, leave-one-out policy, localisation attrition, adaptive replay seeds | L6/public workflow fixtures are `parity` only for named outputs; sparse-support fixtures are `regression`; no causal or empirical validation claimed | Scores are relative within-run support/ranking summaries, not calibrated probabilities or causal kinase-substrate proof |
| Kinase activity methods | Kinase-by-profile activity-like score, KSEA z-score, optional p/q values when membership is independent, ssGSEA rank-walk enrichment score | Effect or abundance matrix with typed activity semantics; kinase-substrate membership; membership provenance; method config | Closed-form known-membership synthetic fixture in `tests/fixtures/release_validation_regression/kinase_activity_known_membership/`; activity parity fixtures where available | Known positive/negative membership must recover expected score direction; sparse membership must be insufficient at the declared substrate floor; coverage-sensitive kinase must change status when `min_substrates` increases | Substrate coverage, independent vs adaptive membership, permutation count, tie-block handling, p/q eligibility | Known-membership fixture is `synthetic_validation`; activity parity lanes are `parity` only for fixture-matched outputs; default adaptive membership is descriptive/regression-validated | Activity outputs are substrate-set summaries. Ordinary KSEA p/q values are allowed only with independent membership provenance; no causal kinase activation claim is made |
| Signalome module selection and network summaries | Score-derived module count, site-cluster assignments, protein module summaries, and descriptive kinase association edges | Downstream score matrix; site-to-protein grouping metadata for workflow outputs; signalome config and scale guards | Planted two-module synthetic fixture in `tests/fixtures/release_validation_regression/signalome_planted_modules/`; public workflow and backend parity fixtures for named outputs | Pairwise coassignment accuracy must equal 1.0 for planted modules; perturbation coassignment stability must equal 1.0; network edges require paired finite observation floor | Seeded perturbation stability, threshold-grid sensitivity, all-missing dimension dropping, partial missing median imputation, small-observation network rejection | Planted modules are `synthetic_validation`; public workflow/backend fixtures are fixture-scoped `parity`; safety fixtures are `regression`; no empirical validation claimed | Signalome outputs are descriptive score-derived summaries and stability diagnostics, not causal modules, directionality, or experimentally validated signalling relationships |
| Importer edge cases | `PhosphositeImportResult` candidate matrices, metadata, peptide evidence, diagnostics, warnings, and dataset-builder request conversion | Targeted MaxQuant and FragPipe/PTMProphet fixture tables plus generic mapped-table inputs | Checked-in importer fixture bytes and expected diagnostics under `tests/fixtures/maxquant/`, `tests/fixtures/fragpipe/`, and `tests/fixtures/release_validation_regression/importer_edge_cases/` | Exact shape/column/diagnostic/warning checks; manifest hash checks for referenced fixture bytes | Contaminant/reverse/decoy handling, case-sensitive MaxQuant prefixes on the carried accession before identity validation, raw/LFQ ambiguity, MaxQuant multiplicity exclusion and summed/label ambiguity, scalar and aligned group identities, blank gene counts, exact-accession FASTA gene label selection and unconfirmed counts, multiple windows, caller-shaped multi-site peptides, ambiguous localisation, protein-vs-peptide position parsing, required-position rejection | Importer fixture index is `regression`; no broad vendor parity, Spectronaut/DIA-NN support, upstream statistical-result import, or empirical validation claimed | An unconfirmed MaxQuant label may belong to another member of the protein group and is used in `display_id`. Importers prepare candidates for dataset building |
| Release-scale builder and differential workflow | Operational scale evidence for public builder, preprocessing, provenance/fingerprinting, and one differential contrast over 50,000 sites x 48 samples | Deterministic generated 50,000 x 48 workload with site/sample metadata, log2 transform, median centering, row-median imputation, and one two-condition contrast | No external scientific reference; benchmark output fingerprints and invariants from the same run | Benchmark report schema requires Python, dependency, machine, runtime, peak-memory, metrics, scientific summary, output fingerprints, and source provenance; workflow invariants must pass before report write | Machine-dependent local runtime/RSS; deterministic output fingerprints; preprocessing-stage sequence and result dimensions | The retained report [release-scale-builder-differential-2026-08-12.json](https://github.com/falconsmilie/phospy/blob/main/benchmarks/evidence/release-scale-builder-differential-2026-08-12.json) is `benchmark_evidence` only; it is generated by explicit `benchmarks/measure_release_scale_builder_differential.py --report-path benchmarks/evidence/<dated-file>.json` invocation and the workload is excluded from CI, release gates, scheduled jobs, and per-commit checks | Production-scale feasibility evidence for one local environment, not a portable runtime guarantee, scientific validation, or scientific parity |

## Scientific Scope Matrix (Single Source of Truth)

<!-- Documentation smoke-test marker: ## Scientific Scope Matrix (Single Source Of Truth) -->

This matrix is the maintained user-facing scope source for PhosPy. Parity is
feature-specific and evidence-scoped. Full PhosR package equivalence is not
claimed.

| Area | Scope category | Current executable support | Evidence and release checks | Limits and non-claims |
| --- | --- | --- | --- | --- |
| Differential analysis | `parity-gated` | `DifferentialAnalysisWorkflow` for two-condition unpaired simple contrasts with empirical-Bayes `standard`/`robust` and optional `trend` over mean intensity or declared quantification depth; fixed-effect batch, categorical covariate, continuous covariate, complete fixed-block terms, and explicit duplicate-correlation paired designs are executable. `duplicate_correlation` estimates one REML consensus correlation and fits compound-symmetry GLS. Upstream-imputed datasets remain rejected by default; `imputed_value_policy="withhold_imputed_features"` is an explicit validated PhosPy policy when imputation observation metadata is present. | `tests/parity/test_differential_analysis_parity.py`, `tests/parity/test_differential_limma_parity.py`, `tests/parity/test_differential_limma_trend_large.py`, `tests/parity/test_differential_deqms_depth_parity.py`, `tests/fixtures/rewrite_parity/differential_duplicate_correlation/`, `tests/fixtures/rewrite_parity/differential_deqms_depth/`, `tests/release/test_differential_adverse_design_contracts.py`, plus unit/integration design, fixed-effect provenance, result-contract tests, and `tests/unit/test_differential_imputation_policy.py` | Limma parity is fixture-scoped, including the 1,600-feature trend fixture and duplicate-correlation fixtures. The DEqMS depth fixture validates count-aware shrinkage behavior for lower- and higher-depth sites and an otherwise identical low/high-depth pair, but PhosPy keeps its existing trend smoother; describe the feature as quantification-depth-aware empirical Bayes moderation inspired by DEqMS, not exact DEqMS-compatible numerical equivalence. Adverse fixed-effect/design cases without external expected values are PhosPy regression contracts, not parity. Fixed-effect batch terms are not batch correction. Fixed-block terms require complete within-block contrast coverage and full-rank/estimable designs. `duplicate_correlation` is one consensus compound-symmetry correlation, not feature-specific random effects. Mixed-effect, random-slope, multi-random-effect, and random subject-effect designs are rejected in this release. Missing values are rejected at analysis-ready boundary before model fitting. Imputed cells are not treated as fully observed by default. `withhold_imputed_features` withholds high-imputation or insufficient-observation rows, reports status, and excludes withheld rows from model fitting and the Benjamini-Hochberg denominator. It is not observed-only fitting. |
| Protein-aware differential analysis: `protein_covariate_adjusted_moderated_linear_model_v1` | `experimental` | Opt-in `DifferentialAnalysisWorkflow` lane selected by `DifferentialAnalysisConfig.protein_aware_model`. The workflow consumes only the current dataset's `ProteinAwarePreparationResult`, fits `y_s = X beta_s + z_p(s) gamma_s + error` by total-protein-row groups, centres the matched protein covariate without standardizing or imputing it, and returns ordinary `DifferentialAnalysisResult` tables with typed full-index attrition, protein-aware diagnostics, caveats, and provenance. The ordinary default is unchanged when the option is absent. | `tests/unit/test_differential_protein_aware_contracts.py`, `tests/unit/test_differential_protein_aware_result_assembly.py`, `tests/integration/test_differential_protein_aware_workflow.py`, and `tests/integration/workflows/differential/test_protein_aware_scientific_validation.py` | Experimental PhosPy estimator only. The condition `logFC` is conditional on measured matched total-protein abundance. It is not phosphosite/protein subtraction, stoichiometry, occupancy, causal separation, MSstatsPTM parity, or MSstatsPTM-style joint PTM/protein inference. `duplicate_correlation`, actual technical-replicate aggregation, mixed effects, protein normalization, protein imputation, and ordinary-lane fallback are unsupported. |
| Peptide-to-site differential evidence | `validated PhosPy implementation` for the sample-intensity route; `withdrawn` for post-hoc estimate combination | Preferred lane resolves peptide evidence at sample-intensity level before differential model fitting during dataset building before `DifferentialAnalysisWorkflow`. The former post-hoc peptide differential estimate-combination facade is withdrawn from public support and its compatibility shell fails closed before calculation. | `tests/unit/test_peptide_to_site_aggregation.py`, dataset peptide-evidence resolution tests, production-path synthetic known-truth fixture tests in `tests/release/test_scientific_validation_fixtures.py`, public export tests, documentation scope tests, installed wheel/sdist boundary probes, and deterministic provenance tests. | The production-path synthetic fixture validates the declared linear fractional-allocation/arithmetic-mean estimator against synthetic known truth only; it is not external parity, empirical validation, biological ground truth, or a claim that the estimator is universally optimal. The withdrawn post-hoc lane is not supported, not fail-open, and not a substitute for sample-level peptide evidence resolution followed by the core differential model. Future public support requires executable mapping semantics, a coherent combined estimand, an inferential result, dependence handling for same-experiment peptide estimates, multiple-testing semantics, provenance semantics, docs, and tests. Mapping policies such as equal splitting or exclusion must not silently execute as ordinary evidence. |
| Kinase scoring | `parity-gated` | `KinaseWorkflow` default `scoring_mode="phosr_rank_weighted"` PhosR-inspired profile/motif scoring and rank-weighted fusion implemented by PhosPy | `tests/parity/test_kinase_workflow_parity.py`, `tests/parity/test_prediction_science_parity.py`, `tests/parity/test_l6_prediction_parity.py`, and sparse-support regression contracts in `tests/release/test_kinase_sparse_support_regression_fixtures.py` | Relative support scoring only; not calibrated causal inference. The mode is not an exact PhosR implementation and is not intended to provide numerical parity with PhosR. Sparse-support, leave-one-out, localisation attrition, production-threshold, and ssGSEA-permutation cases are PhosPy regression/science contracts unless an external expected output is documented. Kinase Library scoring is not the default parity lane. |
| Kinase Library motif scoring | `validated PhosPy implementation` | Pure science-layer `KinaseLibraryMotifScorer` / `score_kinase_library_motifs`, plus opt-in `KinaseWorkflow` modes `kinase_library_contextual_motif`, `kinase_library_motif_only`, and `combined_profile_motif` for supplied Kinase Library-style resources | `tests/unit/test_kinase_library_motif_scoring.py`, `tests/unit/test_kinase_library_workflow_requirements.py`, `tests/unit/test_kinase_library_motif_scoring_science.py`, `tests/integration/test_kinase_library_workflow_scoring.py` | Contextual workflow mode still requires resolved `ReferenceBundle` context with `kinase_substrate_map` overlap, eligible kinases at `min_substrates`, and resolved site sequences. It also requires an explicit compatible local `KinaseLibraryResource`. Missing matching residue-class lanes fail validation; they do not fall back to PhosR-inspired motif scoring. Workflow motif scores are normalized to unit interval per kinase matrix for within-run ranking support; raw science-layer motif scores preserve provider scale. Scores are not probabilities. Ser/Thr and Tyr matrix lanes are not interchangeable. No official Kinase Library parity claim is made. |
| Kinase prediction | `parity-gated` | Deterministic and adaptive kinase prediction in `KinaseWorkflow` | `tests/parity/test_public_predmat_parity.py`, `tests/parity/test_l6_prediction_parity.py`, `tests/parity/test_adaptive_prediction_parity.py`, `tests/parity/test_adaptive_replay_parity.py` | Prediction scores are ranking support, not probabilities. |
| Kinase activity scoring | `validated PhosPy implementation` | Supported exploratory activity score methods: `simplified_weighted_substrate_activity_v1`, `ksea_zscore_activity_v1`, and `ssgsea_substrate_enrichment_activity_v1` | Unit activity tests (`tests/unit/test_activity_science.py`), workflow activity tests (`tests/integration/workflows/kinase/test_activity_ssgsea.py`), and parity activity gate (`tests/parity/test_activity_stage_parity.py`) | Scores depend on substrate coverage and reference evidence; sparse support weakens interpretation. KSEA-style ordinary p/q values are emitted only when typed substrate-membership provenance is independent of the tested matrix; adaptive profile-derived membership is descriptive z-score output only. KSEA-style activity scores are not a claim of full PhosR kinase activity equivalence. ssGSEA-style activity-like scores are a PhosPy rank-walk implementation and are not a PTM-SEA parity claim. Causal kinase activity claims require external validation. |
| Signalome analysis | `parity-gated` | `SignalomeWorkflow` module assignment, network outputs, and protein-site context | `tests/parity/test_signalome_workflow_parity.py`, `tests/parity/test_signalome_clustering_backend_parity.py`, and safety regression contracts in `tests/release/test_signalome_safety_regression_fixtures.py` | Derived summaries, not causal proof. Requires explicit signalome protein grouping metadata in `site_metadata.protein_group_id`; legacy `site_metadata.protein_id` is a migration alias. Small-sample network thresholds, missing-dimension handling, clustering invariance, and historical threshold-2 reconstruction are PhosPy regression/golden-style contracts, not external signalome parity. |
| Signalome sampled candidate scoring policy | `experimental` | `SignalomeConfig.sampled_candidate_scoring()` approximates candidate module-count scoring | Parity/contract coverage through signalome parity tests and workflow contract checks | Approximation applies to candidate scoring only; tree generation remains exact-policy governed. |
| Sequence context | `parity-gated` | `site_sequence` is required as analysis-ready sequence evidence, kinase/signalome validators separately enforce workflow-specific centered sequence-context readiness before sequence-aware scoring/prediction, and peptide evidence can be resolved into site-level rows under explicit multi-site policies. | `tests/parity/test_l6_prediction_parity.py`, `tests/parity/test_prediction_science_parity.py`, and peptide/site regression contracts in `tests/release/test_evidence_resolution_regression_fixtures.py` | Base dataset validation is plausibility-level and does not make every `site_sequence` motif-ready. Kinase Library-style motif scoring requires the exact centered window from the selected `KinaseLibraryResource`, with known source and compatible residue lane. Equal/unequal multi-site splitting, many-peptide-to-one-site resolution, sequence conflict rejection, mixed valid/invalid sequence contexts, and row-order invariance are PhosPy contract fixtures, not external parity. |
| Localisation handling | `validated PhosPy implementation` | Localisation confidence validation and fail-fast threshold policies are supported | `tests/unit/test_localisation_policy_preprocessing.py`, `tests/unit/test_validator_boundaries.py` | No full localisation-filter workflow parity claim in this release. |
| Phosphosite importers | `validated PhosPy implementation` | Generic `MappedPhosphositeTableImporter`, `MaxQuantPhosphositeImporter`, and `FragPipePTMProphetImporter` translate upstream phosphosite tables into `PhosphositeImportResult` candidates and dataset-builder requests. MaxQuant site-table fixtures exercise scalar and group-list identity, flag and prefix-derived removal counts, gene label selection from the carried accession's FASTA header, and the site-level handoff into `display_id` | `tests/unit/test_maxquant_phosphosite_importer.py`, `tests/unit/test_fragpipe_ptmprophet_importer.py`, `tests/integration/test_maxquant_importer_dataset_integration.py`, `tests/integration/test_public_maxquant_site_table.py`, `tests/integration/test_fragpipe_importer_dataset_integration.py` | An unconfirmed MaxQuant label may belong to another member of the protein group. Importers do not construct analysis-ready datasets, infer sample groups, infer contrasts, infer batches or blocks, infer differential design, or bypass builder validation. Targeted MaxQuant and FragPipe/PTMProphet adapters are not broad vendor/search-engine parity, Spectronaut/DIA-NN support, or upstream statistical result import. Generic mapped import of a caller-mapped compatible table is not a dedicated Spectronaut or DIA-NN importer. |
| Missing values | `parity-gated` | Missing-data policy execution in preprocessing and downstream score preconditioning | `tests/parity/test_preprocessing_science_parity.py`, unit missing-data tests | Policy choice changes retained rows and downstream behavior. |
| Imputation | `validated PhosPy implementation` | Supported preprocessing policies include `row_median`, `minprob`, `knn`; imputed datasets expose typed per-feature observation metadata (`imputed_cell_count`, `observed_cell_count`, `imputed_fraction`) and an aligned defensive observed-cell mask export. Differential analysis can consume that metadata only through explicit `imputed_value_policy="withhold_imputed_features"`. | Unit preprocessing/scientific invariant tests plus `tests/unit/test_differential_imputation_policy.py` | Policy-dependent behavior; not blanket PhosR-equivalent imputation. Differential analysis still rejects upstream-imputed datasets by default. The withhold policy reports deterministic row statuses and excludes withheld rows from testing; it does not implement observed-only fitting. |
| Normalisation | `parity-gated` | Supported methods: `none`, `median_center`, `quantile` with stage-order provenance | `tests/parity/test_preprocessing_science_parity.py`, unit preprocessing tests | Method-specific claims only; no blanket normalisation equivalence claim. |
| Total-protein subtraction: `subtract_log_total` | `validated PhosPy implementation` | Dataset preprocessing can subtract matched log-scale total-protein abundance from log-scale phosphosite abundance (`log2_phospho - log2_total`) | Unit total-protein correction tests and dataset integration tests | Direct transformation only. Requires total-protein input and compatible log2 preprocessing. Not protein-aware modelling, not normalisation, not joint PTM/protein inference, and not MSstatsPTM equivalence. |
| Protein-aware preparation | `validated PhosPy implementation` | `DatasetProteinAwarePreparationConfig(policy="prepare_model_inputs")` builds `ProteinAwarePreparationResult` and `ProteinAwarePreparationReport` with matched phosphosite/protein pairs, sample-aligned protein covariates, eligibility rows, mapping diagnostics, sample-alignment diagnostics, transformation-state diagnostics, and explicit limitations | Unit protein-aware preparation/mapping/sample-alignment tests and dataset integration diagnostics tests | Preparation-only model-input preparation. Does not modify phosphosite values, subtract total protein, normalise intensities, run joint PTM/protein modelling by itself, or claim MSstatsPTM-style inference or equivalence. The experimental protein-aware differential estimator consumes this sidecar only when explicitly selected; the ordinary differential lane ignores it. |
| Batch correction: `linear_residualize_batch` | `validated PhosPy implementation` | Dataset preprocessing supports opt-in `linear_residualize_batch` fixed-effect residualisation with explicit batch/condition metadata, condition-preserving design, design adequacy validation, and typed reports | Unit batch-correction engine, metadata, validation, and report tests; dataset integration tests for no-op, applied correction, invalid metadata/designs, and downstream differential consumption | This is the limited fixed-effect residualisation method under the `batch_correction` config group. Confounded batch/condition designs are rejected because preserving condition effects would otherwise be impossible. This is not ComBat, not RUV, not native SPS/RUV-style correction, not limma `removeBatchEffect` parity, not limma `duplicateCorrelation`, and not mixed-effects modelling. It does not solve all batch-effect problems. Differential batch fixed effects are model covariates, not preprocessing correction. |
| Batch correction: `SpsRuvBatchCorrectionConfig` | `validated PhosPy implementation`; fixture-scoped external comparison for SPS discovery and complete-input finite-`k` RUV-III | Dataset preprocessing supports two explicit native control-site correction methods. `sps_ruv_style` retains protected-design estimation and provenance-only optional replicate metadata. `ruv_iii_style` requires replicate metadata and uses its replicate sets directly in the RUV-III calculation. Both consume `ControlSiteSet`, including sets returned by SPS discovery, without reference-matrix reconstruction. Both preserve observation-mask provenance; RUV-III internal row-median completion restores actual missing positions, while analysis-ready construction continues to require complete numeric output. | Unit config/validator and numerical-kernel tests, SPS/RUV regression tests, workflow orchestration/provenance tests, dataset integration tests including direct discovery-control consumption, and pinned external evidence in `tests/parity/test_phosr_sps_ruv_parity.py` plus `tests/fixtures/rewrite_parity/phosr_ruv/` | These are native PhosPy methods, not broad PhosR-equivalent SPS/RUV-III parity, ComBat, or limma `removeBatchEffect`. External agreement is limited to the committed SPS and complete-input finite-`k` RUV-III cases; it excludes full `RUVphospho`, missing values, and `sps_ruv_style`. The two native methods have intentionally different replicate and protected-structure semantics. Controls remain explicit governed annotations; SPS discovery stays separate from correction execution. Unsupported stage orders and temporary-imputation methods are rejected. |
| Joint PTM/protein modelling and MSstatsPTM-style inference | `open gap` | No executable MSstatsPTM-style separate PTM/protein model-output workflow is supported. The only executable protein+phosphosite differential lane is the separately listed experimental version-1 matched-covariate estimator; broader joint/separate-model adjusted inference remains an open gap. | N/A | Do not interpret total-protein subtraction, protein-aware preparation, or `protein_covariate_adjusted_moderated_linear_model_v1` as MSstatsPTM-style inference, MSstatsPTM parity, stoichiometry, occupancy, or equivalence to MSstatsPTM. |
| PhosR-equivalent SPS/RUV-III, ComBat, and `removeBatchEffect` parity | `open gap` | No broad PhosR-equivalent SPS/RUV-III, ComBat, or limma `removeBatchEffect` parity lane is supported. `ruv_readiness` is report-only RUV-readiness metadata. | Narrow pinned SPS and finite-`k` RUV-III external fixtures exist; there is no full `RUVphospho`, ComBat, or `removeBatchEffect` correction parity claim | Do not interpret fixture-scoped SPS/RUV-III kernel evidence or report-only `ruv_readiness` metadata as broad RUV support. Do not interpret `linear_residualize_batch` fixed-effect residualisation as ComBat, RUV, SPS/RUV-III, limma `removeBatchEffect`, or mixed-effects support. Do not interpret native SPS/RUV-style correction as blanket PhosR parity. |
| Enrichment | `validated PhosPy implementation` | `EnrichmentWorkflow` runs offline over-representation analysis over caller-supplied `GeneSetCollection`, `PtmSetCollection`, or homogeneous `EnrichmentSetCollection` inputs with explicit identifier kind, selected identifiers, background universe, and multiple-testing correction | `tests/unit/test_enrichment_ora.py`, `tests/unit/test_enrichment_workflow_validation.py`, `tests/unit/test_public_contract_enrichment.py`, `tests/integration/test_enrichment_workflow.py` | Requires user-supplied collections and explicit background. GO, KEGG, Reactome, PTM-SEA, and PTMsigDB resources are not bundled unless supplied as ordinary local collections. Online Enrichr, gseapy, clusterProfiler, and similar calls are not native core workflow behavior. ORA is not GSEA, ssGSEA, or PTM-SEA support. Gene-level and site-level enrichment require explicit identifier semantics. |
| Visualisation | `deliberate scope difference` | No first-class visualization workflow/API in core PhosPy | N/A | Visualization is intentionally out of current scientific parity scope. |
| Supported bundled organisms and references | `deliberate scope difference` | Bundled runtime references are rat-only for `ReferencePreset.AUTO` in this release. The exact rat `l6_native` snapshot is derived from upstream PhosR 1.20.0 package data. | Runtime behavior, reference compatibility tests, manifest `redistribution_status` release checks, typed exact-file rat manifest evidence, and workflow docs | Human/mouse are valid organisms but require explicit caller-supplied `ReferenceBundle` unless a future release commits approved redistributable packaged data with verified typed evidence. External-only references must not be shipped as bundled data, unresolved bundled references block release, and the rat `l6_native` bundle should not be treated as redistribution approval for other reference data, future bundles, other rat bundles, other organisms, or an independent direct permission claim from PhosphoSitePlus, PRIDE, Kinase Library, or another upstream scientific database. |
| Full PhosR package equivalence claim | `not planned` | Not claimed | Guardrail documentation in this matrix and `docs/parity.md` | Any implication of global PhosR parity is out of scope. |

## Release-Check Scientific Checks

Release-bearing scientific checks are documented and executable through the
maintainer command, `make release-check`. Default `pytest` is not sufficient for
publishing because it does not run threshold-bearing parity lanes, performance
contracts, checked-in reference validation, distribution metadata checks, or
packaged-reference validation. The maintained commands/workflows are:

- Local release command: `make release-check`
- `make release-check` executes lint, type checking, `pytest -m "not parity"`,
  `pytest tests/parity -m "parity and not parity_diagnostic" -s`,
  `pytest tests/performance -m "performance or release_gate"`,
  `pytest -o addopts= tests/release tests/golden -m "release_gate or golden or reproducibility"`,
  `python scripts/validate_reference_bundle_index.py --repo-root .`, and
  distribution build plus installed wheel/sdist verification.
- `make build` starts from an empty `dist/`, builds one wheel and one sdist,
  runs metadata checks, and validates packaged reference manifests and declared
  file hashes in both archives. It does not require Git metadata.
- `make verify-installed-distributions` rebuilds the artifacts, installs the
  wheel and sdist outside the checkout, checks installed import origins,
  verifies bundled rat reference resources and SHA-256 values, and runs
  representative public workflow contracts without repository test fixtures.
- The publish workflow runs `make release-check` once on the checked-out tag,
  verifies the uploaded wheel/sdist artifacts on Python 3.11 and 3.12,
  and publishes those artifacts through trusted publishing only after the
  verifier matrix passes.
- CI runs clean constrained `[dev,test]` installs, the full default
  non-parity source suite, threshold-bearing parity, release/golden gates, and
  performance contracts on Python 3.11 and 3.12.
- CI also runs a Python 3.11 minimum-dependency lane from
  `constraints/minimum.txt`, installs the project with test dependencies under
  those lower-bound pins, runs `pip check`, then runs the non-parity suite plus
  release/golden/reproducibility selectors that do not require external tools.
- These scientific release checks provide normal CI/build confidence. Final
  release verification, including Git-backed staged-byte checks and built
  wheel/sdist verification, is described in [Maintenance](maintenance.md).
- The optional 50,000 x 48 release-scale builder+differential benchmark is
  invoked explicitly through `make benchmark-release-scale` or the benchmark
  script's direct `--report-path` evidence command. It is machine-dependent,
  informational, and excluded from `make release-check`, `make
  test-performance`, and CI.
- CI may validate the retained release-scale benchmark JSON schema, but it must
  not rerun the 50,000 x 48 workload.
- CI parity workflows:
  - `.github/workflows/ci.yml` job `activity-parity-gate` runs `pytest tests/parity/test_activity_stage_parity.py -m "parity and activity_parity" -s`
  - `.github/workflows/ci.yml` job `parity-tests` runs `pytest tests/parity -m "parity and not parity_diagnostic" -s`
  - `.github/workflows/ci.yml` job `parity-diagnostics` runs `pytest tests/parity -m "parity_diagnostic" -s` with `continue-on-error: true`

## Interpretation Limits

- Weighted activity-like score output
  (`simplified_weighted_substrate_activity_v1`) is a heuristic summary over
  predicted substrates above threshold/top-N support.
- KSEA-style kinase activity score output (`ksea_zscore_activity_v1`) applies
  unweighted substrate-set enrichment z-scores after evidence thresholding and
  reports p-values and q-values only when typed substrate-membership provenance
  is inferentially eligible. When membership was selected using the tested
  quantitative matrix, including default profile-derived prediction, combined
  profile/motif selection, or leave-one-out profile scoring, output is
  descriptive z-scores with p/q values unavailable.
- ssGSEA-style activity-like score output
  (`ssgsea_substrate_enrichment_activity_v1`) applies a deterministic rank-walk
  enrichment score over phosphosite effect values using explicit
  kinase-substrate membership. Equal-valued finite sites are handled as
  method-owned tie blocks using the version-2 midrank block-expectation policy,
  so row order and lexical site labels do not break ties. The method reports
  seeded empirical permutation p-values when requested.
- Activity scores depend on substrate coverage and reference evidence; missing
  or sparse substrate support weakens interpretation.
- Causal kinase activity claims require external validation and study design
  support.
- KSEA-style activity scores are not equivalent to full PhosR kinase activity
  inference.
- ssGSEA-style activity-like scores are not a PTM-SEA parity claim.
- Rank-weighted fusion scores in `scoring_mode="phosr_rank_weighted"` are
  PhosR-inspired PhosPy scores. They combine profile-correlation and
  motif-frequency evidence using rank-derived weights, and they are not an
  exact PhosR implementation or numerical compatibility mode.
- Kinase Library-style science-layer motif scores are raw position-specific
  matrix sums on the caller-supplied score scale. Optional percentiles/ranks are
  empirical summaries against caller-supplied reference distributions only.
- Kinase Library workflow motif scores are normalized per kinase matrix to a
  unit interval for within-run ranking support. They are not calibrated
  probabilities and do not imply activity without an explicit activity method.
- An `AnalysisReadyPhosphoDataset` with `site_sequence` has required sequence
  evidence, not guaranteed motif-ready sequence context. Sequence-aware
  workflows may still reject rows or requests that fail centered-context,
  sequence-source, residue, alphabet, padding, or conflict-policy requirements.
- In `KinaseWorkflow`, `scoring_mode="kinase_library_contextual_motif"` still runs inside
  normal kinase workflow orchestration. Reference discovery and display-to-row
  projection happen before scoring; profile context from the resolved
  kinase-substrate map is still required to establish eligible kinases. The
  Kinase Library-style resource supplies motif matrices for the authoritative
  workflow score matrix, not substrate-map membership or activity inference.
- Signalome module/network scores are derived summaries, not probabilities,
  calibrated confidence values, or causal proof.
- Missing kinase correlations stay missing. `0.0` means a finite near-zero
  correlation was estimated.
- Differential phosphorylation results depend on valid design matrices, contrast
  definitions, replicate structure, and upstream preprocessing quality.
- Differential analysis does not resolve peptide/site ambiguity, localisation
  confidence, imputation, normalisation, or broad batch-effect correction.
  Batch-related preprocessing is upstream dataset-builder work: either opt-in
  `linear_residualize_batch` fixed-effect residualisation or native
  SPS/RUV-style correction through `SpsRuvBatchCorrectionConfig`.
- Differential analysis rejects upstream-imputed datasets by default. The
  explicit `withhold_imputed_features` policy consumes dataset-owned imputation
  observation metadata to mark `tested`, `withheld_high_imputation`, and
  `withheld_insufficient_observed_values` rows. Withheld rows receive missing
  `logFC`, `t`, `P.Value`, and `adj.P.Val`, and are excluded from the
  Benjamini-Hochberg denominator. This policy does not implement observed-only
  fitting or feature-specific residual degrees of freedom.
- Shared multiple-testing adjustment ranks or counts finite p-values only; the
  denominator is the finite p-value count passed to the helper. Non-finite
  positions remain missing in adjusted output. Differential workflow output is
  stricter for tested rows: generated `P.Value` values must be finite and in
  `[0, 1]` before BH is called, while imputation-withheld rows are excluded
  before adjustment.
- Dataset preprocessing `linear_residualize_batch` is opt-in fixed-effect
  residualisation. It preserves condition effects by including condition terms
  in the residualisation design, rejects confounded batch/condition designs, and
  records a typed `BatchCorrectionReport`. It is not ComBat, RUV,
  `removeBatchEffect` parity, `duplicateCorrelation`, or mixed-effects
  modelling, and it does not solve all batch-effect problems.
- Native SPS/RUV-style batch correction is exposed only through
  `SpsRuvBatchCorrectionConfig` with explicit controls, protected design terms,
  missingness policy, factor count, diagnostics, and provenance. It is not
  PhosR-equivalent SPS/RUV-III parity. `ruv_readiness` diagnostics are
  report-only metadata readiness signals and must not be interpreted as
  correction support.
- Native SPS/RUV-style support is preprocessing-owned. Differential, kinase,
  enrichment, and signalome workflows must not own correction logic.
- Total-protein correction `subtract_log_total` is a direct
  `log2_phospho - log2_total` transformation for matched rows. It is not
  protein-aware differential modelling, not normalisation, and not
  MSstatsPTM-style inference.
- Protein-aware preparation is preparation-only model-input preparation. It
  produces aligned phosphosite/protein input contracts and diagnostics only. It
  records mapping, missing-total, sample-alignment, transformation-state, and
  limitation fields. It does not modify phosphosite values, does not subtract
  total protein, does not run joint PTM/protein differential modelling, does
  not adjust differential models by itself, and does not claim
  MSstatsPTM-style inference or equivalence.
- `protein_covariate_adjusted_moderated_linear_model_v1` is an experimental
  opt-in differential estimator. It consumes only the current dataset's
  protein-aware preparation sidecar, centres but does not standardize or impute
  the matched total-protein covariate, withholds inadmissible rows without
  ordinary-lane fallback, and reports a condition effect conditional on measured
  total-protein abundance. It is not stoichiometry, occupancy, causal
  decomposition, MSstatsPTM parity, or MSstatsPTM-style joint PTM/protein
  inference.
- Enrichment workflow support is offline ORA against supplied gene-set or
  PTM-set collections. It uses the caller's selected identifiers, explicit
  background universe, and identifier semantics.
- Enrichment ratios are descriptive overlap summaries, and adjusted p-values
  describe statistical evidence under the ORA model and selected correction
  method. They do not prove pathway activation, regulation, mechanism, or
  biological causality.
- Enrichment workflow support does not bundle or fetch GO, KEGG, Reactome,
  PTM-SEA, or PTMsigDB resources. Online Enrichr, gseapy, clusterProfiler, and
  similar calls are not native core workflow behavior.
- Enrichment ORA results must not be interpreted as GSEA, ssGSEA, or PTM-SEA
  support.
- MSstatsPTM-style joint/separate-model PTM/protein adjusted inference is not
  implemented in this release.
- Fixed-effect covariates in differential analysis are ordinary fixed terms in
  the design matrix. Batch can be modelled this way, but this does not remove
  batch effects from data and does not implement ComBat, RUV, or
  `removeBatchEffect`. Explicit fixed-block terms are supported only when every
  block is complete for the requested condition contrasts and the resolved
  design is full rank with estimable contrasts. Explicit
  `duplicate_correlation` designs keep block IDs out of the fixed-effects
  design and model within-block correlation through one consensus
  compound-symmetry GLS fit.
- Adjusted p-values control false discovery rate according to the implemented
  correction method; they do not validate biological causality.

## Scientific Policy Records

Workflow provenance includes machine-readable `scientific_policies` records.
Each record carries:

- stable policy ID
- name and version
- plain-language description
- active parameters
- scientific assumptions
- output scale/meaning

Ownership of scientific policy modules is domain-scoped:

- shared models: `phospy.core.provenance.scientific_policy_models`
- prediction: `phospy.kinase.prediction.policies`
- kinase activity: `phospy.kinase.activity.policies`
- preprocessing: `phospy.preprocessing.provenance.policies`
- signalome workflow: `phospy.signalome.scientific_policies`
- signalome clustering: `phospy.signalome.clustering.scientific_policies`
- withdrawn peptide-to-site differential estimate-combination future-work source:
  `phospy.differential.aggregation.scientific_policies`

Differential outputs now expose structured policy provenance through
`DifferentialAnalysisResult.policy_provenance`, including:

- design formula/description, condition columns, covariate columns, and
  covariate kinds
- paired-design policy, `block_id` field name, block count, included block
  levels, block column names, condition-coverage rule, and fixed-block
  limitations when applicable
- rank and contrast-estimability validation status
- explicit contrast definitions and contrast vectors
- replicate/group requirements and technical-replicate lineage
- empirical-Bayes moderation settings
- p-value and adjusted p-value methods
- missing-value handling policy, differential imputed-value policy, imputation
  fraction threshold, and adjusted-p-value scope
- duplicate-correlation model provenance when selected, including design,
  block-assignment, and analysis-matrix fingerprints plus consensus-correlation
  estimation and GLS status
- protein-aware estimator provenance when selected, including method ID,
  experimental claim status, model formula, conditional `logFC` interpretation,
  preparation/mapping policies, execution sample order, no-standardization,
  no-imputation and no-fallback policies, typed row counts, augmented-design
  condition-number summaries, input fingerprints, limitations, and unsupported
  claims
- unsupported-design rejection policy and intentionally rejected unsupported
  design features such as mixed-effect or random subject-effect modelling

Protein-aware preparation records preparation-only model-input preparation
provenance without implying a downstream model by itself.
`ProteinAwarePreparationReport`
records the preparation mode, protein-mapping policy, eligibility counts,
sample-alignment and
transformation-state diagnostics, missing-total and ambiguous-mapping
diagnostics, and explicit limitations. Dataset run provenance also records the
active preparation summary in
`workflow_parameters["protein_aware_preparation"]` when preparation runs. These
records state that the stage does not modify phosphosite values, does not
subtract total protein, does not normalise intensities, does not run joint
PTM/protein differential modelling by itself, and does not claim MSstatsPTM
equivalence.

Enrichment workflow provenance records the ORA method, identifier column and
kind, collection kind, analysis level, explicit background universe size,
selected identifier count, selected identifier source, set collection
source/name/version metadata when available, multiple-testing correction,
offline/no-online-resource policy, and explicit limitations. These records
state what was executed; they do not imply bundled GO, KEGG, Reactome, PTM-SEA,
online enrichment service access, GSEA, ssGSEA, or PTM-SEA support.

When callers supply typed selected/background identifier-set provenance,
enrichment result provenance also records compact per-role source type, source
label, normalized identifier count, upstream workflow/result IDs, typed
input-intensity-scale evidence, and typed derived-set provenance when the set is
PhosPy-derived quantitative. This provenance is optional for legacy/manual
identifier lists. It is required when a caller labels an identifier set as
PhosPy-derived quantitative, because the enrichment result must preserve source
result fingerprint, profile or contrast, namespace, threshold/direction,
missing-value rule, quantitative scale/meaning, software version, and whether
the upstream quantitative intensity scale was observed through transformation or
declared by the user. Declared evidence produces a role-specific caveat;
observed transformation evidence is recorded without that declared-only caveat.

## Saved Output and Provenance Schemas

Only current PhosPy-generated bundles and provenance payloads are supported.
Legacy saved-result compatibility has been intentionally removed. Regenerate
older development-version outputs rather than relying on schema repair during
loading.

Provenance remains supported for current outputs. Current exact and tolerance
table-hash semantics are unchanged.

### `profile_correlation_shifted_unit_v1`

- What it does:
  transforms profile correlations from `[-1, 1]` to `[0, 1]` using `(r + 1) / 2`.
- Assumptions:
  positive correlation increases support.
- Parameters:
  transform formula, clipping to `[0, 1]`, preserve undefined values as missing.
- Output meaning:
  relative support score; larger means stronger positive agreement.
- Output does not mean:
  calibrated probability or direct evidence of inhibition/activation.
  Negative correlations are treated as lower support, not explicit inhibitory
  evidence.

### `kinase_profile_scoring_v1`

- What it does:
  records kinase profile-construction and scoring behavior, including
  self-inclusion vs leave-one-out semantics.
- Assumptions:
  profile rows can include the same substrate site later scored unless a
  leave-one-out policy is explicitly enabled.
- Parameters:
  profile missing-value strategy, self-inclusion behavior, leave-one-out flag,
  and scoring substrate floors.
- Output meaning:
  explicit provenance of the profile-scoring policy context used for
  downstream support scores.

### `motif_profile_rank_fusion_v1`

- What it does:
  records PhosR-inspired rank-weighted scoring that fuses motif-frequency and
  profile-correlation evidence using rank-derived logarithmic weights.
- Assumptions:
  motif-library size and quantified-substrate count proxy evidence strength.
- Parameters:
  motif/profile weight formulas and fallback/diagnostic flags.
- Output meaning:
  relative downstream support for kinase-site ranking.
- Output does not mean:
  exact PhosR implementation, numerical parity with PhosR, statistical
  enrichment p-value, or calibrated confidence.

### `kinase_library_motif_scoring_v1`

- What it does:
  scores phosphosite sequence windows against Kinase Library-style
  position-specific motif matrices.
- Assumptions:
  Ser/Thr and Tyr residue-class lanes are distinct and must not be substituted
  for each other.
- Parameters:
  score scale, residue classes, upstream/downstream window size, sequence-window
  semantics, and whether reference distributions were supplied.
- Output meaning:
  raw provider-scale motif score sums in the science layer; workflow integration
  records the provider scale and exposes normalized unit-interval motif support
  scores with site and kinase diagnostics.
- Output does not mean:
  calibrated probability, causal kinase-substrate proof, or activity inference
  by itself.

### `simplified_weighted_substrate_activity_v1`

- What it does:
  computes a prediction-weighted kinase activity score and thresholded
  substrate-mean activity-like summary.
- Assumptions:
  predicted substrate support can summarize relative candidate kinase support
  in-run for exploratory interpretation.
- Parameters:
  threshold, `min_substrates`, `top_n_substrates`, and explicit scoring rules.
- Output meaning:
  relative sample-by-kinase activity-like summaries.
- Output does not mean:
  full KSEA-style enrichment statistics, validated kinase activation, or causal
  pathway activity.

### `ksea_zscore_activity_v1`

- What it does:
  computes a KSEA-style z-score inferred kinase activity score.
- Assumptions:
  kinase substrate membership is unweighted after evidence thresholding.
- Parameters:
  evidence threshold, minimum substrates, z-score formula, typed
  membership-selection provenance, p-value eligibility policy, p-value method,
  and optional q-value adjustment for eligible tests only.
- Output meaning:
  substrate-set enrichment z-scores; ordinary p/q values only for
  test-matrix-independent membership under the documented approximation.
- Output does not mean PhosR-equivalent kinase activity inference, validated
  kinase activation, causal pathway activity, or valid ordinary null inference
  when substrate membership was adaptively selected from the tested matrix.

### `ssgsea_substrate_enrichment_activity_v1`

- What it does:
  computes a PhosPy ssGSEA-style rank-walk kinase substrate-set enrichment
  score over site-level phosphosite effect/statistic values.
- Assumptions:
  explicit kinase-substrate membership defines the tested set, and substrate
  concentration near one end of the ranked effect list summarizes candidate
  kinase support. Equal-valued finite sites form tie blocks; mixed
  substrate/non-substrate blocks contribute by the documented block expectation
  rather than arbitrary row order.
- Parameters:
  minimum substrates, ranking direction, optional seeded permutation count,
  optional permutation random seed, optional q-value adjustment, the
  method-versioned tie policy, and the profile/kinase deterministic RNG seed
  policy.
- Output meaning:
  rank-based substrate-supported kinase scores with optional empirical
  permutation p-values.
- Output does not mean:
  PTM-SEA parity, calibrated causal activity, broader pathway enrichment, or
  validated kinase activation.

### `candidate_substrate_selection_v1`

- What it does:
  records candidate substrate filtering for kinase prediction.
- Assumptions:
  top-k ranking, score-threshold filtering, and inclusion floor jointly define
  usable candidate support.
- Parameters:
  `top_k`, threshold rule, threshold value, inclusion floor, and site
  restriction behavior.
- Output meaning:
  explicit provenance of the candidate-selection rule that gates kinase ranking
  and prediction outputs.

### `signalome_module_candidate_score_v1`

- What it does:
  ranks candidate module counts using within-cluster correlation summaries.
- Assumptions:
  stronger within-cluster profile coherence indicates better candidate module
  structure.
- Parameters:
  requested/resolved candidate-scoring policies, mode, guards, and skip/evaluated
  diagnostics.
- Output meaning:
  candidate module-count support score used for ranking/selection.
- Output does not mean:
  biological certainty or causal regulation evidence.

### `signalome_missing_value_clustering_v1`

- What it does:
  records missing-value handling for clustering distance/tree inputs.
- Assumptions:
  non-finite values are normalized to missing; missing values are imputed for
  clustering internals.
- Parameters:
  missing-value policy name, applicability scope, and whether imputed values
  appear in output tables.
- Output meaning:
  explicit provenance for clustering-matrix preparation rules.

### `signalome_score_preconditioning_v1`

- What it does:
  records row-retention policy for downstream score preconditioning before
  signalome execution.
- Assumptions:
  all-missing rows are unsupported and can be dropped or treated as boundary
  errors depending on policy.
- Parameters:
  preconditioning policy, row-retention rule, and input/dropped/retained row
  counts.
- Output meaning:
  explicit provenance for score-row retention behavior that can change site
  coverage and assignments.

### `protein_module_from_site_membership_v1`

- What it does:
  derives protein module IDs from site-cluster membership incidence patterns.
- Assumptions:
  shared site-cluster membership reflects shared protein-level module context.
- Parameters:
  membership-vector representation and module ID assignment rule.
- Output meaning:
  integer protein module IDs for grouping.
- Output does not mean:
  direct mechanistic proof of shared regulation.

### `preprocessing_stage_order_v1`

- What it does:
  records explicit preprocessing stage order used to construct analysis-ready
  dataset inputs.
- Assumptions:
  stage order is scientifically meaningful and can change transformed values,
  row retention, and derived comparison outputs.
- Parameters:
  configured stage order, default order, and supported stage order metadata.
- Output meaning:
  explicit provenance for preprocessing execution order.

### `peptide_to_site_aggregation_v1`

- What it does:
  records only internal withdrawn future-work experiments if that retained
  source is used outside the supported public facade. The public compatibility
  shell fails closed before calculation. The preferred PhosPy-origin lane
  resolves peptide evidence at the sample-intensity level before differential
  fitting.
- Assumptions:
  no public post-hoc combined effect or inference semantics are currently
  supported. Future public support requires executable peptide-to-site mapping
  semantics, a coherent combined estimand, an inferential result, explicit
  dependence handling for same-experiment peptide estimates, multiple-testing
  semantics, and provenance semantics.
- Parameters:
  retained internal provenance records the unsupported/withdrawn support status
  and any experimental uncertainty, identity, approximation, and mapping-policy
  fields. These records are not production support claims.
- Output meaning:
  no supported public output meaning. Any internal post-hoc result is an
  unsupported experiment and must not be presented as a production
  peptide-to-site differential result.

## Where Details Live

- [API Guide](api/guide.md) links to each workflow-specific API page.
  config, and result objects.
- [Scientific Coverage](scientific-coverage.md) is the maintained scope and
  coverage matrix.
- [Parity](parity.md) tracks PhosR comparison evidence, fixture locations, and
  parity test references.
- [ADR-0025](adr/adr_0025_competitive_phosphoproteomics_workflow_coverage.md)
  records future coverage direction and guardrails; it is not a current
  support claim by itself.
- [Performance Contracts](performance.md) covers scale limits.
- [ADR Index](adr/index.md) stores maintainer decision records.

## References

Yang, P., Patrick, E., Humphrey, S. J., Ghazanfar, S., James, D. E., Jothi,
R., & Yang, J. Y. H. (2019). Kinase activity inference from quantitative
phosphoproteomics data using multiple linear models. *Bioinformatics, 35*(14),
i349-i356.

Xiao, D., Yang, P., & Kim, H. J. (2026). *PhosR* (R package manual).
Bioconductor. https://bioconductor.org/packages/release/bioc/manuals/PhosR/man/PhosR.pdf

Xiao, D., Yang, P., & Kim, H. J. (2026). *An introduction to PhosR package*
(Bioconductor vignette). https://bioconductor.org/packages/release/bioc/vignettes/PhosR/inst/doc/PhosR.html
