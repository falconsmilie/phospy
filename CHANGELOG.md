# Changelog

All notable changes to this project are documented here.

## [Unreleased]

### Added

- Added `phospy.api.import_maxquant_site_table`. It accepts a pandas DataFrame
  or a path to a MaxQuant phosphosite table and returns a
  `PhosphositeImportResult` with site candidates and import diagnostics.
  [ADR-0056](docs/adr/adr_0056_supported_maxquant_site_table_import.md)
- Added `blank_gene_policy="remove"` to the MaxQuant site-table importer.
  It drops rows with blank gene names after flag filtering and records the
  removal in diagnostics, the quality report and a warning. The default
  remains `"error"`.
- Added `benchmarks/measure_uniprot_phosphosite_mapping.py` for the offline
  UniProtKB phosphosite mapping benchmark and republished the PXD063667 and
  PXD066687 baselines against UniProtKB/Swiss-Prot 2026_03 at one clean,
  CI-constrained revision. Reference checks report `self_consistent` when
  checked against the staged manifest alone and `verified` after a match
  with a distinct external pin.
  [Baseline and rerun guide](benchmarks/uniprot_phosphosite_mapping/baseline-and-rerun-guide.md)

### Fixed

- The UniProtKB benchmark now counts a discordant row as unobserved when one
  build kept it and the other failed on another row. Two offline runs each of
  the fixture, PXD063667 and PXD066687 reproduced every published row and
  counter. Only the definition changed in the scientific reports.
  [Baseline digests and comparison](benchmarks/uniprot_phosphosite_mapping/baseline-and-rerun-guide.md#run-and-compare-pxd063667-offline)

- MaxQuant identity errors now count failing rows retained by each flag policy
  and explain how to remove them.

- MaxQuant reverse and contaminant counts now identify missing flag columns and
  report when carried accession prefix matches contribute to a count.

- MaxQuant applies reverse and contaminant policies to carried accessions with
  the exact prefixes `REV__` and `CON__` even when their flags are unset.
  Import diagnostics and the quality report count flag and prefix matches separately.

- MaxQuant site-table imports report malformed, out-of-range and mismatched
  peptide positions together with example source row IDs. Blank-gene removals
  now report the contaminant and reverse counts. Mapping any peptide-evidence
  column in the internal reader selects the peptide route under automatic layout.
- MaxQuant site-table imports keep the first listed gene name and warn when the
  matching header's `GN=` value ends the cell and may be truncated. Diagnostics
  now count how many labels changed from the first listed name.
- Match multi-gene MaxQuant site-table labels to the selected accession's
  FASTA header when it supplies a listed gene name. Report unconfirmed
  labels that may belong to another protein group member and feed `display_id`.
- Preserve peptide evidence in MaxQuant auto routing when a peptide sequence
  column is present, and ignore empty residue and position list elements on
  the peptide route. For site-table probability strings, read localisation
  at `Position in peptide` and record the source column and parsing rule.
- MaxQuant default inference now requires explicit `intensity_columns` when
  multiplicity columns lack unsuffixed counterparts, multiple intensity prefixes
  occur, or sample names nest. This prevents pooled precursor intensities from
  being selected silently on reporter-ion tables. Paired multiplicity columns
  are excluded and counted.
- Read MaxQuant `Phospho (STY)Sites.txt` as site-level input without peptide
  sequence columns. Each retained row carries the scalar `Protein` and
  `Position` pair or the selected leading accession's own group position.
  The importer reports malformed identities, blank gene counts and multiple
  sequence windows. Caller-shaped tables still support explicit multi-site
  peptide evidence.

## [1.8.1] - 2026-10-31

### Added

- Added the advanced `CorrectedPreprocessingOutput` contract and
  `create_external_corrected_preprocessing_output(...)` factory for supplying
  finite, axis-aligned, caller-attested `sps_ruv_style` or `ruv_iii_style`
  correction output. The builder validates controls, design fields, unwanted
  factors, fingerprints, stage order, and observation state without claiming
  that PhosPy executed or verified the external method.

### Breaking

- Consolidated supported scientific imports beneath `phospy.api`: ordinary
  imports remain in `phospy.api`, specialist imports moved from
  `phospy.advanced` to `phospy.api.advanced`, and the package root now exposes
  version metadata only. The retired module paths are not forwarded.
- Moved reusable implementation-owner packages, including errors, evidence,
  frames, policies, provenance, quantitative state, references, statistics,
  taxonomy, validation, preparation records, and run lineage, beneath the
  organisational `phospy.core` namespace. These packages remain unsupported
  external import surfaces; retained supported objects continue through the
  aggregate APIs.
- Advanced reloadable bundles now require kinase manifest version 4 or
  signalome manifest version 3. Older bundle versions are rejected because
  they lack enough state for faithful kinase-scoring reconstruction and must be
  regenerated with the current release.

### Fixed

- Preserved complete typed kinase-scoring state when kinase and signalome
  bundles are written and reloaded, including optional tables, score-source
  metadata, validation results, policies, dtypes, and `None` versus empty
  distinctions.
- Made `phospy.__version__` prefer installed distribution metadata and limited
  source fallback to the checkout's fixed, verified `pyproject.toml` layout.
- Corrected installed-distribution verification and aligned it with the two
  supported aggregate API surfaces and the completed package layout.

### Architecture and Release Tooling

- Added namespace-aware owner enforcement, dependency-graph reporting, public
  facade identity checks, run-lineage validation contracts, and generated
  architecture inventories for the completed nested package layout.
- Updated Pyright coverage, examples, documentation checks, release policy,
  and the installed wheel/source-distribution probes for the consolidated
  namespaces. The maintained package release command remains
  `make release-check`, with strict documentation validation through the
  separate `make docs-build` command.

### Scientific and Numerical Behaviour

- Kept scientific algorithms, analysis defaults, dataset invariants, runtime
  dependency lower bounds, Python 3.11/3.12 support, and documented external
  parity scopes unchanged. The external-correction handoff is a validated
  caller-attested input route, not a new estimator or a broader equivalence
  claim.

## [1.8.0] - 2026-10-21

### Architecture

- Reorganised implementation ownership around the Datasets, Preprocessing,
  Differential, Enrichment, Kinase, and Signalome capabilities, with shared
  quantitative, evidence, reference, taxonomy, activity, provenance, and run
  lineage domains. Public workflows retain the validator, interpreter, and
  executor lifecycle and the supported scientific contracts.
- Added generated architecture inventories and enforcement for package
  ownership, dependency direction, public facade composition, and retired
  compatibility routes.

### Breaking

- Reset supported external imports to the aggregate `phospy`, `phospy.api`,
  and `phospy.advanced` facades. The package root now exposes only
  `AnalysisReadyDatasetBuilder`, `KinaseWorkflow`, and `SignalomeWorkflow`;
  import `AnalysisReadyPhosphoDataset` and `DifferentialAnalysisWorkflow` from
  `phospy.api`.
- Removed forwarding subfacades, the `phospy.tables` forwarding package,
  former `phospy.workflows` and implementation-owner routes, semi-public
  science routes, dynamic compatibility exports, and warning-based import
  aliases. Importability outside an aggregate facade is no longer a supported
  contract.
- Made `DesignMatrix` and `ContrastMatrix` internal Differential computation
  models. Public requests continue to use `ExperimentalDesign` and `Contrast`.
- Removed deprecated runtime behaviour including the `DifferentialAnalysis`
  shell, `TechnicalReplicateResolver`, enrichment `load_*` reader aliases,
  `KinaseScoringConfig.default()`, the `"kinase_library_motif"` value alias,
  bare motif-sequence inputs, legacy activity result/summary aliases, inferred
  activity semantics, and deprecated preprocessing and activity arguments.
  Removed routes fail directly without a warning or forwarding shim.

### Changed

- Replaced the BLAS-dependent numerator reduction in profile scoring with a
  fixed sample-order reduction for more stable cross-platform results. This
  preserves the method and decision contracts, although backend-sensitive
  last-bit floating-point values may differ from Version 1.7.6.
- Stabilised adaptive-prediction concurrency and reused validated SPS
  fingerprints across discovery and correction paths without changing their
  supported scientific semantics.
- Kept Python support at 3.11 and 3.12, the runtime dependency lower bounds,
  analysis defaults, dataset invariants, and versioned table and bundle schemas
  unchanged.

### Fixed

- Corrected nullable-value handling during log2 conversion.
- Improved cross-platform execution of numerical, release, and performance
  checks, including separate isolated wall-clock lanes so timing contracts do
  not compete with the broader source/runtime suite.

### Release Tooling

- Added repository-hygiene checks, generated architecture-inventory checks,
  committed-Git byte comparison for production distribution files, and
  expanded clean wheel and source-distribution consumer verification.
- Updated the constrained documentation stack to `mkdocs-material` 9.6.23;
  runtime dependency lower bounds remain unchanged.

### Documentation

- Reworked workflow, public API, architecture, scientific-boundary,
  validation, installation, maintenance, and release-validation guidance for
  the domain-first package layout.
- Added the Version 1.8.0 upgrade guide, including aggregate-facade import
  migration, removed runtime behaviour, persistence guidance, and scientific
  continuity limits.

## [1.7.6] - 2026-09-26

### Changed

- Suspicious declared-log2 diagnostics now explain that the dataset-builder
  override permits construction only. Differential analysis still requires its
  separate, existing `allow_suspicious_declared_input_scale=True` override and
  otherwise fails with direct recovery guidance.

### Scientific and Numerical Behaviour

- Vectorised governed observation-mask materialisation and temporary row-median
  completion in RUV-III and SPS/RUV-style correction preparation. Scalar-oracle
  and complete-executor tests preserve missingness classifications, restored
  positions, diagnostics, provenance, fingerprints, errors, and numerical
  results; this release does not expand external parity claims or change the
  supported estimators.

### Internal

- Moved shared batch-correction mask materialisation into an array-oriented
  helper and added focused equivalence, boundary, and bounded performance
  coverage. Checked-in same-machine benchmark reports document the preparation
  measurements and the accepted temporary-memory tradeoff.

### Documentation

- Clarified in the dataset-building guide, differential quickstart, workflow
  guide, and public docstrings that differential analysis rejects
  upstream-imputed datasets by default, and documented the explicit
  feature-withholding policy's eligibility and fitting semantics.
- Clarified the independent dataset-build and differential-analysis
  suspicious-scale acknowledgements, and added a repository banner to the
  README.

## [1.7.5] - 2026-09-18

### Added

- Added phosphoproteomics-specific SPS discovery across multiple governed
  reference datasets. Discovery uses protein-scoped `site_key` identity,
  deterministic evidence-count-first consensus ranking, explicit configuration
  and attrition, serializable provenance, and a reusable `ControlSiteSet`
  handoff to correction.
- Added the opt-in, replicate-aware `ruv_iii_style` correction method. Replicate
  sets participate directly in RUV-III estimation, protected biological
  condition terms remain explicit, and governed missingness handling preserves
  the original observation mask.
- Added pinned external fixtures comparing the supported complete-reference SPS
  domain with PhosR `getSPS` and complete-data finite-`k` corrected matrices
  with `ruv::RUVIII`, plus scientific validation, downstream differential
  integration, and SPS-specific performance coverage.

### Changed

- Batch-correction orchestration now supports `ruv_iii_style` separately from
  the existing `sps_ruv_style` method. `sps_ruv_style` remains available with
  its prior numerical and replicate-metadata semantics; SPS discovery is
  optional and existing caller-supplied control sets remain valid.
- SPS discovery requires coherent typed organism, biological baseline and
  reference context, reconstructable reference identity, and established
  condition-relative log2 semantics. Immutable discovery lineage is propagated
  through generated controls into correction provenance.
- Partial-reference candidates are ordered first by contributing-reference
  count, then Fisher-style consensus score, then canonical `site_key`.
  Algorithm version `2.0.0` identifies this policy while version `1.0.0`
  results retain legacy deserialization semantics.

### Documentation

- Added the complete SPS reference-preparation, discovery, `ControlSiteSet`
  reuse, `sps_ruv_style`, and replicate-aware `ruv_iii_style` workflow, with
  explicit condition-relative log2 reference semantics, missingness and
  provenance boundaries, method distinctions, valid end-to-end examples, and
  bounded PhosR/`ruv` parity claims.
- Added ADR-0051 to record that SPS reference quantitative-state governance is
  separate from normal target-correction input contracts.
- Added ADR-0052 to specify partial-reference SPS cross-count ordering and its
  complete-reference PhosR parity boundary.
- Documented all RUV-III estimator rejection boundaries, including singleton,
  rank, control-count, non-estimable-`k`, and tied-cutoff restrictions, with
  recovery guidance. CI now runs the strict documentation build alongside the
  existing performance and release-gate jobs.

### Fixed

- Preserved the exact SPS discovery identity through `ControlSiteSet` and into
  correction provenance, so controls selected from different reference
  evidence cannot collapse to the same lineage merely because their selected
  `site_key` values match.
- Defined singleton-replicate rejection and strict rejection of a requested
  non-estimable `k` as deliberate PhosPy input/error contracts. These do not
  change the supported RUV-III mathematics or imply missing-data parity with
  PhosR/`ruv`.

## [1.7.4] - 2026-09-16

### Added

- Added an opt-in `impute_group_aware` dataset missing-data policy that uses
  explicit, aligned sample-group metadata to classify complete, partially
  observed, and fully missing site/group blocks. It routes supported partially
  observed groups to KNN and supported fully missing groups to MinProb when
  their asymmetric reference support is adequate; unsupported or ambiguous
  rows are dropped conservatively.
- Added typed group-routing, mechanism-provenance, row-audit, and diagnostics
  support, including diagnostics schema v2 for preserving exact dataset-facing
  sample and group labels through payload round trips and bundle reconstruction.
- Added release-gated scientific, regression, serialization, and bounded
  performance coverage for group-aware classification, routing, mixed-mechanism
  execution, label alignment, seeded reproducibility, and provenance assembly.

### Changed

- Group-aware requests require aligned `sample_metadata`, an explicit valid
  `group_column`, established log2 input, routing thresholds, KNN and MinProb
  parameters, and strict KNN no-overlap errors. Both mechanisms consume the
  same original retained matrix, so synthetic values never become evidence or
  numerical input for the other route.
- Extracted shared exact-label sample-group metadata resolution and explicit
  target-mask KNN and MinProb primitives while preserving observed/imputed
  observation-mask semantics. Existing standalone `forbid`, row-median,
  MinProb, and KNN policies are unchanged, including standalone KNN's
  configured column-mean fallback.

### Fixed

- Preserved historical diagnostics schema v1 normalization, parsing, round-trip,
  and bundle semantics while binding group-aware diagnostics to schema v2 and
  rejecting invalid schema-v1 `impute_group_aware` payloads.
- Preserved canonical sample identity in group-aware diagnostics and audit
  records, including unequal-size and non-string-labelled sample groups.

## [1.7.3] - 2026-09-10

### Added

- Added opt-in quantification-depth-aware empirical-Bayes moderation for
  differential analysis. Callers can select
  `EmpiricalBayesConfig(trend=True, trend_covariate="quantification_depth",
  quantification_depth_kind=...)` to model feature-specific prior variance
  against `log2(site_metadata["quantification_depth"])`; supported depth kinds
  are `psm_count` and `peptide_count`.
- Added depth-aware moderation support across ordinary differential analysis,
  robust empirical Bayes, duplicate-correlation analysis, and the experimental
  protein-aware differential lane.
- Added separate quantification-depth trend diagnostics and empirical-Bayes
  provenance for the selected trend covariate, depth kind, depth
  transformation, empirical-Bayes method, robust mode, and winsor settings,
  without conflating depth diagnostics with mean-intensity trend diagnostics.
- Added explicit MaxQuant and FragPipe/PTMProphet quantification-depth mapping
  through `quantification_depth` and `quantification_depth_kind`, with
  conservative site-level handling for ambiguous or conflicting site evidence.
- Added a checked-in R/DEqMS `spectraCounteBayes` reference fixture and
  release-gated validation for DEqMS-inspired quantification-depth-aware
  empirical Bayes, without claiming exact DEqMS numerical or API compatibility.

### Changed

- Preserved existing empirical-Bayes behavior: `EmpiricalBayesConfig()` still
  uses the global prior, `EmpiricalBayesConfig(trend=True)` still selects the
  existing mean-intensity variance trend, and quantification-depth moderation is
  a new optional trend mode.
- Clarified differential-analysis and importer documentation around the depth
  metadata contract. Valid quantification depth is required only for features
  that enter differential testing and empirical-Bayes moderation; features
  withheld before testing may still appear in re-expanded results with missing
  quantification-depth trend diagnostics.

### Fixed

- Rejected invalid or non-finite empirical-Bayes trend covariates before
  fitting and made canonical `site_metadata["quantification_depth"]` the
  authority for quantification-depth trend moderation.

## [1.7.2] - 2026-09-08

### Added

- Added an explicit, opt-in experimental protein-aware differential-analysis
  lane selected through `DifferentialProteinAwareModelConfig` and the method
  identifier
  `protein_covariate_adjusted_moderated_linear_model_v1`.
- Added consumption of dataset-owned protein-aware model inputs prepared with
  `DatasetProteinAwarePreparationConfig(policy="prepare_model_inputs")`,
  including dataset and sidecar binding so stale or unrelated preparation
  records fail closed.
- Added grouped protein-covariate-adjusted modelling, full-index typed
  attrition, typed mapping, eligibility, model, and post-fit diagnostics,
  protein-aware provenance, and quantitative input fingerprints for
  release-auditable protein-aware runs.
- Added public protein-aware workflow documentation, an executable public
  example, ADR-0049, synthetic scientific validation, independent-oracle
  estimator validation, and ordinary differential regression protection.

### Changed

- Differential analysis can now consume prepared total-protein covariates when
  callers explicitly select the experimental protein-aware model. The ordinary
  phosphosite differential path remains the default and ignores protein-aware
  preparation sidecars when `protein_aware_model` is absent.
- Clarified that protein-aware `logFC` is the requested phosphosite condition
  contrast conditional on the included matched total-protein covariate. It is
  not `subtract_log_total`, phosphorylation stoichiometry, causal separation of
  protein abundance and phosphorylation regulation, MSstatsPTM-style joint
  PTM/protein inference, or an MSstatsPTM parity claim.
- Protein-aware requests now validate sample alignment, established-log2
  transformation state, mapping eligibility, model rank, residual degrees of
  freedom, and contrast estimability explicitly, and reject unsupported
  combinations rather than silently downgrading to ordinary fitting.

### Fixed

- Protein-aware site eligibility now uses the resolved reliability-profile
  replicate threshold, so exploratory and production replicate policies are
  applied consistently.
- Protein-aware post-fit numerical failures are withheld per site instead of
  aborting valid sites, and invalid post-fit sites are excluded from
  empirical-Bayes moderation and multiple-testing families.
- Protein-row grouping and duplicate validation avoid unnecessary quadratic
  scans, improving release-scale behavior without changing supported
  scientific claims.

## [1.7.1] - 2026-08-24

### Added

- Added explicit `paired_design_policy="duplicate_correlation"` support for
  blocked differential designs. The policy keeps `block_id` as a correlation
  group instead of fixed design coefficients, estimates feature-wise
  within-block correlations with the implemented residual-space
  variance-component REML formulation, combines eligible estimates through a
  Fisher-`atanh` 15% trimmed consensus, and fits final feature models by
  compound-symmetry GLS before using the existing contrast and empirical-Bayes
  moderation pipeline.
- Added typed duplicate-correlation provenance for the selected and normalized
  paired-design policy, block treatment, covariance structure, estimator policy,
  matrix/design/block fingerprints, block summaries, estimator feature counts,
  typed failure reasons, convergence and boundary summaries, imputation
  participation, design rank, and GLS fit status.
- Added version-pinned R/limma duplicate-correlation parity fixtures and
  release-gated fixture-integrity coverage. Fixtures A-C verify the complete
  supported public workflow through final moderated statistics; fixture D is
  scoped to estimator and GLS behavior for controlled feature-level
  missingness/failure cases.
- Added installed-distribution smoke coverage that exercises the public
  duplicate-correlation workflow from built wheel and source-distribution
  installations outside the source checkout.

### Fixed

- Preserved the existing paired-design default of `reject` and kept
  `fixed_block` and `reject` as supported policies. PhosPy still does not choose
  a paired-design policy automatically, and `fixed_block` remains a valid
  fixed-nuisance-coefficient model rather than a deprecated or invalid route.
- Hardened duplicate-correlation failure behavior so unsupported weighting,
  missing or unusable block metadata, rank or residual-degree-of-freedom
  failures, estimator failures, invalid covariance, and final GLS failures do
  not silently fall back to fixed blocking, ordinary least squares, or zero
  correlation.
- Documented the estimator formulation, feature-level correlation clamp policy,
  consensus positive-definite validation, fixture-D parity scope, and the
  distinction between consensus-contribution failures and final GLS failures.
- Corrected release documentation to state that MkDocs is a standalone
  documentation-maintenance command only. It is not part of package building,
  wheel or source-distribution verification, installed-distribution checks, or
  `make release-check`.

## [1.7.0] - 2026-08-14

### API

- Breaking: dropped Python 3.10 support. Python 3.11 is now the minimum
  supported version, with active support limited to Python 3.11 and Python
  3.12. The Python 3.10 CI lanes and compatibility dependencies were removed,
  and PhosPy now uses the standard-library `tomllib` module directly.
- Added governed public API stability tiers. `phospy.api` is the stable
  beta-user route for ordinary workflow code, `phospy.advanced` is the supported
  route for specialist configuration, diagnostics, references, and publishing
  helpers, and implementation modules remain unsupported import targets.
- Deprecated the internal `PreprocessingPipeline(stage_metadata_registry=...)`
  constructor alias. It still works with a `DeprecationWarning`, but callers
  must use `stage_contract_registry=...`; passing both aliases now raises.
  Planned removal: PhosPy 1.8.0.
- Breaking: sealed ordinary direct construction of
  `AnalysisReadyPhosphoDataset`. The class remains importable as the public
  analysis-ready result/domain type, but `AnalysisReadyPhosphoDataset(...)`
  now raises immediately. Use
  `AnalysisReadyDatasetBuilder().run(DatasetBuildRequest(...))` for ordinary
  construction, or
  `AnalysisReadyPhosphoDataset.from_trusted_tables(..., trusted_construction_assertions=...)`
  for advanced reconstruction from already analysis-ready trusted tables with
  complete `TrustedDatasetConstructionAssertions`. Migration examples:
  replace `AnalysisReadyPhosphoDataset(phospho=..., site_metadata=..., ...)`
  with `AnalysisReadyDatasetBuilder().run(DatasetBuildRequest(phospho=..., site_metadata=..., ...))`
  for normal inputs, or with
  `AnalysisReadyPhosphoDataset.from_trusted_tables(..., trusted_construction_assertions=assertions)`
  for audited trusted-table replay.
- Removed internal dataset processing-state and diagnostic implementation
  classes from `phospy.api.datasets`. Stable users should inspect diagnostics
  through dataset properties, builder reports, workflow results, and provenance
  records.
- Withdrew the post-hoc peptide-to-site differential estimate-combination route
  from public support under
  `unsupported_withdrawn_posthoc_estimate_combination_v1`. Supported public
  science facades no longer export `PeptideToSiteAggregator` or the typed
  post-hoc config/result as production functionality. The retained
  compatibility shell fails closed because coherent combined effect/inference
  and executable peptide-to-site mapping semantics are not implemented. The
  preferred PhosPy-origin lane remains peptide evidence resolution at
  sample-intensity level before `DifferentialAnalysisWorkflow`.
- Breaking: kinase activity statistics tables now use `profile_id` as the
  canonical row identity. Canonical result and bundle tables no longer include
  `condition` for sample, contrast, or effect profiles; `condition` is reserved
  for genuine condition-summary activity results and must equal `profile_id`
  when present. Use
  `KinaseActivityResult.legacy_condition_statistics_table_dataframe()` only for
  deprecated condition-shaped compatibility snapshots.
- Breaking: ordinary kinase workflow execution requires explicit scoring
  reliability intent through exploratory, production, or custom
  `KinaseScoringConfig` routes. A bare `KinaseScoringConfig()` is rejected.
- `KinaseWorkflowRequest.activity_config` now defaults to `None`, so
  activity-like summaries are disabled unless callers supply a
  `KinaseActivityConfig`.

### Added

- Added native SPS/RUV-style preprocessing correction through
  `SpsRuvBatchCorrectionConfig`, including explicit caller-supplied control
  sites, missingness policy, protected-design handling, factor-feasibility
  validation, selected-control provenance, observation-mask provenance, and
  dataset preprocessing integration.
- Added dataset group-coverage filtering, configurable multiple-testing
  correction, differential contrast helper functions, and differential result
  filtering/ranking helpers.
- Added shared structured `ResultCaveat` records for differential, kinase,
  signalome, and enrichment workflow results.
- Added typed row-attrition provenance across dataset building, differential,
  kinase, signalome, and enrichment workflows.
- Added reference-context compatibility records to datasets and workflow
  results, with configurable workflow handling for unknown or mismatched
  contexts.
- Added typed intensity-transformation events, derived quantitative data
  provenance, preprocessing quantitative-operation contracts, and trace evidence
  sidecars for row audits, observation masks, total-protein mappings, and
  resolved stochastic seeds.
- Added kinase reliability profiles, profile self-inclusion policy,
  leave-one-out profile scoring, true Kinase Library-style motif-only scoring,
  method-specific quantitative contracts, and optional substrate contribution
  tables.
- Added signalome module-selection stability diagnostics, edge-skip diagnostics,
  paired-observation network guards, and stronger small-sample/fully-missing
  clustering behavior.
- Added importer quality reports and shared reader table-parsing helpers for
  documented dataset/input readers.
- Added a large-feature R/limma differential trend parity fixture, PhosPy-owned
  release-validation regression fixture families for evidence resolution,
  sparse kinase support, and signalome safety.
- Added `benchmarks/measure_release_scale_builder_differential.py` and
  `make benchmark-release-scale` for the opt-in local 50,000-site by 48-sample
  builder/preprocessing/provenance/fingerprinting/differential scale benchmark.
- Added `constraints/minimum.txt` and a Python 3.11 CI lane that installs the
  project with test dependencies under declared lower-bound pins, runs
  `pip check`, and executes non-parity plus release/golden selectors.
- Added `scripts/verify_installed_distributions.py` and
  `make verify-installed-distributions` to install and execute the built wheel
  and sdist in isolated environments outside the checkout, including bundled
  reference resource hash checks and representative public workflow contracts.
- Hardened release-scale policy tests to detect effective 50,000-site by
  48-sample workloads through renamed targets/scripts, simple arithmetic,
  aliases, dictionaries/config objects, local helper imports, required markers,
  Make dependency closure, and CI/publication workflow command reachability.
- Added installed-artifact regressions that build real wheel/sdist artifacts,
  damage a manifest-declared bundled resource in each format, install the
  damaged artifact outside the checkout, and assert standalone verifier
  failures. The installed probe now reports the resolved Ticket 1 withdrawn
  post-hoc peptide-to-site public boundary.

### Fixed

- Made ssGSEA-style substrate-enrichment activity method policy version 2
  invariant to equal-valued row ordering by scoring ties as method-owned
  midrank expectation blocks. Tied-input scores and seeded permutation p/q
  values no longer depend on arbitrary row order; seeded permutation streams
  change with the method version because the version is part of seed material.
- Decomposed internal batch-correction dataset validation into focused design,
  applied-provenance, and control-site modules. Applied
  `BatchCorrectionProvenance.control_site_source` validation now rejects
  conflicting `source_type`/`source` declarations deterministically.
- Reused the kinase validator-owned immutable dataset view during ordinary
  kinase workflow interpretation, avoiding duplicate phospho and site-metadata
  internal snapshots within a single run while preserving independent snapshots
  across separate `KinaseWorkflow.run(...)` calls.
- Reused one Signalome validator-owned immutable dataset view across ordinary
  Signalome validation, interpretation, protein grouping, executor table
  construction, and result identity validation. Standalone Signalome bundle
  reconstruction still performs independent dataset identity validation from an
  isolated snapshot.
- Converted the 50,000-site by 48-sample release-scale workload from a
  release-blocking pytest/CI performance contract into an explicitly invoked
  local benchmark. The benchmark runs the full workflow once, reports runtime,
  output, missingness, fingerprint/provenance, and process-RSS observations,
  and no longer performs a duplicate tracemalloc subprocess run or enforces
  machine-specific release thresholds.
- Corrected manifest-governed release-validation fixture transport bytes to a
  cross-platform UTF-8/LF/final-newline policy, regenerated affected fixture
  manifests, and added Windows/Linux fixture-integrity coverage so
  `make release-check` no longer depends on checkout newline conversion.
- Added the `test-release-gates` target to `make release-check` and a
  collection-only selector audit so release-blocking `tests/release`,
  `tests/golden`, parity, and performance nodes cannot be omitted silently from
  authoritative release targets.
- Replaced the former wheel-only CI smoke with substantive installed wheel and
  sdist verification on Python 3.11 and 3.12. Publish jobs now
  wait for that verifier matrix before trusted publishing.
- Rejected conflicting supplied peptide-evidence `site_sequence` contexts for
  the same resolved phosphosite deterministically instead of selecting whichever
  sequence appeared first in input row order.
- Prevented quantitative-meaning relabelling from reusing unrelated
  intensity-scale establishment provenance. Meaning changes now require
  authority-gated semantic provenance; dataset-build caller declarations are
  limited to `unknown`, `phosphosite_abundance`, and
  `phosphosite_log_abundance`, and derived total-protein meanings carry
  operation fingerprints.
- Enforced preprocessing `QuantitativeOperationContract.required_evidence` as
  executable policy. Pipeline execution now rejects stages before trace
  acceptance when declared evidence is missing, and processing-state
  reconstruction revalidates typed trace evidence before establishing completed
  quantitative state.
- Hardened peptide evidence resolution so conflicting peptide accessions or
  supplied `site_sequence` contexts for the same resolved phosphosite fail
  deterministically.
- Hardened native SPS/RUV-style correction boundaries, including ambiguous axis
  rejection, complete control-source audit provenance, selected-control
  uniqueness, finite observed inputs, unsupported stage-order rejection, and
  rejection of corrected outputs after downstream preprocessing stages.
- Hardened signalome network construction for low paired-observation counts and
  fully missing clustering input.
- Hardened DataFrame ownership, recursively immutable public JSON-like state,
  immutable public scientific containers, provenance hashing, package dependency
  DAG checks, strict Pyright suppressions, and public-boundary adversarial
  coverage.

### Changed

- Advanced kinase bundle schema to manifest version 3. Current bundles now
  persist exact typed kinase activity input semantics and profile metadata,
  including profile axes, quantitative semantics, identifiers, and
  condition-summary aggregation records. Current-schema reconstruction no
  longer infers activity semantics from method names, rejects manifest/provenance
  contradictions, and rejects legacy kinase version-2 bundles with instructions
  to regenerate them.
- Added `quantitative_meaning_provenance` to saved `IntensityScaleState`
  payloads. New bundle payloads round-trip the semantic provenance exactly;
  legacy payloads without the field are loaded only through the explicit
  migration path as `legacy_unverified`, not as derived evidence.
- Preprocessing trace records can now carry typed quantitative-operation
  evidence sidecars for requirements such as row audits, observation masks,
  total-protein row mappings, and resolved stochastic seeds. Fingerprints and
  typed summaries are persisted instead of retaining full DataFrames.
- Consolidated duplicate public/science configuration definitions so each
  config concept has one owner. Public `phospy.api.configs` imports and
  constructor behavior are preserved, while duplicate internal class identities
  and copied validation helpers were removed.
- Consolidated scientific table schema implementations under
  `phospy.science.tables`, with generic `TableSchema` infrastructure under
  `phospy.frames`. Supported `phospy.tables.*` imports are preserved as
  identity-preserving compatibility re-exports.
- Replaced reflective preprocessing collaborator negotiation with explicit
  stage contracts and typed resolved preprocessing-plan sections.
- Result bundles now use explicit overwrite policy, transactional writes, and
  content-addressed integrity checks.
- Expanded CI release-science coverage so the default non-parity suite,
  threshold-bearing parity suite, release/golden gates, and performance
  contracts run on Python 3.11 and 3.12. Build and publication remain
  single-artifact flows.

### Documentation

- Aligned reference documentation with completed FU-01 through FU-05 follow-up
  behavior: wheel reference-bundle validation; typed exact-snapshot
  redistribution evidence; strict manifest/evidence schema
  rejection of unknown fields; strict raw JSON Boolean approval-state parsing;
  mandatory explicit `verified_at` dates for approved bundled evidence; separate
  local `reference_version` and upstream `source_version` in the builder,
  including the deterministic content-derived fallback; typed selected and
  background enrichment provenance without changing ORA statistics; and causal
  kinase/signalome site-row attrition while preserving legacy compatibility
  metrics such as site/kinase-pair counts.
- Superseded the retained-evidence release process with ADR-0039's lightweight
  solo-maintainer release path. The planned final attestation run is cancelled:
  releases now rely on normal CI/build confidence, fresh wheel/sdist builds,
  metadata checks, archive-level packaged-reference validation, installed
  wheel/sdist execution verification, and trusted publishing rather than formal
  exact-source/exact-artifact attestation.

## [1.6.0] - 2026-06-18

### Added

- protein-scoped phosphosite `site_key` row identity, derived `display_id` metadata, and builder support for deriving
  auditable site identity from explicit protein context.
- dedicated dataset identity validators for encoded site keys, display-label handling, and protein-scoped site metadata
  coherence.
- local reference-bundle builder support, stricter reference manifests/provenance, caller-supplied human and mouse
  reference bundle handling, and explicit rat bundled-reference licence/provenance metadata.
- Kinase Library reference schema loading, motif scoring, reference display-ambiguity policy handling, and KinaseWorkflow
  integration.
- ssGSEA-style kinase substrate-enrichment activity scoring, method-specific activity diagnostics, and method-neutral
  activity result matrices.
- MaxQuant phosphosite and FragPipe/PTMProphet importers on top of a shared phosphosite importer foundation, including
  importer validation, fixtures, documentation, and examples.
- fixed-effect differential design contracts covering paired policy defaults, fixed block terms, design-matrix
  construction, validation, execution, and provenance.
- linear batch-residualisation preprocessing, including configuration, metadata resolution, validation, reports, and
  integration into dataset preprocessing.
- protein-aware preparation preprocessing, including site mapping, sample-alignment diagnostics, result models, and
  executable workflow documentation.
- native offline enrichment analysis with gene/PTM set collections, GMT/CSV/TSV readers, ORA execution, p-value
  correction, request/result contracts, validation, and public workflow docs.
- imputation observation metadata, deterministic KNN imputation regression coverage, and imputation-aware differential
  safety/support contracts.
- ADR-0023 through ADR-0029 plus expanded importer, reference-bundle, enrichment, workflow, scientific-scope, and testing
  documentation.
- regression coverage for `site_key` identity across dataset construction, kinase, differential, signalome, bundle
  reconstruction, public output-table boundaries, importers, enrichment, fixed-effect differential designs, batch
  correction, and protein-aware preparation.

### Changed

- analysis-ready datasets and workflows now operate on encoded `site_key` indexes while preserving `display_id` in
  site-level outputs for human-readable reporting.
- split dataset convention normalisation and site-sequence resolution into focused collaborators for metadata
  normalisation, total-matrix handling, conflict resolution, diagnostics, and request building.
- tightened kinase, differential, and signalome workflow contracts around explicit `site_key` identity and metadata
  coherence.
- moved technical-replicate aggregation out of the differential validator and into dedicated workflow aggregation logic.
- treated `protein_id` as optional source/workflow metadata at the base dataset boundary, with completeness enforced only
  by workflows that require protein grouping such as signalome.
- split differential computation, interpretation, public result construction, and provenance responsibilities into more
  explicit workflow contracts.
- expanded public request/result validation boundaries, duplicate sample-metadata rejection, duplicate site-key
  resolution policies, dataframe/payload snapshot helper constraints, and strict output-table identity checks.
- preferred `KinaseActivityResult.activity_matrix` and method-neutral `substrate_count_matrix` for activity outputs while
  keeping legacy accessors during the deprecation window.
- tightened bundled-reference runtime policy, PhosR-inspired scope wording, unsupported-support-claim guards, and
  semi-public `phospy.science` import policy documentation.
- reorganised workflow API documentation into dedicated kinase, differential, signalome, and enrichment pages and
  refreshed README, quickstart, examples, MkDocs navigation, maintenance docs, and testing audit assets.
- stabilised CI performance contracts and Pyright formatting/typing coverage.
- expanded strict typing across dataset, validation, prediction, differential, kinase, and signalome boundaries.

### Deprecated

- `load_enrichment_sets_gmt`, `load_enrichment_sets_table`, `load_enrichment_sets_csv`, and
  `load_enrichment_sets_tsv` now emit `DeprecationWarning`; migrate to the matching `read_enrichment_sets_*`
  functions.
- `KinaseActivityResult.activity_scores` and `KinaseActivityResult.weighted_activity` now emit
  `DeprecationWarning`; migrate to `KinaseActivityResult.activity_matrix`.
- bare motif sequence strings passed to `build_motif_library_from_sequences` now emit `DeprecationWarning`; migrate to
  `ExplicitMotifSequence` values or structured mapping entries with stable `reference_id`, optional `site_id`,
  `kinase`, and `sequence` fields.
- Post-hoc peptide-to-site differential aggregation is not a supported production route. Resolve peptide evidence at
  sample-intensity level before `DifferentialAnalysisWorkflow`; any future public post-hoc support requires a separate
  scientific design with executable mapping semantics and coherent combined inference.
- `TechnicalReplicateResolver` now emits `DeprecationWarning` when constructed or run; migrate low-level callers to
  `TechnicalReplicateAggregationPlanner` plus `TechnicalReplicateAggregator`, or use `DifferentialAnalysisWorkflow` for
  normal workflow execution.

### Removed

- BREAKING: removed legacy provenance and saved-bundle compatibility paths. PhosPy now supports only the current
  provenance and bundle schemas. Bundles or provenance payloads generated by older development versions may need to be
  regenerated.
- removed internal constructed-site-ID fallbacks, site-matrix compatibility wrappers, and unused signalome compatibility
  primitive helpers.

### Fixed

- rejected unsafe display-ID fallbacks, mismatched explicit builder `site_key` values, and semantic `site_key`/metadata
  incoherence at dataset and public result boundaries.
- resolved duplicate phosphosite handling by protein-scoped `site_key` identity instead of display labels, allowing
  repeated human-readable `display_id` values under unique rows.
- preserved `site_key` and `display_id` through workflow outputs and validated encoded site keys in signalome assignment
  tables.
- accepted NumPy integer phosphosite positions in site-key building and tightened strict `position`/`site_position`
  metadata validation.
- hardened differential result invariants and numerical edge cases, including public result identity coherence.
- pinned BH multiple-testing semantics to finite p-values and added explicit infinite-value coverage.
- fixed public API `__all__` compatibility exports and made request validation boundaries explicit.
- hardened MaxQuant and FragPipe/PTMProphet importers with realistic edge-case fixtures and dataset handoff regression
  coverage.
- preserved protein-aware preparation boundaries before modelling support and constrained unsupported PhosR-style
  SPS/RUV-III, ComBat, mixed-effect, and external enrichment support claims.
- tightened bundled rat reference provenance/licence metadata, Kinase Library workflow requirements, and motif-scoring
  support-boundary documentation.
- moved differential imputation summary logic behind a dataset-domain API and added direct dataset invariant tests for
  imputation observation-mask alignment.
- regenerated testing audit documentation and stabilised performance-contract expectations.

## [1.5.2] - 2026-05-22

### Added

- explicit KSEA z-score activity scoring, shared threshold-membership policy handling, and condition-specific
  `activity_substrate_counts` reporting.
- native limma-style moderated differential analysis as a first-class workflow, including robust eBayes trend
  moderation, explicit quantitative meaning/provenance, and technical replicate aggregation policies.
- peptide-evidence and multi-site ambiguity models with policy-driven peptide-to-site aggregation integrated into
  dataset construction.
- FASTA-backed site-sequence resolution components with configurable conflict policies and durable preprocessing/kinase
  provenance reporting.
- stricter phosphosite identity/localisation contracts, sequence provenance, and workflow scientific-eligibility
  reporting surfaces.
- opt-in missing-data preprocessing policies for MinProb and KNN imputation, plus explicit forbid-path diagnostics and
  preprocessing readiness reporting.
- structured identifier normalisation provenance and conflict diagnostics across dataset ingestion and reference-table
  boundaries.
- schema-aware table readers with strict metadata/numeric parsing and explicit exact-vs-tolerance table hash metadata.
- expanded signalome clustering components (candidate scoring/selection, module selection, tree building, scale guards,
  and backend diagnostics schemas) with explicit policy records.
- expanded scientific and governance docs, including ADR-0016 through ADR-0022, testing audit assets, workflow
  contracts, and a PhosR compatibility/scope matrix.

### Changed

- reorganised domain implementation under `phospy.science` and moved internal contract ownership from `phospy.api` into
  dedicated `phospy.contracts` modules.
- split preprocessing configuration and processing-state responsibilities into focused modules/packages, with an
  authoritative stage registry and stricter diagnostics parsing.
- split dataset-builder and preprocessing orchestration responsibilities into focused collaborators with stricter
  `site_sequence` and sample-metadata contract enforcement.
- refactored kinase and signalome workflow orchestration into dedicated runner/result/provenance collaborators for
  clearer ownership boundaries.
- promoted high-impact scientific/workflow behaviour toggles to explicit enum-backed policy models with stricter public
  validation boundaries.
- expanded strict typing and CI quality gates (Pyright coverage, realistic performance/data-scale benchmark contracts,
  and broader boundary/parity regression suites).
- refreshed docs, examples, and MkDocs structure/styling to match the current public API and scientific-scope claims.

### Removed

- removed the legacy `phospy` console-script CLI entry point and retired obsolete CLI workflow docs/tests.

### Fixed

- deterministic provenance hashing with typed label/index handling, explicit structure hashing, and composite
  stage-hash compatibility support.
- MinProb preprocessing stability by column identity plus preserved stage ordering and row-median provenance persistence.
- duplicate/conflict handling for site identifiers and reference accession normalisation, including explicit
  post-normalisation conflict/duplicate reporting.
- stricter scientific matrix guard behaviour (forbid-policy enforcement, bool-frame rejection, and fail-fast invalid
  preprocessing metadata handling).
- fixed centred site-sequence validation and phosphosite identity collision handling, and removed duplicate
  analysis-ready validation paths.
- enforced established log2 intensity scale before differential `logFC` emission and prevented unaudited
  intensity-scale establishment.

## [1.5.1] - 2026-04-29

### Added

- typed run provenance with deterministic table fingerprints, persisted stage-table fingerprints, and bundle
  round-trip support.
- preprocessing provenance surfaces for duplicate/conflict reporting, comparison sidecar stats, row-audit
  filtering, and site/protein context tables.
- opt-in preprocessing lanes for log2, median centering, and quantile processing with explicit provenance
  reporting.
- lightweight internal table-schema wrappers and enforced public output schemas for signalome assignments,
  modules, and network tables.
- a pluggable signalome clustering backend protocol with `exact_python` and `scipy_hierarchical` engines,
  backend-aware reporting, and parity/contract coverage.
- strict motif sequence validation, explicit total-protein identity mapping validation, and quantitative-meaning
  export audits across user-facing payloads.
- performance-contract docs, benchmark scripts, and CI regression coverage for preprocessing and signalome
  clustering.
- pinned CI constraints and a Pyright gate for core scientific/API modules.

### Changed

- Split public API config models into focused modules and replaced overloaded clustering/backend configuration
  terminology with explicit engine/policy naming.
- Replaced `TransformationState` with explicit intensity-scale and processing-state models throughout preprocessing and
  bundle serialization.
- Refactored signalome workflow and clustering internals into focused components with centralised dispatch/diagnostics
  helpers and stricter guard ordering.
- Tightened API/workflow boundary behaviour to fail fast on invalid states (including invalid `module_count`) instead of
  silently repairing or clamping inputs.
- Consolidated user-facing docs into a flatter `docs/` layout and refreshed examples against the current public API.

### Fixed

- total-protein correction scale semantics and enforced strict versioned diagnostics state during bundle load/save
  paths.
- signalome backend/tree guard contracts, including explicit module-count provenance and failure ordering.
- score-preconditioning site-index retention and preserved undefined signalome correlation states in outputs.

## [1.5.0] - 2026-04-22

### Release Overview

- Clarified the supported product shape: build an analysis-ready dataset, run kinase scoring/prediction, and optionally
  run signalome analysis.
- Kept the public API centred on `run(request)` workflow entrypoints.
- Made `phospy.api` the main import surface for requests, configs, results, enums, references, and public exceptions.

### Scientific Scope

- Bundled runtime references are rat-only in this release.
- `ReferencePreset.AUTO` resolves bundled data for rat datasets.
- Human and mouse workflows require a caller-supplied `ReferenceBundle`.
- Kinase scoring and prediction keep fixture-backed parity checks on explicit comparison surfaces.
- Activity output is documented as thresholded substrate-mean activity and weighted activity, not full KSEA enrichment.
- Signalome requires explicit `site_metadata.protein_id` for every interpreted site.

### Documentation

- Release notes: `docs/release-notes.md`.
- Main user docs: `docs/quickstart.md`, `docs/api/guide.md`, `docs/cli.md`, `docs/validation.md`, and
  `docs/output_bundles.md`.
- Scientific and maintainer docs: `docs/scientific-coverage.md`, `docs/parity.md`, `docs/performance.md`, and
  `docs/maintenance.md`.

## [1.4.0] - 2026-04-15

### Added

- Added `ReferenceBundle` contracts for bundled and caller-supplied reference handling.
- Added the strict `AnalysisReadyPhosphoDataset` boundary.
- Added a shared `KinaseWorkflow` path and broader workflow validation coverage.

### Changed

- Reorganised public workflows, dataset construction, validation, preprocessing, reference handling, and result models
  into clearer package areas.
- Made scientific preprocessing policies explicit and configurable.
- Improved prediction and signalome hot paths through dataframe-copy reduction and vectorised processing where
  appropriate.

### Fixed

- Tightened comparison validation, activity scoring validation, prediction-matrix validation, and output publisher
  recovery-path validation.

## [1.2.3] - 2026-04-09

### Added

- Added public workflow coverage for prediction matrix generation and signalome construction.
- Added structured signalome result outputs for downstream analysis.
- Added parity documentation and benchmark tooling for supported comparison surfaces.

### Changed

- Reorganised validation by validation type.
- Clarified prediction mode behaviour and release thresholds.
- Added smoke coverage for documented public workflow examples.

### Fixed

- Repaired benchmark output path handling.
- Updated README and workflow examples to match the supported API at the time.

## [1.2.1] - 2026-04-04

### Documentation

- Simplified README and docs pages so the main workflows were easier to find.
- Aligned API docs with current public classes, methods, CLI options, and output files.

## [1.0.0] - 2026-03-26

### Scope

- First supported PhosPy release.
- Covered core preprocessing, kinase analysis, a small public API, and CLI support for the initial workflow lane.

[Unreleased]: https://github.com/falconsmilie/phospy/compare/v1.8.1...HEAD
[1.8.1]: https://github.com/falconsmilie/phospy/compare/v1.8.0...v1.8.1
