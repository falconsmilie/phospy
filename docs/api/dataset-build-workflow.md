# Build an Analysis-Ready Dataset

An analysis-ready dataset brings quantitative phosphosite measurements together
with the scientific context that PhosPy workflows need. Building one is the
boundary where PhosPy aligns the input tables, applies the preprocessing you
request, validates the result, and records how it was prepared.

This walkthrough starts with the smallest site-level build: one intensity table
and one aligned metadata table. Run the Python blocks in order in one notebook
or script. Each block continues from the values created before it.

## Start With the Intensity Table

A phosphosite is an amino-acid position on a protein that may carry a phosphate
group. The `phospho` table stores its measured abundance. Each row is one
phosphosite, and each column is one sample. These example values are positive
intensities on a linear scale.

```python
import pandas as pd

phospho = pd.DataFrame(
    {
        "control_1": [1000.0, 900.0],
        "control_2": [1050.0, 880.0],
        "treated_1": [1800.0, 930.0],
        "treated_2": [1750.0, 920.0],
    },
    index=["MAPK14;Y182;", "GSK3A;S21;"],
)
```

The row labels are readable phosphosite labels. `MAPK14;Y182;`, for example,
means tyrosine (`Y`) at position 182 of the protein represented here by
`MAPK14`.

## Add the Site Metadata

Intensity values do not contain enough biological context on their own. The
`site_metadata` table provides one descriptive row for each phosphosite:

- `gene_symbol` is the readable gene name.
- `site` identifies the modified amino acid and its position.
- `site_sequence` is the surrounding amino-acid sequence, which sequence-based
  workflows use to interpret the site.
- `protein_id` supplies the protein identity used by this example.
- `localisation_confidence` records how confidently the phosphate group was
  assigned to that position.

```python
site_metadata = pd.DataFrame(
    {
        "gene_symbol": ["MAPK14", "GSK3A"],
        "site": ["Y182", "S21"],
        "site_sequence": [
            "LDFGLARHTDDEMTGYVATRWYRAPEIMLNW",
            "PSGGGPGGSGRARTSSFAEPGGGGGGGGGGP",
        ],
        "protein_id": ["MAPK14", "GSK3A"],
        "localisation_confidence": [0.95, 0.94],
    },
    index=phospho.index,
)
```

The metadata index is copied from `phospho`, so the two tables describe the
same rows in the same order. PhosPy checks this alignment during the build.

## Establish the Intensity Scale

PhosPy needs an established intensity scale before it can return an
analysis-ready dataset. Because this example begins with positive linear
values, ask PhosPy to calculate `log2(value + pseudocount)`. The default
pseudocount is `1.0`.

```python
from phospy.api.advanced import DatasetIntensityTransformConfig

intensity_transform = DatasetIntensityTransformConfig(policy="log2")
```

A log2 scale makes multiplicative differences additive. This is the required
scale for some downstream workflows, but it does not by itself establish
phosphorylation occupancy or a biological mechanism.

## Set the Localisation Requirement

Localisation confidence describes how strongly the evidence supports one
specific modified position. This configuration reads the
`localisation_confidence` column and retains sites whose value is at least
`0.75`.

```python
from phospy.api import DatasetLocalisationConfig

localisation = DatasetLocalisationConfig(
    mode="require_threshold",
    confidence_column="localisation_confidence",
    min_confidence=0.75,
)
```

Both example sites pass. The threshold is an example choice, not a universal
scientific recommendation. Choose it to match the localisation method and the
analysis plan for your study.

## Group the Preprocessing Choices

`DatasetPreprocessingConfig` collects the policies that the builder should
apply together. Only the two choices introduced above differ from the other
conservative defaults in this example.

```python
from phospy.api import DatasetPreprocessingConfig

preprocessing_config = DatasetPreprocessingConfig(
    intensity_transform=intensity_transform,
    localisation=localisation,
)
```

## Describe the Dataset

A `DatasetBuildRequest` records the inputs, organism, and preprocessing choices
for one build. Creating the request does not read, transform, or validate the
tables yet. `Organism.RAT` states the species represented by this example and
becomes part of the dataset's scientific context.

```python
from phospy.api import DatasetBuildRequest, Organism

dataset_request = DatasetBuildRequest(
    phospho=phospho,
    site_metadata=site_metadata,
    organism=Organism.RAT,
    preprocessing_config=preprocessing_config,
)
```

## Build the Dataset

The builder is the supported path from user inputs to an
`AnalysisReadyPhosphoDataset`. Its `run()` method validates the request, aligns
the tables, applies the configured preprocessing, and records provenance for
the returned dataset.

```python
from phospy.api import AnalysisReadyDatasetBuilder

builder = AnalysisReadyDatasetBuilder()
dataset = builder.run(dataset_request)
```

## Inspect the Dataset

Check the dimensions, sample order, intensity scale, organism, and a compact
site summary before using the dataset in another workflow. Data-frame
properties return defensive snapshots, so inspecting or changing an exported
table does not mutate the dataset held by PhosPy.

```python
dataset_shape = dataset.phospho.shape
sample_labels = dataset.phospho.columns.tolist()
intensity_scale = dataset.intensity_scale_state.label
organism = dataset.organism.value if dataset.organism is not None else None
site_summary = dataset.site_metadata.loc[
    :, ["display_id", "gene_symbol", "site", "localisation_confidence"]
].reset_index(drop=True)
provenance_workflow = (
    dataset.provenance.workflow_name if dataset.provenance is not None else None
)

print("Phosphosites by samples:", dataset_shape)
print("Samples:", sample_labels)
print("Intensity scale:", intensity_scale)
print("Organism:", organism)
print(site_summary)
print("Provenance workflow:", provenance_workflow)
```

The exact output is:

```text
Phosphosites by samples: (2, 4)
Samples: ['control_1', 'control_2', 'treated_1', 'treated_2']
Intensity scale: log2
Organism: rat
     display_id gene_symbol  site  localisation_confidence
0  MAPK14;Y182;      MAPK14  Y182                     0.95
1    GSK3A;S21;       GSK3A   S21                     0.94
Provenance workflow: dataset_builder
```

`display_id` preserves the readable input label. The builder also establishes
the strict protein-scoped row identity required by PhosPy workflows and stores
it in the built tables. You do not need to construct that identity yourself for
this input route.

## Understand the Main Validation Boundaries

The first build succeeds because its inputs satisfy several important
boundaries:

| Boundary | What the Builder Requires |
| --- | --- |
| Table alignment | `phospho` and `site_metadata` describe the same rows; optional sample metadata and total-protein data must also align with the relevant sample labels. |
| Quantitative values | The intensity matrix is numeric and finite after the selected missing-data policy. A linear scale cannot contain negative abundance values. |
| Site context | Each retained row resolves to a protein-scoped serine, threonine, or tyrosine position and has usable `site_sequence` context. |
| Localisation | In `require_threshold` mode, the confidence column must exist and contain valid, non-missing values at or above `min_confidence`. |
| Duplicate sites | Rows that resolve to the same strict site identity fail by default because choosing or combining them is a scientific decision. |

PhosPy raises a public input or validation error when one of these boundaries
fails. Correct the table or choose an explicit supported policy rather than
changing the data only to silence validation.

The remaining sections are reference material for larger or less direct input
routes. You do not need them to understand the first successful build.

## Use Other Supported Input Tables

`DatasetBuildRequest` accepts pandas data frames or paths to `.csv`, `.tsv`,
`.txt`, and `.parquet` files. CSV, TSV, and TXT files use the first column as
the row index.

| Table | Shape | Purpose | Main Requirements |
| --- | --- | --- | --- |
| `phospho` | Sites × samples | Quantitative phosphosite matrix. | Numeric values; unique sample columns; row labels aligned with `site_metadata`. |
| `site_metadata` | Sites × fields | Site, sequence, protein, and localisation context. | Must align with phospho rows and provide enough information to derive strict `site_key` values. |
| `sample_metadata` | Samples × fields | Descriptive labels and preprocessing metadata. | Index must align with phospho columns; column names must be unique. |
| `total` | Proteins × samples | Optional total-protein matrix. | Sample columns must align with phospho columns. |
| `peptide_evidence` | Peptides × fields | Alternative peptide-evidence input lane. | Requires explicit intensity columns and multi-site handling. |

Text metadata is preserved as text: values such as `"NA"` and identifiers with
leading zeros are not silently converted. Quantitative tables must contain
numeric cells; invalid cells fail with row and column context.

`sample_metadata` does not define a differential design automatically. The
[differential workflow](differential-analysis.md) uses an explicit
`ExperimentalDesign` and `Contrast` objects.

## Understand Site Identity

Readable labels such as `MAPK14;Y182;` are useful for display, but the same
label can refer to different proteins or isoforms. The finished dataset
therefore separates three pieces of information:

- `site_key` is the unique, protein-scoped row index used by workflows.
- `display_id` is the readable `GENE;SITE;` label.
- `site_sequence` supplies the sequence context around the modified residue.

Duplicate `display_id` values remain valid when the corresponding `site_key`
values differ. Duplicate rows that resolve to the same `site_key` are a
scientific ambiguity and fail by default. Select a non-error duplicate-site
policy only when choosing or aggregating those rows is scientifically
justified, then inspect the duplicate-resolution report.

For routine construction, use the builder. Direct
`AnalysisReadyPhosphoDataset` construction raises immediately. The
advanced/trusted route,
`AnalysisReadyPhosphoDataset.from_trusted_tables(...)`, is for callers that
already own fully validated analysis-ready tables, complete typed assertions,
and provenance-linked fingerprints. It is not a shortcut around the builder.

## Review the Full Request Contract

Create a `DatasetBuildRequest`.

| Parameter | Type | Required or Default | Description | Main Constraint |
| --- | --- | --- | --- | --- |
| `phospho` | `pandas.DataFrame`, `str`, `Path`, or `None` | Required for `site_level_resolved` | Site-by-sample intensity matrix. | Must align with `site_metadata`. |
| `site_metadata` | `pandas.DataFrame`, `str`, `Path`, or `None` | Required for `site_level_resolved` | Site and protein metadata. | Must provide or safely support derivation of analysis-ready identity and `site_sequence`. |
| `sample_metadata` | `pandas.DataFrame`, `str`, `Path`, or `None` | `None` | Sample metadata used by selected preprocessing policies. | Index must align with phospho columns. |
| `total` | `pandas.DataFrame`, `str`, `Path`, or `None` | `None` | Total-protein matrix. | Used only by total-protein correction or protein-aware preparation. |
| `site_resolution_mode` | `str` | `"site_level_resolved"` | Selects site-level or peptide-evidence input. | Supports `"site_level_resolved"` and `"peptide_evidence"`. |
| `peptide_evidence` | `pandas.DataFrame`, `str`, `Path`, or `None` | Required for `peptide_evidence` | Peptide-level evidence table. | Must contain the metadata needed for peptide-to-site interpretation. |
| `peptide_evidence_sample_intensity_columns` | `tuple[str, ...]` or `None` | Required for `peptide_evidence` | Names the quantitative sample columns in `peptide_evidence`. | Values must be unique and present. |
| `peptide_site_mapping` | `pandas.DataFrame`, `str`, `Path`, or `None` | `None` | Optional explicit peptide-to-site mapping. | Must agree with the selected resolution policy. |
| `multi_site_policy` | `str` or `None` | Required when ambiguous peptide evidence is possible | Controls ambiguous multi-site peptides. | Use one of the supported policies listed below. |
| `allow_opaque_site_values` | `bool` | `False` | Allows site values outside strict serine, threonine, or tyrosine residue/position notation. | Enable only for a documented nonstandard use case. |
| `organism` | `Organism` or `None` | `None` | Species represented by the dataset. | Must agree with supplied identity metadata. |
| `preprocessing_config` | `DatasetPreprocessingConfig` | `DatasetPreprocessingConfig()` | Groups dataset preprocessing policies. | Incompatible stages fail before construction. |
| `input_intensity_scale` | `IntensityScaleKind`, `str`, or `None` | `None` | Declares an already established `"linear"` or `"log2"` scale when no transform establishes it. | Suspicious declarations fail by default. |
| `allow_suspicious_declared_input_intensity_scale` | `bool` | `False` | Allows dataset construction with a suspicious declared log2 scale while retaining recorded warnings. | Applies only to dataset construction; use only when independent evidence supports the declaration. |
| `quantitative_meaning` | `QuantitativeMeaning`, `str`, or `None` | `None` | Declares what the supplied matrix represents. | Must agree with the established scale and cannot claim an operation PhosPy did not perform. |
| `corrected_preprocessing_output` | `CorrectedPreprocessingOutput` or `None` | `None` | Supplies externally corrected output created with `phospy.api.advanced.create_external_corrected_preprocessing_output`. | Cannot be combined with downstream matrix-changing preprocessing stages or another correction operation. |

Constructing the request stores these choices. Validation happens when
`AnalysisReadyDatasetBuilder().run(request)` is called.

## Choose Other Preprocessing Policies

`DatasetPreprocessingConfig` keeps related policies together. Defaults are
conservative: no transform, no normalisation, no correction, missing values
forbidden, and localisation required at 0.75.

| Configuration Group | Default | Purpose |
| --- | --- | --- |
| `intensity_transform` | `policy="identity"` | Keeps values unchanged or applies a log2 transform. |
| `normalisation` | `policy="none"` | Keeps distributions unchanged, median-centres samples, or applies quantile normalisation. |
| `missing_data` | `policy="forbid"` | Rejects missing values or applies a selected imputation method. |
| `group_coverage_filter` | `enabled=False` | Filters rows by finite-value coverage within sample groups. |
| `localisation` | `mode="require_threshold"` | Enforces localisation evidence at dataset build time. |
| `batch_correction` | `method="none"` | Applies fixed-effect residualisation or explicit native SPS/RUV-style correction. |
| `total_protein_correction` | `policy="none"` | Optionally subtracts matched log2 total-protein values. |
| `protein_aware_preparation` | `policy="disabled"` | Prepares aligned phosphosite/protein model inputs without changing intensities. |
| `site_matrix` | `policy="as_input"` | Controls duplicate-site handling and optional metadata-based construction. |
| `site_sequence_resolution` | no FASTA path | Optionally validates or fills sequences from a local FASTA file. |
| `comparisons` | `policy="none"` | Optionally builds descriptive pairwise comparison columns. |
| `ruv_readiness` | `enabled=False` | Records report-only readiness metadata; it does not modify the matrix. |

Common presets are available as
`DatasetPreprocessingConfig.strict()` and
`DatasetPreprocessingConfig.from_raw_phosphosite_table()`.

<details markdown="1">
<summary><strong>Common Preprocessing Parameters</strong></summary>

### Intensity Transform

`DatasetIntensityTransformConfig` accepts `policy="identity"` or
`policy="log2"`. For log2 transformation, `pseudocount` defaults to 1.0 and
must be finite and nonnegative.

When you keep the identity policy, declare the supplied scale explicitly:

```python
from phospy.api import IntensityScaleKind

request = DatasetBuildRequest(
    phospho=phospho,
    site_metadata=site_metadata,
    input_intensity_scale=IntensityScaleKind.LINEAR,
)
```

A suspicious declared log2 scale fails by default rather than being silently
accepted or transformed again. Any deliberate override is recorded in the
preprocessing report and provenance.

This is a two-stage acknowledgement for scale-sensitive analysis.
`DatasetBuildRequest.allow_suspicious_declared_input_intensity_scale=True`
permits dataset construction and preserves the suspicious-scale warning; it
does not authorize downstream workflows. A downstream workflow may validate
the declaration independently. In particular, differential analysis that
produces `logFC` requires its own explicit acknowledgement with
`DifferentialAnalysisConfig.allow_suspicious_declared_input_scale=True`.

### Normalisation

`DatasetNormalisationConfig.policy` supports:

| Value | Effect |
| --- | --- |
| `"none"` | Keeps sample distributions unchanged. |
| `"median_center"` | Subtracts each sample's median. |
| `"quantile"` | Makes sample columns share one empirical distribution. |

Use quantile normalisation only when that distributional assumption is
scientifically appropriate.

### Missing Data

`DatasetMissingDataConfig.policy` supports:

| Value | Main Parameters | Notes |
| --- | --- | --- |
| `"forbid"` | None | Fails when missing values remain. |
| `"impute_row_median"` | `min_observed_values`, `input_scale` | Replaces missing cells with the row median after the row passes the observation threshold. |
| `"impute_minprob"` | `q`, `width`, `seed`, `max_missing_fraction_per_row`, `input_scale` | Stochastic lower-tail imputation; set a seed for reproducibility. |
| `"impute_knn"` | `k`, `distance`, `max_missing_fraction_per_row`, `input_scale`, `no_overlap_policy` | KNN imputation with explicit missingness limits. |
| `"impute_group_aware"` | `group_column`, `min_partial_observed_fraction`, `min_reference_observed_fraction`, `q`, `width`, `seed`, `k`, `distance`, `input_scale`, `no_overlap_policy` | Log2-only, seeded-stochastic routing to KNN or MinProb using aligned sample metadata. Unsupported rows are dropped first; both mechanisms consume the same original retained matrix. `no_overlap_policy` defaults to `"error"` and no other value is accepted. |

The dataset retains observation metadata so downstream workflows can distinguish
originally observed values from imputed replacements.

!!! warning "Differential analysis rejects imputed datasets by default"
    Choosing `"impute_row_median"`, `"impute_minprob"`, `"impute_knn"`, or
    `"impute_group_aware"` can produce an analysis-ready dataset that carries
    imputed cells. Successful dataset construction does not itself authorise
    differential testing of those values. If the resulting dataset carries any
    imputed cells, `DifferentialAnalysisWorkflow` rejects it under its default
    configuration. Before choosing an imputation policy, review the
    [Missing, Imputed, and Authoritative Matrix Policy](differential-analysis.md#missing-imputed-and-authoritative-matrix-policy)
    and decide whether to supply a non-imputed dataset or explicitly use the
    feature-level `"withhold_imputed_features"` policy.

#### Group-Aware KNN + MinProb

`policy="impute_group_aware"` exists for experiments where forcing every
eligible missing cell through one whole-matrix mechanism would ignore useful
experimental-group structure. PhosPy uses **observed missingness patterns to
select an imputation model**. It cannot determine whether an individual missing
value is truly missing at random (MAR) or missing not at random (MNAR).

The policy requires `sample_metadata`, with its index aligned exactly to the
phospho sample columns, and an explicit `group_column` containing a non-missing,
non-blank group label for every sample. Groups are not inferred from sample
names. Routing uses the original observation pattern before any values are
imputed:

- A group that is partially observed routes its missing cells to KNN only when
  its observed replicate fraction is at least
  `min_partial_observed_fraction`.
- A group that is completely unobserved routes its cells to MinProb only when
  another group for the same phosphosite has an observed replicate fraction at
  least `min_reference_observed_fraction`. This route adopts a left-censored
  missingness assumption; it does not establish MNAR for any cell.
- A fully observed group needs no imputation. If any group in a row is an
  unsupported partial or unsupported fully missing case, the entire row is
  conservatively dropped instead of being forcibly imputed.

Configure KNN with `k` and `distance="nan_euclidean"`. Group-aware KNN also
requires `no_overlap_policy="error"` (the omitted value resolves to
`"error"`): a target without an overlapping observed donor fails with
site/cell context, and the standalone KNN column-mean fallback is unavailable.
Configure MinProb with `q`, `width`, and `seed`. Both observed-fraction
thresholds must satisfy `0 < value <= 1`. The standalone row filter
`max_missing_fraction_per_row` does not apply because routing owns row
eligibility.

The complete input to this mixed policy must be on an established log2 scale.
A configured log2 transform therefore runs before group-aware imputation; input
declared as already log2 does not need another transform. The policy is recorded
as seeded-stochastic because MinProb is one of its configured mechanisms, even
when a particular dataset routes no cells to MinProb. Reusing the same input,
configuration, and integer `seed` makes the random draws reproducible.

KNN and MinProb each consume an independent copy of the same original retained
matrix, so one mechanism's synthetic values never become evidence or numerical
input for the other. Preprocessing provenance and row audit records preserve
the selected policy, resolved groups, thresholds, seed, routing classifications,
target-mask evidence, and per-row mechanism assignment. The dataset observation
mask is also preserved: `True` means originally observed and `False` means
imputed. Mechanism-specific routing masks remain diagnostic details and are not
public API objects.

```python
from phospy.api.advanced import DatasetMissingDataConfig

missing_data = DatasetMissingDataConfig(
    policy="impute_group_aware",
    group_column="condition",
    min_partial_observed_fraction=0.6,
    min_reference_observed_fraction=0.6,
    k=5,
    distance="nan_euclidean",
    q=0.01,
    width=0.3,
    seed=12345,
    input_scale="log2",
    no_overlap_policy="error",
)
```

These values are a concise configuration example, not universally optimal
scientific defaults. Choose thresholds and imputation parameters for the
experimental design and analysis plan.

PhosR's `scImpute` is not KNN: it uses within-condition site-specific
imputation for partially observed groups, while PhosR uses a separate paired-tail
strategy for asymmetric missingness. PhosPy's group-aware KNN + MinProb policy
follows the same broad principle of separating missingness patterns, but is not
a numerical reimplementation or parity claim for PhosR `scImpute`/`ptImpute`.
Standalone missing-data policies retain their existing behaviour and do not
consume sample metadata merely because this policy does.

### Group Coverage Filter

`DatasetGroupCoverageFilterConfig` uses `sample_metadata[group_column]` to keep
rows with sufficient finite observations in a requested number of groups.
Choose either `min_finite_observations_per_group` or
`min_finite_fraction_per_group`, then set `min_groups_passing_threshold`.
PhosPy does not infer groups from sample names.

### Localisation

`DatasetLocalisationConfig` accepts:

| Mode | Meaning |
| --- | --- |
| `"require_threshold"` | Requires every retained row to contain a valid confidence value at or above `min_confidence`. |
| `"allow_missing_with_waiver"` | Allows missing evidence only with a nonempty `waiver_reason`. |
| `"ignore"` | Deliberately ignores localisation evidence. |

The strict mode fails when the confidence column is absent, values are invalid
or missing, or any retained value is below `min_confidence`.

</details>

<details markdown="1">
<summary><strong>Site Construction, Sequences, and Comparisons</strong></summary>

### Site Matrix

`DatasetSiteMatrixConfig` controls how rows become a site matrix.

| Parameter | Default | Supported Values |
| --- | --- | --- |
| `policy` | `"as_input"` | `"as_input"`, `"build_from_metadata"` |
| `duplicate_site_policy` | `"error"` | `"error"`, `"max_mean_signal"`, `"first"`, `"aggregate_mean"`, `"aggregate_median"` |
| `missing_data_policy` | `"drop_any_missing"` | `"drop_any_missing"` |
| `minimum_observed_values` | `None` | Must remain `None` at the strict public boundary. |

The default rejects duplicate `site_key` rows. When you choose a non-error
policy, inspect `dataset.preprocessing_report.duplicate_site_resolution` and
`dataset.preprocessing_report.metadata_conflicts`.

### Site-Sequence Resolution

`DatasetSiteSequenceResolutionConfig` can validate, fill, or replace
`site_sequence` values from a local FASTA file.

| Parameter | Default | Supported Values or Meaning |
| --- | --- | --- |
| `fasta_path` | `None` | Local FASTA path; no online lookup occurs. |
| `mode` | `"validate_existing_and_fill_missing"` | Also supports `"fill_missing_only"`, `"validate_existing_only"`, and `"replace_existing"`. |
| `conflict_policy` | `None` | `"error"`, `"preserve_existing"`, or `"replace_existing"`. |
| `flank_size` | `7` | Residues requested on each side of the modified residue. |
| `accession_column` | `"protein_accession"` | Site-metadata accession column. |
| `site_column` | `"site"` | Site label column, such as `S939`. |

### Comparison Building

`DatasetComparisonBuildingConfig(policy="sample_metadata_pairs")` can build
pairwise dataset columns from `sample_metadata`. Use `sample_group_column` to
name the group field and `pairs` for explicit group pairs. These descriptive
comparisons do not replace the differential workflow's design and contrast
contracts.

### RUV Readiness

`ruv_readiness` diagnostics are report-only. `DatasetRuvReadinessConfig`
records whether named control-feature, replicate-group, and optional batch
columns are available. It does not select controls, estimate factors, or change
the matrix.

</details>

## Configure Batch Correction

PhosPy keeps two correction methods separate because they answer different
technical questions.

### Limited Fixed-Effect Residualisation

`linear_residualize_batch`, a limited fixed-effect residualisation, removes
configured batch terms while including condition terms in the design. It is
not ComBat, not RUV, not limma `removeBatchEffect` parity, and not mixed-effects
modelling.

```python
from phospy.api.advanced import DatasetBatchCorrectionConfig

batch_correction = DatasetBatchCorrectionConfig(
    method="linear_residualize_batch",
    batch_column="batch",
    condition_column="condition",
    preserve_condition_effects=True,
)
```

This method requires aligned `sample_metadata`. A confounded batch and condition
design fails before correction because the condition effect cannot be
preserved. Inspect `dataset.preprocessing_report.batch_correction` for its
status, observed levels, confounding-check status, matrix shapes, warnings, and
limitations.

### Native SPS/RUV-Style Correction

Native PhosPy SPS/RUV-style preprocessing correction estimates unwanted factors
from eligible control-site residuals after protected-design handling. The
caller supplies the controls, protected condition columns, missingness policy,
and number of factors. PhosPy does not fetch or silently choose controls.

Batch terms are resolved for validation and diagnostics; they are not directly
residualized as fixed effects by the native correction. This implementation is
not PhosR-equivalent SPS/RUV-III parity.

For the complete reference-preparation, SPS-discovery, control-reuse, and
correction workflow, including the reference-input contract and an end-to-end
example, see [SPS Discovery and RUV-Style Correction](sps-ruv.md). The
condition-relative log2 contract belongs to SPS **reference** datasets used for
discovery; it is not imposed on every correction target.

For the default `sps_ruv_style` method, optional `replicate_column` metadata is
checked and recorded for diagnostics and provenance only. For
`ruv_iii_style`, the column is required and defines the replicate-set mapping
used in numerical unwanted-factor estimation.

<details markdown="1">
<summary><strong>Native Correction Configuration and Safety Boundaries</strong></summary>

Control metadata is explicit. Caller-supplied controls must provide auditable
control-source metadata or field-level `metadata_missing_reason` rationale. The
audited fields include `organism`, `identifier_namespace`, source identity,
`source_version`, `license`, and `redistribution`. PhosPy rejects incompatible
organism or namespace metadata when present. Formal or external source names
require source version. Packaged controls, if added, require complete organism,
namespace, source, version, license, and redistribution metadata. PhosPy does
not infer metadata from `site_key` strings and does not fetch metadata online.

Native correction requires:

- a caller-supplied `ControlSiteSet` with auditable source metadata;
- aligned `sample_metadata` with `batch_column` and all protected
  `condition_columns`;
- an explicit `CorrectionMissingnessPolicy`;
- `n_unwanted_factors >= 1`, supported by the eligible controls and residual
  rank; and
- diagnostics plus `provenance_enabled=True`.

Multiple protected condition columns are represented as observed joint condition
strata, such as `condition=treated|timepoint=early`. This is not additive
protected-condition modelling, and the method does not fit additive
protected-condition terms. Correction runs after missing-data handling
and before downstream matrix consumers. Other stage placements are rejected.

#### Minimal Valid Native-Correction Example

Minimal valid native-correction example:

Replace the example keys with `site_key` values present in your dataset input.

```python
from phospy.api.advanced import (
    ControlSiteSet,
    ControlSiteSourceMetadata,
    CorrectionMissingnessPolicy,
    SpsRuvBatchCorrectionConfig,
)
from phospy.api import DatasetPreprocessingConfig

control_site_keys = (
    "phospy:v1|organism=rat|protein_namespace=protein_id|"
    "protein_identifier=MAPK14|residue=Y|position=182",
    "phospy:v1|organism=rat|protein_namespace=protein_id|"
    "protein_identifier=SRC|residue=Y|position=416",
)

control_source = ControlSiteSourceMetadata(
    organism="rat",
    identifier_namespace="site_key",
    source_name="manual-curated-controls",
    source_version="manual-v1",
    license="caller local use",
    redistribution="not redistributed",
)

native_correction = SpsRuvBatchCorrectionConfig(
    control_site_set=ControlSiteSet.from_site_keys(
        control_site_keys,
        source_metadata=control_source,
    ),
    batch_column="batch",
    condition_columns=("condition",),
    replicate_column="replicate",
    missingness_policy=CorrectionMissingnessPolicy(),
    n_unwanted_factors=1,
    diagnostics_enabled=True,
    provenance_enabled=True,
)

preprocessing = DatasetPreprocessingConfig(
    batch_correction=native_correction,
)
```

The example uses the default `method="sps_ruv_style"`, where replicate metadata
remains provenance/diagnostic-only. Set `method="ruv_iii_style"` to select the
separate replicate-aware estimator; `replicate_column` is then required and its
assignments directly affect correction.

The public `sps_ruv_style` workflow requires a complete correction-stage matrix
and rejects actual missing values (NaNs) before executor invocation. RUV-III can
temporarily complete governed missing cells and restores those positions after
correction, but analysis-ready construction still requires upstream missing-data
preprocessing to supply complete numeric values with an observation mask.
Upstream-imputed cells may remain identified with observation-mask provenance
through an `ObservationMask`; they are not treated as observed evidence.

```python
from phospy.api.advanced import (
    ObservationMask,
    OriginallyMissingCellTracking,
    TemporaryImputationMethod,
    TemporaryImputationPolicy,
)

mask = ObservationMask(
    feature_ids=("site_a", "site_b", "site_c"),
    sample_ids=("sample_1", "sample_2", "sample_3", "sample_4"),
    originally_missing_cells=(("site_b", "sample_2"),),
)

missingness_policy = CorrectionMissingnessPolicy(
    temporary_imputation=TemporaryImputationPolicy(
        allowed=True,
        method=TemporaryImputationMethod.ROW_MEDIAN_TEMPORARY,
        method_parameters={"min_observed_values": 2},
    ),
    originally_missing_cells_tracked_by=(
        OriginallyMissingCellTracking.OBSERVATION_MASK
    ),
    observation_mask=mask,
)
```

`TemporaryImputationMethod.ROW_MEDIAN_TEMPORARY` is a recorded correction
mechanic. It does not reclassify completed or upstream-imputed cells as observed
evidence. In RUV-III executor diagnostics, actual missing positions are restored;
they cannot be emitted as analysis-ready observed measurements.

#### Rejected Unsafe Example

Rejected unsafe example:

This configuration requests one factor from only one control site. Validation
rejects it instead of selecting fallback controls.

```python
unsafe_correction = SpsRuvBatchCorrectionConfig(
    control_site_set=ControlSiteSet.from_site_keys(
        (control_site_keys[0],),
        source_metadata=control_source,
    ),
    batch_column="batch",
    condition_columns=("condition",),
    replicate_column="replicate",
    missingness_policy=CorrectionMissingnessPolicy(),
    n_unwanted_factors=1,
    provenance_enabled=True,
)
```

Successful correction records typed provenance, selected and rejected controls,
factor diagnostics, singular values, variance summaries, observation-mask
fingerprints, warnings, and input/output matrix fingerprints.

</details>

#### Supply a Correction Run Outside PhosPy

Use `create_external_corrected_preprocessing_output(...)` when a supported
SPS/RUV-style correction was run by another tool. The factory creates the
report and passive provenance records; callers do not construct internal
reports, authority tokens, or provenance objects.

`pre_correction_matrix` must be the exact finite matrix at the correction
boundary. Its row and sample axes must match `corrected_matrix`. The example
uses `DatasetPreprocessingConfig.strict()` and an already resolved `site_key`
index so the input reaches that boundary without a matrix-changing step.
The public `ControlSiteSet`, unwanted-factor count, batch column, and protected
condition columns record the externally executed method's required scientific
inputs. PhosPy validates their internal consistency without claiming it chose
the controls or executed the correction.

```python
import pandas as pd

from phospy.api.advanced import (
    ControlSiteSet,
    ControlSiteSourceMetadata,
    CorrectedPreprocessingOutput,
    create_external_corrected_preprocessing_output,
)
from phospy.api import (
    AnalysisReadyDatasetBuilder,
    DatasetBuildRequest,
    DatasetPreprocessingConfig,
    Organism,
)

site_keys = pd.Index(
    (
        "phospy:v1|organism=rat|protein_namespace=protein_id|"
        "protein_identifier=MAPK14|residue=Y|position=182",
        "phospy:v1|organism=rat|protein_namespace=protein_id|"
        "protein_identifier=SRC|residue=Y|position=416",
    ),
    name="site_key",
)
phospho = pd.DataFrame(
    {"sample_1": (10.0, 20.0), "sample_2": (12.0, 24.0)},
    index=site_keys,
)
site_metadata = pd.DataFrame(
    {
        "gene_symbol": ("MAPK14", "SRC"),
        "protein_id": ("MAPK14", "SRC"),
        "site": ("Y182", "Y416"),
        "site_sequence": (
            ("A" * 15) + "Y" + ("A" * 15),
            ("A" * 15) + "Y" + ("A" * 15),
        ),
        "localisation_confidence": (0.95, 0.98),
    },
    index=site_keys.copy(),
)

# This frame stands in for the finite result returned by the external tool.
externally_corrected = phospho.subtract(phospho.mean(axis="columns"), axis="index")

external_controls = ControlSiteSet.from_site_keys(
    tuple(site_keys),
    source_metadata=ControlSiteSourceMetadata(
        organism="rat",
        identifier_namespace="site_key",
        source_name="external-correction-controls",
        source_version="1",
        license="caller local use",
        redistribution="not redistributed",
    ),
)

corrected_output: CorrectedPreprocessingOutput = (
    create_external_corrected_preprocessing_output(
        pre_correction_matrix=phospho,
        corrected_matrix=externally_corrected,
        method="sps_ruv_style",
        source_software="external-correction-tool",
        source_version="2.1",
        control_site_set=external_controls,
        n_unwanted_factors=1,
        batch_column="batch",
        condition_columns=("condition",),
        parameters={"centering": "external-tool-default"},
        diagnostics={"convergence": "reported_by_external_tool"},
    )
)

dataset = AnalysisReadyDatasetBuilder().run(
    DatasetBuildRequest(
        phospho=phospho,
        site_metadata=site_metadata,
        organism=Organism.RAT,
        preprocessing_config=DatasetPreprocessingConfig.strict(),
        input_intensity_scale="log2",
        corrected_preprocessing_output=corrected_output,
    )
)
```

The factory supports `"sps_ruv_style"` and `"ruv_iii_style"`, matching the
registered strict correction validators. `"ruv_iii_style"` also requires
`replicate_column`. The factory records the software name, version, controls,
unwanted-factor count, design columns, parameters, diagnostics, input/output
fingerprints, and observation state. The record identifies execution as
caller-attested and externally nonverified. PhosPy does not turn that record
into native execution provenance.

Externally supplied output is accepted only at its safe boundary. Provide it as
the only matrix-changing preprocessing input; do not combine it with
total-protein correction, site-matrix construction, normalisation, comparison
building, or a configured batch-correction operation. Construction rejects
axis changes, nonfinite values, incompatible input fingerprints, altered output
or observation-state fingerprints, unsafe stage placement, and attempts to
apply correction twice.

## Configure Total-Protein Options

`DatasetTotalProteinCorrectionConfig(policy="subtract_log_total")` calculates
log2 phosphosite minus matched log2 total protein. It requires a log2 transform,
an aligned `total` table, and explicit identity matching.

```python
from phospy.api.advanced import (
    DatasetTotalProteinCorrectionConfig,
    DatasetTotalProteinCorrectionIdentityConfig,
)

correction = DatasetTotalProteinCorrectionConfig(
    policy="subtract_log_total",
    identity=DatasetTotalProteinCorrectionIdentityConfig(
        mode="direct",
        phosphosite_key="protein_id",
        total_protein_key="__index__",
    ),
)
```

Identity configuration supports direct matching or an explicit mapping table,
strict matching, duplicate handling, and unmatched-row handling. Inspect the
processing state when you intentionally allow partial correction.

### Protein-Aware Preparation

`DatasetProteinAwarePreparationConfig` prepares aligned phosphosite and protein
model inputs and diagnostics. It does not change the phosphosite matrix, does
not subtract total protein, does not normalise intensities, and does not itself
run differential analysis. It also does not claim MSstatsPTM-style inference.

```python
from phospy.api.advanced import DatasetProteinAwarePreparationConfig

preprocessing = DatasetPreprocessingConfig(
    protein_aware_preparation=DatasetProteinAwarePreparationConfig(
        policy="prepare_model_inputs",
        protein_mapping_policy="require_unambiguous",
    )
)
```

After building the dataset:

```python
preparation = dataset.protein_aware_preparation
report = dataset.preprocessing_report.protein_aware_preparation
site_eligibility = report.site_eligibility_dataframe()
```

The experimental protein-aware differential lane consumes this dataset-owned
preparation result only when the caller explicitly selects
`DifferentialAnalysisConfig.protein_aware_model`. The ordinary differential
lane ignores the sidecar.

## Use Peptide-Evidence Input

Use `site_resolution_mode="peptide_evidence"` when the input contains
peptide-level evidence rather than resolved site rows. Ambiguous multi-site
peptides require an explicit policy.

Supported analysis-ready policies are:

- `reject`: Fail when ambiguous peptide evidence is present.
- `exclude_from_sequence_scoring`: Remove ambiguous peptide evidence before the analysis-ready dataset is built.
- `split`: Allocate ambiguous peptide evidence to strict site-level rows.

The `split` policy requires evidence that can be resolved to strict
residue/position identities for `AnalysisReadyPhosphoDataset`.

```python
import pandas as pd

from phospy.api import DatasetBuildRequest, Organism

peptide_evidence = pd.DataFrame(
    [
        {
            "peptide_row_id": "pep_joint",
            "site_id": "MAPK1;S10;",
            "unique_feature_id": "feature_joint",
            "gene_symbol": "MAPK1",
            "protein_accession": "P28482",
            "site_string": "S10,T12",
            "sample_a": 10.0,
            "sample_b": 12.0,
            "peptide_sequence": "AAAAA",
            "modified_peptide_sequence": "AA[+80]AAA",
            "multi_site": True,
            "provenance_source": "example",
            "site_sequence": "AAAAAAAAAAAAAAASAAAAAAAAAAAAAA",
            "localisation_confidence": 0.95,
        }
    ]
)

peptide_request = DatasetBuildRequest(
    site_resolution_mode="peptide_evidence",
    peptide_evidence=peptide_evidence,
    peptide_evidence_sample_intensity_columns=("sample_a", "sample_b"),
    multi_site_policy="split",
    organism=Organism.HUMAN,
    input_intensity_scale="linear",
)
```

## Inspect Other Result Properties

`AnalysisReadyDatasetBuilder.run(...)` returns an
`AnalysisReadyPhosphoDataset`. Data-frame properties return defensive snapshots,
so changing a returned table does not mutate the dataset.

| Attribute | Format | Meaning | Presence |
| --- | --- | --- | --- |
| `phospho` | `pandas.DataFrame` | Analysis-ready site-by-sample quantitative matrix indexed by `site_key`. | Always |
| `site_metadata` | `pandas.DataFrame` | Required identity, site, sequence, and scientific metadata aligned to `phospho`. | Always |
| `sample_metadata` | `pandas.DataFrame` or `None` | Aligned sample metadata supplied to the builder. | When supplied |
| `total` | `pandas.DataFrame` or `None` | Aligned total-protein input. | When supplied |
| `comparisons` | `pandas.DataFrame` or `None` | Optional builder-created comparison columns. | When configured |
| `intensity_scale_state` | `IntensityScaleState` | Established intensity scale and supporting evidence. | Always |
| `processing_state` | `DatasetProcessingState` | Typed preprocessing and quantitative-meaning state. | Always |
| `preprocessing_report` | `DatasetPreprocessingReport` or `None` | Row counts, operations, attrition, correction, sequence, and conflict diagnostics. | Built datasets normally include it |
| `imputation_observation_metadata` | Typed metadata or `None` | Originally observed versus imputed-cell evidence. | When imputation metadata exists |
| `imputation_feature_metadata` | `pandas.DataFrame` or `None` | Per-feature imputation summary. | When imputation metadata exists |
| `protein_aware_preparation` | `ProteinAwarePreparationResult` or `None` | Prepared protein-aware model inputs and report. | When configured |
| `organism` | `Organism` or `None` | Dataset species. | When established |
| `opaque_site_values_allowed` | `bool` | Whether the advanced opaque-site policy was enabled. | Always |
| `provenance` | `RunProvenance` or `None` | Inputs, parameters, stage evidence, fingerprints, and caveats. | Built datasets normally include it |
| `reference_context` | Reference context or `None` | Reference compatibility information derived from provenance. | When available |
| `trusted_construction_assertions` | `TrustedDatasetConstructionAssertions` or `None` | Evidence supplied through the advanced/trusted construction route. | Trusted-table construction only |

The most useful preprocessing report tables are:

| Attribute | Meaning |
| --- | --- |
| `row_counts` | Row counts at named preprocessing stages. |
| `operations` | Applied operations, parameters, shapes, and status. |
| `row_audit` | Row-level retention and removal reasons. |
| `duplicate_site_resolution` | How duplicate `site_key` rows were handled. |
| `metadata_conflicts` | Conflicting metadata discovered during row resolution. |
| `batch_correction` | Typed correction status and diagnostics. |
| `protein_aware_preparation` | Typed preparation report. |

### Reading the FASTA validation summary

```python
summary = dataset.preprocessing_report.site_sequence_resolution_summary()
validation = summary.fasta_validation
if validation.counts is not None:
    print(validation.counts.confirmed_supplied, "confirmed out of", validation.denominator)
else:
    print(validation.status)
```

FASTA validation checks a supplied window at the carried accession and one-based
site position. Its width is `2 * flank_size + 1`. Every in-bounds position
must match the protein residue and every position beyond either terminus must
be an underscore. For example, with flank size 2, S2 in `ASA` has the window
`_ASA_`. A differing window follows the configured conflict policy. Deriving
a missing window requires the full flank on both sides.

The UniProt benchmark fixture supplies windows for all 24 rows in its main
build. With FASTA enabled, 13 windows agree (including 4 padded windows), 1 has conflicting flanks, 3 have a
residue mismatch, and 1 position is outside the protein. Comparison is
unavailable for the other 6 rows because their accessions could not be found. The build retains the supplied windows,
so both `provided_by_input` and `final_sequence_complete_sites` are 24.

The denominator counts rows entering FASTA resolution. Each row contributes to
one outcome. A retained or replaced conflict counts as `conflicting_window`.
Mode-driven skips count as `skipped`, and a newly supplied FASTA window counts
as `filled_from_fasta`. For an `available` summary the counts sum to the
denominator. A build without FASTA reports `not_run`. Missing or incomplete
validation evidence gives `evidence_unavailable`. Both statuses omit counts.

Kinase and signalome bundles expose the same breakdown through
`processing_state.site_sequence_resolution.fasta_validation`. Older bundles
without the stage denominator report `evidence_unavailable`. In a previously
exported benchmark JSON report, a missing `fasta_validation` field likewise
means the evidence is unavailable.

## Common Problems

### The intensity scale is not established

Apply an explicit log2 transform or declare the supplied scale with
`input_intensity_scale`. Do not label raw-looking linear values as log2 merely
to pass validation.

### Localisation validation fails

Check the configured confidence column, missing values, and threshold. Use a
waiver only when the missing evidence and its scientific consequences are
understood and recorded.

### Sample metadata does not align

The `sample_metadata` index and `total` columns must match the phospho sample
columns. PhosPy does not reorder ambiguous or duplicate identifiers silently.

### Duplicate sites are rejected

Confirm whether the rows truly represent the same protein-scoped site. Choose a
non-error duplicate policy only when retaining or aggregating those rows is a
deliberate scientific decision.

### Missing values remain

The analysis-ready boundary is complete by design. Filter insufficient rows or
select an explicit imputation policy, then inspect the recorded observation
metadata before downstream inference.

## Complete Runnable Example

```python
import pandas as pd

phospho = pd.DataFrame(
    {
        "control_1": [1000.0, 900.0],
        "control_2": [1050.0, 880.0],
        "treated_1": [1800.0, 930.0],
        "treated_2": [1750.0, 920.0],
    },
    index=["MAPK14;Y182;", "GSK3A;S21;"],
)

site_metadata = pd.DataFrame(
    {
        "gene_symbol": ["MAPK14", "GSK3A"],
        "site": ["Y182", "S21"],
        "site_sequence": [
            "LDFGLARHTDDEMTGYVATRWYRAPEIMLNW",
            "PSGGGPGGSGRARTSSFAEPGGGGGGGGGGP",
        ],
        "protein_id": ["MAPK14", "GSK3A"],
        "localisation_confidence": [0.95, 0.94],
    },
    index=phospho.index,
)

from phospy.api.advanced import DatasetIntensityTransformConfig

intensity_transform = DatasetIntensityTransformConfig(policy="log2")

from phospy.api import DatasetLocalisationConfig

localisation = DatasetLocalisationConfig(
    mode="require_threshold",
    confidence_column="localisation_confidence",
    min_confidence=0.75,
)

from phospy.api import DatasetPreprocessingConfig

preprocessing_config = DatasetPreprocessingConfig(
    intensity_transform=intensity_transform,
    localisation=localisation,
)

from phospy.api import DatasetBuildRequest, Organism

dataset_request = DatasetBuildRequest(
    phospho=phospho,
    site_metadata=site_metadata,
    organism=Organism.RAT,
    preprocessing_config=preprocessing_config,
)

from phospy.api import AnalysisReadyDatasetBuilder

builder = AnalysisReadyDatasetBuilder()
dataset = builder.run(dataset_request)

dataset_shape = dataset.phospho.shape
sample_labels = dataset.phospho.columns.tolist()
intensity_scale = dataset.intensity_scale_state.label
organism = dataset.organism.value if dataset.organism is not None else None
site_summary = dataset.site_metadata.loc[
    :, ["display_id", "gene_symbol", "site", "localisation_confidence"]
].reset_index(drop=True)
provenance_workflow = (
    dataset.provenance.workflow_name if dataset.provenance is not None else None
)

print("Phosphosites by samples:", dataset_shape)
print("Samples:", sample_labels)
print("Intensity scale:", intensity_scale)
print("Organism:", organism)
print(site_summary)
print("Provenance workflow:", provenance_workflow)
```

## Continue

- [Run your first analysis](../quickstart.md)
- [Differential analysis](differential-analysis.md)
- [Dataset builder reference](dataset-builders.md)
- [SPS discovery and RUV-style correction](sps-ruv.md)
- [Scientific interpretation and limitations](../scientific-interpretation.md)
