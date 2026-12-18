# Phosphosite Importers

Importers translate upstream search-engine phosphosite tables into PhosPy
dataset-builder input candidates. Use one when your source columns need to be
mapped or interpreted before dataset construction.

The normal sequence is:

1. run an importer;
2. inspect its quality report and candidate tables;
3. convert the import result into a dataset-build request; and
4. run `AnalysisReadyDatasetBuilder`.

Importers do not construct `AnalysisReadyPhosphoDataset` objects or infer an
experimental design.

## Choose an Import Route

Use `phospy.api.import_maxquant_site_table` for MaxQuant phosphosite site
tables. Integrations for other formats can implement the `PhosphositeImporter`
protocol with the `PhosphositeImportRequest` and `PhosphositeImportResult`
contracts from `phospy.api` and hand the result to the public builder.

Current implementations cover:

- `import_maxquant_site_table` for MaxQuant phosphosite site tables;
- `FragPipePTMProphetImporter` for supported FragPipe/Philosopher tables with
  PTMProphet localisation evidence; and
- `MappedPhosphositeTableImporter` for explicitly mapped compatible tables.

Spectronaut and DIA-NN phosphosite importers are not currently implemented as
dedicated semantic importers. A caller may still use
`MappedPhosphositeTableImporter` for a manually mapped compatible table, but
that is generic mapped-table support, not Spectronaut/DIA-NN support and not
upstream statistical result import.

## Understand the Responsibility Boundary

Importers own:

- explicit source-column mapping
- sample intensity column extraction
- localisation-confidence normalisation to `localisation_confidence`
- site metadata candidate assembly
- optional peptide-evidence candidate assembly
- duplicate and multi-site diagnostics

`AnalysisReadyDatasetBuilder` still owns:

- input-source and analysis-ready validation
- site-key derivation
- site-sequence handling
- missing-value and localisation policy enforcement
- duplicate-site handling
- peptide-evidence resolution into site-level matrices

Importers never infer sample groups, contrasts, batches, or differential
designs from column names.

## Inspect the Import Quality Report

Importer results expose `import_result.quality_report`. This report records
input quality facts before dataset construction, such as rows read and
retained, detected intensity columns, missing intensity counts, localisation
confidence parsing, duplicate keys, format-specific flag counts when available,
and warnings.

Not every importer reports every field. Missing or unsupported fields use an
explicit `not_reported` or `not_applicable` status. The report is informational:
dataset validation, site-key derivation, duplicate-site handling, localisation
policy enforcement, and missing-value policy remain owned by
`AnalysisReadyDatasetBuilder`.

Useful fields include:

- `rows_read`, `rows_retained`, and `rows_dropped`: how many input rows the
  importer read and retained after importer-owned filtering, such as
  contaminant, reverse, or decoy removal.
- `detected_intensity_columns`: source intensity columns mapped to PhosPy
  sample IDs. These are column mappings only; importers do not infer sample
  conditions from names.
- `missing_intensity`: missing intensity values after the importer has parsed
  the retained rows.
- `localisation_confidence`: the localisation source column, output column,
  scale, missing count, and invalid count when a localisation field is mapped.
- `flagged_rows`: contaminant, reverse, and decoy counts when that format
  supports them. For MaxQuant, `source_column` names the flag column when present.
  If carried accession prefixes contribute additional rows, `reason` says so.
  When the flag column is missing, `reason` identifies it and `source_column`
  names the accession column used for prefix matching, even for a count of zero.
  On group tables this is the resolved leading-proteins column when available,
  otherwise the group accession column.
- `duplicate_keys`: duplicate mapped `site_key`, `display_id`, and
  gene/site candidate counts when those fields are available.
- `format_specific`: adapter details such as resolved source columns,
  filtering counts, and format-specific adaptation counts.
- `warnings`: plain-language messages for facts that may need review before
  building an analysis-ready dataset.

Format-specific fields are intentionally limited to facts present in the input
or produced by importer parsing. MaxQuant reports contaminant and reverse
counts from flag columns and carried accession prefixes. FragPipe/PTMProphet reports contaminant
and decoy counts; if explicit flag columns are absent, it can still report
prefix-derived contaminant or decoy counts from protein accessions.

Common warnings mean:

- Missing or invalid localisation values were retained as missing candidate
  values. Use a dataset localisation config if analysis-ready input must meet a
  threshold.
- Duplicate site candidates were retained. Let the dataset builder's duplicate
  handling resolve them, or inspect the upstream table first.
- Multi-site or ambiguous rows were retained as candidates. Use the
  peptide-evidence builder lane with an explicit multi-site policy when
  site-level resolution is needed.
- Missing contaminant, reverse, or decoy columns mean that importer could not
  use those specific flags. Both MaxQuant and FragPipe/PTMProphet also check accession prefixes.

## Import MaxQuant Phosphosites

Pass the path to a `Phospho (STY)Sites.txt` export or a pandas DataFrame with
those headers. The importer returns `PhosphositeImportResult`.

The default call below requires a gene name on every retained row and one
per-sample intensity family. See [retained rows and gene names](#retained-rows-and-gene-names)
and [sample intensity inference](#sample-intensity-inference).

```python
from phospy.api import (
    AnalysisReadyDatasetBuilder,
    Organism,
    PhosphositeImportResult,
    import_maxquant_site_table,
)

result: PhosphositeImportResult = import_maxquant_site_table("Phospho (STY)Sites.txt")
dataset = AnalysisReadyDatasetBuilder().run(
    result.to_dataset_build_request(
        organism=Organism.HUMAN,
        input_intensity_scale="linear",
    )
)
```

For a table with scalar coordinates, you can supply the identity and source ID
explicitly. `intensity_columns` accepts a sequence of source headers or a
mapping from source headers to sample IDs. The benchmark supplies its eight
intensity headers and explicitly maps its site-table columns.

```python
result = import_maxquant_site_table(
    "Phospho (STY)Sites.txt",
    column_mapping={
        "protein_accession": "Protein",
        "site_position": "Position",
        "row_id": "id",
    },
    intensity_columns={"Intensity A1.1": "A1.1", "Intensity A1.2": "A1.2"},
    contaminant_policy="remove",
    reverse_policy="remove",
    localisation_confidence_scale="probability",
)
```

### Sample Intensity Inference

Default inference requires one per-sample intensity family. For example,
`Intensity Rep 1 horas` yields the sample ID `Rep 1 horas`. The reader
ignores the bare `Intensity` total. It excludes a header ending in `___` and
digits only when its unsuffixed counterpart exists. The exclusion count is
available as `excluded_multiplicity_columns` in `result.diagnostics["maxquant"]`
and `result.quality_report.format_specific["maxquant"]`.

For reporter-ion site tables, pass the desired channels in `intensity_columns`.
When reporter channels exist only in multiplicity-resolved form, inference
reports the missing counterparts even if pooled precursor intensities are
available. Raw and LFQ columns for the same sample raise a duplicate sample-ID
error. Distinct sample IDs under different prefixes also require explicit selection.

Within one prefix, inference rejects a sample name that matches the leading
or trailing part of another name at a whitespace boundary. MaxQuant uses this
pattern for label totals and label-resolved columns. Label-free experiment
names such as `Control` and `Control 2` also trigger this check. Pass
`intensity_columns` to select the intended headers in either case.

### Site-Table Identity and Localisation

The MaxQuant reader recognises genuine `Phospho (STY)Sites.txt` exports from
their identity headers. The default schema uses `Amino acid`, `Gene names`,
`Localization prob` or `Phospho (STY) Probabilities`, and sample intensity
columns such as `Intensity Control`. The reader uses `id` for source row
identity when present and carries `Sequence window` into site metadata.
Set `source_name` to supply a provenance label. Other column roles accepted
by `column_mapping` are `amino_acid`, `modified_site`, `gene_symbol`,
`localisation_confidence`, `site_sequence`, `potential_contaminant` and
`reverse`, plus the group identity roles below.

The internal reader's `input_layout="auto"` selects peptide evidence when
the table has a `Sequence` or `Peptide sequence` column or an explicit
mapping for `peptide_sequence`, `modified_peptide_sequence` or
`unique_feature_id`. The peptide route requires an unmodified peptide
sequence column. This applies even when `Protein` and `Position`
are present. `input_layout="site_table"` and the public
`import_maxquant_site_table` entrypoint force the site-table route.

The reader selects one identity rule for a site table.

| Site-table layout | Identity selection |
| --- | --- |
| `Protein` and `Position` with `Amino acid` | Use the scalar pair, even when it differs from the first group member. Each retained row must supply one accession, one positive one-based position, and one S, T, or Y residue. |
| `Proteins`, `Positions within proteins`, `Leading proteins`, and `Amino acid` | Pair the group lists by index. Use the first leading accession and its matching position, preserving isoform suffixes. A blank leading field selects the first group member. |
| Reduced or custom site table | Use `protein_accession` and `site_position` mappings for custom scalar headers or `group_proteins` and `group_positions` for custom group lists. An absent leading column selects the first group member. Use `leading_proteins` to map a custom leading column. |

Before validating row identity, MaxQuant applies `reverse_policy` to a set
`Reverse` flag or a carried accession starting with `REV__`. It applies
`contaminant_policy` to a set `Potential contaminant` flag or a carried
accession starting with `CON__`. Matching is case-sensitive and checks only
the selected accession. The default `remove` drops matching rows. With
`flag`, retained rows carry the corresponding boolean metadata flag and
undergo ordinary identity validation. When MaxQuant lists a decoy accession
in `Leading proteins` but omits it from `Proteins`, a retained reverse row
fails the group-route membership check. Rows that pass the importer reach
the dataset builder through the build request, where the builder validates
them like any other row. Use `remove` for the corresponding policy to exclude
those rows before building. With `error`, a match fails the import.

In the diagnostics and quality report, MaxQuant's `filtering` section gives
`reverse_flag_rows`, `reverse_prefix_rows`, `potential_contaminant_flag_rows`
and `potential_contaminant_prefix_rows`. Each prefix count covers rows whose
corresponding flag was unset or absent. A single warning gives nonzero prefix
counts and example source rows.

A partially supplied scalar pair, misaligned group lists, invalid identity
values, and missing or conflicting coordinates for the selected leading
accession fail at import. Empty site-table list elements are rejected.
On the peptide-evidence route, empty residue and position list elements from
separators are ignored. The resulting residue and position counts must match.
Distinct group members can share a coordinate. An
explicit `modified_site` mapping must agree with the site derived from the
selected identity and residue. Row errors include counts, source columns and
example row IDs when available.

Site tables yield site candidates without peptide evidence. The site-level
handoff accepts valid site candidates. A peptide-evidence handoff reports
missing evidence. Mapping `peptide_sequence`, `modified_peptide_sequence`,
or `unique_feature_id` on this route is an input error.

For either site-table identity route, a single distinct gene name supplies
the gene symbol directly. When a row lists several gene names, the importer
looks for a UniProt-style entry in `Fasta headers` with the exact selected
accession, including any isoform suffix. It uses that entry's `GN=` value
when the symbol appears in the row's gene names and is followed by another
field or a semicolon separating headers. A `GN=` value at the end of the
cell may be truncated, even when it matches a listed name. If the column
is absent or no header confirms a symbol, the importer keeps the first listed
name. This unconfirmed label may belong to another member of the protein group. The dataset builder
uses the label in `display_id`, which kinase scoring uses to look up reference
substrate sequences.

The MaxQuant `adaptation` diagnostics and quality report include these counts
for retained site-table rows.

| Count | Meaning |
| --- | --- |
| `gene_group_rows_collapsed_to_first_symbol` | All rows with several distinct gene names. The existing key retains this meaning. |
| `gene_group_rows_selected_from_header` | Multi-gene rows whose matching header supplies a listed name, including when it confirms the first name. |
| `gene_group_rows_changed_from_first_symbol` | Rows selected from the header whose symbol differs from the first listed name. |
| `gene_group_rows_unconfirmed` | Multi-gene rows that keep the first name without header confirmation. A warning reports this count when it is positive. |

The localisation output column is `localisation_confidence`. It is numeric and
normalised to a probability in `[0.0, 1.0]` by the shared importer helpers.
The reader prefers the numeric `Localization prob` column when present
unless you map another column. When the resolved column contains probability
strings such as `AS(0.05)AT(0.95)`, a site table requires `Position in peptide`.
This one-based index counts amino acids in the unmodified peptide, skipping
parenthesised probabilities. The example gives 0.95 at peptide position 4.
The indexed residue must match the row's amino acid, ignoring case. A malformed
index, an index outside the peptide, or a residue mismatch raises one input
error with the affected row count, source columns and example row IDs when
available. A matching residue without a probability token yields a missing value. The
peptide-evidence route uses the minimum probability over the peptide's
candidate residues. The MaxQuant adaptation diagnostics record the source
column and the rules used. If you map a score-like column, it must already
be threshold-ready on the configured scale.

Quantification depth is opt-in in the owner-internal MaxQuant reader. To emit the shared
`quantification_depth` metadata column, set both
`MaxQuantColumnMapping.quantification_depth` and
`MaxQuantColumnMapping.quantification_depth_kind`. Supported depth kinds match
the differential empirical-Bayes contract: `psm_count` and `peptide_count`.
Mapped depth values must be finite integer counts greater than or equal to one.
Importer diagnostics and `quality_report.format_specific["maxquant"]` record
the source column, output column, and depth kind.

When peptide evidence or duplicate site rows later collapse several source
observations to one site, depth is not summed. PhosPy preserves an identical
unambiguous site-level count, and leaves the site-level depth unavailable when
the evidence is split across sites or has conflicting counts.

### Retained Rows and Gene Names

The flag policies determine which source rows the importer retains.

- `contaminant_policy="remove"` and `reverse_policy="remove"` drop flagged rows
  by default.
- `contaminant_policy="flag"` and `reverse_policy="flag"` retain rows and add
  `maxquant_potential_contaminant` / `maxquant_reverse` metadata columns.
- `contaminant_policy="error"` and `reverse_policy="error"` fail if flagged rows
  are present.

After flag policies are applied, `blank_gene_policy` applies to the retained
rows, including rows kept with a `"flag"` policy.

- `blank_gene_policy="error"` is the default. The importer rejects blank
  gene names in one counted error with the source column and example row IDs
  when available.
- `blank_gene_policy="remove"` drops rows with blank gene names. The importer
  adds one warning if it drops any and raises an input error if none remain.
  The `maxquant.filtering` section of both `result.diagnostics` and
  `result.quality_report.format_specific` records `blank_gene_policy`,
  `blank_gene_column` and `blank_gene_rows_removed`. The quality report's
  `rows_dropped` includes the rows removed by all three policies.
  `blank_gene_contaminant_rows_removed` and `blank_gene_reverse_rows_removed`
  count each flag on rows removed for blank genes. A row carrying both flags
  contributes to both counts. The blank-gene warning includes each positive
  count. The totals in `quality_report.flagged_rows` count flags in the source.

Every retained row must have a gene name supplied by the source. The importer
preserves supplied window cells and counts rows with more than one distinct
nonblank window. The site-level builder
rejects delimiter-separated windows. The UniProtKB benchmark counts and
excludes blank-gene rows before import and excludes delimiter-separated windows
and candidates below its localisation threshold before build.
The importer owns identity validation, flag handling and localisation parsing.
The builder owns site-key uniqueness, window validity and threshold enforcement.
The benchmark records its exclusions and independent reference checks in
`check_attribution`. [Benchmark workflow](https://github.com/falconsmilie/phospy/blob/main/benchmarks/uniprot_phosphosite_mapping/mapping-benchmark.md#6-who-performs-each-check)

Diagnostics and the quality report record the resolved columns, the identity
rule, and retained protein-group and multiple-window counts. The importer
generates protein/site-scoped row IDs when a source ID column is unavailable.

The owner-internal MaxQuant reader also handles caller-shaped peptide tables
that supply an actual peptide sequence and either
explicit modified-site tokens or matched residue and position lists. Every
position needs its own residue. Use `input_layout="peptide_evidence"` to
select this route explicitly. The peptide-evidence lane can split a multi-site
peptide when requested.

```python
request = import_result.to_dataset_build_request(
    site_resolution_mode="peptide_evidence",
    multi_site_policy="split",
    organism=Organism.HUMAN,
    input_intensity_scale="linear",
)
```

## Import FragPipe/PTMProphet Evidence

The IO implementation also recognises FragPipe/Philosopher peptide or site
tables with PTMProphet localisation probabilities. Its concrete mappings and
reader classes remain owner-internal. Integrations should translate those
tables through an implementation of the public `PhosphositeImporter` protocol.

By default, PTMProphet positions such as `S4(0.95)` are interpreted as
peptide-relative positions and translated with `protein_start`. If your table
already reports protein-relative tokens such as `S473(0.98)`, set
`ptmprophet_position_reference="protein"`.

The importer does not accept localisation strings as opaque labels. Supported
probability tokens include forms such as `S4(0.95)` and `S4:0.95`; malformed
strings fail fast. Modified peptides are parsed for common phospho annotations
such as `[pS]`, `S[+79.9663]`, and `(ph)S`.

Ambiguous PTMProphet evidence is represented explicitly. If a single-phospho
peptide has tied top candidates, the importer emits a joint multi-site row
such as `S10,T11` rather than silently selecting the first site. It also adds
`fragpipe_ptmprophet_candidate_sites`,
`fragpipe_ptmprophet_site_probabilities`, and
`fragpipe_ptmprophet_ambiguous` metadata columns for auditability.

The localisation output column remains the shared
`localisation_confidence` probability column, so it can be enforced by
`DatasetLocalisationConfig` during dataset building.

Quantification depth is opt-in for FragPipe/PTMProphet as well. Set both
`FragPipeColumnMapping.quantification_depth` and
`FragPipeColumnMapping.quantification_depth_kind` to emit the shared
`quantification_depth` metadata column. Supported depth kinds are `psm_count`
and `peptide_count`; mapped values must be finite integer counts greater than
or equal to one. The importer records the mapped source column, output column,
and declared depth kind in diagnostics and in the importer quality report.

FragPipe/PTMProphet imports do not infer PSM or peptide counts from arbitrary
metadata columns. When peptide evidence is later split across multiple sites,
PhosPy leaves depth unavailable instead of inventing per-site counts.

## Map a Compatible Table

The foundation importer is intentionally generic. The current dedicated
tool-specific phosphosite importers are MaxQuant and FragPipe/PTMProphet. Any
future dedicated Spectronaut or DIA-NN importer should stay a small adapter
that maps known columns into this contract, emits `PhosphositeImportResult`
candidates, and still relies on dataset-builder validation.

```python
import pandas as pd

from phospy.api import AnalysisReadyDatasetBuilder
from phospy.api import Organism, PhosphositeImporter, PhosphositeImportRequest

source = pd.DataFrame(
    {
        "gene": ["MAPK14", "GSK3B"],
        "site": ["Y182", "S9"],
        "protein": ["MAPK14", "GSK3B"],
        "sequence_window": [
            "AAAAAAAAAAAAAAAYAAAAAAAAAAAAAAA",
            "AAAAAAAAAAAAAAASAAAAAAAAAAAAAAA",
        ],
        "localisation_percent": [95.0, 92.0],
        "intensity_a": [10.0, 20.0],
        "intensity_b": [11.0, 21.0],
    }
)

def build_dataset(importer: PhosphositeImporter):
    import_request = PhosphositeImportRequest(
        source=source,
        sample_intensity_columns={
            "intensity_a": "sample_a",
            "intensity_b": "sample_b",
        },
        gene_symbol_column="gene",
        site_column="site",
        protein_id_column="protein",
        site_sequence_column="sequence_window",
        localisation_confidence_column="localisation_percent",
        localisation_confidence_scale="percent",
    )

    import_result = importer.run(import_request)

    dataset_request = import_result.to_dataset_build_request(
        organism=Organism.RAT,
        input_intensity_scale="linear",
    )

    builder = AnalysisReadyDatasetBuilder()
    return builder.run(dataset_request)
```

`import_result.phospho_matrix_candidate` and
`import_result.site_metadata_candidate` are defensive snapshots. Inspect
`import_result.warnings` and `import_result.diagnostics` before running the
builder when upstream output may contain duplicate site rows, multi-site
peptides, missing localisation scores, or invalid localisation scores.

## Continue With Peptide Evidence

When peptide-level evidence columns are mapped, importer output can be handed to
the builder peptide-evidence lane:

```python
request = import_result.to_dataset_build_request(
    site_resolution_mode="peptide_evidence",
    multi_site_policy="split",
    organism=Organism.RAT,
    input_intensity_scale="linear",
)

dataset = AnalysisReadyDatasetBuilder().run(request)
```

The explicit `multi_site_policy` is required. Ambiguous localisation or
multi-site rows are retained in importer output and reported; they are not
silently dropped by importers.

For the complete set of dataset policies, continue with
[Build an Analysis-Ready Dataset](api/dataset-build-workflow.md).
