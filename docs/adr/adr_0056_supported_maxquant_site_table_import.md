# ADR-0056 Supported MaxQuant site-table import

## Status

- **ADR ID:** ADR-0056
- **Status:** Amended
- **Date:** 2026-12-18

Accepted for PHOSPY-UNIPROT-07 and amended by PHOSPY-MAXQUANT-03 and PHOSPY-MAXQUANT-06.

## Context

The UniProtKB benchmark uses the MaxQuant `Phospho (STY)Sites.txt` export.
PHOSPY-MAXQUANT-01 established site-table identity selection and diagnostics
in IO. Consumers need a supported way to invoke that importer and hand its
candidates to the public site-level dataset builder.

## Decision

| Name | Logical owner | Decision |
| --- | --- | --- |
| `import_maxquant_site_table` | IO/readers | Add ordinary |

`phospy.api` re-exports the IO-defined function directly under the aggregate
policy of ADR-0054 and ADR-0055. The function accepts a table or path plus
optional source-column and intensity overrides, flag policies, localisation
scale and source name. It selects the site-table layout, delegates to the IO
reader, and returns `PhosphositeImportResult` with the reader's diagnostics.
Default intensity inference requires a single prefix, unsuffixed counterparts
for multiplicity columns, and unique sample names without whitespace-delimited
nesting. Callers can select ambiguous families explicitly with `intensity_columns`.
The reader, its request and its mapping class remain IO implementation details.

The site-level handoff uses `PhosphositeImportResult.to_dataset_build_request`
and `AnalysisReadyDatasetBuilder`. The builder owns dataset checks, and the
benchmark owns the exclusions and independent reference comparisons it applies.

The ordinary aggregate includes 67 names. The controlled inventory and API
baseline record the new function and its IO definition. The root and advanced
facades keep their inventories under ADR-0054 and ADR-0055.

### Carried accession prefixes

The IO reader applies the reverse and contaminant policies before row identity
validation. A set flag qualifies the row. When the corresponding flag is blank
or absent, the case-sensitive prefix `REV__` or `CON__` on the selected accession
qualifies it for the same policy. Other protein-group members do not contribute.
The importer records column-derived and prefix-derived counts per policy in
diagnostics and the quality report. One warning identifies prefix matches by
count and example row IDs. Rows retained by `flag` undergo identity validation.

### Blank gene names

`phospy.api.import_maxquant_site_table` accepts `blank_gene_policy` as a
keyword-only argument. The IO import request carries the same policy.
The importer applies it to rows retained by the contaminant and reverse
policies, including rows kept with `"flag"`.

- `"error"` is the default and raises a single counted error with the
  source column and example row IDs when available.
- `"remove"` drops rows with blank gene names and records the policy,
  source column and removal count in the importer diagnostics and quality
  report. The importer adds one warning when it drops rows for this reason
  and raises an input error if none remain.

Gene-symbol metadata represents a gene label supplied by the source. A
protein accession identifies a protein, so using it as a fallback gene label
would misrepresent the source annotation. The importer requires a supplied
gene label for every retained row.
