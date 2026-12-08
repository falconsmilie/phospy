# ADR-0056 Supported MaxQuant site-table import

## Status

- **ADR ID:** ADR-0056
- **Status:** Accepted
- **Date:** 2026-12-08

Accepted for PHOSPY-UNIPROT-07.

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
The reader, its request and its mapping class remain IO implementation details.

The site-level handoff uses `PhosphositeImportResult.to_dataset_build_request`
and `AnalysisReadyDatasetBuilder`. The builder owns dataset checks, and the
benchmark owns the exclusions and independent reference comparisons it applies.

The ordinary aggregate includes 67 names. The controlled inventory and API
baseline record the new function and its IO definition. The root and advanced
facades keep their inventories under ADR-0054 and ADR-0055.
