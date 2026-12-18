# UniProtKB phosphosite mapping benchmark: workflow audit and input selection

Ticket PHOSPY-UNIPROT-01. Audited on 2026-12-08 against PhosPy 1.8.1 at commit
`d4cde53e`, with Python 3.11.15 and pandas 2.2.3.

This note records what the public import and dataset-building workflow does to
phosphosite identity and sequence context, and it fixes the reference release,
the dataset and the conventions the benchmark will use. It contains no
benchmark code and no packaged reference. Those belong to PHOSPY-UNIPROT-02,
-03 and -04.

PHOSPY-UNIPROT-07 subsequently moved both benchmark modes to
`phospy.api.import_maxquant_site_table` with an explicit scalar identity
mapping. Sections 1 and 3 record the entry points and behaviour observed at
the audited revision. [Current benchmark workflow](mapping-benchmark.md#3-what-a-run-does)

PHOSPY-UNIPROT-22 subsequently added FASTA validation of supplied terminal
windows. Sections 4 and 7 describe the original resolver. [Ramos replay](baseline-and-rerun-guide.md#terminal-window-replay)

The counts quoted here are audit observations. They were produced with
throwaway scripts that are not part of the repository, and they show that the
selected inputs are usable. They are not the recorded baseline, which
PHOSPY-UNIPROT-04 regenerates through the benchmark itself.

## 1. Decisions

| Item | Decision |
| --- | --- |
| Importer entry point | `MaxQuantPhosphositeImporter().run(MaxQuantPhosphositeImportRequest(...))` with an explicit `MaxQuantColumnMapping`, imported from `phospy.io.readers`. It returns the public `PhosphositeImportResult`. |
| Builder entry point | `AnalysisReadyDatasetBuilder().run(DatasetBuildRequest(...))` from `phospy.api`, site-level lane, returning `AnalysisReadyPhosphoDataset`. |
| Organism | *Homo sapiens*, NCBI taxon 9606, `Organism.HUMAN`. |
| Reference | UniProtKB/Swiss-Prot release 2026_03 of 2 September 2026, archive `uniprot_sprot-only2026_03.tar.gz`. |
| Dataset | PRIDE project PXD063667, DOI `10.6019/PXD063667`, processed file `Phospho_STY_Sites.txt`. |
| Site identity | Accession exactly as carried by the workflow, residue S, T or Y, one-based position on that accession's sequence. Isoforms are identified by UniProt isoform ID in the accession. |
| Sequence window | 31 residues, 15 on each side of the site, padded with `_` beyond either terminus. |
| Localisation | The source table's `Localization prob` on a 0 to 1 scale. Rows at or above 0.75 enter the build. It is never compared with UniProtKB. |
| Annotation evidence | `MOD_RES` phosphoserine, phosphothreonine or phosphotyrosine carrying at least one `ECO:0000269` or `ECO:0007744` evidence tag. |
| Blockers | None. Five workflow limitations need caller-side handling in the benchmark (section 10). Changing importer or builder behaviour to remove them is separate scope. |

## 2. How the audit was done

Three kinds of evidence support the statements below.

- Source reading of the importer, the builder and the phosphosite identity
  modules at the audited commit.
- Probes that ran synthetic rows through the importer and builder to observe
  each behaviour directly, including a toy FASTA with a canonical and an
  isoform sequence.
- A run of the real PXD063667 site table through the importer and builder, and
  an independent join of the same table against the pinned release using only
  the Python standard library.

Where a statement rests on an observation rather than on the source alone, the
text says "observed".

## 3. Public workflow traced

### 3.1 Entry points

The supported import surface in `phospy.api` is the `PhosphositeImporter`
protocol with the `PhosphositeImportRequest` and `PhosphositeImportResult`
contracts. No concrete importer class is exported from `phospy.api` or
`phospy.api.advanced`. `docs/importers.md` names three current implementations,
all in the owner-internal package `phospy.io.readers`.

| Symbol | Import route | Status |
| --- | --- | --- |
| `PhosphositeImporter`, `PhosphositeImportRequest`, `PhosphositeImportResult` | `phospy.api` | Supported public contract. |
| `MaxQuantPhosphositeImporter`, `MaxQuantPhosphositeImportRequest`, `MaxQuantColumnMapping` | `phospy.io.readers` | Documented implementation, not exported from a supported aggregate. |
| `MappedPhosphositeTableImporter` | `phospy.io.readers` | The shared implementation. It accepts the public `PhosphositeImportRequest`, and the MaxQuant importer delegates to it. |
| `AnalysisReadyDatasetBuilder`, `DatasetBuildRequest`, `AnalysisReadyPhosphoDataset`, `DatasetPreprocessingConfig`, `DatasetLocalisationConfig`, `Organism` | `phospy.api` | Supported public contract. |
| `DatasetSiteSequenceResolutionConfig`, `DatasetSiteMatrixConfig` | `phospy.api.advanced` | Supported advanced configuration. |

At the audited revision the benchmark had to import the importer class from
`phospy.io.readers`. That matches existing benchmark scripts, which already
import owner modules, and `tests/unit/test_benchmark_scripts_smoke.py` treats
`phospy` as a local import root. The original report recorded the internal
importer route and the public result and builder handoff.

`MaxQuantPhosphositeImporter.run` takes its own request type rather than
`PhosphositeImportRequest`. It satisfies the protocol's method name and returns
the public result type, but only `MappedPhosphositeTableImporter` accepts the
public request object.

### 3.2 Import boundary

`MaxQuantPhosphositeImportRequest` fields: `source` (DataFrame or path to
`.csv`, `.tsv`, `.txt` or `.parquet`), `column_mapping`, `contaminant_policy`
and `reverse_policy` (`"remove"` by default, also `"flag"` and `"error"`),
`localisation_confidence_scale` (`"probability"` by default, also
`"percent"`), `intensity_column_prefixes` and `source_name`.

`MaxQuantColumnMapping` fields and what the importer tries when a field is left
unset. Matching is exact first, then case- and whitespace-insensitive.

| Field | Required | Columns tried in order |
| --- | --- | --- |
| `protein_accession` | Yes | `Leading proteins`, `Leading protein`, `Proteins`, `Protein`, `Protein IDs`, `Majority protein IDs` |
| `gene_symbol` | Yes | `Gene names`, `Gene name`, `Genes`, `Gene` |
| `modified_site` | One of this or the next pair | `Modified site`, `Phosphosite`, `Phospho site`, `Site` |
| `amino_acid` and `site_position` | One of this pair or the previous field | `Amino acid`, `Amino acids`, `Modified amino acid`; `Positions within proteins`, `Position within protein`, `Position`, `Positions` |
| `localisation_confidence` | Yes | `Localization prob`, `Localization probability`, `Localisation prob`, `Localisation probability`, `Phospho (STY) Probabilities` |
| `peptide_sequence` | Yes | `Sequence`, `Peptide sequence` |
| `modified_peptide_sequence` | No | `Modified sequence`, `Modified peptide sequence` |
| `intensity_columns` | At least one column | Explicit list or mapping, otherwise every column starting with `Intensity `, `LFQ intensity ` or `Reporter intensity corrected ` |
| `site_sequence` | No | `Sequence window`, `Sequence Window`, `Window sequence` |
| `potential_contaminant`, `reverse` | No | `Potential contaminant`, `Potential contaminant?`; `Reverse`, `Reverse?` |
| `unique_feature_id` | No | `id`, `ID`, `Phospho (STY) site IDs`, `Site IDs`, `Evidence IDs` |
| `row_id` | No | Not inferred |
| `quantification_depth`, `quantification_depth_kind` | No | Not inferred |

What the importer does, in order:

1. Reads a file path with every cell as text and no missing-value inference.
   A DataFrame source is copied and used as given.
2. Resolves columns, then applies the contaminant and reverse policies. This is
   the only row filter the importer owns.
3. For each retained row takes the first token of the protein column as both
   `protein_accession` and `protein_id`, takes the first gene name, and builds
   the `site` token from residue plus position.
4. Passes the sequence window through unchanged apart from trimming.
5. Parses `Localization prob` as a number, or takes the lowest probability from
   a string such as `S(0.95)`. Values outside the scale become missing and are
   reported.
6. Parses intensities. Blank, `na`, `n/a`, `nan` and `null` become missing. A
   zero stays zero.
7. Delegates to the mapped importer, which assembles the candidate tables and
   a peptide-evidence candidate.

The importer does not set `organism` or `isoform_id`, does not derive or check
a sequence window, and does not compare anything with a protein sequence.

### 3.3 Build boundary

`PhosphositeImportResult.to_dataset_build_request(...)` returns a
`DatasetBuildRequest` holding the two candidate tables. The same request can be
built directly from filtered candidates, which the real-data run needs
(section 8).

The builder runs validator, interpreter and executor in that order. For site
identity and sequence context the relevant steps are:

1. Normalise the gene symbol and the site token, then derive `display_id`,
   `organism`, `protein_namespace`, `protein_identifier` and `site_key`.
2. Under the default site-matrix policy `as_input`, re-index both tables by
   `site_key` and reject duplicate keys. Row order is preserved (observed).
3. Reject a mix of rows with and without `isoform_id` for the same accession,
   residue and position.
4. Run the optional FASTA site-sequence stage, then the localisation,
   missing-data, intensity, total-protein, site-matrix, normalisation and
   comparison stages.
5. Require a non-blank `site_sequence` on every row and validate identity
   metadata at the dataset boundary.

Options that change site-level behaviour:

| Option | Default | Effect |
| --- | --- | --- |
| `organism` | `None` | Needed to derive `site_key` unless every row has an `organism` value. |
| `preprocessing_config.localisation` | `require_threshold`, 0.75, column `localisation_confidence` | Fails the build if the column is absent or any row is missing, invalid or below the threshold. Modes `allow_missing_with_waiver` and `ignore` keep all rows. No mode removes rows. |
| `preprocessing_config.missing_data` | `forbid` | Fails the build if any intensity is missing. |
| `preprocessing_config.site_matrix` | `as_input`, duplicates `error` | `build_from_metadata` with `first`, `max_mean_signal`, `aggregate_mean` or `aggregate_median` merges rows that share a `site_key`. |
| `preprocessing_config.site_sequence_resolution` | No FASTA | With `fasta_path` set, validates supplied windows and fills missing ones. Mode defaults to `validate_existing_and_fill_missing`, the conflict policy resolves to `preserve_existing`, and `flank_size` defaults to 7. |
| `allow_opaque_site_values` | `False` | Leave at the default. |

### 3.4 What is observable at each boundary

| Boundary | Observable | Counting unit |
| --- | --- | --- |
| Before import | The staged file, read by the benchmark. | One row of the site table: one modified residue within one protein group. `id` is unique. |
| After import | `site_metadata_candidate`, `phospho_matrix_candidate`, `peptide_evidence`, `sample_column_mapping`, `warnings`, `diagnostics`, `quality_report`. | One candidate row per retained source row, indexed by row ID. |
| Import counts | `quality_report.rows_read`, `rows_retained`, `rows_dropped`, `flagged_rows` for contaminant and reverse, `duplicate_keys`, `localisation_confidence`, `missing_intensity`. `diagnostics["maxquant"]` gives resolved columns and the number of protein-group and gene-group rows reduced to their first member. | Rows. |
| After build | `dataset.site_metadata` and `dataset.phospho`, both indexed by `site_key`. Columns observed: `gene_symbol`, `site`, `protein_id`, `protein_accession`, `site_sequence`, `localisation_confidence`, `display_id`, `organism`, `protein_namespace`, `protein_identifier`, `site_key`. | One row per `site_key`. |
| Build counts | `dataset.preprocessing_report.row_counts` per stage, `site_attrition_summary()`, `row_audit`, `duplicate_site_resolution`, `metadata_conflicts`, `site_sequence_resolution_summary()`. | Rows in, rows out, rows dropped. |
| FASTA validation detail | `dataset.provenance.preprocessing_stages`, the entry whose `stage` is `site_sequence_resolution`, attribute `diagnostics`. It holds `row_diagnostics` with one status per row, `unresolved_counts_by_reason`, `resolved_site_count`, `existing_sequence_conflict_count` and `fasta_sha256`. | One entry per row, keyed by `site_key`. |

With `as_input` a row and a `site_key` are the same unit after the build,
because duplicates fail. The unit changes only when `build_from_metadata`
merges rows.

## 4. Field-by-field audit

Classification terms: *derived* means PhosPy computes the value, *validated or
normalised* means PhosPy checks or rewrites a supplied value, *preserved* means
it is carried unchanged, and *benchmark-only* means nothing in PhosPy performs
the comparison.

| Field | Origin | Importer | Builder | Benchmark-only comparison |
| --- | --- | --- | --- | --- |
| Accession | Source column. The MaxQuant adapter reduces a `;`-separated list to its first token. | Preserved after that selection. No format check and no lookup. The other group members are not carried. | Preserved in `protein_accession` and `protein_id`. Derived into `protein_identifier` with namespace `protein_accession`, and into `site_key`. Validated only as a non-blank string. | Whether the accession exists in the pinned release, whether it is canonical, an isoform, secondary or absent, and whether the source row was a shared protein group. |
| Isoform | Embedded in the accession, for example `P46379-3`. An `isoform_id` column exists in the generic request but the MaxQuant adapter never fills it. | Preserved as part of the accession. | Preserved. An isoform accession stays one opaque identifier. `isoform_id`, when supplied, is appended to `site_key` and checked only for mixed scope. PhosPy never derives an isoform and never maps an isoform coordinate to a canonical one. The FASTA stage looks up the accession text exactly and ignores `isoform_id`. | Whether the isoform ID is declared in the release and has a sequence, and any projection of an isoform coordinate onto the canonical sequence. |
| Coordinate | Source column. | Derived into the `site` token by joining residue and position. Validated as a positive integer. | Normalised to upper case and validated against the strict form `S`, `T` or `Y` followed by a positive integer without leading zeros. Derived into `site_key`. Not checked against any sequence unless a FASTA is configured. | Whether the position lies within the reference sequence. |
| Residue | Source column. | Validated as `S`, `T` or `Y` and merged into `site`. | Validated against the centre of `site_sequence` when the window is purely alphabetic and of odd length. A window containing `_` or `-`, or of even length, skips this check. | Whether the reference sequence has that residue at that position. |
| Sequence window | Source column. | Preserved. Trimmed only. | Preserved exactly, including case and padding. Validated as non-blank, at least three characters, drawn from the 20 standard residues plus `X`, `_` and `-`. Derived only when the value is missing and a FASTA is configured: the window is the residues from position minus `flank_size` to position plus `flank_size` with no padding. For rat only, a missing window can instead be looked up in the bundled reference by gene symbol and site. | An independently computed 31-residue reference window, including both termini. |
| Localisation confidence | Source column, a search-engine probability. | Normalised to a 0 to 1 probability. Invalid values become missing with a warning. | Preserved. Validated by the localisation policy, which fails the build rather than removing rows. | None against UniProtKB. The benchmark only stratifies by it. |
| Gene symbol | Source column. | First token of a `;`-separated list. A blank value aborts the import. | Normalised to upper case (observed: `C1orf174` becomes `C1ORF174`). Used for `display_id` only, never for identity. | None. |
| `site_key`, `display_id` | Not supplied. | Not produced. | Derived. `site_key` is `phospy:v1|organism=...|protein_namespace=...|protein_identifier=...|residue=...|position=...`, with `|isoform_id=...` appended when present. | None. |

### What PhosPy validates against a sequence

Only the FASTA stage compares a site with a protein sequence, and only against
the FASTA the caller supplies. Its per-row outcomes are listed below. With a
supplied window, every status except `ambiguous_accession` was observed. The
build failure without a supplied window was observed for a residue mismatch
and for insufficient flanking sequence. The other statuses leave the row
without a window in the same way.

| Status | Meaning | Effect when a window was supplied | Effect when no window was supplied |
| --- | --- | --- | --- |
| `resolved` | Accession found, position in range, residue matches, full flanks present, and the supplied window equals the FASTA window. | Row kept. | Window filled from the FASTA. |
| `existing_sequence_conflict` | As above but the supplied window differs. | Row kept with the supplied window. Fails the build only under `conflict_policy="error"`. | Not applicable. |
| `residue_mismatch` | The residue at the position differs from the site token. | Row kept. Recorded only in provenance diagnostics. | Build fails. |
| `site_out_of_bounds` | Position exceeds the sequence length. | Row kept. Recorded only in diagnostics. | Build fails. |
| `accession_not_found` | No FASTA record has exactly this accession. | Row kept. Recorded only in diagnostics. | Build fails. |
| `insufficient_flanking_sequence` | Fewer than `flank_size` residues on one side. | Row kept. Recorded only in diagnostics. | Build fails. |
| `ambiguous_accession` | The FASTA has more than one record for the accession. Read from the source, not exercised. | Row kept. Recorded only in diagnostics. | Build fails. |

Three consequences matter for the benchmark.

- A wrong residue or coordinate in a row that carries a supplied window does
  not fail the build. It is visible only in `row_diagnostics`, or to an
  independent comparison.
- `site_sequence_resolution_summary()` reported `provided_by_input=7,
  unresolved=0, conflicts=1` for seven rows of which four could not be
  validated. Use `row_diagnostics`, not the summary, to count validated rows.
- PhosPy cannot derive a window for a site within `flank_size` residues of
  either terminus, and it cannot validate a supplied terminal window. Terminal
  sites are evaluable only by the benchmark.

Without a FASTA, the builder accepted a wrong residue when the window was
padded, a coordinate shifted by one, and a position far beyond the protein
length (all observed). These values are carried through unchecked.

## 5. Filtering, failure and merge behaviour

The public workflow is fail-closed. Apart from the contaminant and reverse
filter and an explicit duplicate policy, nothing removes rows. A single
offending row fails the whole import or build.

| Condition | Where | Outcome |
| --- | --- | --- |
| Contaminant or reverse row | Importer | Removed by default and counted in `quality_report`. |
| Blank gene name | Importer | Import aborts with `PhosPyInputError`. |
| No `Sequence` or `Peptide sequence` column | Importer | Import aborts unless `peptide_sequence` is mapped. |
| One leading protein but several group positions in the default columns | Importer | The positions of the other group members are read as further sites on the leading protein. Repeated positions abort the import with a duplicate site token error. Distinct positions are imported as one multi-site row such as `S10,S25`. |
| Non-numeric intensity | Importer | Import aborts. |
| Invalid localisation value | Importer | Kept as missing, with a warning. |
| Duplicate `site_key` | Builder, `as_input` | Build fails. |
| Duplicate `site_key` | Builder, `build_from_metadata` with a non-error policy | Rows merged. `row_audit` and `duplicate_site_resolution` list every source row ID, the retained row and the reason. |
| Localisation missing, invalid or below threshold | Builder, `require_threshold` | Build fails. |
| Missing intensity | Builder, `forbid` | Build fails. |
| Window blank, or containing a character outside the allowed alphabet, including `;` and `U` | Builder | Build fails. |
| Window centre differs from the site residue, for an unpadded odd-length window | Builder | Build fails with a validation error. |
| Site token outside the strict form, including multi-site tokens | Builder, site-level lane | Build fails. |
| Missing window, no FASTA, organism human | Builder | Build fails because bundled references exist for rat only. |

The observed exception classes all derive from the public `PhosPyError`:
`PhosPyInputError`, `UnsupportedInputFormatError`, `DatasetValidationError`,
a subclass of the public `PhosPyValidationError`, and, for the last row,
`UnsupportedOrganismError`, a subclass of the public `PhosPyReferenceError`.

### Traceability gaps

- The importer row ID is not kept after the build. `site_metadata` is indexed
  by `site_key` and has no source row column. Lineage has to be rebuilt by the
  benchmark, either by position, since `as_input` preserves row order, or by
  the pair of `protein_accession` and `site`, which was unique in the selected
  dataset. Rows that take part in a duplicate merge are the exception, because
  `row_audit` names their source row IDs.
- Row IDs generated by the MaxQuant adapter have the form
  `maxquant:<accession>:<site>:row<N>`, where N counts rows after the
  contaminant and reverse filter. N is not the file row number. Mapping
  `row_id="id"` makes the candidate index equal the table's own `id` column
  (observed) and should always be used.
- Protein-group membership is reduced to a count. The other accessions and
  their positions are not available after import, and additional windows
  survive only as one `;`-joined string. Shared and ambiguous mappings must be
  classified from the staged file.
- Rows rejected by a fail-closed check never reach an observable output. The
  error message names at most a few examples. The benchmark must identify such
  rows itself before the call.

## 6. Reference

### 6.1 Selection

Organism: *Homo sapiens*, taxon 9606. Of the three organisms PhosPy accepts,
human has the most qualifying annotations and by far the most isoform
sequences in the pinned release, and public human phosphoproteomics data is
plentiful.

| Organism | Swiss-Prot entries | Phospho S/T/Y `MOD_RES` | Qualifying under section 6.3 | Isoform sequences |
| --- | ---: | ---: | ---: | ---: |
| Human | 20,431 | 41,513 | 31,125 | 22,131 |
| Mouse | 17,283 | 37,359 | 15,698 | 8,475 |
| Rat | 8,233 | 19,232 | 6,469 | 1,669 |

PhosPy bundles references for rat only. That does not matter here, because the
benchmark supplies its own reference and never uses `ReferencePreset.AUTO`.

Release: UniProtKB/Swiss-Prot 2026_03, dated 2 September 2026, 575,748
Swiss-Prot entries. It was the newest release under `previous_releases` on the
audit date, the current release being 2026_04. An archived release has a
stable path and published checksums, whereas `current_release` changes with
every release.

| File | Size in bytes | MD5 | SHA-256 computed in this audit |
| --- | ---: | --- | --- |
| `uniprot_sprot-only2026_03.tar.gz` | 1,738,792,501 | `72bde90a790a012836fb9f3227e11c92`, published by UniProt and matched | `12e2a115784fcc5a389adada32a3fca34c87c2fec990b1ba7c9aa40e6d48bd69` |
| member `uniprot_sprot.dat.gz` | 700,301,138 | `a31b5d0756f0a8f94164bf20b703812c` | `c87208822a56e8ae0d6bf5072c287b35e42a8b9f25e8bd771389abc5b7a29c38` |
| member `uniprot_sprot.fasta.gz` | 93,801,562 | `bc9d398533e6df582b563c6c03093bd0` | `a9c3496aa727e61d25d9e1291c9ba28d2c2ad19c0e26569dc083d53ec4169536` |
| member `uniprot_sprot_varsplic.fasta.gz` | 8,585,077 | `89523edbab859c132949bb25dd91b4eb` | `58a49a6c0d30e6363075f0ab71fa97d33948e4d30cfd477b1354a11d968899f7` |
| member `uniprot_sprot.xml.gz` | 941,852,360 | Not computed | Not needed |

Source locations:

- Archive:
  `https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_03/knowledgebase/uniprot_sprot-only2026_03.tar.gz`,
  mirrored under the same path on `ftp.ebi.ac.uk`.
- Published checksum and licence: `RELEASE.metalink` in the same directory. It
  lists the size and MD5 of the archive and states CC BY 4.0. UniProt publishes
  no checksum for the members, so the member values above are this audit's own.
- Release statement: `relnotes.txt` one directory up.

The archive has no release-date file. The release is identified by the
directory name, the metalink `version` element, and the `DT` lines of entries
updated in that release, which read `02-SEP-2026, entry version N`.

### 6.2 Obtaining sequences, annotations and evidence

Everything comes from the three extracted members, offline.

| Need | Source | Rule |
| --- | --- | --- |
| Organism subset | `uniprot_sprot.dat.gz` | Entries whose `OX` line contains `NCBI_TaxID=9606`. |
| Canonical sequence | The entry's `SQ` block, or the record `sp|ACC|NAME` in `uniprot_sprot.fasta.gz` with `OX=9606`. | Observed identical for all 20,431 human entries. |
| Accessions | `AC` lines | The first accession is primary. The rest are secondary. |
| Sequence and entry version | `DT` lines | `sequence version N`, `entry version N`. |
| Isoform declarations | `CC -!- ALTERNATIVE PRODUCTS` | `IsoId=...; Sequence=...;` where the sequence is `Displayed`, a list of `VSP_` identifiers, `External` or `Not described`. |
| Isoform sequences | `uniprot_sprot_varsplic.fasta.gz`, records `sp|ACC-N|NAME Isoform ... OX=9606` | One record per isoform described by `VSP_` features. The displayed isoform has no record there because it is the canonical sequence. |
| Phosphorylation annotations | `FT   MOD_RES` | Qualifier `/note` starting with `Phosphoserine`, `Phosphothreonine` or `Phosphotyrosine`. Text after a semicolon, such as `; by PKA`, is descriptive. |
| Coordinate system of an annotation | The `FT` location | A plain integer applies to the canonical sequence. `ISOID:position`, for example `P42684-4:647`, applies to that isoform sequence only. |
| Evidence | Qualifier `/evidence` | A comma-separated list of `ECO:code` optionally followed by `|source`, wrapped across lines. |
| Isoform to canonical correspondence | `FT   VAR_SEQ` | Describes each isoform's differences from the canonical sequence. |

Example from the release, `VIGLN_HUMAN` (Q00341):

```text
FT   MOD_RES         31
FT                   /note="Phosphoserine"
FT                   /evidence="ECO:0007744|PubMed:18669648,
FT                   ECO:0007744|PubMed:19369195, ECO:0007744|PubMed:19690332,
```

### 6.3 Conventions

**Identifiers.** A site is identified by accession, residue and position. The
accession is compared as an exact, case-sensitive string. A canonical site uses
the primary accession without a suffix. An isoform site uses the UniProt
isoform ID, such as `P46379-3`. Gene symbols and entry names are never used
for identity.

**Coordinates.** Positions are one-based on the full sequence as stored in the
release, counting the initiator methionine as position 1 even when it is
annotated as removed. A coordinate is meaningful only together with the
accession whose sequence it indexes.

**Sequence window.** Width 31: positions p-15 to p+15 of the same sequence,
with the site at the sixteenth character. Positions before residue 1 or after
the last residue are written as `_`, so the window is always 31 characters.
Residues are upper-case one-letter codes exactly as in the release, including
`U` and `X`. Comparison is exact string equality with no case folding,
trimming or wildcard. The width and padding match the source table, so
supplied windows are compared without transformation. The FASTA stage is
configured with `flank_size=15` so that PhosPy's own validation uses the same
width.

**Residue.** The reference residue at the position must be `S`, `T` or `Y` and
equal the reported residue.

**Evidence inclusion.** An annotation qualifies when it has at least one
evidence tag with code `ECO:0000269`, experimental evidence used in manual
assertion, or `ECO:0007744`, combinatorial computational and experimental
evidence used in manual assertion, which UniProt uses for sites from
large-scale proteomics. Every source attached to a qualifying tag is recorded,
whether `PubMed:`, `PDB:` or an entry-local `Ref.N`. Annotations supported only
by `ECO:0000250` (sequence similarity), `ECO:0000255` (sequence model),
`ECO:0000305` (curator inference) or `ECO:0000303` (non-traceable author
statement) do not qualify. Two further rules apply:

- An annotation is comparable only if the pinned sequence has the annotated
  residue at that position. Two human annotations in the release fail this
  because they describe a variant residue (`Phosphoserine; in variant
  Ser-159` on Q15154 and `in variant Ser-6` on O75478).
- Several annotations at the same sequence and position, for example
  `alternate` entries, count as one site, which qualifies if any of them does.

**Localisation.** The source table's `Localization prob`, the search engine's
probability that the phosphate sits on this residue, on a 0 to 1 scale. The
benchmark reports rows at or above 0.75 and below 0.75 separately. The value
describes the experiment and says nothing about the reference.

### 6.4 Classification rules

Accession, applied to the accession the workflow carries:

| Class | Rule | Evaluable for sequence agreement |
| --- | --- | --- |
| Canonical | Equals a primary accession of a human entry. | Yes, on the canonical sequence. |
| Isoform | Equals an isoform ID that has a record in the varsplic file. | Yes, on the isoform sequence. |
| Displayed isoform | Equals an isoform ID declared `Sequence=Displayed`. | Yes, on the canonical sequence. The declaration is the evidence. |
| Missing isoform | Isoform ID declared `External` or `Not described`, or an isoform-style ID whose base is a primary accession but which the entry does not declare. | No. Unresolved. |
| Secondary accession | Equals a secondary accession of one entry. | No for the primary metrics. Reported as its own class. |
| Ambiguous secondary accession | Equals a secondary accession of more than one entry. In the release 359 of 70,193 human secondary accessions do. | No. Ambiguous. |
| Not in reference | Anything else, including TrEMBL, obsolete and non-human accessions. | No. Unresolved. |

Unresolved and ambiguous rows are unevaluable. They are never counted as
sequence disagreement.

Shared peptides. A source row whose `Proteins` column lists more than one
accession is a shared mapping. The identity evaluated is the single accession
and position the workflow carries. The benchmark records, from the staged
file, the number of group members, whether their positions differ and whether
the row offers more than one sequence window. A row with more than one distinct
window is classified as an ambiguous sequence context and cannot enter the
build.

Ambiguous coordinates. A coordinate is ambiguous when the carried accession is
ambiguous under the rules above, or when the source offers several windows for
the row. Differing positions among group members do not make the carried
coordinate ambiguous, because a coordinate is scoped to its accession. Low
localisation is reported as a stratum and is not a mapping error.

Isoform coordinates. An isoform position is treated as a canonical position
only when the pinned release supplies the evidence:

1. the isoform is declared in the entry and has a varsplic sequence;
2. a projection built from the entry's `VAR_SEQ` features maps the isoform
   position to a canonical position, with the residue lying in sequence shared
   by both; and
3. the canonical sequence has the same residue at the projected position.

Without that, an isoform site is compared only with annotations given in that
isoform's own coordinates, and otherwise its annotation status is "not
comparable" and it stays out of the annotation-coverage denominator. Equal
position numbers or equal windows are not sufficient on their own.

A site that is sequence-consistent and comparable but has no qualifying
annotation has unknown phosphorylation status in the reference. That status
affects coverage only.

### 6.5 Observed content of the human subset

| Quantity | Value |
| --- | ---: |
| Human entries, all reviewed | 20,431 |
| Secondary accessions | 70,193 |
| Entries with alternative products | 10,684 |
| Isoform sequences in the varsplic file | 22,131 |
| Isoforms declared `External` or `Not described` | 232 and 50 |
| Entries whose displayed isoform is not numbered 1 | 481 |
| `MOD_RES` phosphoserine, phosphothreonine and phosphotyrosine | 41,513 |
| of which given in isoform coordinates | 597 |
| Qualifying under section 6.3 | 31,125 |
| Qualifying phosphoserine, phosphothreonine, phosphotyrosine | 25,239, 4,579 and 1,307 |
| Qualifying in isoform coordinates | 583 |
| Entries with at least one qualifying annotation | 6,569 |
| Not qualifying, mostly `ECO:0000250` alone | 10,388 |
| Entries containing selenocysteine `U` | 25 |

## 7. Dataset

### 7.1 Selection

PRIDE project PXD063667, "Microtubule anchoring and coupling of CD20 to the
RhoA/Rock1 pathway (PKCdelta KO SILAC phosphoproteomics)".

| Property | Value |
| --- | --- |
| Dataset DOI | `10.6019/PXD063667` |
| Associated article DOI | `10.1038/s44318-026-00781-5` |
| Licence | Creative Commons Public Domain (CC0), as stated by PRIDE |
| Sample | Ramos human B-cell line, SILAC, phosphopeptide-enriched and total fractions |
| Processing | MaxQuant 2.6.7.0, search database "human proteome set with isoforms" from UniProt |
| PRIDE status | Complete submission, public since 2026-04-17 |
| File base | `https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/04/PXD063667/` |
| Published checksums | `https://www.ebi.ac.uk/pride/ws/archive/v3/files/checksum/PXD063667` |

| File | Role | Size in bytes | MD5 published by PRIDE, matched | SHA-256 computed in this audit |
| --- | --- | ---: | --- | --- |
| `Phospho_STY_Sites.txt` | Benchmark input | 31,329,954 | `48960008b400d5b22d58a5f39949857f` | `71b9f2d82babf0ac31ee82c05d8cc00755c6b46ebefb76b10bfd01e617ac47b4` |
| `parameters.txt` | Provenance: MaxQuant version and settings | 4,413 | `41be995f9773a7e8772cfdd5231cc75a` | `38933b5e193094d9d80477d93c223d4bff27501e88c95a8fc12c4fabacf3d8bc` |
| `summary.txt` | Provenance: raw file to experiment | 20,490 | `07717ee57e54e3f32a06bebc0d490494` | `d192f00d8c34ebb2c730608aa60d47ddd9564b8a67224b3578f5dd0412a560ae` |
| `UniProt_ProteomeSet_Human_Isoform.fasta` | Diagnostic only: the search database | 56,151,003 | `d9d8f87fea224560cef3efda0ea5a7ec` | `768090c22df7aa9eacc89cd69f35f800928b193371c99c9958a013771e6f2a2f` |

PRIDE file identifiers: `Phospho_STY_Sites.txt` is
`ae828c4c67b69e13c0ce6e3618fa9703abf3a956fba959805af116c3b3947cc8`,
`parameters.txt` is
`5ba5cc4e101314c43f5f372ae9759567f42e0e75b76a9d77bdcd2f4d8ddd72f3`,
`summary.txt` is
`ec556b3bdb666330145c804817f72239c9c360991bdbd11542d3cdcf986c10b9`, and the
FASTA is `0711a72abd2f35117376706440fc3dce1aa3eecc4760a061789b109df8baccf0`.

Only `Phospho_STY_Sites.txt` is a benchmark input. The search database is
never used as a reference. It was read once to understand why some rows
disagree with the pinned release.

### 7.2 Schema and sample examined

The whole file was examined: UTF-8 with a byte-order mark, LF line endings,
one header line, 7,793 data rows and 1,205 columns. Columns that matter:

| Column | Content | Observed |
| --- | --- | --- |
| `id` | Unique row number from 0 | Unique. |
| `Proteins`, `Positions within proteins` | Every protein in the group and the site position in each, in matching order | 6,287 rows list more than one position. Blank on reverse rows. |
| `Leading proteins` | The leading subset of the group | 370 rows list more than one. Its first entry equals the first entry of `Proteins` on every non-reverse row. |
| `Protein`, `Position` | One protein and the position in it | Never blank. `Position` differs from the first entry of `Positions within proteins` on 139 non-reverse rows. |
| `Gene names` | Gene symbols, `;`-separated | Blank on 111 rows, of which 22 are neither reverse nor contaminant. |
| `Amino acid` | `S`, `T` or `Y` | 6,778, 982 and 33 rows. |
| `Localization prob` | Probability from 0 to 1 | Never blank. 5,142 rows at or above 0.75 and 2,651 below. |
| `Sequence window` | 31 characters, `_` padded, site at the centre | 37 rows hold two or more windows separated by `;`. 651 rows are padded. |
| `Phospho (STY) Probabilities` | Peptide with per-residue probabilities | Non-blank on every row the importer retained. |
| `Reverse`, `Potential contaminant` | `+` flags | 76 and 17 rows, 91 distinct. |
| `Intensity A1.1` to `Intensity D1.2` | Summed intensity for the eight phospho-enriched experiments | Numeric. Half of the cells are zero. |

The file has no `Sequence` and no `Modified sequence` column. A second real
site table from another project (MaxQuant 2.0.0.2) also lacks them.

Checked against the published search database: for all 7,702 non-reverse,
non-contaminant rows, the window computed at `Protein` and `Position` equals
one of the row's windows. It is the first window on 7,682 rows and a later one
on 20. `Protein` with `Position` is therefore the table's own statement of
site identity, and the first listed window does not always belong to it.

### 7.3 Importer and builder compatibility

Observed, in the order the problems appear:

| Attempt | Result |
| --- | --- |
| Default request on the file path | Fails: `peptide_sequence` cannot be inferred because the table has no `Sequence` column. |
| `peptide_sequence` mapped to `Phospho (STY) Probabilities` | Fails at the first non-flagged row with a blank gene name. |
| Additionally passing a DataFrame without the 22 such rows | Fails at the first row. The default pairing of `Leading proteins` with `Positions within proteins` reads the positions of all group members as sites on the one leading protein, which here gives duplicate site tokens. On a synthetic row with distinct group positions the same pairing imported a spurious multi-site row instead of failing. |
| Additionally mapping `protein_accession="Protein"`, `site_position="Position"`, `amino_acid="Amino acid"` | Import succeeds: 7,771 rows read, 91 removed as reverse or contaminant, 7,680 retained. No multi-site rows. No duplicate accession and site pairs. |
| Build with the default configuration | Fails: 2,602 candidate rows are below the localisation threshold. |
| Build with localisation ignored | Fails: 37 candidate rows carry several windows, and `;` is not an allowed window character. |
| Build after excluding rows with several windows and rows below 0.75 | Succeeds: 5,047 rows in, 5,047 rows out, nothing dropped or merged. |
| Same build with the pinned human FASTA and `flank_size=15` | Succeeds with the same 5,047 rows. |

So the dataset is compatible once the benchmark supplies an explicit column
mapping and performs three exclusions that the workflow cannot perform itself.
Through that path `site`, `protein_accession`, `protein_id` and
`site_sequence` were identical before and after the build on all 5,047 rows,
`localisation_confidence` was unchanged, and 17 gene symbols differed in case
only.

Row ledger for that run:

| Stage | Rows | Owner of the change |
| --- | ---: | --- |
| Staged file | 7,793 | |
| Excluded before import: blank gene name, not flagged | 22 | Benchmark |
| Passed to the importer | 7,771 | |
| Removed as reverse or contaminant | 91 | PhosPy importer |
| Importer candidates | 7,680 | |
| Excluded before build: several windows, or localisation below 0.75 | 2,633 (37 and 2,602, with 6 in both) | Benchmark |
| Passed to the builder | 5,047 | |
| Built dataset | 5,047 | PhosPy builder, no change |

### 7.4 Join to the pinned reference

Independent join of the staged file to the 2026_03 human subset, over the
7,702 rows that are neither reverse nor contaminant, using `Protein`,
`Position`, `Amino acid` and `Sequence window`:

| Outcome | Rows |
| --- | ---: |
| Accession is canonical | 3,325 |
| Accession is an isoform with a sequence | 1,521 |
| Accession is a secondary accession of one entry | 4 |
| Accession is not in the human Swiss-Prot subset | 2,852 |
| **Rows with a reference sequence** | **4,846** |
| Residue agrees at the position | 4,822 |
| Position beyond the sequence | 16 |
| Residue differs | 8 |
| **Among the 4,822 agreeing rows** | |
| Single source window, equal to the reference window | 4,798 |
| Several source windows, one equal to the reference window | 24 |
| Within 15 residues of a terminus | 396 |
| Canonical site with a qualifying annotation | 2,135 |
| Canonical site with only non-qualifying annotation | 141 |
| Canonical site with no annotation | 1,033 |
| Isoform site with a qualifying annotation in its own coordinates | 32 |
| Isoform site needing projection evidence | 1,481 |

This confirms that the dataset joins to the reference, that thousands of sites
are uniquely mappable and evaluable for sequence agreement, and that both
annotated and unannotated sequence-consistent sites occur.

PhosPy's own FASTA validation agreed with an independent recomputation on the
5,047 built rows, class for class: 2,902 validated, 1,843 accession not found,
290 insufficient flanking sequence, 5 residue mismatch, 7 out of bounds, and no
window conflict.

Real rows that illustrate the fixture classes, checked against the release:

| Site | What it shows |
| --- | --- |
| Q00341 S31 | Canonical, window `RSGLVPQQIKVATLNSEEESDPPTYKDAFPP`, qualifying annotation with seven sources. |
| P46379-3 S994 | Isoform site with no annotation in isoform coordinates. Canonical P46379 has the same 31-residue window at S964, where a qualifying annotation exists. Using 964 requires the projection evidence of section 6.4. |
| Q16851-2 S2 | N-terminal isoform site, window `______________MSQDGASQFQEVIRQEL`, annotated in isoform coordinates. |
| P30566 S9 | Near the N-terminus, sequence-consistent, no annotation. |
| Q14669 S991 | Residue differs. The search database held sequence version 1 with 1,992 residues and the release holds a 2,067-residue sequence. |
| P07900 S743 | Position beyond the 732-residue canonical sequence. |

### 7.5 Limitations for the real-data baseline

- 2,852 of 7,702 target rows, 37 per cent, carry a TrEMBL accession as
  `Protein` and cannot be evaluated against Swiss-Prot, even where a Swiss-Prot
  member sits in the same protein group. The benchmark must not substitute
  another group member, because that would evaluate an identity PhosPy did not
  carry. These rows are reported as unresolved.
- The search database predates the pinned release. Among its Swiss-Prot
  records, 106 canonical and 68 isoform sequences differ from 2026_03, and 7
  canonical accessions and 25 isoform IDs have no sequence under that
  identifier in the release. Some disagreement is therefore expected and
  reflects release drift, not a workflow error.
- The published search database has 105,276 headers where the project
  description states 105,300 entries, and its P07900 record is 1,244 residues
  long against 732 in the release. That is consistent with concatenated
  records and explains at least the P07900 out-of-range rows. The cause was
  not investigated further.
- 1,513 residue-agreeing rows are isoform sites. All but 32 need the
  projection reference from PHOSPY-UNIPROT-02 before they can contribute to
  annotation coverage.
- Missing intensities are written as zero in the table and are imported as
  zero. The built dataset is fit for identity comparison only. It must not be
  used for any quantitative conclusion.
- Rows below 0.75 localisation and rows with several windows never pass
  through the builder. They are compared with the reference at the import
  stage only.
- The associated article's DOI does not occur anywhere in the release flat
  file, so the dataset is not itself a source of the annotations it is
  compared with.

### 7.6 Alternatives considered

| Project | Finding | Decision |
| --- | --- | --- |
| PXD066687, human A549, iTRAQ, MaxQuant 2.6.7.0, reviewed-only search database | 10,489 of 10,529 target rows are canonical Swiss-Prot accessions and 10,471 agree in residue. No isoform accessions. No search database published. | Fallback. Choose it if maintainers prefer near-complete evaluability over isoform coverage. |
| PXD079682, human xenograft tumours, label-free, MaxQuant 2.0.0.2 | 10,753 rows with many isoform accessions. Xenograft material can contain non-human peptides, and neither parameters nor search database is published. | Rejected. |
| PXD000612, HeLa, MaxQuant 1.5.0.0 | `combined.zip` holds peptide and protein tables but no site table. Licensed under EBI terms of use, not CC0. | Rejected. |

## 8. Benchmark configuration for the dependent tickets

Read the staged table with every column as text, without missing-value
inference, as UTF-8 with a byte-order mark.

Importer request. `protein_accession`, `site_position` and `peptide_sequence`
must be mapped for the import to succeed, and `row_id` keeps lineage. The
other fields resolve to the same columns by inference and are stated so that
nothing depends on it. The two request objects below were run as written
against the staged inputs and gave the counts in sections 7.3 and 7.4.

```python
MaxQuantPhosphositeImportRequest(
    source=table,
    column_mapping=MaxQuantColumnMapping(
        protein_accession="Protein",
        site_position="Position",
        amino_acid="Amino acid",
        peptide_sequence="Phospho (STY) Probabilities",
        row_id="id",
        unique_feature_id="id",
        gene_symbol="Gene names",
        localisation_confidence="Localization prob",
        site_sequence="Sequence window",
        potential_contaminant="Potential contaminant",
        reverse="Reverse",
        intensity_columns=[
            "Intensity A1.1", "Intensity A1.2", "Intensity B1.1", "Intensity B1.2",
            "Intensity C1.1", "Intensity C1.2", "Intensity D1.1", "Intensity D1.2",
        ],
    ),
    contaminant_policy="remove",
    reverse_policy="remove",
    localisation_confidence_scale="probability",
)
```

`peptide_sequence` is a required field that the site-level lane never reads.
The mapping above satisfies it with the only peptide-like column the table
has.

Benchmark-owned exclusions, each counted and reported with its reason:

1. Before import: rows with a blank gene name that are neither reverse nor
   contaminant.
2. Before build: candidate rows whose window contains `;`.
3. Before build: candidate rows with localisation below 0.75.

Builder request. Build it from the filtered candidate tables with the same
fields `to_dataset_build_request` sets, or call that method directly when no
exclusion is needed, as in the fixture.

```python
DatasetBuildRequest(
    phospho=phospho_candidate,
    site_metadata=site_metadata_candidate,
    organism=Organism.HUMAN,
    input_intensity_scale="linear",
    preprocessing_config=DatasetPreprocessingConfig(
        localisation=DatasetLocalisationConfig(
            mode="require_threshold",
            min_confidence=0.75,
            confidence_column="localisation_confidence",
        ),
        site_sequence_resolution=DatasetSiteSequenceResolutionConfig(
            fasta_path=reference_fasta,
            mode="validate_existing_and_fill_missing",
            flank_size=15,
        ),
    ),
)
```

The reference FASTA is the human canonical records plus the human varsplic
records of the pinned release, 42,562 records, with UniProt-style headers so
that PhosPy keys each record by the accession between the first two `|`
characters. Accessions must be unique in the file.

Comparisons and their owners:

| Comparison | Owner |
| --- | --- |
| Rows removed as reverse or contaminant | PhosPy importer, read from `quality_report`. |
| Accession, site token, window and localisation equal before and after the build | Benchmark, joining candidates to the dataset by position or by accession and site. This measures preservation. |
| Site token form, window alphabet, window centre against residue, localisation threshold, duplicate keys | PhosPy builder. Observable only as a build failure. |
| Per-row agreement of accession, position, residue and window with the supplied FASTA | PhosPy FASTA stage, read from `row_diagnostics`. |
| Accession class, residue agreement, bounds, reference window including termini, shared and ambiguous mapping, isoform projection, annotation coverage and evidence | Benchmark only, from the pinned reference and the staged file. |

Expected workflow behaviour for the fixture case classes, from the probes:

| Case | Without FASTA | With FASTA |
| --- | --- | --- |
| Valid canonical or isoform site, interior | Built, values preserved. | `resolved`. |
| Valid site within 15 residues of a terminus, padded window supplied | Built, window preserved. | `insufficient_flanking_sequence`, row kept. |
| Same, no window supplied | Build fails. | Build fails. |
| Isoform coordinate presented under the canonical accession | Built unchanged. | `residue_mismatch`, `existing_sequence_conflict` or `site_out_of_bounds`, row kept. If the canonical residue happens to match and the window is equal, `resolved`. |
| Wrong residue, unpadded window whose centre shows the true residue | Build fails on the centre check. | Build fails on the centre check. |
| Wrong residue, padded window | Built unchanged. | `residue_mismatch`, row kept. |
| Wrong coordinate, correct residue letter | Built unchanged. | `residue_mismatch`, `existing_sequence_conflict` or `site_out_of_bounds`, row kept. |
| Accession absent from the reference | Built unchanged. | `accession_not_found`, row kept. |
| Shared protein group | Built for the carried accession. Group membership is not observable. | As for the carried accession. |
| Two rows with the same accession and site | Build fails under `as_input`. Merged under `build_from_metadata` with an explicit policy. | Same. |
| Several windows in one row, localisation below threshold, blank gene name | Import or build fails. | Same. |

Because one invalid row fails a whole build, the benchmark has to run invalid
fixture cases in isolation from the valid ones.

## 9. Staging, verification and redistribution

Neither input is committed to the repository. The UniProt archive is 1.7 GB.
The site table is 31 MB, below the 50 MiB review limit in
`scripts/check_repository_hygiene.py` but far larger than a fixture should be.

Obtain and verify, in an empty directory outside the tracked tree:

```bash
curl -L -O https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_03/knowledgebase/uniprot_sprot-only2026_03.tar.gz
curl -L -O https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_03/knowledgebase/RELEASE.metalink
md5sum uniprot_sprot-only2026_03.tar.gz      # 72bde90a790a012836fb9f3227e11c92
sha256sum uniprot_sprot-only2026_03.tar.gz   # 12e2a115784fcc5a389adada32a3fca34c87c2fec990b1ba7c9aa40e6d48bd69
tar -xzf uniprot_sprot-only2026_03.tar.gz uniprot_sprot.dat.gz uniprot_sprot.fasta.gz uniprot_sprot_varsplic.fasta.gz

curl -L -O https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/04/PXD063667/Phospho_STY_Sites.txt
curl -L -O https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/04/PXD063667/parameters.txt
curl -L -O https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/04/PXD063667/summary.txt
md5sum Phospho_STY_Sites.txt                 # 48960008b400d5b22d58a5f39949857f
sha256sum Phospho_STY_Sites.txt              # 71b9f2d82babf0ac31ee82c05d8cc00755c6b46ebefb76b10bfd01e617ac47b4
```

On Windows, `Get-FileHash -Algorithm MD5` and `Get-FileHash -Algorithm SHA256`
give the same digests. The MD5 values are the ones the providers publish and
tie the copy to the source. The SHA-256 values are this audit's and are the
ones the benchmark should record. Keep the downloaded bytes unchanged: do not
re-save, re-encode or convert line endings, and do not place them where Git
normalises text.

Checksums to compute and record when the inputs are staged:

- SHA-256 and size of the archive, of each extracted member used, and of
  `Phospho_STY_Sites.txt`, `parameters.txt` and `summary.txt`;
- SHA-256 of every prepared file derived from them: the human entry subset,
  the reference FASTA, the annotation table, the isoform projection table and
  the fixture inputs and expected results;
- the `fasta_sha256` PhosPy reports for the reference FASTA, which must equal
  the benchmark's own digest of that file.

Redistribution:

| Material | Licence | Constraint |
| --- | --- | --- |
| UniProtKB release files and anything derived from them | CC BY 4.0, stated in the metalink and in every entry | May be redistributed with attribution to the UniProt Consortium and the release number. A small fixture subset can be committed with that attribution in its manifest. |
| PXD063667 files | CC0, as stated by PRIDE | No licence restriction. Cite the dataset DOI. Stage the full table and commit at most a few rows. |

Repository conventions that affect PHOSPY-UNIPROT-02:

- Small fixtures belong under `tests/fixtures/` with provenance, per ADR-0015.
  Reference material staged for the benchmark is not runtime reference data
  and must not go under `src/phospy/data/`.
- `.gitattributes` normalises `tests/fixtures/**` files ending in `.csv`,
  `.json`, `.md`, `.txt` and `.tsv` to LF. Fixture checksums must be computed
  on LF bytes. No rule covers `.fasta`, so a committed FASTA needs its own rule
  or it may change bytes between platforms, which would change the
  `fasta_sha256` PhosPy reports.

## 10. Blockers and separate-scope items

No blocker prevents the benchmark. The following limitations are worked around
in benchmark code. Removing any of them means changing supported importer or
builder behaviour, which needs its own ticket.

| Limitation | Evidence | Benchmark handling |
| --- | --- | --- |
| The MaxQuant importer cannot read a genuine site table with default settings. It requires a peptide `Sequence` column the table does not have. Its default protein and position columns read the positions of other protein-group members as extra sites on the leading protein, which either aborts the import or creates a spurious multi-site row. | Sections 5 and 7.3. The repository's own fixtures in `tests/fixtures/maxquant/` include `Sequence` and `Modified sequence` columns and omit `Leading proteins`, so current tests do not exercise the real layout. `docs/importers.md` says the implementation recognises these exports. | Explicit column mapping to `Protein` and `Position`, which hold one value per row. |
| A blank gene name aborts the import. | 22 target rows in PXD063667. | Counted exclusion before import. |
| A row with several sequence windows passes the importer and then fails the build. | 37 rows. | Counted exclusion before build, classified as ambiguous sequence context. |
| No localisation mode removes rows. | 2,602 rows below 0.75 fail the default build. | Counted exclusion before build. |
| Concrete importers are not exported from a supported aggregate. | Section 3.1. | Import from `phospy.io.readers` and say so in the report. |

Observations that do not need handling but should be known:

- `site_sequence_resolution_summary()` counts supplied windows that could not
  be validated as provided, with zero unresolved. The benchmark reads
  `row_diagnostics` instead. The layout of that diagnostics payload is not
  described in the user documentation, so the benchmark should read it
  defensively and record the PhosPy version.
- The FASTA stage has no terminal padding, and the window alphabet rejects
  `U`. A window that reaches a selenocysteine would fail the build. None
  occurred in the selected dataset.
- If the dataset or the reference is replaced, re-run the checks in sections
  7.2 to 7.4 before reusing these decisions.

## 11. Handoff

PHOSPY-UNIPROT-02:

- Stage and extract the archive of section 6.1. Build the human subset with
  the parsing rules of section 6.2 and the evidence rules of section 6.3.
- Keep, for every annotation, the sequence ID and coordinate system it applies
  to. Build the `VAR_SEQ` projection that section 6.4 requires and record which
  isoform positions it covers.
- Write fixture inputs as a MaxQuant-style site table with the real column
  layout of section 7.2, not the layout of the existing MaxQuant fixtures.
- Derive expected windows with the 31-residue padded convention. Cover the
  case classes in the last table of section 8. The real sites in section 7.4
  are candidates.

PHOSPY-UNIPROT-03:

- Use the request objects of section 8 and the counting units of section 3.4.
- Rebuild lineage as described in section 5, and always map `row_id="id"`.
- Report unevaluable rows separately from discordant rows, following section
  6.4.
- Follow `tests/unit/test_benchmark_scripts_smoke.py` for script conventions.

PHOSPY-UNIPROT-04:

- Regenerate every count in sections 7.3 and 7.4 through the benchmark. Treat
  the values here as a cross-check, not as the baseline.
- Carry the limitations of section 7.5 into the published interpretation.
