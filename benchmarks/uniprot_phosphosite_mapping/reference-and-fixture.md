# UniProtKB phosphosite mapping benchmark: pinned reference and frozen fixture

Ticket PHOSPY-UNIPROT-02. Prepared on 2026-12-08 from the inputs selected in
[the workflow audit](workflow-audit-and-input-selection.md), referred to below
as "the audit".

This note records what the reference contains, how to stage and verify it, and
what the frozen fixture expects. It adds no benchmark entry point and runs no
workflow assertion. Those belong to PHOSPY-UNIPROT-03.

## 1. What was added

| Path | Content |
| --- | --- |
| `benchmarks/uniprot_phosphosite_mapping/uniprot-release-2026_03.json` | Release descriptor: source locations, licence and checksums of the archive and the three members used. |
| `benchmarks/uniprot_phosphosite_mapping/human-reference-manifest.json` | Pinned manifest of the whole-organism reference: rules, coverage and the checksum of every prepared file. The files themselves are staged locally. |
| `tests/fixtures/uniprot_phosphosite_mapping/` | The frozen fixture: reference subset, input tables, expected results, `MANIFEST.json` and `PROVENANCE.md`. |
| `scripts/active/prepare_uniprot_phosphosite_reference.py` | Builds a reference directory from the staged release, checks its file digests, or verifies it against a pin. |
| `scripts/support/uniprot_reference_preparation.py` | Flat-file parser and table builders used by the script above. |
| `scripts/active/generate_uniprot_phosphosite_mapping_fixture.py` | Writes the input tables and expected results from the committed reference subset. |
| `scripts/active/verify_uniprot_phosphosite_mapping_fixture.py` | Re-derives every expected value offline, with code independent of the generator. |

All four scripts use the standard library only. None imports PhosPy and none
opens a network connection.

## 2. Pinned reference

### 2.1 Source

| Item | Value |
| --- | --- |
| Database | UniProtKB/Swiss-Prot |
| Release | 2026_03, dated 2 September 2026 |
| Organism | *Homo sapiens*, NCBI taxon 9606 |
| Licence | CC BY 4.0. Attribution: UniProt Consortium, UniProtKB/Swiss-Prot release 2026_03. |
| Archive | `https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_03/knowledgebase/uniprot_sprot-only2026_03.tar.gz`, mirrored under the same path on `ftp.ebi.ac.uk` |
| Published checksum | `RELEASE.metalink` in the same directory gives the archive size and MD5. UniProt publishes nothing for the members. |

| File | Size in bytes | MD5 | SHA-256 |
| --- | ---: | --- | --- |
| `uniprot_sprot-only2026_03.tar.gz` | 1,738,792,501 | `72bde90a790a012836fb9f3227e11c92` (published) | `12e2a115784fcc5a389adada32a3fca34c87c2fec990b1ba7c9aa40e6d48bd69` |
| `uniprot_sprot.dat.gz` | 700,301,138 | `a31b5d0756f0a8f94164bf20b703812c` | `c87208822a56e8ae0d6bf5072c287b35e42a8b9f25e8bd771389abc5b7a29c38` |
| `uniprot_sprot.fasta.gz` | 93,801,562 | `bc9d398533e6df582b563c6c03093bd0` | `a9c3496aa727e61d25d9e1291c9ba28d2c2ad19c0e26569dc083d53ec4169536` |
| `uniprot_sprot_varsplic.fasta.gz` | 8,585,077 | `89523edbab859c132949bb25dd91b4eb` | `58a49a6c0d30e6363075f0ab71fa97d33948e4d30cfd477b1354a11d968899f7` |

Every digest in this table was recomputed on the staged copy for this ticket
and equals the value the audit recorded.

### 2.2 Reference directory

A reference directory has the same five files whether it covers the whole
organism or a subset. PHOSPY-UNIPROT-03 can therefore read the fixture subset
and the staged human reference with one loader.

| File | One row or record per | Columns or content |
| --- | --- | --- |
| `sequences.fasta` | Sequence | Canonical records, then isoform records, copied line for line from the release with their UniProt headers. PhosPy keys each record by the text between the first two `\|` characters. |
| `accessions.tsv` | Accession or isoform ID | `accession`, `accession_class`, `entry_accessions`, `entry_names`, `sequence_id`, `sequence_length`, `isoform_sequence_source`, `isoform_projection`, `primary_isoform_ids` |
| `phospho_annotations.tsv` | `MOD_RES` phosphoserine, phosphothreonine or phosphotyrosine annotation | `entry_accession`, `sequence_id`, `coordinate_basis`, `position`, `modification`, `annotated_residue`, `sequence_residue`, `comparable`, `qualifying`, `qualifying_evidence`, `other_evidence`, `note` |
| `isoform_projection.tsv` | Stretch an isoform shares with its canonical sequence | `isoform_id`, `canonical_accession`, `isoform_start`, `isoform_end`, `canonical_start`, `canonical_end` |
| `reference_manifest.json` | | Release, organism, scope, conventions, rules, coverage counts and the size and SHA-256 of the four files above. |

Tables are UTF-8, tab-separated, LF-terminated, with one header line and no
quoting. Lists inside a cell are joined with `;`.

### 2.3 Selection procedure

1. Keep every flat-file entry whose `OX` line has `NCBI_TaxID=9606`. The
   first accession on the `AC` lines is primary and the rest are secondary.
2. Take the canonical record `sp|ACC|NAME` of each entry from
   `uniprot_sprot.fasta.gz` and require it to equal the entry's `SQ` block.
3. Take every `OX=9606` record of `uniprot_sprot_varsplic.fasta.gz` as an
   isoform sequence. Each must be declared in an `ALTERNATIVE PRODUCTS`
   comment.
4. Classify each accession and isoform ID (section 2.4).
5. Record each phospho `MOD_RES` annotation with the sequence and coordinate
   system its location names (sections 2.5 and 2.6).
6. For each isoform with a sequence, apply its `VAR_SEQ` edits to the canonical
   sequence. Keep the unchanged stretches as projection segments only if the
   result equals the isoform's FASTA sequence exactly.

A subset reference applies the same steps to the whole organism and then keeps
the rows of the selected entries. Accession classes therefore keep their
organism-wide meaning: a secondary accession shared with an entry outside the
subset is still `ambiguous_secondary`, and `entry_accessions` still names every
owning entry.

### 2.4 Accession and isoform policy

| `accession_class` | Rule | Evaluated on | Human entries in 2026_03 |
| --- | --- | --- | ---: |
| `canonical` | Primary accession of an entry. | Canonical sequence. | 20,431 |
| `isoform` | Isoform ID with a record in the isoform FASTA. | That isoform sequence. | 22,131 |
| `displayed_isoform` | Isoform ID declared `Sequence=Displayed`. The declaration is the evidence. | Canonical sequence named by `sequence_id`. | 10,684 |
| `secondary_isoform` | Further ID listed after the first in an `IsoId` field, for exactly one isoform. | Not evaluated. Own class. | 95 |
| `ambiguous_secondary_isoform` | The same, for more than one isoform. | Not evaluable. | 1 |
| `missing_isoform` | Declared isoform ID to which no human entry gives a sequence. | Not evaluable. | 50 |
| `secondary` | Secondary accession of exactly one entry. | Not evaluated for the primary metrics. Own class. | 69,834 |
| `ambiguous_secondary` | Secondary accession of more than one entry. | Not evaluable. | 359 |

Two further classes are decided at comparison time because they concern
identifiers the table does not list:

- `undeclared_isoform`: an isoform-style ID absent from `accessions.tsv` whose
  base is a canonical accession.
- `not_in_reference`: any other accession, including TrEMBL, obsolete and
  non-human accessions.

An accession is compared as an exact, case-sensitive string. Gene symbols and
entry names are never used for identity.

Three points go beyond the audit's table. None changes its dataset counts: the
join of section 6 reproduces them.

- An isoform ID can be declared by several entries. It takes the first class
  that applies, in the order `isoform`, `displayed_isoform`,
  `secondary_isoform`, `missing_isoform`. The 232 `External` declarations in
  the human entries name 224 distinct IDs. Another human entry gives 211 of
  them a sequence (110 `isoform`, 101 `displayed_isoform`), so those are
  evaluable. The other 13 are secondary isoform IDs. None is a missing
  isoform: the 50 missing isoforms are all `Not described`.
- 114 declarations list more than one ID. The audit did not classify the extra
  IDs. They are `secondary_isoform` here, by analogy with secondary accessions.
  `Q08AF8-1` is such an ID for two isoforms and is the one
  `ambiguous_secondary_isoform`.
- 345 isoform IDs have a base that is not the primary accession of the
  declaring entry. Ownership is therefore read from the declaration, never
  from the ID text.

### 2.5 Evidence rules

For each `FT MOD_RES` feature, read the `/note` up to the first semicolon,
trim surrounding whitespace and remove a leading `(Microbial infection) `
qualifier, if present. Include the feature when the remaining text exactly
matches `Phosphoserine`, `Phosphothreonine` or `Phosphotyrosine`. The table
stores the bare name in `modification` and the full note, including the
qualifier and any descriptive suffix such as `; by PKA`, in `note`.

Other modifications remain outside this reference, including
`Phosphohistidine`, `Diphosphoserine`, `O-(pantetheine 4'-phosphoryl)serine`,
`O-(2-cholinephosphoryl)serine` and `5-glutamyl glycerylphosphorylethanolamine`.
Preparation counts each excluded `MOD_RES` feature in scope whose full note
contains any of the three included names as a whole word, ignoring case for
this count. The CLI and the manifest's `coverage.excluded_phospho_like_features`
field report the total. A nonzero count allows preparation to complete and
flags notes for review. The count is zero for this release.

An annotation qualifies when at least one of its evidence tags has code
`ECO:0000269` or `ECO:0007744`. Every tag with a qualifying code is recorded
with its source in `qualifying_evidence`, for example
`ECO:0007744|PubMed:18669648`. Tags with any other code go to
`other_evidence`. Non-qualifying annotations are kept in the table so that "no
annotation" and "only a non-qualifying annotation" can be told apart.

`comparable` is `true` only when the pinned sequence has the annotated residue
at the annotated position. Three annotations in the release fail this: the two
variant-residue annotations the audit found (Q15154 position 159, O75478
position 6) and one in isoform coordinates, `Q96PH1-4:490`, annotated as
phosphothreonine where the isoform sequence has serine.

Several annotations at one `sequence_id` and position are one site, which
qualifies when any of them does.

| Quantity, human entries | Value |
| --- | ---: |
| Phospho `MOD_RES` annotations | 41,520 |
| in canonical coordinates, in isoform coordinates | 40,923 and 597 |
| Excluded phospho-like `MOD_RES` features | 0 |
| Qualifying | 31,132 |
| Qualifying phosphoserine, phosphothreonine, phosphotyrosine | 25,242, 4,583 and 1,307 |
| Qualifying in isoform coordinates | 583 |
| Qualifying and comparable | 31,129, on 31,119 distinct sites |
| Entries with at least one qualifying annotation | 6,569 |
| Not qualifying | 10,388 |

The microbial infection qualifier adds seven qualifying annotations in
canonical coordinates and two distinct qualifying sites to the original
reference.

### 2.6 Coordinate basis

Positions are one-based on the full sequence stored in the release. A position
is meaningful only with the `sequence_id` whose sequence it indexes.

| `coordinate_basis` | `MOD_RES` location | `sequence_id` | The position indexes |
| --- | --- | --- | --- |
| `canonical` | A plain integer, such as `31` | The entry's primary accession | The canonical sequence |
| `isoform` | `ISOFORM_ID:integer`, such as `P46379-4:832` | That isoform ID | That isoform sequence only |

An isoform position is treated as a canonical position only inside a segment
of `isoform_projection.tsv`. Within a segment the canonical position is
`canonical_start + (position - isoform_start)`. Residues inside a replaced
stretch are never projected, even when the replacement repeats part of the
original. All 22,131 human isoform sequences were rebuilt exactly from their
`VAR_SEQ` edits, giving 34,263 segments. An isoform that could not be rebuilt
would be marked `vsp_reconstruction_failed` and get no segments.

The sequence window is the audit's: 31 characters, positions p-15 to p+15 of
the same sequence, `_` beyond either terminus, compared by exact string
equality.

### 2.7 Scope for annotation coverage

The manifest's `scope` and `annotation_evaluation_scope` blocks state this in
machine-readable form.

| Situation | Meaning |
| --- | --- |
| Accession in `accessions.tsv` with a `sequence_id` | The reference has the entry. Sequence agreement can be evaluated. |
| Such a site, sequence-consistent, with no row in `phospho_annotations.tsv` | A missing annotation on a comparable entry. Phosphorylation status is unknown in the reference. The site counts in the coverage denominator only. |
| The same with only non-qualifying rows | Also unknown status, denominator only. |
| Isoform site with no annotation in its own coordinates and outside every projection segment | Not comparable. Outside the denominator. |
| Accession absent from `accessions.tsv`, or of a class without a sequence | A missing reference entry. Unevaluable. Never counted as disagreement or as a missing annotation. |

The reference includes every `MOD_RES` feature in supported coordinates for
entries in scope whose note matches the rule in section 2.5. In 2026_03, this
includes the seven microbial infection annotations and the scan found zero
excluded features naming one of the three modifications as a whole word.
For a canonical or displayed-isoform site the annotations
are those with that `sequence_id` and position. For an isoform site they are the
annotations in the isoform's own coordinates together with, inside a projection
segment, those at the projected canonical position.

Preparation rejects phospho `MOD_RES` features explicitly located on a
`Sequence=Displayed` isoform. The benchmark stores that sequence under the
canonical accession and uses canonical-coordinate annotations for displayed
isoform lookups.

The whole-organism reference can call any accession it does not list "not in
the reference". A subset cannot: it is complete for its own entries only. The
subset selection therefore lists `declared_absent_accessions`. Each entry has a
required `accession` string, an optional `role` describing its use in the fixture,
and an optional `absence_scope`. For both scopes, preparation rejects an accession
found in the complete organism accession and isoform table or on any `AC` line
in the pinned release.

| Selection `absence_scope` | Claims recorded in the subset manifest |
| --- | --- |
| Omitted or `"release"` | Both `absent_from_organism_reference` and `absent_from_release_accession_lines` are `true`. |
| `"organism"` | Only `absent_from_organism_reference` is recorded as `true`. |

Any other value fails preparation. The fixture uses the default for its two
UniProt-style identifiers and `"organism"` for the MaxQuant identifier `REV__H3BV60`.

## 3. Staging and verification

### 3.1 Stage the release

Use an empty directory outside the repository. Keep the downloaded bytes
unchanged.

```bash
STAGE=/path/outside/the/repository/uniprot_2026_03
mkdir -p "$STAGE/release" && cd "$STAGE"
curl -L -O https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_03/knowledgebase/uniprot_sprot-only2026_03.tar.gz
curl -L -O https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_03/knowledgebase/RELEASE.metalink
md5sum uniprot_sprot-only2026_03.tar.gz   # 72bde90a790a012836fb9f3227e11c92, as in RELEASE.metalink
tar -xzf uniprot_sprot-only2026_03.tar.gz -C release \
  uniprot_sprot.dat.gz uniprot_sprot.fasta.gz uniprot_sprot_varsplic.fasta.gz
```

This is the only step that needs the network. On Windows, run the `tar` line in
Git Bash with a POSIX path, or use `Get-FileHash` and any archive tool.

### 3.2 Prepare the whole-organism reference

From the repository root:

```bash
python scripts/active/prepare_uniprot_phosphosite_reference.py \
  --release-dir "$STAGE/release" \
  --archive "$STAGE/uniprot_sprot-only2026_03.tar.gz" \
  --outdir "$STAGE/reference_human" \
  --expect-manifest benchmarks/uniprot_phosphosite_mapping/human-reference-manifest.json
```

The script checks the size and SHA-256 of each member against the release
descriptor before reading it, and the size, MD5 and SHA-256 of the archive when
`--archive` is given. It writes the directory only if the result reproduces the
pinned manifest. It took under a minute on the development machine.

| Prepared file | Size in bytes | Records | SHA-256 |
| --- | ---: | ---: | --- |
| `sequences.fasta` | 29,338,408 | 42,562 | `e98c215d7c1bf5c1bcc0578210e8fe693c5c07568bc630145643c38e09278a13` |
| `accessions.tsv` | 6,749,620 | 123,585 | `76987cdbb137ed6119707efce798218a35cc1acd55bab9176b9e497e4ca074e4` |
| `phospho_annotations.tsv` | 4,930,654 | 41,520 | `e01d4ffafab7741998b2e4aa7aa44e6a187c19f495e4ee4866ccd02f70b69868` |
| `isoform_projection.tsv` | 1,019,611 | 34,263 | `9eb8ea11f96f3d9b019e064575add76cc487f99865c118c90714c5a00e98406a` |

These files are not committed: together they are 42 MB, and the reference
FASTA alone is 29 MB. Repeated builds from the same members gave identical
bytes.
`sequences.fasta` is the file to pass to PhosPy's FASTA stage, and its SHA-256
is the value PhosPy should report as `fasta_sha256`.

### 3.3 Verify a staged copy later

```bash
python scripts/active/prepare_uniprot_phosphosite_reference.py --check-only \
  --outdir "$STAGE/reference_human" \
  --release-dir "$STAGE/release" \
  --expect-manifest benchmarks/uniprot_phosphosite_mapping/human-reference-manifest.json
```

`--check-only` checks the prepared files' sizes and digests against the local
manifest. Adding `--release-dir` checks the staged release members as well.
Without `--expect-manifest`, a successful run prints
`reference_status=self_consistent` followed by
`Reference was not compared with a pin.`. In both preparation and check-only mode,
a matching `--expect-manifest` prints `reference_status=verified`, followed by
`expected_manifest_path` (the resolved path) and `expected_manifest_sha256`
(the digest of that file's bytes). The pin must be a distinct file outside the
staged directory. Links to the staged manifest are refused. A separate copy of
the staged manifest also compares equal, so use the committed repository pin
to establish agreement with the reviewed reference.

### 3.4 Check or recut the fixture subset

The subset under `tests/fixtures/uniprot_phosphosite_mapping/reference` is cut
from the same release by the entries listed in its `selection.json`.

```bash
# confirm the committed subset is what the release gives
python scripts/active/prepare_uniprot_phosphosite_reference.py \
  --release-dir "$STAGE/release" \
  --selection tests/fixtures/uniprot_phosphosite_mapping/reference/selection.json \
  --outdir "$STAGE/reference_fixture_check" \
  --expect-manifest tests/fixtures/uniprot_phosphosite_mapping/reference/reference_manifest.json
```

To change the subset, edit `selection.json`, run the same command with
`--outdir tests/fixtures/uniprot_phosphosite_mapping/reference` and without
`--expect-manifest`, then regenerate the fixture (section 3.5) and review the
diff.

### 3.5 Verify the fixture offline

No staged release is needed.

```bash
python scripts/active/verify_uniprot_phosphosite_mapping_fixture.py
# or: make verify-uniprot-phosphosite-mapping-fixture
```

Expected output ends with `network_access=blocked` and
`fixture_status=verified`. The verifier replaces the socket constructors with
ones that raise for the whole run, so any attempt to reach the network fails
the command. It checks, in order:

1. every file is listed in `MANIFEST.json` with a matching SHA-256, in UTF-8
   with LF line endings and a final newline;
2. the reference subset agrees with itself: sequence lengths, accession
   classes, each annotation's residue and flags, and the residues of every
   projection segment;
3. each input row equals the `input` block of its case;
4. each case's reference, benchmark and workflow expectations are reproduced;
5. the cases cover every required scenario.

The same checks run in the test suite, together with a byte-for-byte
regeneration of the fixture:

```bash
python -m pytest -o addopts= tests/release/test_uniprot_phosphosite_mapping_fixture.py
```

To regenerate the fixture after a deliberate change:

```bash
python scripts/active/generate_uniprot_phosphosite_mapping_fixture.py
# or: make fixtures-uniprot-phosphosite-mapping
```

## 4. Fixture

### 4.1 Layout

```text
tests/fixtures/uniprot_phosphosite_mapping/
  MANIFEST.json                 family manifest with the SHA-256 of every file
  PROVENANCE.md                 attribution and licences
  reference/                    reference subset: 8 entries, 17 sequences
    selection.json              which entries, and which accessions are declared absent
    reference_manifest.json
    sequences.fasta  accessions.tsv  phospho_annotations.tsv  isoform_projection.tsv
  inputs/
    phospho_sty_sites.txt       main table, 31 rows
    isolated/                   4 tables that must each be run alone
  expected/
    expected_results.json       one case per input row
```

The subset holds Q00341, P28482, P46379, Q16851, P30566, P20963, P0CG34 and
P0CG35 with their 9 isoform sequences, 42 phospho annotations and 23
projection segments. It is redistributed under CC BY 4.0 with the attribution
in `PROVENANCE.md`. Under ADR-0015 it is test fixture data. It is not runtime
reference data and is not packaged.

### 4.2 Input tables

The tables have the column layout of a genuine MaxQuant
`Phospho (STY)Sites.txt`, reduced to the columns the audit identified, in their
original order: `Proteins`, `Positions within proteins`, `Leading proteins`,
`Protein`, `Gene names`, `Localization prob`, `Amino acid`, `Sequence window`,
`Phospho (STY) Probabilities`, `Intensity A1.1` to `Intensity D1.2`, `Reverse`,
`Potential contaminant`, `id`, `Position`. Like a genuine export they are
tab-separated UTF-8 with a byte-order mark and LF line endings, and have no
`Sequence` or `Modified sequence` column.

The workflow calls `phospy.api.import_maxquant_site_table` and uses `Protein` and
`Position` for the carried identity. `id` supplies source row lineage and
`Localization prob` supplies localisation confidence. The import emits site
candidates without peptide evidence. [Current benchmark workflow](mapping-benchmark.md#3-what-a-run-does)

The rows are constructed, not copied from a dataset. Windows and peptides are
taken from the pinned sequences except for the synthetic window and peptide of
the unflagged reverse row shaped after PXD066687 row 7035. Three kinds of value come from PXD063667
(CC0): the contaminant row, the window of the TrEMBL accession, and the
localisation probability of the seven rows whose site also occurs in that
project. Intensities are placeholders with no scientific meaning. A few are
zero, as missing values are in a genuine table.

One invalid row fails a whole import or build. The fixture therefore has two
kinds of table:

- the main table, for one import and one build after the benchmark's
  documented exclusions. It holds the valid rows, the rows the benchmark must
  exclude, and the deliberate errors PhosPy carries through;
- four isolated tables, each run alone without exclusions, for the paths in
  which PhosPy rejects the input or derives a value.

### 4.3 Expected results

`expected/expected_results.json` has one case per input row. Each case has a
stable `case_id`, its `table_id` and `row_id`, and four blocks.

| Block | Content | Authority |
| --- | --- | --- |
| `input` | The row as the benchmark should read it. | The input table. |
| `reference_expectation` | Accession class, sequence and isoform ID, sequence length, position, reference residue, 31-residue reference window, terminus flag, canonical projection, and the annotations found. | The pinned reference only. |
| `benchmark_expectation` | `mapping_outcome`, `window_outcome` and `annotation_outcome` with reasons, the annotation basis, the shared-group summary, and which supplied window equals the reference window. | The audit's classification rules applied to the block above. |
| `workflow_expectation` | Benchmark exclusion, importer outcome, importer candidate, builder outcome with and without the FASTA, FASTA-stage status, expected output values, and what PhosPy does if an excluded row is passed anyway. | The documented benchmark workflow and builder behaviour. |

The file also defines every outcome value under `vocabulary`, records the
request settings the workflow expectations assume under
`workflow_configuration`, and gives per-table row ledgers and expected
site-table importer diagnostics.

Outcome values:

| Field | Values |
| --- | --- |
| `mapping_outcome` | `sequence_agreement`; `sequence_disagreement` (`position_out_of_bounds`, `residue_mismatch`); `ambiguous` (`ambiguous_secondary_accession`, `ambiguous_secondary_isoform`, `multiple_sequence_windows`); `unresolved` (`accession_not_in_reference`, `undeclared_isoform`, `missing_isoform_sequence`, `secondary_accession`, `secondary_isoform`); `not_evaluated` (`reverse`, `potential_contaminant`) |
| `window_outcome` | `window_agreement`; `window_disagreement`; `not_comparable` |
| `annotation_outcome` | `qualifying_annotation`; `no_qualifying_annotation` (`no_annotation`, `non_qualifying_annotation_only`); `not_comparable` |

Ambiguous and unresolved rows are unevaluable and are never counted as
disagreement. Reverse and contaminant rows are outside the comparison.

### 4.4 Cases

Main table, `inputs/phospho_sty_sites.txt`. "Built" means present in the
dataset with accession, site and window preserved. The status after it is the
expected per-row status of PhosPy's FASTA stage.

| Case | Reported site | Mapping | Window | Annotation | Public workflow |
| --- | --- | --- | --- | --- | --- |
| `canonical-phosphoserine` | Q00341 S31 | agreement | agreement | qualifying | built, `resolved` |
| `canonical-phosphothreonine` | P28482 T185 | agreement | agreement | qualifying | built, `resolved` |
| `canonical-phosphotyrosine` | P28482 Y187 | agreement | agreement | qualifying | built, `resolved` |
| `n-terminal-site-without-annotation` | P30566 S9 | agreement | agreement | none: unknown status | built, `insufficient_flanking_sequence` |
| `n-terminal-isoform-site-annotated-in-isoform-coordinates` | Q16851-2 S2 | agreement | agreement | qualifying, isoform coordinates | built, `insufficient_flanking_sequence` |
| `c-terminal-phosphotyrosine` | P20963 Y153 | agreement | agreement | qualifying | built, `insufficient_flanking_sequence` |
| `c-terminal-last-residue-without-annotation` | P28482 S360 | agreement | agreement | none: unknown status | built, `insufficient_flanking_sequence` |
| `isoform-coordinate-differs-from-canonical` | P46379-3 S994 | agreement | agreement | qualifying, projected to P46379 S964 | built, `resolved` |
| `isoform-specific-sequence` | Q00341-2 S21 | agreement | agreement | not comparable: no projection | built, `resolved` |
| `isoform-site-projected-without-annotation` | P20963-3 S123 | agreement | agreement | none at projected P20963 S124 | built, `resolved` |
| `displayed-isoform-id` | P20963-1 Y111 | agreement, on P20963 | agreement | qualifying | built, `accession_not_found` |
| `non-qualifying-annotation-only` | Q00341 S35 | agreement | agreement | non-qualifying only: unknown status | built, `resolved` |
| `shared-group-same-position` | P28482 S29, group of 2 | agreement | agreement | qualifying | built, `resolved` |
| `shared-group-different-positions` | P20963 Y142, group at 142 and 141 | agreement | agreement | qualifying | built, `resolved` |
| `multiple-windows-carried-accession-first` | Q00341 S11, two windows | ambiguous | not comparable | not comparable | excluded before build |
| `multiple-windows-carried-accession-second` | Q00341-2 Y324, two windows | ambiguous | not comparable | not comparable | excluded before build |
| `residue-error-padded-window` | P30566 T12, true residue S | disagreement: residue | not comparable | not comparable | built, `residue_mismatch` |
| `coordinate-error-same-residue` | P46379 S973 with the window of S964 | agreement | disagreement | not comparable | built, `existing_sequence_conflict` |
| `coordinate-error-different-residue` | Q00341 S32 with the window of S31 | disagreement: residue | not comparable | not comparable | built, `residue_mismatch` |
| `coordinate-error-out-of-bounds` | Q00341 S1300, length 1,268 | disagreement: bounds | not comparable | not comparable | built, `site_out_of_bounds` |
| `isoform-coordinate-under-canonical-accession` | P46379 S994, valid on P46379-3 only | disagreement: residue | not comparable | not comparable | built, `residue_mismatch` |
| `accession-not-in-reference` | A0A024R4E5 S31 | unresolved | not comparable | not comparable | built, `accession_not_found` |
| `secondary-accession` | B4DTQ2 S317 | unresolved | not comparable | not comparable | built, `accession_not_found` |
| `ambiguous-secondary-accession` | Q99406 S16 | ambiguous | not comparable | not comparable | built, `accession_not_found` |
| `missing-isoform-not-described` | P20963-2 Y72 | unresolved | not comparable | not comparable | built, `accession_not_found` |
| `undeclared-isoform-id` | Q00341-3 S1252 | unresolved | not comparable | not comparable | built, `accession_not_found` |
| `reverse-hit` | REV__Q00341 S1238 | not evaluated | not comparable | not comparable | removed by the importer |
| `unflagged-reverse-prefix` | REV__H3BV60 S72 | unresolved | not comparable | not comparable | removed by the reverse policy from the accession prefix |
| `potential-contaminant` | CON__P00761 S99 | not evaluated | not comparable | not comparable | removed by the importer |
| `blank-gene-name` | Q16851 S13 | agreement | agreement | qualifying | excluded before import |
| `localisation-below-threshold` | P28482 T190, probability 0.552179 | agreement | agreement | qualifying | excluded before build |

Isolated tables, under `inputs/isolated/`:

| Case | Reported site | Mapping | Build without FASTA | Build with FASTA |
| --- | --- | --- | --- | --- |
| `isolated-residue-error-unpadded-window` | Q00341 S437, true residue Y | disagreement: residue | fails: window centre differs from the residue | fails for the same reason |
| `isolated-interior-site-without-window` | Q00341 S317, blank window | agreement | fails: no window | built. PhosPy derives the window, expected `VKKSQHKYVIGPKGNSLQEILERTGVSVEIP` |
| `isolated-terminal-site-without-window` | Q00341 T1261, blank window | agreement | fails: no window | fails: PhosPy cannot derive a terminal window |
| `isolated-duplicate-site-first-row`, `-second-row` | Q00341 S1247, twice | agreement | fails: duplicate site key | fails: duplicate site key |

Row ledger the main table should produce:

| Stage | Rows | Owner of the change |
| --- | ---: | --- |
| Table | 31 | |
| Excluded before import: blank gene name | 1 | Benchmark |
| Passed to the importer | 30 | |
| Removed by flag (2) or carried accession prefix (1) | 3 | PhosPy importer |
| Importer candidates | 27 | |
| Excluded before build: several windows 2, localisation below 0.75 1 | 3 | Benchmark |
| Passed to the builder | 24 | |
| Built | 24 | PhosPy builder, no change |

Expected FASTA-stage statuses of the 24 built rows: 9 `resolved`, 6
`accession_not_found`, 4 `insufficient_flanking_sequence`, 3
`residue_mismatch`, 1 `site_out_of_bounds`, 1 `existing_sequence_conflict`.

Expected outcomes over the 31 main rows: 17 sequence agreement, 4 sequence
disagreement, 3 ambiguous, 5 unresolved, 2 not evaluated. Among the 17, 16
windows agree and 1 disagrees. Annotation coverage has 11 sites with a
qualifying annotation and 4 without, so its denominator is 15. Two
sequence-agreement rows stay outside it: the isoform-specific site and the
shifted coordinate.

Requirement coverage:

| Requirement | Cases |
| --- | --- |
| Valid phosphoserine, phosphothreonine, phosphotyrosine on canonical sequences | `canonical-phosphoserine`, `canonical-phosphothreonine`, `canonical-phosphotyrosine` |
| Isoform whose coordinates differ from the canonical sequence | `isoform-coordinate-differs-from-canonical`, `isoform-site-projected-without-annotation`, `n-terminal-isoform-site-annotated-in-isoform-coordinates` |
| Shared or ambiguously mapped peptides | `shared-group-same-position`, `shared-group-different-positions`, `multiple-windows-carried-accession-first`, `multiple-windows-carried-accession-second`, `ambiguous-secondary-accession` |
| Both protein termini, with padded expected windows | N: `n-terminal-site-without-annotation`, `n-terminal-isoform-site-annotated-in-isoform-coordinates`. C: `c-terminal-phosphotyrosine`, `c-terminal-last-residue-without-annotation` |
| Deliberate residue errors | `residue-error-padded-window` (carried through), `isolated-residue-error-unpadded-window` (rejected by PhosPy) |
| Deliberate coordinate errors | `coordinate-error-same-residue`, `coordinate-error-different-residue`, `coordinate-error-out-of-bounds`, `isoform-coordinate-under-canonical-accession` |
| Evaluable site with no qualifying annotation | `n-terminal-site-without-annotation`, `non-qualifying-annotation-only`, `c-terminal-last-residue-without-annotation`, `isoform-site-projected-without-annotation` |
| Unevaluable mapping | `accession-not-in-reference`, `secondary-accession`, `ambiguous-secondary-accession`, `missing-isoform-not-described`, `undeclared-isoform-id` |

### 4.5 How the expected values were derived and checked

No expected value comes from PhosPy. A test asserts that the four scripts
import only standard-library modules.

Each reference value has three independent supports.

1. **The author's intent.** Each case definition in the generator states the
   outcome it is meant to show. The generator stops if the pinned reference
   gives a different one.
2. **Two implementations.** The generator computes the expected values. The
   verifier recomputes them with separately written code that shares nothing
   with the generator: it walks the window one position at a time and pads as
   it goes, where the generator slices and pads. Tests change a window, an
   input residue and a pinned sequence in a copy of the fixture and confirm the
   verifier reports each.
3. **A third party.** Seven sites also occur in PXD063667. For each, the
   window MaxQuant derived from its own search database for the same accession
   and position equals the reference window. The windows are quoted under
   `cross_checks`: rows 0, 2, 66, 98, 7262, 7263 and 7781.

Any value can be checked by hand:

```bash
python scripts/active/verify_uniprot_phosphosite_mapping_fixture.py --explain c-terminal-phosphotyrosine
```

prints the FASTA header, the sequence length, the residue at the position, the
residue range and the padded window. The same result needs nothing from this
repository but the FASTA file:

```python
text = open("tests/fixtures/uniprot_phosphosite_mapping/reference/sequences.fasta").read()
record = text.split(">sp|P20963|")[1].split(">")[0]
sequence = "".join(record.splitlines()[1:])
print(len(sequence), sequence[153 - 1], sequence[153 - 16 : 153 + 15])
# 164 Y HDGLYQGLSTATKDTYDALHMQALPPR   -> pad with four "_" to 31 characters
```

Workflow expectations are a different kind of statement. They are the audit's
documented behaviour, sections 4, 5 and 8, applied to each row and to the
pinned sequences. They were written without running PhosPy.

### 4.6 Compatibility with the public workflow

**2026-12-08 update.** The observation below predates PHOSPY-MAXQUANT-01 and
PHOSPY-UNIPROT-07. The
[benchmark release tests](../../tests/release/test_uniprot_phosphosite_mapping_benchmark.py)
and the
[MaxQuant site-table integration tests](../../tests/integration/test_public_maxquant_site_table.py)
now assert compatibility with `phospy.api.import_maxquant_site_table`.

To confirm that the tables are readable by the workflow of the audit, the
fixture was run once through `MaxQuantPhosphositeImporter` and
`AnalysisReadyDatasetBuilder` in PhosPy 1.8.1 with the request objects of audit
section 8, using a throwaway script that is not in the repository. This is a
compatibility observation, not the benchmark, and no expected value was changed
because of it.

Observed: every row ledger count, importer candidate, built accession, site
and window, FASTA-stage status and isolated-table outcome matched
`expected_results.json`. PhosPy's `fasta_sha256` equalled the SHA-256 of
`reference/sequences.fasta`. The window PhosPy derived for
`isolated-interior-site-without-window` equalled the independently derived
one.

## 5. Conventions fixed here for PHOSPY-UNIPROT-03

- **Sequence-consistent** means `mapping_outcome` is `sequence_agreement` and
  `window_outcome` is not `window_disagreement`. Only sequence-consistent sites
  enter annotation coverage. Without this, `coordinate-error-same-residue`
  would count as covered, because the wrong position happens to carry a
  qualifying annotation.
- **Several windows in one row** make the mapping `ambiguous`, as audit
  section 6.4 states, although the residue agrees. The case still records
  which supplied window equals the reference window. In
  `multiple-windows-carried-accession-second` it is the second, so a
  comparison that reads only the first window would report a false
  disagreement.
- **Shared groups** are evaluated on the carried accession and its position.
  Group size, differing positions and window count are reported, not judged.
- **Reference comparison population**: rows that are neither reverse nor
  contaminant, read from the input table. This includes rows the benchmark
  excludes before import or build.
- **Lineage**: the tables have an `id` column counting from 0 and no duplicate
  accession and site in the main table, so both lineage routes of audit
  section 5 work.

## 6. Observations for later tickets

These are observations, not baseline results.

- Joining PXD063667 to the prepared human reference reproduced the audit's
  independent join exactly: 3,325 canonical, 1,521 isoform, 4 secondary and
  2,852 absent accessions; 4,822 residue agreements, 8 residue differences and
  16 positions out of bounds; 4,798 single windows equal and 24 rows with
  several windows of which one is equal.
- Of the 1,481 residue-agreeing isoform rows the audit left pending a
  projection, 1,457 lie in a projection segment (875 reach a qualifying
  canonical annotation, 97 a non-qualifying one, 485 none) and 24 lie in
  isoform-specific sequence. PHOSPY-UNIPROT-04 should regenerate these through
  the benchmark.
- In the compatibility run, a blank `Sequence window` cell with no FASTA
  failed with `UnsupportedInputFormatError`, which asks for blank values to be
  removed. The audit lists `UnsupportedOrganismError` for a missing window.
  That applies when the column is absent. The importer always supplies the
  column.
- With several failing rows in one build, PhosPy reports one cause. The
  `outcome_if_not_excluded` values therefore describe a row passed alone.

Not covered by the fixture: `secondary_isoform` and
`ambiguous_secondary_isoform` accessions, an isoform whose projection failed
(none exists in this release), a window that reaches a selenocysteine, and
merging of duplicate rows under `build_from_metadata`.

## 7. Refreshing the reference

1. Stage the new archive and write a new release descriptor beside
   `uniprot-release-2026_03.json`, with the published MD5 and freshly computed
   digests.
2. Prepare the whole-organism reference with `--release-descriptor` and
   without `--expect-manifest`. Compare `coverage` and `integrity_checks` with
   the previous manifest, then commit the new manifest.
3. Recut the fixture subset (section 3.4) and regenerate the fixture. The
   generator stops at any case whose intended outcome no longer holds, for
   example because a sequence or an annotation changed. Decide for each
   whether the case or the release moved, and update `STABLE_CASE_IDS` in the
   test only for a deliberate change.
4. Run the verifier and the tests of section 3.5.
