# PhosPy 1.8.2 Release Notes

PhosPy 1.8.2 adds a public importer for MaxQuant phosphosite tables, reports
how many supplied sequence windows a local FASTA confirms, and provides two
offline UniProtKB mapping benchmarks. For the previous release, see the
[1.8.1 release notes](release-notes-1.8.1.md).

## Import a MaxQuant site table

Pass a path to `Phospho (STY)Sites.txt` or a pandas DataFrame to
`import_maxquant_site_table`. Each retained row carries its scalar protein
accession and position, or the selected leading accession and its own position
in the protein group. The result contains site candidates and import
diagnostics. To build a dataset, supply the organism and the scale of the
selected measurements.

```python
from phospy.api import AnalysisReadyDatasetBuilder, Organism, import_maxquant_site_table

result = import_maxquant_site_table(
    "Phospho (STY)Sites.txt",
    intensity_columns={"Intensity Control": "Control", "Intensity Treated": "Treated"},
)
dataset = AnalysisReadyDatasetBuilder().run(
    result.to_dataset_build_request(organism=Organism.HUMAN, input_intensity_scale="linear")
)
```

Omit `intensity_columns` when the export contains one unambiguous per-sample
intensity family. The importer ignores the bare `Intensity` total and skips
multiplicity columns such as `Intensity Control___1` when the unsuffixed
counterpart exists. Supply the desired headers, as a sequence or a mapping
to sample IDs, in these cases:

- A multiplicity column lacks its unsuffixed counterpart. For reporter-ion
  exports, select the desired reporter channels explicitly.
- Multiple intensity prefixes occur, including raw and LFQ intensities.
- A sample name matches the start or end of another at a whitespace boundary,
  as with `Control` and `Control 2`.
- The table has no recognizable per-sample family or inference yields
  duplicate sample IDs.

Diagnostics record how reverse and contaminant flags and accession prefixes
affected the imported rows. Blank gene names raise an error by default.
Use `blank_gene_policy="remove"` to drop and count those rows after flag
filtering. [MaxQuant importer guide](importers.md#sample-intensity-inference)

## Check supplied windows against FASTA

When the builder validates a supplied window, it now checks terminal padding
against the protein sequence. Each in-bounds residue must match, and each
position beyond a terminus must contain an underscore. Inspect
`dataset.preprocessing_report.site_sequence_resolution_summary().fasta_validation`
for the denominator and counts of confirmed windows, conflicts and other
outcomes. [Dataset build guide](api/dataset-build-workflow.md#reading-the-fasta-validation-summary)

## Reproduce the offline mapping benchmarks

The benchmark runs the public importer and dataset builder against a pinned
human UniProtKB/Swiss-Prot 2026_03 reference. A frozen fixture checks expected
outcomes. Two real-data baselines record row-level classifications, sequence
agreement and annotation coverage. PXD063667 exercises isoform mapping.
The reviewed-only PXD066687 dataset provides a second comparison with 10,452
sequence-evaluable rows out of 10,529 compared.

A reference checked against its own manifest is reported as `self_consistent`.
The `verified` designation requires a match to a distinct external pin.
A discordant row counts as retained only when every receiving build mode
confirms retention. If a batch fails on another row, that mode's response to
the discordant row is unobserved. In a subsequent PXD063667 replay, all 290
previously unresolved terminal windows matched the padded reference.

Run `make benchmark-uniprot-phosphosite-mapping-fixture` from the checkout
to exercise the frozen fixture offline. The rerun guide lists the inputs,
checksums, commands and denominators for both real-data baselines.
[Baseline and rerun guide](https://github.com/falconsmilie/phospy/blob/main/benchmarks/uniprot_phosphosite_mapping/baseline-and-rerun-guide.md)
