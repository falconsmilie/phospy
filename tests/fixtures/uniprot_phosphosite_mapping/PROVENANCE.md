# UniProtKB phosphosite mapping fixture provenance

This directory is a manifest-governed test fixture family. It is not
runtime reference data and is not packaged with PhosPy.

## Reference subset

- Source: UniProtKB/Swiss-Prot release 2026_03, dated
  2026-09-02.
- Organism: Homo sapiens, NCBI taxon
  9606.
- Content: 8 entries under
  `reference/`, listed in `reference/selection.json`.
- Attribution: UniProt Consortium, UniProtKB/Swiss-Prot release 2026_03, https://www.uniprot.org/, CC BY 4.0.
- Licence: Creative Commons Attribution 4.0 International (CC BY 4.0),
  https://creativecommons.org/licenses/by/4.0/.
- Changes: sequence records are copied unchanged. Accession classes,
  annotation rows and projection segments are tables derived by
  `scripts/active/prepare_uniprot_phosphosite_reference.py`.

## Input tables

The rows under `inputs/` are constructed for this fixture in the column
layout of a genuine MaxQuant `Phospho (STY)Sites.txt`. Intensities are
placeholders with no scientific meaning. Windows and peptides come from
the pinned sequences except for the synthetic window and peptide of the
unflagged reverse row shaped after PXD066687 row 7035. Three kinds of
value come from PRIDE project
PXD063667 (doi:10.6019/PXD063667, CC0): the contaminant row, the window
of the TrEMBL accession, and the localisation probability of the seven
rows whose site also occurs in that project. The cross-check windows
quoted in `expected/expected_results.json` are from the same project.

## Expected results

`expected/expected_results.json` is written by
`scripts/active/generate_uniprot_phosphosite_mapping_fixture.py`.
No value in it is produced by PhosPy.

## Guide

Staging, verification and the case table are described in
`benchmarks/uniprot_phosphosite_mapping/reference-and-fixture.md`.
