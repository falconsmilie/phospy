# Script Layout

Repository scripts are split by maintenance status:

- `active/`: supported maintainer generators used by default workflows
- `support/`: helper modules used by active generators

Default maintainer fixture bootstrap paths are wired through `Makefile`
targets that execute scripts in `active/`.

## Active Maintainer Scripts

The following scripts are protected release infrastructure for parity,
provenance, and public-workflow reference generation.

| Script | Purpose | Expected output location(s) |
| --- | --- | --- |
| `scripts/active/generate_l6_prediction_parity_fixtures.py` | Regenerate Python L6 scoring/prediction parity fixtures. | `tests/fixtures/rewrite_parity/r_reference_l6_prediction/` (`native_profile_scores.csv`, `native_rank_weighted_fusion_scores.csv`, `native_score_fusion_weights.csv`, `predMat.csv`, `native_prediction_top30.csv`, `native_candidate_substrates.csv`) |
| `scripts/active/generate_provenance_goldens.py` | Refresh provenance golden JSON fixtures used by integration contract tests. | `tests/fixtures/public_workflow_reference/kinase_public_predmat_provenance_golden.json`, `tests/fixtures/public_workflow_reference/signalome_l6_provenance_golden.json` |
| `scripts/active/generate_public_predmat_rewrite_reference.py` | Regenerate rewrite-owned public predMat lane references. | `tests/fixtures/public_workflow_reference/predmat_rewrite_stable.csv`, `tests/fixtures/public_workflow_reference/predmat_rewrite_r_parity.csv` |
| `scripts/active/generate_release_validation_regression_fixtures.py` | Regenerate compact PhosPy-owned release-validation regression and synthetic validation fixtures. | `tests/fixtures/release_validation_regression/` including `evidence_resolution/peptide_evidence.csv`, `evidence_resolution/MANIFEST.json`, `kinase_sparse_support/substrate_map.csv`, `signalome_safety/clustering_missing_dimensions.csv`, `sps_ruv_planted_unwanted_factor/`, `peptide_site_bias_regimes/`, `kinase_activity_known_membership/`, `signalome_planted_modules/`, and `importer_edge_cases/` |
| `scripts/active/generate_signalome_public_workflow_reference.py` | Regenerate rewrite-owned signalome public-workflow reference fixtures and contract metadata. | `tests/fixtures/public_workflow_reference/` (`signalome_rewrite_l6_module_assignments.csv`, `signalome_rewrite_l6_modules.csv`, `signalome_rewrite_l6_network_nodes.csv`, `signalome_rewrite_l6_network_edges.csv`, `signalome_rewrite_l6_expanded_signalome.csv`, `signalome_rewrite_l6_contract.json`) |
| `scripts/active/generate_differential_duplicate_correlation_limma_fixtures.R` | Regenerate version-pinned R/limma duplicate-correlation differential parity fixtures. | `tests/fixtures/rewrite_parity/differential_duplicate_correlation/` (`MANIFEST.json`, `fixture_a_complete_pairs/`, `fixture_b_three_observation_blocks/`, `fixture_c_incomplete_unequal_blocks/`, `fixture_d_feature_level_failures/`) |
| `scripts/active/generate_large_differential_limma_trend_fixture.R` | Regenerate the large-feature R/limma trend differential parity fixture. | `tests/fixtures/rewrite_parity/differential_limma_trend_large/` (`matrix.csv`, `limma_B_vs_A.csv`, `MANIFEST.json`) |
| `scripts/active/generate_phosr_ruv_parity_fixtures.R` | Regenerate version-pinned external SPS discovery and finite-`k` RUV-III evidence. | `tests/fixtures/rewrite_parity/phosr_ruv/` (`REFERENCE_ENVIRONMENT.json`, SPS preparation/intermediate outputs, RUV-III corrected matrices, `MANIFEST.json`) |
| `scripts/active/generate_r_l6_fixtures.R` | Regenerate R/PhosR-side L6 parity fixtures and prediction trace artefacts. | `tests/fixtures/rewrite_parity/r_reference_l6/` and `tests/fixtures/rewrite_parity/r_reference_l6/prediction_trace/` |
| `scripts/active/prepare_uniprot_phosphosite_reference.py` | Build the pinned UniProtKB/Swiss-Prot phosphosite reference from a staged release archive, or verify a prepared copy by checksum. Standard library only; never imports PhosPy and never contacts the network. | With `--selection`: `tests/fixtures/uniprot_phosphosite_mapping/reference` (`reference_manifest.json`, `sequences.fasta`, `accessions.tsv`, `phospho_annotations.tsv`, `isoform_projection.tsv`). Without it: a whole-organism reference in a staging directory outside the repository, pinned by `benchmarks/uniprot_phosphosite_mapping/human-reference-manifest.json`. |
| `scripts/active/generate_uniprot_phosphosite_mapping_fixture.py` | Regenerate the frozen UniProtKB phosphosite mapping fixture from the committed reference subset. Expected values are derived from the pinned sequences, not from PhosPy. | `tests/fixtures/uniprot_phosphosite_mapping` (`inputs/phospho_sty_sites.txt`, `inputs/isolated/`, `expected/expected_results.json`, `PROVENANCE.md`, `MANIFEST.json`) |
| `scripts/active/verify_uniprot_phosphosite_mapping_fixture.py` | Re-derive every expected value of the UniProtKB phosphosite mapping fixture with code independent of the generator, from local files and with network access blocked. | No fixture output; reads `tests/fixtures/uniprot_phosphosite_mapping` and prints `key=value` status lines. |
| `scripts/run_pyright.py` | Resolve a suitable interpreter and run repository pyright checks. Pair with `tools/testing/pyright_strict_coverage.py --check` for strict-scope policy enforcement. | No fixture output; forwards diagnostics to stdout/stderr. |
| `scripts/verify_installed_distributions.py` | Install and execute exactly one built wheel and one built sdist outside the checkout, including installed import-origin, bundled-resource hash, and representative public workflow checks. | No fixture output; writes only temporary virtual environments and prints JSON status. |

Generators that write manifest-governed text fixtures must emit UTF-8 bytes
with LF line endings and a final newline. They must hash the exact bytes they
write, not platform-translated text-mode output. The text fixture extensions
under `tests/fixtures` are pinned to LF in `.gitattributes` so Git checkout and
archive bytes match the manifest digests without marking binary assets as text.

### PhosR/RUV reference regeneration

The SPS/RUV generator is deliberately separate from ordinary tests. Recreate
the exact environment recorded in
`tests/fixtures/rewrite_parity/phosr_ruv/REFERENCE_ENVIRONMENT.json`: R 4.5.2,
Bioconductor 3.22, PhosR 1.13.1 from Git commit
`1be74902b775833c64f5833e70538eaf843cf6a5`, `ruv` 0.9.7.1, and the exact
construction/serialization package versions listed there. The archived `ruv`
source URL and the immutable PhosR commit URL are part of that specification.
The generator checks all recorded versions and refuses an unpinned environment
by default.

Run from the repository root only after constructing that isolated maintainer
environment:

```bash
Rscript scripts/active/generate_phosr_ruv_parity_fixtures.R \
  --outdir tests/fixtures/rewrite_parity/phosr_ruv \
  --timestamp 2026-09-17T00:00:00Z \
  --allow-unpinned-environment false
```

Review the regenerated manifest, metadata, input-preparation evidence, and
fixture diff before accepting it. Do not use
`--allow-unpinned-environment true` for release evidence. The command is never
run by normal CI.

### UniProtKB phosphosite mapping reference and fixture

The reference subset under
`tests/fixtures/uniprot_phosphosite_mapping/reference` is cut from a staged
UniProtKB/Swiss-Prot release archive. That step needs the 1.7 GB archive and is
never run by CI. The fixture generator and the verifier need only committed
files. Staging locations, checksums, commands and the case table are in
[the benchmark guide](../benchmarks/uniprot_phosphosite_mapping/reference-and-fixture.md).

## Support Modules

- `scripts/support/generate_peptide_site_bias_regime_fixtures.py`: independent
  standard-library payload builder for peptide-to-site synthetic known-truth
  fixture rows consumed by the release-validation generator.
- `scripts/support/public_workflow_reference.py`: shared helper for building
  supported L6 dataset inputs used by active public-workflow generators.
- `scripts/support/uniprot_reference_preparation.py`: standard-library parser
  for UniProtKB flat-file entries and builder of the accession, annotation and
  isoform-projection tables used by `prepare_uniprot_phosphosite_reference.py`.
