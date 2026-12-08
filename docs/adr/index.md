# ADR Index

Architecture Decision Records explain why major design choices were made.

Use the [API Guide](../api/guide.md) and [Validation Guide](../validation.md) for current behaviour.
Use these ADRs when you need rationale and tradeoffs.

ADRs preserve the terminology and constraints of the decision at the time it
was made. A superseded or historical import route in an ADR is not a supported
user API.

## Status Vocabulary

- `Accepted`
- `Superseded`
- `Amended`
- `Deprecated`
- `Draft`

## ADRs

| ID | Title | Status | Date | Link |
|---|---|---|---|---|
| ADR-0001 | Public API Contract for PhosPy | Accepted | 2026-05-02 | [adr_0001_public_api_contract.md](adr_0001_public_api_contract.md) |
| ADR-0002 | Internal Workflow Architecture for PhosPy | Accepted | 2026-04-16 | [adr_0002_internal_workflow_architecture.md](adr_0002_internal_workflow_architecture.md) |
| ADR-0003 | Analysis-Ready Dataset and Preprocessing Boundary for PhosPy | Accepted | 2026-04-16 | [adr_0003-analysis_ready_dataset_and_preprocessing_boundary.md](adr_0003-analysis_ready_dataset_and_preprocessing_boundary.md) |
| ADR-0004 | Reference Resolution Strategy and `ReferenceBundle` Contract for PhosPy | Accepted | 2026-04-16 | [adr_0004_reference_resolution_strategy_and_referencebundle_contract.md](adr_0004_reference_resolution_strategy_and_referencebundle_contract.md) |
| ADR-0005 | Result Model Design for PhosPy | Accepted | 2026-04-16 | [adr_0005__result_model_design.md](adr_0005__result_model_design.md) |
| ADR-0006 | Intensity-Scale and Processing-State Contract for PhosPy Datasets | Accepted | 2026-05-13 | [adr_0006_transformation_state_and_transformer_contract.md](adr_0006_transformation_state_and_transformer_contract.md) |
| ADR-0007 | Validation Domain Architecture for PhosPy | Accepted | 2026-05-13 | [adr_0007_validation_domain_architecture.md](adr_0007_validation_domain_architecture.md) |
| ADR-0008 | Analysis-Ready Dataset Builder Architecture for PhosPy | Accepted | 2026-04-16 | [adr_0008_analysis_ready_dataset_builder_architecture.md](adr_0008_analysis_ready_dataset_builder_architecture.md) |
| ADR-0009 | Exception and Error Taxonomy for PhosPy | Accepted | 2026-04-16 | [adr_0009_exception_and_error_taxonomy.md](adr_0009_exception_and_error_taxonomy.md) |
| ADR-0010 | Internal Package and Module Layout for PhosPy | Accepted | 2026-05-02 | [adr_0010_internal_package_and_module_layout.md](adr_0010_internal_package_and_module_layout.md) |
| ADR-0011 | Builder Public API Contract for PhosPy | Accepted | 2026-04-16 | [adr_0011_builder_public_api_contract.md](adr_0011_builder_public_api_contract.md) |
| ADR-0012 | Rewrite Roadmap and Fresh-Start Plan for PhosPy | Superseded | 2026-04-16 | [adr_0012_rewrite_roadmap_and_fresh_start_plan.md](adr_0012_rewrite_roadmap_and_fresh_start_plan.md) |
| ADR-0013 | Scientific Parity Strategy and Parity-Testing Policy for PhosPy | Accepted | 2026-04-16 | [adr_0013_scientific_parity_strategy_and_parity_testing_policy.md](adr_0013_scientific_parity_strategy_and_parity_testing_policy.md) |
| ADR-0014 | Test Suite Structure and Policy for PhosPy | Accepted | 2026-05-02 | [adr_0014_test_suite_structure_and_policy.md](adr_0014_test_suite_structure_and_policy.md) |
| ADR-0015 | Reference and Fixture Data Policy for PhosPy | Accepted | 2026-04-16 | [adr_0015_reference_and_fixture_data_policy.md](adr_0015_reference_and_fixture_data_policy.md) |
| ADR-0016 | DataFrame and Series Ownership at Public Boundaries | Accepted | 2026-05-02 | [adr_0016_dataframe_and_series_ownership_at_public_boundaries.md](adr_0016_dataframe_and_series_ownership_at_public_boundaries.md) |
| ADR-0017 | Stochastic Reproducibility and Adaptive Prediction Seed Governance | Accepted | 2026-05-02 | [adr_0017_stochastic_reproducibility_and_adaptive_prediction_seed_governance.md](adr_0017_stochastic_reproducibility_and_adaptive_prediction_seed_governance.md) |
| ADR-0018 | Localisation Confidence and Site-Level Eligibility Policy | Accepted | 2026-05-11 | [adr_0018_phosphosite_identity_and_localisation_policy.md](adr_0018_phosphosite_identity_and_localisation_policy.md) |
| ADR-0019 | Experimental Design, Contrast, and Replicate Contract | Accepted | 2026-05-13 | [adr_0019_experimental_design_and_contrast_contract.md](adr_0019_experimental_design_and_contrast_contract.md) |
| ADR-0020 | Peptide Evidence and Site-Level Resolution Policy | Accepted | 2026-05-12 | [adr_0020_peptide_evidence_and_site_level_resolution_policy.md](adr_0020_peptide_evidence_and_site_level_resolution_policy.md) |
| ADR-0021 | Phosphosite Identity and Protein Context Policy | Superseded | 2026-05-12 | [adr_0021_phosphosite_identity_and_protein_context_policy.md](adr_0021_phosphosite_identity_and_protein_context_policy.md) |
| ADR-0022 | Python API as the Supported Scientific Workflow Interface | Accepted | 2026-05-18 | [adr_0022_python_api_as_supported_scientific_workflow_interface.md](adr_0022_python_api_as_supported_scientific_workflow_interface.md) |
| ADR-0023 | Supported Phosphosite Display-Site Identity Scope | Superseded | 2026-05-26 | [adr_0023_supported_phosphosite_display_site_identity_scope.md](adr_0023_supported_phosphosite_display_site_identity_scope.md) |
| ADR-0024 | Protein-Scoped Phosphosite Row Identity | Accepted | 2026-05-27 | [adr_0024_protein_scoped_phosphosite_row_identity.md](adr_0024_protein_scoped_phosphosite_row_identity.md) |
| ADR-0025 | Competitive Phosphoproteomics Workflow Coverage Roadmap | Accepted | 2026-06-11 | [adr_0025_competitive_phosphoproteomics_workflow_coverage.md](adr_0025_competitive_phosphoproteomics_workflow_coverage.md) |
| ADR-0026 | Differential Imputation Policy | Accepted | 2026-06-14 | [adr_0026_differential_imputation_policy.md](adr_0026_differential_imputation_policy.md) |
| ADR-0027 | Target Future Native PhosR-Style SPS/RUV-III Correction | Accepted | 2026-06-14 | [adr_0027_target_future_native_phosr_style_sps_ruv_iii_correction.md](adr_0027_target_future_native_phosr_style_sps_ruv_iii_correction.md) |
| ADR-0028 | Semi-Public Science Import Policy | Superseded | 2026-06-15 | [adr_0028_semi_public_science_import_policy.md](adr_0028_semi_public_science_import_policy.md) |
| ADR-0029 | Native SPS/RUV-Style Batch Correction Prerequisites | Accepted | 2026-06-23 | [adr_0029_native_sps_ruv_style_batch_correction_prerequisites.md](adr_0029_native_sps_ruv_style_batch_correction_prerequisites.md) |
| ADR-0030 | Ranked-List Enrichment Prerequisites | Accepted | 2026-06-23 | [adr_0030_ranked_list_enrichment_prerequisites.md](adr_0030_ranked_list_enrichment_prerequisites.md) |
| ADR-0031 | Public API Stability Tiers | Accepted | 2026-06-30 | [adr_0031_public_api_stability_tiers.md](adr_0031_public_api_stability_tiers.md) |
| ADR-0032 | Differential Declared Scale Eligibility Override | Accepted | 2026-07-01 | [adr_0032_differential_declared_scale_eligibility_override.md](adr_0032_differential_declared_scale_eligibility_override.md) |
| ADR-0033 | Result Caveats and Scientific Warning Ownership | Amended | 2026-07-06 | [adr_0033_result_caveats.md](adr_0033_result_caveats.md) |
| ADR-0034 | Quantitative State, Motif Scoring Semantics, and Reference Context | Amended | 2026-07-09 | [adr_0034_quantitative_state_motif_semantics_and_reference_context.md](adr_0034_quantitative_state_motif_semantics_and_reference_context.md) |
| ADR-0035 | Provenance Immutability and Stable Serialization | Accepted | 2026-07-15 | [adr_0035_provenance_immutability_and_stable_serialization.md](adr_0035_provenance_immutability_and_stable_serialization.md) |
| ADR-0036 | Enrichment Universe and Attrition Policy | Accepted | 2026-07-16 | [adr_0036_enrichment_universe_and_attrition_policy.md](adr_0036_enrichment_universe_and_attrition_policy.md) |
| ADR-0037 | Deterministic KNN Missing-Data Imputation | Accepted | 2026-07-16 | [adr_0037_deterministic_knn_missing_data_imputation.md](adr_0037_deterministic_knn_missing_data_imputation.md) |
| ADR-0038 | Release Verification and Artifact Reproducibility | Superseded | 2026-07-16 | [adr_0038_release_verification_and_artifact_reproducibility.md](adr_0038_release_verification_and_artifact_reproducibility.md) |
| ADR-0039 | Lightweight Solo-Maintainer Release Process | Accepted | 2026-07-20 | [adr_0039_lightweight_solo_maintainer_release_process.md](adr_0039_lightweight_solo_maintainer_release_process.md) |
| ADR-0040 | Signalome Statistical Evidence Policy | Accepted | 2026-07-23 | [adr_0040_signalome_statistical_evidence_policy.md](adr_0040_signalome_statistical_evidence_policy.md) |
| ADR-0041 | Peptide-to-Site Differential Uncertainty Policy | Accepted | 2026-07-29 | [adr_0041_peptide_to_site_differential_uncertainty_policy.md](adr_0041_peptide_to_site_differential_uncertainty_policy.md) |
| ADR-0042 | Signalome Module-Selection Stability Diagnostics | Accepted | 2026-07-30 | [adr_0042_signalome_module_selection_stability_diagnostics.md](adr_0042_signalome_module_selection_stability_diagnostics.md) |
| ADR-0043 | Result Bundle Integrity and Transactional Writes | Accepted | 2026-08-02 | [adr_0043_result_bundle_integrity_and_transactional_writes.md](adr_0043_result_bundle_integrity_and_transactional_writes.md) |
| ADR-0044 | Differential Replicate Reliability Policy | Accepted | 2026-08-02 | [adr_0044_differential_replicate_reliability_policy.md](adr_0044_differential_replicate_reliability_policy.md) |
| ADR-0045 | Enrichment Derived Identifier-Set Provenance | Accepted | 2026-08-03 | [adr_0045_enrichment_derived_identifier_set_provenance.md](adr_0045_enrichment_derived_identifier_set_provenance.md) |
| ADR-0046 | Kinase Activity Inferential Eligibility | Accepted | 2026-08-05 | [adr_0046_kinase_activity_inferential_eligibility.md](adr_0046_kinase_activity_inferential_eligibility.md) |
| ADR-0047 | ssGSEA Tie-Block Policy | Accepted | 2026-08-05 | [adr_0047_ssgsea_tie_block_policy.md](adr_0047_ssgsea_tie_block_policy.md) |
| ADR-0048 | Duplicate-Correlation Scientific Contract | Accepted | 2026-08-18 | [adr_0048_duplicate_correlation_scientific_contract.md](adr_0048_duplicate_correlation_scientific_contract.md) |
| ADR-0049 | Protein-Covariate-Adjusted Differential Estimator | Accepted | 2026-08-31 | [adr_0049_protein_covariate_adjusted_differential_estimator.md](adr_0049_protein_covariate_adjusted_differential_estimator.md) |
| ADR-0050 | Group-Aware Mixed-Mechanism Missing-Data Imputation | Accepted | 2026-09-15 | [adr_0050_group_aware_mixed_mechanism_missing_data_imputation.md](adr_0050_group_aware_mixed_mechanism_missing_data_imputation.md) |
| ADR-0051 | SPS Reference Quantitative State and Discovery Separation | Accepted | 2026-09-17 | [adr_0051_sps_reference_quantitative_state_and_discovery_separation.md](adr_0051_sps_reference_quantitative_state_and_discovery_separation.md) |
| ADR-0052 | Partial-Reference SPS Consensus Ordering | Accepted | 2026-09-18 | [adr_0052_partial_reference_sps_consensus_ordering.md](adr_0052_partial_reference_sps_consensus_ordering.md) |
| ADR-0053 | Domain-First Capability Architecture and Dependency Governance | Accepted | 2026-09-26 | [adr_0053_domain_first_capability_architecture.md](adr_0053_domain_first_capability_architecture.md) |
| ADR-0054 | Public API Reset and Compatibility Removal | Accepted | 2026-09-26 | [adr_0054_public_api_reset_and_compatibility_removal.md](adr_0054_public_api_reset_and_compatibility_removal.md) |
| ADR-0055 | Nested Owner Namespaces and API Consolidation | Accepted | 2026-10-30 | [adr_0055_nested_owner_namespaces_and_api_consolidation.md](adr_0055_nested_owner_namespaces_and_api_consolidation.md) |
| ADR-0056 | Supported MaxQuant site-table import | Accepted | 2026-12-08 | [adr_0056_supported_maxquant_site_table_import.md](adr_0056_supported_maxquant_site_table_import.md) |

ADR-0028 is fully superseded by
[ADR-0054](adr_0054_public_api_reset_and_compatibility_removal.md), which removes
the semi-public API tier.

ADR-0055 amends the final physical namespaces and root convenience policy in
ADR-0053 and ADR-0054 while retaining their logical owners, exact API
inventories and compatibility-removal decision.

## Decision Assessments (Non-ADRs)

These bounded assessments record recommendations without changing accepted
architecture policy or authorising implementation.

- [ARCH-002B: Dataset Path Ingestion Ownership Assessment](assessment_arch_002b_dataset_path_ingestion_ownership.md)
