# CB018 audit

Post hoc exploratory sensitivity, not confirmatory.

Verdict PASS. Selected cells 2929, retained 2613, new B cells 316.
Independent metric recompute max abs diff 2.776e-17.
Retained re-embed sample 32 cells, scGPT max abs diff 5.960e-08, Geneformer max abs diff 1.192e-06, tolerance 1e-4.

- PASS preregistration_hash_matches
- PASS cb015_hashes_unchanged
- PASS donor_count_20
- PASS cap20_all_donor_labels
- PASS b_cap20_every_donor
- PASS source_rows_unique
- PASS preprocessing_indices_unique
- PASS retained_preprocessing_index_equals_cb015_index
- PASS new_preprocessing_indices_above_cb015_range
- PASS new_cells_all_b
- PASS non_b_cells_all_retained
- PASS complete_b_map
- PASS manifest_labels_match_map
- PASS b_selection_reproduced_from_asset_metadata
- PASS b_pool_includes_ighm_labels
- PASS asset_hash_verified
- PASS retained_identity_matches_cb015
- PASS retained_count_rows_identical
- PASS retained_scgpt_embeddings_exact_cb015_rows
- PASS retained_geneformer_embeddings_exact_cb015_rows
- PASS embeddings_finite
- PASS scgpt_unit_norms
- PASS y_idx_matches_manifest
- PASS scgpt_probabilities_shape
- PASS scgpt_probability_rows_sum_1
- PASS geneformer_probabilities_shape
- PASS geneformer_probability_rows_sum_1
- PASS logistic_probabilities_shape
- PASS logistic_probability_rows_sum_1
- PASS headline_metrics_recomputed_within_1e_9
- PASS lodo_folds_donor_disjoint
- PASS new_cell_checkpoint_hashes_match
- PASS scgpt_reembed_sample_max_abs_diff_le_1e_4
- PASS geneformer_reembed_sample_max_abs_diff_le_1e_4
