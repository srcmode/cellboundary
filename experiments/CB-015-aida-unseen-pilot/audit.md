# CB015 independent review

Verdict PASS_WITH_LIMITATIONS.

Selected cells 2900. Donors 20. Classes 8.
Maximum metric recompute absolute difference 0.

Checks:
- asset_size_match: True
- asset_etag_seen: True
- asset_sha256_recorded: True
- protocol_hash: True
- amendment01_hash: True
- donor_label_amendment_hash: True
- sampling_manifest_hash: True
- selected_counts_hash: True
- twenty_donors: True
- max_3200_cells: True
- eight_classes: True
- cap_20: True
- unique_source_rows: True
- unique_barcode_sample_identity: True
- selected_row_index_contiguous: True
- source_row_extraction_order: True
- amendment_before_sampling_flag: True
- selected_donors_match_amendment: True
- label_map_match: True
- y_idx_match: True
- embedding_shapes: True
- embeddings_finite: True
- scgpt_unit_norm: True
- probabilities_valid: True
- donor_separation: True
- sample_separation: True
- metrics_recomputed_exact: True
- gate_arithmetic: True
- claim_boundary_wording: True
- acquisition_pinned_fields: True
- control_healthy_primary_exclusion: True
- model_hashes: True
- checkpoint_hashes_present: True
- fingerprint_agreement: True
- fold_records: True
- predictions_file_agreement: True
- secondary_metrics_complete: True
- materiality_decisions: True
- gate_combined_arithmetic: True

Limitations:
- Private pre-release sharing cannot be excluded.
- Author annotation provenance and country batch confounding remain.
- Pilot cap changes class balance.
- Frozen embeddings and linear heads only.
- Official Tier 2 preprocessing equivalence is not claimed.
- Full cohort extraction remains NO GO.
