# CB019 analysis report: corrected CB007 marker deletion rerun

## Status
Corrected rerun under preregistration docs/preregistrations/cb019_cb007_corrected_marker_deletion.md (SHA256 7ba93cf03f9da9e27c9a772b8cdf6b31a2892df85b48a3b5c1a747f5a0365bbc), registered before execution at commit 8d20cd1. Historical CB-007 artifacts are preserved unchanged with their flaw disclosed. Audit verdict PASS. No commit was made.

## Flaw and correction
Historical CB-007 kept only the first gene column per marker symbol, omitting duplicate symbol marker tokens. Corrected token counts by group are {'t_cell': 7, 'b_cell': 8, 'monocyte': 7, 'nk': 5, 'megakaryocyte': 4} against historical {'t_cell': 7, 'b_cell': 6, 'monocyte': 7, 'nk': 5, 'megakaryocyte': 4}; omitted tokens restored by group are {'t_cell': [], 'b_cell': [20034, 24034], 'monocyte': [], 'nk': [], 'megakaryocyte': []}; all marker tokens 31 corrected against 29 historical. Per symbol gene columns, Ensembl IDs, and tokens are in marker_token_audit.json. The random control also changes because its matched count and non marker pool follow the corrected all marker set, and because fixed code samples deletion positions where historical code sampled token values and deleted by value at the same seed. Both changes are disclosed in historical_comparison.json and confound any pure correction attribution for the random control.

## Method
Identical real Kang pilot subset (n=1206, 20 per donor label), identical markers, targets, seed, Geneformer weights, tokenization, batch size 16, and logistic head trained on the full CB-004 pilot. Baseline subset accuracy 0.9909 is in sample for the head, so only paired within cell deletion contrasts are interpreted. A historical embedding cache was reused read only where its cache key exactly matched the corrected token sequences, proving those sequences unchanged; every changed variant received fresh real Geneformer inference checkpointed in this folder. Variant sources are listed below and in model_manifest.json. A CB019 checkpoint source means fresh inference from the first execution attempt, which failed during audit reload on an object array serialization bug after all variant inference completed, and a second resumed attempt that failed audit precision checks at float32 row sum and displacement rounding; the final resumed run reused those checkpoints by exact cache key, renormalised head probabilities in float64, and computed displacement in float64 from the saved float32 embeddings. See first_run_failure.log.

## Results
- delete_t_cell: corrected acc 0.9726 (historical 0.9726, difference +0.0000), mean displacement 0.1742 (historical 0.1742), source reused_cb019_checkpoint_exact_sequence_key_match
- delete_b_cell: corrected acc 0.9643 (historical 0.9643, difference +0.0000), mean displacement 0.4391 (historical 0.4391), source reused_cb019_checkpoint_exact_sequence_key_match
- delete_monocyte: corrected acc 0.9602 (historical 0.9602, difference +0.0000), mean displacement 0.2853 (historical 0.2853), source reused_cb019_checkpoint_exact_sequence_key_match
- delete_nk: corrected acc 0.9527 (historical 0.9527, difference +0.0000), mean displacement 0.2698 (historical 0.2698), source reused_cb019_checkpoint_exact_sequence_key_match
- delete_megakaryocyte: corrected acc 0.9594 (historical 0.9594, difference +0.0000), mean displacement 0.0777 (historical 0.0777), source reused_cb019_checkpoint_exact_sequence_key_match
- delete_all_markers: corrected acc 0.8806 (historical 0.8806, difference +0.0000), mean displacement 0.8899 (historical 0.8899), source reused_cb019_checkpoint_exact_sequence_key_match
- delete_random_matched: corrected acc 0.9710 (historical 0.9710, difference +0.0000), mean displacement 0.5953 (historical 0.5953), source reused_cb019_checkpoint_exact_sequence_key_match

Specificity contrasts (target minus non target recall drop):
- t_cell: corrected specificity +0.0771 (historical +0.0771, difference +0.0000); target recall drop +0.0750, non target -0.0021
- b_cell: corrected specificity +0.0338 (historical +0.0338, difference +0.0000); target recall drop +0.0563, non target +0.0224
- monocyte: corrected specificity +0.0944 (historical +0.0944, difference +0.0000); target recall drop +0.1000, non target +0.0056
- nk: corrected specificity +0.2103 (historical +0.2103, difference +0.0000); target recall drop +0.2201, non target +0.0098
- megakaryocyte: corrected specificity +0.3324 (historical +0.3324, difference +0.0000); target recall drop +0.3333, non target +0.0009

Full probabilities for baseline and every variant are in probabilities_full.npz and predictions_full_probabilities.csv.gz. Embeddings, deletion counts, cell manifest, manifests, audit recomputation, and hashes are in this folder.

## Interpretation
Read the corrected specificity signs and the all marker against random matched gap directly from the table above. Positive specificity means corrected marker deletion hurts the corresponding lineage more than other lineages. Displacement without recall drop means redundancy in the remaining transcriptome. Neither outcome is mechanism proof; deletion is an in silico intervention on a frozen model, not a wet lab perturbation, and the historical CB-007 numbers remain flawed evidence that this rerun supersedes only for the corrected design.

## Limitations
Head in sample baseline; one cohort; marker sets canonical but incomplete; rank re encoding after deletion shifts positions of remaining tokens, which is part of the model input semantics; random control matched on count, not rank position, and its seed stream mapping changed with the disclosed position sampling fix. Reused embeddings are proven sequence identical by cache key and spot checked in audit.json, but they are historical inference, not new inference, for unchanged variants.

## Next
Rank position matched random control and Wilk replication remain the justified follow ups. Any such run needs its own preregistration.

## Audit revision
Corrected accuracies and specificity contrasts exactly equal historical values because the two restored tokens occur in zero subset sequences. See audit_revision.md. No number was changed after execution.
