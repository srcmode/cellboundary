# CB019 independent review

Verdict PASS WITH LIMITS

Scope

I read only docs/preregistrations/cb019_cb007_corrected_marker_deletion.md and experiments/CB-019-cb007-corrected-marker-deletion/. I recomputed accuracy and recall and specificity from probabilities_full.npz with my own script at build/cb019_review.py. I recomputed displacement from embeddings.npz in float64. The old audit files were preserved and were not edited. No commit was made.

Recomputed accuracy and displacement

baseline accuracy 0.9908789386401327 with 1195 correct cells from 1206 cells. The saved value matches exactly.
delete_t_cell accuracy 0.972636815920398 with 1173 correct cells and mean displacement 0.1741526356121393. Accuracy error against metrics.json is 0. Displacement error against metrics.json is 0. Largest per label recall error is 0. Largest per label displacement error is 0.
delete_b_cell accuracy 0.9643449419568823 with 1163 correct cells and mean displacement 0.4391326911035328. Accuracy error against metrics.json is 0. Displacement error against metrics.json is 0. Largest per label recall error is 0. Largest per label displacement error is 0.
delete_monocyte accuracy 0.9601990049751243 with 1158 correct cells and mean displacement 0.2853403272442149. Accuracy error against metrics.json is 0. Displacement error against metrics.json is 0. Largest per label recall error is 0. Largest per label displacement error is 0.
delete_nk accuracy 0.9527363184079602 with 1149 correct cells and mean displacement 0.2697973062792273. Accuracy error against metrics.json is 0. Displacement error against metrics.json is 0. Largest per label recall error is 0. Largest per label displacement error is 0.
delete_megakaryocyte accuracy 0.9593698175787728 with 1157 correct cells and mean displacement 0.07769665620568257. Accuracy error against metrics.json is 0. Displacement error against metrics.json is 0. Largest per label recall error is 0. Largest per label displacement error is 0.
delete_all_markers accuracy 0.8805970149253731 with 1062 correct cells and mean displacement 0.8898534217389813. Accuracy error against metrics.json is 0. Displacement error against metrics.json is 0. Largest per label recall error is 0. Largest per label displacement error is 0.
delete_random_matched accuracy 0.9709784411276948 with 1171 correct cells and mean displacement 0.5952900691459991. Accuracy error against metrics.json is 0. Displacement error against metrics.json is 0. Largest per label recall error is 0. Largest per label displacement error is 0.

Every probability matrix has shape 1206 by 8. Every value is finite. The largest row sum error is 0.000000000000000333. predictions_full_probabilities.csv.gz has 9648 rows and matches probabilities_full.npz exactly in the checks run.

Cells with no deleted token still show tiny embedding drift against the saved baseline. Mean drift in those cells ranges from 0.000001878550348465379 to 0.000003060107637474126 across variants. The largest such cell drift is 0.000010043377697925263. This drift is negligible beside variant mean displacement values from 0.07769665620568257 to 0.8898534217389813.

Specificity

Specificity here is target label recall drop minus nontarget label recall drop. Each side is an unweighted mean over labels. It is not weighted by cells and it is not weighted by donors.
t_cell specificity 0.07710953878406705 from target recall drop 0.07499999999999996 and nontarget recall drop minus 0.002109538784067092. Error against metrics.json is 0.
b_cell specificity 0.03384037577295071 from target recall drop 0.05625000000000002 and nontarget recall drop 0.02240962422704932. Error against metrics.json is 0.
monocyte specificity 0.09441091688247631 from target recall drop 0.1 and nontarget recall drop 0.005589083117523726. Error against metrics.json is 0.
nk specificity 0.2103043575920935 from target recall drop 0.2201257861635221 and nontarget recall drop 0.009821428571428568. Error against metrics.json is 0.
megakaryocyte specificity 0.3324404761904762 from target recall drop 0.3333333333333334 and nontarget recall drop 0.0008928571428571397. Error against metrics.json is 0.

All five specificity values are positive. The smallest is b_cell at 0.03384037577295071. All marker accuracy is lower than random matched accuracy by 0.0903814262023217. That supports selective lineage degradation and a real all marker effect beyond the count matched random control on this frozen subset.

Donor design

The cell manifest has 1206 rows with 8 donors and 8 labels and all 64 donor label groups present. No group has more than 20 cells. Ten groups have fewer than 20 cells and each one matches a source count below 20 in dataset_manifest.json. Donor totals range from 134 to 160 cells. Label totals range from 111 to 160 cells. Pilot indices are unique and sorted and range from 0 to 2557. Manifest order matches probabilities_full.npz and embeddings.npz.

The folder alone cannot prove that each group holds the first 20 cells by pilot order because the full pilot cell list is not saved in this folder. It also cannot prove the earlier pilot cap selection. The saved counts and order are fully consistent with the frozen design.

Duplicate token correction

marker_token_audit.json is internally consistent for every symbol and every group. Corrected tokens total 31 with no overlap across groups. Historical tokens total 29. The only restored tokens are 20034 and 24034 in b_cell. Token 24034 comes from the second CD79A gene column ENSG00000272985. Token 20034 comes from the second mapped HLA-DRA gene column ENSG00000234794. No other group changes.

The correction restores every mapped duplicate symbol token in the audit. It does not restore duplicate gene columns with no token. CD4 has one extra column with no token. HLA-DRA has five extra columns with no token. TRAC has no gene column and no token. Those limits are visible in the audit and they bound the claim.

Deletion counts also line up. Lineage deletion counts sum to the all marker count in every cell. Random matched deletion equals the all marker count in every cell. Totals are 860 for delete_t_cell and 2143 for delete_b_cell and 2115 for delete_monocyte and 996 for delete_nk and 294 for delete_megakaryocyte and 6408 for delete_all_markers and 6408 for delete_random_matched.

The audit revision claim that tokens 20034 and 24034 occur in zero subset sequences cannot be recomputed from this folder because token sequences are not saved here. The folder gives strong indirect support. Corrected accuracy and specificity match the preregistration historical targets exactly for baseline and every variant and every lineage. Saved historical displacement differs by at most 0.0000001153436908207794. A restored token occurrence with real deletion effect would be expected to move displacement by far more than that. The safe claim is zero effect on this frozen subset. The flaw could still matter on other cells.

Hashes and provenance

The preregistration hash computed in this audit is 7ba93cf03f9da9e27c9a772b8cdf6b31a2892df85b48a3b5c1a747f5a0365bbc and it matches all three manifests. Recorded hashes for the fixed script and pilot embeddings and model weights and historical metrics match the strings in the preregistration. Manifest hash fields match across experiment_metadata.json and dataset_manifest.json and model_manifest.json.

sha256sums.txt listed 24 files before this independent review was added. Every listed file verified with zero mismatches and no saved artifact was missing from the list apart from sha256sums.txt itself. The list does not cover review.md or review.json because those files are the output of this audit.

All seven checkpoint embedding arrays match embeddings.npz exactly and each checkpoint cache key matches model_manifest.json. Every variant source is recorded as reused_cb019_checkpoint_exact_sequence_key_match. audit.json records no reuse spot check and an empty reused variant list for historical cache reuse.

External historical files and model weights and pilot embeddings and source code were outside the read scope for this audit. Their bytes were not verified here. Cache keys and marker tokens remaining and fresh inference provenance also cannot be verified from this folder alone because token sequences and code are not saved here.

Limits and wording faults

Historical displacement differences are larger than the preregistration tolerance of 0.000000001 for variants proven identical by cache key. The folder discloses the reason as float64 displacement against historical float32 displacement. The largest difference is 0.0000001153436908207794. This is a minor disclosed precision deviation and it does not change any conclusion.

One limitation sentence in analysis_report.md says reused embeddings were spot checked and were historical inference. That sentence conflicts with audit.json and model_manifest.json. The recorded source is CB019 checkpoint reuse and no spot check was performed. The numbers still pass but that sentence should not be relied on.

The head baseline is in sample. The cohort is one Kang subset. Marker sets are canonical and incomplete. Rank shifts after deletion remain part of the input. The random control matches deletion count and not rank position. Specificity pools cells and gives each label equal weight with no donor level uncertainty. The claim stays inside those bounds.

Final judgement

PASS WITH LIMITS. Saved arithmetic and donor counts and hash coverage and duplicate token records pass. The corrected result supports the historical headline numbers for this subset only. It does not prove the historical flaw harmless in general and it does not supply mechanism proof or cross cohort evidence.
