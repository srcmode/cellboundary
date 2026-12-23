# CB010 consolidated validation report

Date 2026-12-21. Branch research/cb010-validation. Historical CB010 artifacts unchanged. Nothing published.

## Decision
Scientific Auditor verdict is REQUIRES_REVISION.

Full cohort extraction is NO GO for Wilk and Kang at present.

A verified unseen cohort is conditional GO for bounded pilot only after provenance, parity, truncation sensitivity, runtime, and independent review gates pass.

## Historical CB010 result
CB010 used identical 4667 pilot cells and leave one donor out folds. Kang scGPT accuracy was 0.8617 against logistic 0.8901 and Geneformer 0.8337. Wilk scGPT accuracy was 0.9243 against logistic 0.8962 and Geneformer 0.8752. Two audits reproduced headline metrics and predictions from saved artifacts and found no donor leakage. CB010 remains historical evidence and was not overwritten.

## Part 1 pretraining overlap
Wilk inclusion is probable but not confirmed. It matched published organism, tissue, and disease filters, was in CELLxGENE before the 26 December 2022 access date, and falls inside the exact 65 dataset metadata reconstruction.

Kang exclusion is probable but not confirmed. Lupus donors fall outside the published disease filter and no Kang or GSE96583 record was found among 415 current CELLxGENE collections. Historical metadata changes and composite atlas inclusion remain unknown.

No original 65 dataset identifier list or cell manifest was found. Neither inclusion nor exclusion is proven. The Wilk gain cannot be claimed as clean unseen cohort generalization.

Evidence is in pretraining_overlap_evidence.md and pretraining_overlap_evidence.json.

## Part 2 official inference parity
Official parity was not established.

One bounded isolated installation and execution of pinned official scGPT code. Official repository was bowang-lab scGPT at commit cebd6fae655b9c585a4807daa3ac31bb764f06b4. Package version was 0.2.5. Checkpoint hash was recorded before execution. Existing project environment was not modified.

Both permitted installation attempts were used. Final blocker was pyarrow 27.0.0 requiring NumPy 2.0 or newer while the disposable environment had NumPy 1.26.4. Official package import failed through scbank, datasets, and pyarrow.

Tier 1 identical tensors did not execute. Tier 2 official end to end did not execute. Tensor loading accounting and official embeddings are unavailable. GELU versus ReLU remains untested. No activation was changed and no substitute implementation was used.

CB010 reconstruction on 32 fixed real pilot cells matched saved embeddings with median cosine 1.0 and maximum normalized absolute difference about 1.13e minus 7. Donor fold heads reproduced 32 of 32 saved predictions. Maximum reproduced confidence difference was 0.030777096774 in the parity environment. Follow up check explained it as a SciPy solver version effect. Original environment with SciPy 1.11.4 reproduced maximum confidence difference 0.00000095, while parity environment with SciPy 1.17.1 reproduced the exact 0.030777 gap with same embeddings and head design. Parity CSV lacks reproduced and official prediction columns and requires revision.

Evidence is in official_parity_feasibility.md, official_parity_results.md, official_parity_results.json, official_parity_run.log, official_parity_embeddings.npz, and official_parity_predictions.csv.

## Part 3 Wilk truncation sensitivity
Actual truncation was 612 of 2100 Wilk cells at 29.14 percent against 47 of 2567 Kang cells at 1.83 percent. Earlier 614 count included two Wilk cells with exactly 1199 detected vocabulary genes that lost no genes.

Median detected vocabulary genes were 980.5 in Wilk and 498 in Kang. Vocabulary coverage was similar and does not explain the gap. Wilk truncation ranged from 13.73 percent in donor H6 to 36.94 percent in donor H3. It was concentrated in FCGR3A positive monocytes, dendritic cells, and CD14 positive monocytes.

Saved Wilk truncated cells had higher accuracy than non truncated cells, but depth, donor, and label confounding prevent a causal claim. Kang truncated subgroup was small and weaker. Embedding geometry showed no aggregate Wilk degradation.

Controlled sensitivity design reuses all 4667 pilot cells and identical donor folds, runs new inference only for 659 actually truncated cells, and compares saved random sampling against top expression selection, five random replicates, expression stratified selection, and an exploratory full length arm gated by parity and memory checks. It includes fixed head and retrained head analyses, embedding and prediction changes, calibration, donor bootstrap intervals, audit checks, compute limits, failure gates, and a prespecified materiality rule.

Evidence is in truncation_characterization.md and truncation_summary.json.

## Independent review
Scientific Auditor confirmed nine CB010 historical artifact hashes unchanged, headline accuracies reproduced, embeddings finite and unit norm, and 42 tests passing. Overlap classification and truncation correction were verified. Official parity failure and untested GELU versus ReLU were confirmed.

Discrepancies requiring revision are the 614 versus 612 truncation count in earlier wording and incomplete parity prediction columns. Head confidence difference is now explained as a SciPy solver version effect.

Evidence is in scientific_audit.md and scientific_audit.json.

## Required gates before extraction
A compatible environment still needs to be prepared for one compatible official parity environment because both recorded install attempts are used.

Tier 1 identical tensor parity must execute.

Tier 2 official end to end parity must execute.

Prediction columns must be completed. Future head reproduction must pin SciPy beside scikit-learn and NumPy and state confidence tolerance before comparison.

Truncation sensitivity must run on 659 actually truncated cells under the prespecified design.

Any unseen cohort must have verified provenance, licence, donor structure, label meaning, and pretraining overlap assessment.

Runtime and memory must be benchmarked before full cohort extraction.

Independent review must pass or pass with limitations before extraction.

## Final recommendation
Do not launch full cohort Wilk or Kang extraction now.

Next justified work is a fresh bounded parity environment, then Tier 1 and Tier 2 official parity, then truncation sensitivity, then verified unseen cohort pilot design. Preserve all failures and negative results. 
