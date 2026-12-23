# CB010 validation Scientific Audit

Date 2026-12-21. Branch research/cb010-validation at 73fb497. Read only audit apart from this report and its JSON companion.

## Verdict

REQUIRES_REVISION for validation completeness. NO GO for full cohort extraction for Wilk and Kang at present. Conditional GO only for a verified unseen cohort after the gates below pass, starting with a bounded pilot rather than full extraction.

The three investigations are honest and mostly well bounded. Overlap and truncation conclusions are supported within stated limits. Official parity was not established because the official package never imported. That failure is preserved correctly and must not be described as parity failure of the encoder itself.

## Independent checks

CB010 historical artifacts match the pre validation SHA256 record for all nine files. Git diff shows no change to experiments/CB-010 or src/cellboundary/scgpt.py. Only untracked validation files and scripts/run_cb010_official_parity.py are present.

Saved predictions recompute Kang scGPT accuracy 0.8617062719 and logistic 0.8901441371 from 2567 cells. Wilk scGPT accuracy 0.9242857143 and logistic 0.8961904762 from 2100 cells. Embeddings are finite with Kang shape 2567 by 512, Wilk shape 2100 by 512, and row norms within 0.99999976 to 1.00000024.

Repository tests pass. Forty two tests ran with no failures.

## Part 1 overlap

Classification is sound. Fifteen evidence items contain nine confirmed, two probable, one weak, and three unknown. Wilk inclusion is probable, not confirmed. Kang exclusion is probable, not confirmed. Exact 65 dataset reconstruction is strong supporting evidence, but current metadata, possible version changes, and missing original identifiers prevent proof. Cell and donor membership remain unknown.

No claim exceeds evidence. Safe claim correctly prevents Wilk gain being read as clean unseen cohort generalization.

## Part 2 official parity

Install bounds were respected. Two attempts only. Official repository and commit cebd6fae655b9c585a4807daa3ac31bb764f06b4 and checkpoint hashes were recorded. Environment was disposable and outside the repository. No activation change, substitute implementation, CB010 modification, commit, push, merge, or publication occurred.

Attempt 1 installed pinned scGPT 0.2.5 then import failed on missing IPython. Attempt 2 installed pinned no deps package and import closure, then import failed because pyarrow 27.0.0 requires NumPy 2.0 or newer while NumPy 1.26.4 was reused. Tier 1 identical tensors and Tier 2 end to end were not executed. GELU versus ReLU remains untested.

Local CB010 tensor reconstruction on 32 fixed real cells passed with cosine 1.0 to reported precision and maximum normalized absolute difference 1.13375044575e-07. Parity NPZ contains only CB010 tensors and embeddings, correctly with no official embeddings.

Discrepancy requiring revision. Donor fold head predictions matched 32 of 32, but maximum confidence difference was 0.030777096774. Earlier audit reported exact confidence reproduction from saved embeddings. Parity report does not explain this difference. Environment solver or package version difference is plausible because parity environment recorded SciPy 1.17.1, but that cause is not proven in artifacts. Confidence reproduction must not be called exact.

Minor artifact discrepancy. official_parity_predictions.csv contains saved prediction, saved confidence, and local cosine only. It does not contain reproduced or official prediction columns despite report wording suggesting per cell prediction and confidence comparisons. JSON does contain head reproduction rows.

## Part 3 truncation

Correction is verified. Metrics counted retained length equal to 1199. Two Wilk cells had exactly 1199 detected vocabulary genes and lost no genes. Actual truncation is 612 of 2100 Wilk cells at 29.142857 percent and 47 of 2567 Kang cells at 1.830931 percent. Rate ratio is 15.917.

Characterization by donor, label, detected genes, counts, correctness, confidence, and embedding geometry is appropriately confounded and does not claim truncation helped Wilk. Sensitivity design is controlled, preserves CB010, reuses non truncated embeddings, limits new inference to 659 truncated cells, saves full probabilities, and prespecifies materiality and failure gates.

Sensitivity experiment itself has not run. Design alone does not pass the truncation gate.

## Decision

Wilk full cohort extraction is NO GO. Probable pretraining exposure, unresolved official parity, and 29.14 percent truncation exposure make scaling scientifically weak.

Kang full cohort extraction is NO GO at present. Exclusion is probable and truncation is low, but official parity is unresolved and Kang truncated subgroup performance is weak. Kang is the cleaner candidate after parity and sensitivity gates.

Verified unseen cohort is CONDITIONAL GO for bounded pilot only after provenance gates. It is NO GO for immediate full extraction.

## Required gates before extraction

1. Obtain fresh protocol decision for one new bounded official parity environment that resolves NumPy and pyarrow compatibility without modifying project environment or official code. Record exact versions before execution.
2. Execute Tier 1 identical tensors on fixed 32 cells. Verify all 153 encoder tensors, CLS cosine, absolute difference, relative L2, prediction agreement, and confidence differences. Report GELU versus ReLU effect honestly.
3. Execute Tier 2 official end to end or prove a narrower official model path with explicit preprocessing differences.
4. Explain and reproduce head confidence discrepancy in the original CB010 environment. Require prediction and confidence tolerance stated before comparison.
5. Run truncation sensitivity arms for 659 truncated cells with fixed and retrained heads, full probabilities, donor bootstrap, McNemar, calibration, and independent metric recomputation.
6. For any unseen cohort, verify dataset provenance, licence, donor structure, label meaning, and pretraining exclusion evidence before inference. Unknown overlap means pilot only with cautious claim.
7. Benchmark runtime and memory on longest cells. Stop if projected cost exceeds approved cap.
8. Scientific Auditor must pass or pass with limitations from saved artifacts before full cohort extraction.
9. Publication, push, merge, collaborator contact, and paid resources were outside that audit scope.

## Limitations

Audit did not rerun full CB010 inference, official inference, or truncation sensitivity. Overlap reconstruction depends on current CELLxGENE metadata. Parity blocker is dependency compatibility, not evidence for or against encoder equivalence.
