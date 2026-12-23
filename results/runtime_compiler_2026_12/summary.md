# Runtime Compiler Runtime Compiler validation verdict

Date 23 Dec 2026.

## Plain answer

No invention is proven to beat logistic on clean AIDA from completed evidence.

AIDA A1 mass pooling scored 0.9625 accuracy. Plain scGPT scored 0.9554. Logistic scored 0.9793. So folding with expression mass pooling repaired part of the truncation loss and still lost to logistic by 0.0168 pooled accuracy and 0.0170 donor mean accuracy.

AIDA A1 uniform pooling scored 0.9449. That is worse than plain scGPT. Uniform pooling is a failed hypothesis on AIDA.

Wilk A2 scored 0.9310 with both poolings. Plain scGPT scored 0.9243 and logistic scored 0.8962 on Wilk. Wilk may have been in scGPT pretraining. That overlap is unverified. So Wilk cannot prove clean unseen cohort advantage.

Wilk A1 uniform scored 0.9043 and Wilk A1 mass scored 0.9233. Ranked chunks alone did not beat plain scGPT on Wilk.

## Completed numbers

| Cohort | Method | Cells | Donors | Accuracy | Macro F1 | ECE | Donor mean gap vs logistic |
|---|---|---:|---:|---:|---:|---:|---:|
| Kang | logistic baseline | 2567 | 8 | 0.8901 | 0.8723 | 0.0597 | 0.0000 |
| Kang | scGPT baseline | 2567 | 8 | 0.8617 | 0.8548 | 0.0747 | minus 0.0289 |
| Kang | Geneformer baseline | 2567 | 8 | 0.8337 | 0.8201 | 0.1014 | minus 0.0576 |
| Wilk | logistic baseline | 2100 | 6 | 0.8962 | 0.8699 | 0.0661 | 0.0000 |
| Wilk | scGPT baseline | 2100 | 6 | 0.9243 | 0.9266 | 0.0402 | plus 0.0277 |
| Wilk | Geneformer baseline | 2100 | 6 | 0.8752 | 0.8709 | 0.0749 | minus 0.0209 |
| Wilk | scGPT A1 uniform | 2100 | 6 | 0.9043 | 0.9037 | 0.0547 | plus 0.0076 |
| Wilk | scGPT A1 mass | 2100 | 6 | 0.9233 | 0.9259 | 0.0403 | plus 0.0269 |
| Wilk | scGPT A2 uniform | 2100 | 6 | 0.9310 | 0.9342 | 0.0373 | plus 0.0344 |
| Wilk | scGPT A2 mass | 2100 | 6 | 0.9310 | 0.9342 | 0.0395 | plus 0.0344 |
| AIDA | logistic baseline | 4395 | 47 | 0.9793 | 0.9797 | 0.0071 | 0.0000 |
| AIDA | scGPT baseline | 4395 | 47 | 0.9554 | 0.9564 | 0.0152 | minus 0.0240 |
| AIDA | Geneformer baseline | 4395 | 47 | 0.9347 | 0.9362 | 0.0233 | minus 0.0448 |
| AIDA | scGPT A1 uniform | 4395 | 47 | 0.9449 | 0.9461 | 0.0196 | minus 0.0347 |
| AIDA | scGPT A1 mass | 4395 | 47 | 0.9625 | 0.9633 | 0.0116 | minus 0.0170 |

Baseline reproduction matched frozen accuracy within 0.0005 on every cohort and every method. Largest absolute delta was 0.000044.

## Gene symbol audit completed

Kang had 6191 unmapped unique symbols. Of those 3560 were Ensembl mismatch resolvable and 126 were alias resolvable and 317 were approved but not in vocabulary and 3 were ambiguous alias and 2185 were true out of vocabulary. Deterministic B1 mapping would touch 3686 symbols and 2560 of 2567 Kang cells.

Wilk had 4927 unmapped unique symbols. Of those 2 were Ensembl mismatch resolvable and 1 was alias resolvable and 1642 were approved but not in vocabulary and 3282 were true out of vocabulary. Deterministic B1 mapping would touch only 3 symbols and 22 of 2100 Wilk cells.

The audit is real and useful. The re-embedding after mapping did not run. So B1 benefit is UNKNOWN.

## Incomplete and UNKNOWN

AIDA A2 uniform is INCOMPLETE UNKNOWN. AIDA A2 mass is INCOMPLETE UNKNOWN. The run stopped at 32 of 10191 windows. Partial artifact is artifacts/partial_aida_second_folding.npz with SHA256 a19386e47b484b0adfa7754538f4f857b4eb5af4dd70edf5534307839e284602.

Kang B1 re-extract is INCOMPLETE UNKNOWN. Wilk B1 re-extract is INCOMPLETE UNKNOWN. Kang B2 proxy is INCOMPLETE UNKNOWN. Wilk B2 proxy is INCOMPLETE UNKNOWN. C1 cascade router is INCOMPLETE UNKNOWN on all cohorts. C2 soft mixture is INCOMPLETE UNKNOWN on all cohorts.

No routing claim is made. No simulated FLOPs claim is made. No 100x claim is made.

## Strongest mechanism supported

Expression mass pooling over ranked folding windows is the only repair with clean AIDA support. It lifted scGPT from 0.9554 to 0.9625. Donor paired mean gain against plain scGPT was plus 0.0070 with 27 wins and 8 ties and 12 losses across 47 donors. Wilcoxon p was 0.0230.

It still lost to logistic with 7 wins and 8 ties and 32 losses. Wilcoxon p against logistic was 0.00000062.

Anchor folding A2 looked stronger on Wilk. Clean AIDA A2 evidence does not exist. So A2 cannot be named the proven strongest mechanism.

## Runtime

Heavy model inference recorded in the resource record was 6658.7 seconds across Wilk A1 and Wilk A2 and AIDA A1. Repaired windows used bf16 autocast. Frozen baseline embeddings stayed fp32. Bf16 cosine against fp32 on 32 full length windows was mean 0.999999 and minimum 0.999998 in the earlier throughput check.

## Files

metrics_summary.csv holds completed rows and INCOMPLETE UNKNOWN rows. ablation_results.json holds rows and donor paired stats and artifact hashes and the stopping point. audit_notes.md holds the audit. environment_check.json holds environment and artifact discovery. cache holds prediction artifacts and embedding artifacts and logs and the A2 partial checkpoint.
