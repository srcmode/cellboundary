# Audit notes report

Date 23 Dec 2026. Audit scope is completed evidence only. AIDA A2 and Gene mapping re-extract and Routing routing are INCOMPLETE UNKNOWN and carry no metric claim.

## Verdict

PASS for reported completed numbers tracing to saved prediction artifacts. FAIL for any claim that an invention beat logistic on clean AIDA. UNKNOWN for AIDA A2 and B1 benefit and B2 benefit and routing benefit.

## Baseline parity

Every reproduced baseline accuracy was within plus or minus 0.0005 of frozen accuracy. Kang logistic delta was plus 0.000044. Kang scGPT delta was plus 0.000006. Kang Geneformer delta was minus 0.000042. Wilk logistic delta was minus 0.000010. Wilk scGPT delta was minus 0.000014. Wilk Geneformer delta was plus 0.000038. AIDA logistic delta was minus 0.000005. AIDA scGPT delta was plus 0.000004. AIDA Geneformer delta was minus 0.000001. No INVALID_BASELINE_DRIFT.

## Artifact trace

Every metric row in metrics_summary.csv was recomputed in the final audit pass from its saved prediction artifact under cache. Each row carries prediction_artifact and prediction_sha256. Full artifact hashes for cache npz and json and log files are in ablation_results.json under artifact_sha256.

Code file is run_runtime_compiler_validation.py with SHA256 df999fb679986d3cb9ce7de0b30df49f48a0807849664a206c0f9fe510264b60.

AIDA A2 partial checkpoint is artifacts/partial_aida_second_folding.npz with SHA256 a19386e47b484b0adfa7754538f4f857b4eb5af4dd70edf5534307839e284602 and done count 32 of 10191 windows. It was preserved and not used for any metric.

Probability row sums were checked. Minimum row sum across reported artifacts was 0.99999981 and maximum was 1.00000019. The sklearn warning about rows not summing to one is float32 rounding only.

## Leakage checks

Donor folds were asserted disjoint in the audit pass. Kang had 8 folds and all were donor disjoint. Wilk had 6 folds and all were donor disjoint. AIDA had 47 folds and all were donor disjoint.

Linear heads and scalers in completed arms were fit inside training donor folds only. Folding windows use only the cell itself and fixed rank rules. No label use. No test donor fit.

B2 proxies did not run. Router and temperature selection did not run. So no B2 or C leakage claim can be verified and none is made. Their status stays INCOMPLETE UNKNOWN.

## Synthetic and hardcoded check

Code search for synthetic and mock and hardcoded and fake and random array generation in the evaluation path returned no hits. Reported metrics come from saved probability artifacts and frozen cohort labels and donors.

## Hyperparameter flag

Completed arms were preregistered A1 and A2 with uniform and mass pooling. Four folding arms per cohort were planned and each completed arm is reported. No arm was selected by test score and hidden. Uniform pooling failure is preserved. This is more than 3 evaluated combos across pooling variants so selection bias risk is flagged. Headline claim uses the clean AIDA result and still loses to logistic so no selection rescue is claimed.

Temperature grid and router settings were coded but never run. They are not evidence.

## Donor paired stats

AIDA A1 mass against logistic had donor mean delta minus 0.0170 and median minus 0.0112 and IQR minus 0.0330 to 0.0000 with 7 wins and 8 ties and 32 losses across 47 donors. Wilcoxon p was 0.00000062.

AIDA A1 mass against plain scGPT had donor mean delta plus 0.0070 and median plus 0.0104 and IQR minus 0.0052 to plus 0.0160 with 27 wins and 8 ties and 12 losses. Wilcoxon p was 0.0230.

AIDA A1 uniform against plain scGPT was negative in pooled accuracy at 0.9449 against 0.9554. Full per donor deltas for every arm against logistic and against plain scGPT are in ablation_results.json under donor_paired_stats.

Wilk A2 uniform against logistic had donor mean delta plus 0.0344 and median plus 0.0334 and IQR plus 0.0246 to plus 0.0376 with 6 wins and 0 ties and 0 losses across 6 donors. Wilcoxon p was 0.03125.

Wilk A2 uniform against plain scGPT had donor mean delta plus 0.0067 and median plus 0.0082 and IQR plus 0.0068 to plus 0.0124 with 5 wins and 0 ties and 1 loss. Wilcoxon p was 0.21875.

## Caveats preserved

Wilk scGPT pretraining overlap is unverified. Wilk gains cannot prove clean unseen cohort generalization.

Repaired windows used bf16 autocast while frozen baseline embeddings were fp32. Bf16 cosine against fp32 was mean 0.999999 and minimum 0.999998 on the throughput check. Precision remains a small confound and is disclosed.

Non truncated cells reused frozen baseline embeddings in folding arms. Gene set and binned values were identical for those cells and only order could change. Encoder has no positional encoding in this setup. This reuse is disclosed in code and verdict.

Singapore donor share and pooled allocation limits from CB024-R1 still apply to AIDA. Country claims are not made here.

## Withdrawn claims

Any claim that folding beats logistic on clean AIDA is withdrawn. Any claim that A2 is proven strongest is withdrawn until AIDA A2 completes. Any B1 or B2 benefit claim is withdrawn. Any routing or FLOPs or latency claim is withdrawn. Any 100x claim is withdrawn. Uniform pooling benefit claim is withdrawn.

## Stopping point

The long A2 run was stopped at a safe checkpoint on 23 Dec 2026. Process check after stopping showed no run_runtime_compiler_validation process. Partial artifacts and hashes were preserved. No push. No publication. No contact. No submission. Zero spend.
