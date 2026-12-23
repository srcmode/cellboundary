# CB-004 analysis report

## Question
Do frozen Geneformer V1-10M embeddings beat the CB-002/CB-003 logistic protocol when both are trained and tested on identical pilot cells under identical leave-one-donor-out folds?

## Model execution
Real inference, CPU only. Hugging Face ctheodoris/Geneformer revision 1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5, Geneformer-V1-10M/model.safetensors (SHA-256 in model_manifest.json), Apache-2.0 per model card at that revision. V1 rank-value tokenization with gc30M token/median/mapping dictionaries, no CLS/EOS, truncation 2048, mean pooling over non-pad last-hidden states. 10288722 parameters. Pilot cap 50 cells per donor-label stratum, seed 20261220: Kang n=2567 of 12315, Wilk n=2100 of 14974. Head: StandardScaler on training donors plus logistic regression C=1.0. Baseline: identical CB-002/CB-003 protocol (log-normalize 10k, top-2000 variance genes on training donors, logistic C=1.0) recomputed on the same pilot cells.

## Results
Kang Geneformer: acc 0.8337, balanced 0.8134, macro F1 0.8201, log loss 0.8225, ECE 0.1014, error AUROC 0.7830. Kang logistic same cells: acc 0.8901, balanced 0.8670, macro F1 0.8723, log loss 0.3827, ECE 0.0597, error AUROC 0.8636. Paired accuracy difference -0.0565, donor-bootstrap 95% CI [-0.0710, -0.0450], McNemar discordant 102 vs 247, p=5.16e-15.

Wilk Geneformer: acc 0.8752, balanced 0.8641, macro F1 0.8709, log loss 0.4625, ECE 0.0749, error AUROC 0.8609. Wilk logistic same cells: acc 0.8962, balanced 0.8613, macro F1 0.8699, log loss 0.3968, ECE 0.0661, error AUROC 0.8883. Paired accuracy difference -0.0210, donor-bootstrap 95% CI [-0.0351, -0.0083], McNemar discordant 90 vs 134, p=0.00397.

Full-cohort logistic references (not paired): CB-002 acc 0.9457, CB-003 acc 0.9147. Pilot sampling is label-balanced by cap, so pilot accuracy is not comparable to full-cohort accuracy; only the paired same-cell contrast is interpretable.

## Interpretation
See metrics.json per-donor tables. Any gain is a frozen-representation transfer result. Genecorpus-30M pretraining may include PBMC data overlapping these cohorts, so donor-held-out head training does not establish decontaminated generalization. Labels remain annotation-derived in both cohorts.

## Limitations
Pilot cap subsamples common classes; rare classes are retained near-fully, shifting class balance. One foundation model, one pooling, linear head only, no fine-tuning. Kang donors have lupus and pooled capture; Wilk healthy separately prepared Seq-Well; cohort contrast confounds disease, chemistry, depth and label provenance. Runtime 117s on CPU.

## Next experiments
CB-005 decomposes context shift in embedding space (label vs donor vs cohort). CB-006 tests counterfactual IFN-beta perturbation reliability on Kang stimulated arm. CB-007 tests mechanistic marker/pathway consistency under in-silico deletion. CB-008 maps failure geometry.
