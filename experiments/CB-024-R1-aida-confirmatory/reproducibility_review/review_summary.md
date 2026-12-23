# CB024 R1 scientific reproducibility and interpretation review

## Verdict

PASS WITH LIMITATIONS for the frozen pipeline claim.

The reported numbers reproduce exactly. Donor level evidence is consistent. No fold leakage or identity misalignment was found.

The claim must stay narrow. Frozen scGPT blood and Geneformer V1 10M pipelines with this preprocessing and linear heads underperformed direct gene logistic regression on new AIDA donors under this allocation.

The review does not prove the underlying representations are worse under matched preprocessing, fine tuning, longer context, official preprocessing or natural composition tasks.

Material disadvantage follows the frozen rule. It does not prove the true effect exceeds 0.01.

## Statistical reproducibility

Independent recomputation used saved probabilities and the sampling manifest.

Cells numbered 4395. Donors numbered 47. Japan 10. Korea 11. Singapore 22. Thailand 4.

scGPT minus logistic donor mean was minus 0.024015. Bootstrap interval was minus 0.030642 to minus 0.017367.

Geneformer minus logistic donor mean was minus 0.044807. Bootstrap interval was minus 0.053087 to minus 0.037115.

Both sign flip tests had zero exceedances in 100000 draws. Raw p values were 0.000010. Holm p values were 0.000020. Frozen decisions were material disadvantage for both.

Pooled accuracy was logistic 0.979295, scGPT 0.955404 and Geneformer 0.934699.

752 reported fields matched metrics at tolerance 1e minus 12. Discrepancies numbered zero.

## Donor consistency and sensitivity

scGPT donor differences were negative for 38 donors, zero for 2 and positive for 7.

Geneformer donor differences were negative for 44 donors, zero for 2 and positive for 1.

Leave one donor out ranges stayed below minus 0.01 for both models.

Leave one country out stayed negative and below minus 0.01 for both models in all four cases.

Equal country weighting gave scGPT minus 0.025612 and Geneformer minus 0.045858.

Removing Singapore gave scGPT minus 0.028012 and Geneformer minus 0.045052.

The deficit concentrated in CD4 and CD8 T cells. B cells were perfect for all methods.

Calibration ordering stayed logistic best and Geneformer worst under several ECE variants.

These cuts were post hoc and descriptive. They support robustness of sign. They do not create new confirmatory claims.

## Leakage and preprocessing

Fold leakage was not found. Test donor, sample and library never entered training in the 47 folds. Scaler and logistic gene selection fit on training donors only.

Identity alignment passed across manifest, embeddings, probabilities and detected genes.

Preprocessing asymmetry is high severity for interpretation. Logistic used continuous values for top 2000 variance genes. scGPT used quantile bins and a 512 dimensional CLS embedding. Geneformer used rank value encoding and a 256 dimensional mean pooled embedding. Nominal regularization strength is not comparable across these feature spaces.

scGPT truncation affected 3816 of 4395 cells. Geneformer truncation affected 2219 of 4395 cells. Gaps persisted in truncated and untruncated subsets, but those subsets differ by detected gene count.

Prior library reuse is moderate severity. Donors and samples were new, but all 37 prior libraries reappeared and covered 42.2 percent of R1 cells. New donors were not new batches relative to earlier exploratory work.

Label construction is moderate severity. The complete gate mapped 26 author labels and excluded 9. Excluded ambiguous populations and broad merging likely raised all accuracies and may favour direct gene logistic.

Donor eligibility and cap sampling created near balanced classes. This was not natural PBMC composition and not a random AIDA donor sample.

Singapore supplied 46.8 percent of donors. The estimand is allocation specific. Singapore dominance does not create the sign.

Pretraining exposure cannot explain the deficit because exposure would favour foundation models. Private sharing still cannot be excluded, so proven decontamination must not be claimed.

Alternative heads on saved embeddings did not reverse either deficit. Best post hoc rows must not replace the frozen headline.

## Frontier choice

Population representation transfer scored 28 of 30 and should advance first.

CB024 R1 tested new donors while other donors from each population group remained in head training. The open question is whether the foundation model gap widens when the whole population group is absent from head training.

The smallest next study uses Singapore donors only. Chinese donors number 9. Indian donors number 8. Malay donors number 5. Saved embeddings and selected counts avoid new foundation inference and download.

The design needs a size matched represented donor control, frozen seeds, donor bootstrap intervals, Holm correction, label permutation control and batch confounding gate. It is a same cell secondary analysis after headline results were seen, so it cannot be called confirmatory.

Perturbation failure warning scored 20 of 30 and should park. Existing work already covers simple baseline failure and error ranking.

Stochastic inference label flips scored 21 of 30 and should become an audit gate. Existing truncation and stability work overlaps, and a seed grid would spend heavy model hours.

## Boundaries and next step

No new major experiment ran in this review. No new model extraction ran. Spend was zero. Nothing was pushed or published. CB020 FAIL stayed unchanged.

Next recommendation is preregister the Singapore population group holdout design before execution. Full cohort extraction stays blocked.
