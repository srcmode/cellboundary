# CB018 CB015 corrected B-map sensitivity

## Status
Post hoc exploratory sensitivity. Not confirmatory and not a replication.
Preregistered before CB018 selection or performance inspection at
docs/preregistrations/cb018_cb015_corrected_b_sensitivity.md, SHA256
f7a9443b4e7638155052f6a5b0ce9dca1fb9f64d132da7d5e6a70617d6e912b4. CB015 artifacts were preserved read-only.

## Design
Same 20 CB015 donors, same 8 classes, same eligibility. Complete B map
adds memory_B_IGHMhi and memory_B_IGHMlo to B cells, the two author
labels CB015 omitted. Non-B cells are exactly the CB015 selected non-B
cells, holding them fixed to isolate the B-map correction. B cells are a
deterministic cap-20-per-donor draw from the complete B pool with the
unchanged sample_cells function, seed 20261221. Selected cells
2929, retained from CB015 2613,
new B cells 316. B author-label counts in the
selected B stratum: {"B_unknown": 17, "atypical_B": 27, "memory_B_IGHMhi": 50, "memory_B_IGHMlo": 126, "memory_B_unknown": 19, "naive_B": 161}. Identical
cells and leave-one-donor-out folds for scGPT, Geneformer, and logistic.
Full probabilities saved. Retained embeddings were reused only where
cell identity and scGPT preprocessing row index are identical to CB015;
new B cells received fresh checkpointed CPU inference for both models.

## Results
scGPT accuracy 0.9406, balanced accuracy 0.9441, macro F1 0.9442, log loss 0.1880, Brier 0.0922, ECE 0.0239, error AUROC 0.9001.

Geneformer accuracy 0.9266, balanced accuracy 0.9306, macro F1 0.9312, log loss 0.2118, Brier 0.1106, ECE 0.0299, error AUROC 0.9023.

Logistic accuracy 0.9737, balanced accuracy 0.9747, macro F1 0.9750, log loss 0.0812, Brier 0.0411, ECE 0.0083, error AUROC 0.9459.

Paired scGPT minus logistic accuracy difference
-0.0331
with donor bootstrap 95 percent interval
-0.0427 to
-0.0235.
Decision material_disadvantage.

Paired Geneformer minus logistic accuracy difference
-0.0471
with donor bootstrap 95 percent interval
-0.0544 to
-0.0397.
Decision material_disadvantage.

Descriptive change versus CB015 headline, CB018 minus CB015: scGPT
accuracy +0.0009, balanced accuracy
+0.0006, macro F1
+0.0004; Geneformer accuracy
+0.0018, balanced accuracy
+0.0009, macro F1
+0.0010; logistic accuracy
+0.0003, balanced accuracy
+0.0003, macro F1
+0.0002. Per B author-label recall is in
metrics.json under b_author_label_recall.

## Interpretation and limitations
This sensitivity isolates the B-map correction only under a hold-fixed
non-B design with a fresh B draw, so B resampling noise remains and no
confirmatory or universal generalization claim follows. It is not a full
redraw replication of CB015, whose single-generator sampler would shift
every stratum when the B pool grows. Author annotations remain label
provenance, country and batch confounding remain, one checkpoint per
model with frozen embeddings and linear heads was tested, and official
preprocessing equivalence is not claimed. Full-cohort extraction remains
NO GO and claims remain bounded to this protocol.
