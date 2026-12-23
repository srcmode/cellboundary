# CB016 clean rerun of CB-003: analysis report

## Question
Does a clean rerun of the frozen CB-003 design from the same on disk Wilk
data reproduce the historical headline LODO pooled accuracy 0.9147?
Preregistration: docs/preregistrations/cb016_cb003_clean_rerun.md
(SHA256 a631ef7827a459625e5a70cc394a228f51390365e5b354e2c359d4dab6faf1b4), registered before execution. Historical CB-003
artifacts were not modified.

## Verdict
exact_reproduction. CB016 LODO pooled accuracy 0.9147188460 against
historical 0.9147188460, absolute difference 0.000e+00. Correct
cells 13697 of 14974 against historical
13697 of 14974. Barcode, label and
donor order identical: True. Maximum absolute per cell
probability difference 1.1102230246251565e-16, mean
7.595082887341483e-18, prediction agreement
1.0. Full comparison in
reproduction_comparison.json.

## Results
LODO pooled accuracy 0.9147, balanced accuracy
0.8673, macro F1 0.8749, log loss
0.5195, Brier 0.1488, ECE 0.0660. Confidence
error detection AUROC 0.8751, AUPRC
0.3686. Selective accuracy at 80
percent coverage 0.9705, at 50
percent 0.9911. Donor level
accuracy mean 0.9126 (SD 0.0296,
range 0.8601 to 0.9413). Random
5 fold accuracy 0.9199. Transfer accuracy CB001 to Wilk
0.8295, Kang to Wilk 0.8795, Wilk to CB001
0.8212, Wilk to Kang 0.7678 on 7 shared
classes. Centroid, downsampling, panel, per donor, per class, depth and
bootstrap results are in metrics.json with full probabilities for every
arm in probabilities_full.npz.

## Interpretation and limitations
This is a reproducibility check of a frozen pipeline on annotation
derived Wilk labels (14974 retained healthy cells, 6 donors, Seq-Well).
Reproduction does not validate the labels, clinical utility, or any
foundation model claim. The harmonized CELLxGENE object label provenance
is incompletely stated, Platelet is very small and distinct from
Megakaryocytes, donor H4 is NK dominated, and cross cohort transfer mixes
chemistry, depth, disease and label provenance. Runtime
474s on CPU.
