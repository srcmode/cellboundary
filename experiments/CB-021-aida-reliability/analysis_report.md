# CB021 AIDA reliability analysis of CB018 artifacts

## Status
Post hoc exploratory. Not confirmatory and not a replication. CB018
headline performance was inspected before this design was frozen.
Preregistration docs/preregistrations/cb021_aida_reliability.md,
SHA256 c1921b890f8516eb29521afa9feddce553f1a21c2861488595007d26e0b64ca7, frozen before any CB021 quantity was computed.
No new foundation-model inference, no download, no new selection.
Outer probabilities are the saved CB018 leave-one-donor-out
probabilities for 2929 cells, 20 donors, 8 classes. Inner probabilities
come from linear heads refit on saved frozen embeddings and saved
counts, trained excluding both the outer and the inner donor, so
temperature and conformal calibration never see the outer donor.

## Calibration, conformal, selective results
scgpt: accuracy 0.9406, ECE raw 0.0239 scaled 0.0150, log loss raw 0.1880 scaled 0.1664, median T 1.591 (range 1.548 to 1.609), conformal90 coverage 0.9010 mean set size 0.934 singleton 0.9338, conformal95 coverage 0.9519 mean set size 1.027, Mondrian90 coverage 0.9027 mean set size 0.972, selective accuracy raw confidence at 50/80/90/95 percent coverage 0.9993/0.9825/0.9735/0.9580.
geneformer: accuracy 0.9266, ECE raw 0.0299 scaled 0.0102, log loss raw 0.2118 scaled 0.1893, median T 1.555 (range 1.512 to 1.582), conformal90 coverage 0.9003 mean set size 0.949 singleton 0.9488, conformal95 coverage 0.9525 mean set size 1.055, Mondrian90 coverage 0.9037 mean set size 1.005, selective accuracy raw confidence at 50/80/90/95 percent coverage 0.9980/0.9782/0.9617/0.9483.
logistic: accuracy 0.9737, ECE raw 0.0083 scaled 0.0025, log loss raw 0.0812 scaled 0.0784, median T 1.251 (range 1.139 to 1.321), conformal90 coverage 0.9041 mean set size 0.908 singleton 0.9082, conformal95 coverage 0.9515 mean set size 0.966, Mondrian90 coverage 0.9027 mean set size 0.911, selective accuracy raw confidence at 50/80/90/95 percent coverage 0.9993/0.9974/0.9954/0.9892.

Conformal quantiles use the finite-sample corrected order statistic
k = ceil((n + 1) * (1 - alpha)). Donor shift breaks exchangeability
between inner calibration donors and the outer donor, so coverage is
descriptive transfer evidence, not a guarantee. Full per-donor
temperatures and quantiles, set-size distributions, risk-coverage
curves, AURC, and donor bootstrap intervals are in metrics.json and
risk_coverage_curves.csv.gz.

## Failure geometry error detection
scgpt: errors 174/2929, confidence error AUROC 0.9001, geometry-only meta AUROC 0.8837, geometry-plus-confidence meta AUROC 0.9053, difference versus confidence +0.0053 with donor bootstrap 95 percent interval -0.0089 to +0.0229. Per-feature AUROCs are in metrics.json.
geneformer: errors 215/2929, confidence error AUROC 0.9023, geometry-only meta AUROC 0.8644, geometry-plus-confidence meta AUROC 0.9040, difference versus confidence +0.0017 with donor bootstrap 95 percent interval -0.0163 to +0.0158. Per-feature AUROCs are in metrics.json.

Geometry features follow CB-008 with k = 15, reference excluding the
cell donor, predicted label only. Meta-classifiers are strictly donor
held out, with training features recomputed excluding both the
training cell donor and the meta test donor.

## Per country breakdown
scgpt JP: n 741, donors 5, accuracy 0.9312, ECE raw 0.0280 scaled 0.0174, conformal90 coverage 0.8853 mean set size 0.916.
scgpt KR: n 754, donors 5, accuracy 0.9562, ECE raw 0.0186 scaled 0.0192, conformal90 coverage 0.9324 mean set size 0.964.
scgpt SG: n 846, donors 6, accuracy 0.9232, ECE raw 0.0366 scaled 0.0223, conformal90 coverage 0.8712 mean set size 0.914.
scgpt TH: n 588, donors 4, accuracy 0.9575, ECE raw 0.0122 scaled 0.0245, conformal90 coverage 0.9235 mean set size 0.946.
geneformer JP: n 741, donors 5, accuracy 0.9190, ECE raw 0.0391 scaled 0.0139, conformal90 coverage 0.8907 mean set size 0.941.
geneformer KR: n 754, donors 5, accuracy 0.9403, ECE raw 0.0212 scaled 0.0124, conformal90 coverage 0.9164 mean set size 0.955.
geneformer SG: n 846, donors 6, accuracy 0.9113, ECE raw 0.0465 scaled 0.0294, conformal90 coverage 0.8901 mean set size 0.950.
geneformer TH: n 588, donors 4, accuracy 0.9405, ECE raw 0.0256 scaled 0.0115, conformal90 coverage 0.9065 mean set size 0.949.
logistic JP: n 741, donors 5, accuracy 0.9771, ECE raw 0.0056 scaled 0.0106, conformal90 coverage 0.8907 mean set size 0.893.
logistic KR: n 754, donors 5, accuracy 0.9775, ECE raw 0.0083 scaled 0.0037, conformal90 coverage 0.9218 mean set size 0.930.
logistic SG: n 846, donors 6, accuracy 0.9634, ECE raw 0.0185 scaled 0.0097, conformal90 coverage 0.8983 mean set size 0.902.
logistic TH: n 588, donors 4, accuracy 0.9796, ECE raw 0.0076 scaled 0.0103, conformal90 coverage 0.9065 mean set size 0.908.

Country is confounded with donor, site, and population group, so no
country effect is attributed causally. Per donor, per broad label, and
per author label breakdowns are in breakdown_by_donor.csv,
breakdown_by_broad_label.csv, and breakdown_by_author_label.csv, and
in metrics.json. Small strata are descriptive only.

## Interpretation and limitations
See limitations.md. Nothing here upgrades CB015 or CB018, establishes
clinical validity, or supports a coverage guarantee under donor shift.
Full-cohort extraction remains NO GO and publication remains local
within the bounded protocol scope.
