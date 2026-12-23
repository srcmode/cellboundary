# CB023 preregistration

Registered 2026-12-22 before CB023 execution. Historical CB009 and CB020
artifacts are read only. CB020 audit verdict FAIL stays preserved. This
fresh rerun exists because CB020 preregistration wrongly said fixed code
changes had no numeric effect outside conformal quantities. Independent
second review found corrected coverage arithmetic exact and found the failed
check pattern consistent with a Geneformer embedding dtype shift to
float64 in the fixed head path.

Question. With correct finite sample conformal rank and disclosed
float64 Geneformer head path do temperature scaling and conformal
prediction fitted only on training donors give near nominal 90 percent
coverage on held out donors on identical pilot cells and folds.

Design is identical to CB020. Real Kang and Wilk pilot cells. Existing
Geneformer embeddings. Logistic baseline. Nested leave one donor out.
Inner donor rotation for temperature and calibration. Outer donor
untouched until evaluation. Alpha 0.10. Score is one minus true class
probability after temperature scaling. Marginal and Mondrian quantiles
use kth smallest calibration score where k is ceiling of n plus one
times 0.90. Mondrian fallback below 20 scores stays.

Resource limits apply. Expected runtime below one hour. No download. No new

Audit rules fixed now. Saved probabilities must recompute scaled values
quantiles sets coverage set sizes singleton rates empty rates and per
class coverage within 1e9 tolerance written in code as 1e-9. Donor folds
must be disjoint. Historical CB009 hashes must stay unchanged. Logistic
unchanged metrics and temperatures must reproduce historical within
1e-6. Geneformer unchanged metrics may differ only through disclosed
float64 head path and largest absolute difference must stay at or below
0.02. Corrected coverage and mean set size must not exceed historical
values in any cohort or method. Failure of any rule gives FAIL and the
result is preserved without tuning or silent rerun.

Claim boundary. Pilot distribution only. One alpha level. Pooled near
nominal coverage does not prove donor exchangeability. Historical CB009
coverage stays flawed. CB020 FAIL stays part of record. Geneformer
historical difference mixes rank correction with head refit shift and
must not be credited to rank correction alone.

CB022 numeric audit passed but document audit failed because generated report overstated donor exchangeability. CB023 fixes report wording before execution. No design metric threshold or data change.
