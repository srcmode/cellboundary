# CB-009 analysis report

## Question
Can temperature scaling and conformal prediction, fitted only on training donors, restore calibration and coverage guarantees on a held-out donor?

## Method
Nested leave-one-donor-out on CB-004 pilot cells. Inner donor rotation produces honest validation probabilities for temperature fitting and conformal calibration; the outer donor is untouched until evaluation. Score is 1 minus true-class probability after temperature scaling, nominal 90% coverage, plus Mondrian class-conditional quantiles. Both Geneformer head and logistic baseline.

## Results
Kang Geneformer: ECE 0.1014 to 0.0257 after temperature, log loss 0.8225 to 0.5449, conformal coverage 0.905 mean set size 1.20, Mondrian coverage 0.905 size 1.57. Kang logistic: ECE 0.0597 to 0.0125 after temperature, log loss 0.3827 to 0.3062, conformal coverage 0.900 mean set size 1.03, Mondrian coverage 0.907 size 1.10.
Wilk Geneformer: ECE 0.0749 to 0.0131 after temperature, log loss 0.4625 to 0.3489, conformal coverage 0.904 mean set size 1.07, Mondrian coverage 0.909 size 1.16. Wilk logistic: ECE 0.0661 to 0.0283 after temperature, log loss 0.3968 to 0.2880, conformal coverage 0.900 mean set size 1.01, Mondrian coverage 0.906 size 1.22.

Per-class Mondrian coverage and temperatures per outer donor are in metrics.json. Selective accuracy at 50/80/90% coverage is inside the classification metrics for raw and scaled probabilities.

## Interpretation
Conformal coverage near 0.90 on held-out donors means donor exchangeability holds well enough for marginal guarantees; systematic under-coverage quantifies donor shift breaking exchangeability, and per-class Mondrian gaps show which classes pay for it. Temperature fitted on other donors transferring or not is itself a shift diagnostic.

## Limitations
Pilot cap sampling changes class balance, so coverage is for the pilot distribution. Inner validation heads train on fewer donors than the outer head, making calibration scores slightly pessimistic. One alpha level.

## Next
Conformal under IFN-beta perturbation (calibrate control, test stim) and class-conditional selective abstention using CB-008 geometry.
