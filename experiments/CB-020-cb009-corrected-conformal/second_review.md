# CB-020 independent second review

Verdict FAIL preserved. The corrected conformal claim is supported within the preregistered pilot design. The disclosure explains the failed reproduction check but does not change the summary.

## Scope and method

I read only docs/preregistrations/cb020_cb009_corrected_conformal.md and the artifacts in experiments/CB-020-cb009-corrected-conformal/. I recomputed every quantity below from the saved probabilities with my own script at build/second review_cb020.py. I did not edit any old artifact and I made no commit.

## Recomputed coverage and set size

Kang Geneformer marginal coverage was 0.9046 with mean set size 1.1944 on 2567 cells. Kang logistic marginal coverage was 0.8995 with mean set size 1.0245. Wilk Geneformer marginal coverage was 0.9033 with mean set size 1.0629 on 2100 cells. Wilk logistic marginal coverage was 0.8995 with mean set size 1.0062. Every marginal value sits within 0.0046 of the 0.90 nominal level.

Mondrian coverage was 0.8995 for Kang Geneformer and 0.9034 for Kang logistic and 0.9052 for Wilk Geneformer and 0.9024 for Wilk logistic. Mondrian mean set sizes were 1.5255 and 1.0904 and 1.1119 and 1.1952 in the same order.

Corrected sets were smaller than the historical sets in all four cohort and method pairs for both marginal and Mondrian rules. I also applied the old one rank conservative rule to the saved CB-020 probabilities. Corrected sets were subsets of those old rule sets in every pair and mean set size fell in every pair. That comparison holds the probabilities fixed so it isolates the rank correction even for Geneformer.

## Exactness of the saved arithmetic

Probability rows summed to one within 4.44e-16. Temperature scaled probabilities recomputed exactly from raw probabilities and the saved temperatures using a log clip at 1e-15. Every marginal and Mondrian quantile recomputed exactly from the saved inner validation probabilities and labels using the kth order statistic with k equal to the ceiling of (n + 1) times 0.90. Prediction sets and covered flags and coverage and set sizes and singleton rates and empty rates and per class Mondrian coverage all matched metrics.json with zero error. Raw accuracy and raw and scaled ECE also matched with zero error under ten equal width confidence bins.

## Hashes

All 15 files listed in sha256sums.txt matched their recorded hashes. The only unlisted file before this second review was sha256sums.txt itself. The preregistration hash recomputed as 4fab124fc9bd31c49bae5c22c04f0b7bbd7ddf2e0c1645d4bd75883a9dd76cfb and matched both manifests. Recorded hashes for the historical metrics and the pilot embeddings and the fixed script were internally consistent across the manifests and matched the values fixed in the preregistration. Historical artifacts and input embeddings and executed code were outside my permitted reading scope so I did not hash those files directly. The cell manifest held 4667 rows and its donor and label counts matched the saved arrays in both cohorts. The predictions file held 9334 rows which is two methods times 4667 cells.

## Donor leakage design

I found no donor leakage violation. The outer donor was absent from the outer training donors and from every inner fold and from the saved inner validation donor arrays. Each inner donor was absent from its own inner training donors. Each inner fold partitioned the outer training donors exactly. Inner validation donor counts matched the pilot counts for the training donors. Test counts matched the saved donor arrays. Mondrian calibration counts ranged from 36 to 350 so the fallback below 20 scores never triggered.

One design limit remains. Temperature fitting and conformal calibration use the same inner validation cells. The outer donor stays untouched until evaluation so the held out coverage estimate is honest. Strict exchangeability of the calibration scores is still not established by this design.

## Unchanged parts and the float64 disclosure

The preregistered tolerance for unchanged parts was 1e-6. Logistic raw accuracy and raw ECE and scaled ECE and temperatures reproduced the historical values with difference exactly zero in both cohorts. Geneformer raw accuracy was 0.00039 below historical in Kang and 0.00238 below historical in Wilk. The largest unchanged part difference was 0.01274 for a Kang Geneformer temperature. The check therefore fails as recorded.

The float64 disclosure in audit_revision.md is consistent with the saved numbers. A change confined to the embedding head path would move Geneformer only and leave logistic exact and leave cells and folds unchanged. That is the pattern in the artifacts. I could not verify the code claim directly because the executed code was outside my permitted reading scope.

The disclosure does not change the summary. The preregistration wrongly described the other fixed code changes as validation only with no intended numeric effect. A later correction of that description explains the failure but cannot convert a failed preregistered check into a pass. The FAIL record in audit.md and audit.json stays as the summary.

Attribution needs care. Historical against corrected differences for logistic isolate the rank correction because the logistic probabilities reproduced exactly. Historical against corrected differences for Geneformer mix the rank correction with the head refit shift and must not be credited to the rank correction alone. The corrected CB-020 coverage values themselves remain valid for the saved CB-020 probabilities under the corrected rank rule and my recomputation confirms them exactly.

## Limitations

Coverage is for cap sampled pilot cells and not for the source cohorts. Only one alpha level was tested. Pooled coverage near nominal hides wide donor level variation. Per donor marginal coverage ranged from 0.7927 to 0.9307 for Kang Geneformer and from 0.8049 to 0.9247 for Kang logistic and from 0.8736 to 0.9416 for Wilk Geneformer and from 0.8687 to 0.9183 for Wilk logistic. Kang donor 1039 was covered at about 0.79 by Geneformer and about 0.80 by logistic so donor shift is real even though pooled coverage looks nominal. Cells from one donor are not independent so a naive binomial standard error of about 0.006 understates the uncertainty. Inner validation heads train on fewer donors than the outer head which makes calibration scores slightly pessimistic. Near nominal pooled coverage here does not prove donor exchangeability in general and does not rehabilitate the historical CB-009 coverage numbers.

sha256sums.txt predates this second review and does not list second review.md or second review.json because old artifacts were not edited.
