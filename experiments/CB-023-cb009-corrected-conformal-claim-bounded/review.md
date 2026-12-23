# CB023 independent review

Verdict PASS.

Only the named preregistration and the CB023 experiment folder were read. An independent script rebuilt scaled probabilities from raw probabilities and saved temperatures. It rebuilt marginal and Mondrian quantiles from inner validation probabilities with the preregistered kth smallest score rule. It rebuilt prediction sets and all reported conformal summaries.

## Recomputed results

Kang Geneformer marginal coverage 0.9045578496 with 2322 covered cells from 2567. Mean set size 1.1943903389. Singleton rate 0.8075574601. Empty rate 0.0000000000.
Kang Geneformer Mondrian coverage 0.8994935723 with 2309 covered cells from 2567. Mean set size 1.5255161667. Singleton rate 0.5395403194. Empty rate 0.0007791196.
Kang Geneformer per class Mondrian coverage follows. B cells 0.9029649596 from 371 cells. CD14+ Monocytes 0.9025000000 from 400 cells. CD4 T cells 0.8875000000 from 400 cells. CD8 T cells 0.9046242775 from 346 cells. Dendritic cells 0.9211822660 from 203 cells. FCGR3A+ Monocytes 0.8879781421 from 366 cells. Megakaryocytes 0.8934426230 from 122 cells. NK cells 0.9025069638 from 359 cells.

Kang logistic marginal coverage 0.8994935723 with 2309 covered cells from 2567. Mean set size 1.0245422672. Singleton rate 0.9505259057. Empty rate 0.0124659135.
Kang logistic Mondrian coverage 0.9033891702 with 2319 covered cells from 2567. Mean set size 1.0903778730. Singleton rate 0.8979353331. Empty rate 0.0074016362.
Kang logistic per class Mondrian coverage follows. B cells 0.9272237197 from 371 cells. CD14+ Monocytes 0.9000000000 from 400 cells. CD4 T cells 0.9075000000 from 400 cells. CD8 T cells 0.8988439306 from 346 cells. Dendritic cells 0.8817733990 from 203 cells. FCGR3A+ Monocytes 0.8989071038 from 366 cells. Megakaryocytes 0.9262295082 from 122 cells. NK cells 0.8913649025 from 359 cells.

Wilk Geneformer marginal coverage 0.9033333333 with 1897 covered cells from 2100. Mean set size 1.0628571429. Singleton rate 0.9328571429. Empty rate 0.0023809524.
Wilk Geneformer Mondrian coverage 0.9052380952 with 1901 covered cells from 2100. Mean set size 1.1119047619. Singleton rate 0.8533333333. Empty rate 0.0204761905.
Wilk Geneformer per class Mondrian coverage follows. B cells 0.9133333333 from 300 cells. CD14+ Monocytes 0.9033333333 from 300 cells. CD4 T cells 0.8966666667 from 300 cells. CD8 T cells 0.9133333333 from 300 cells. Dendritic cells 0.9033457249 from 269 cells. FCGR3A+ Monocytes 0.9141791045 from 268 cells. NK cells 0.8933333333 from 300 cells. Platelet 0.9047619048 from 63 cells.

Wilk logistic marginal coverage 0.8995238095 with 1889 covered cells from 2100. Mean set size 1.0061904762. Singleton rate 0.9804761905. Empty rate 0.0066666667.
Wilk logistic Mondrian coverage 0.9023809524 with 1895 covered cells from 2100. Mean set size 1.1952380952. Singleton rate 0.7985714286. Empty rate 0.0157142857.
Wilk logistic per class Mondrian coverage follows. B cells 0.9266666667 from 300 cells. CD14+ Monocytes 0.9033333333 from 300 cells. CD4 T cells 0.8933333333 from 300 cells. CD8 T cells 0.8800000000 from 300 cells. Dendritic cells 0.9070631970 from 269 cells. FCGR3A+ Monocytes 0.9253731343 from 268 cells. NK cells 0.8900000000 from 300 cells. Platelet 0.8730158730 from 63 cells.

## Numeric checks

Scaled probabilities matched saved values exactly. Marginal quantiles matched exactly. Mondrian quantiles matched exactly. Coverage matched exactly. Mean set size matched exactly. Stored singleton and empty rates matched exactly. Per class Mondrian coverage matched exactly. The largest probability row sum error was 0.0000000000000004440892098500626. Prediction set cells had no mismatches. Covered flags had no mismatches. The prediction csv had 9334 rows and no mismatches against the saved probability arrays.

Exact agreement required clipping raw probabilities at 0.000000000000001 before taking logs and dividing by temperature. That clip is not stated in the artifacts inside the audit scope. Unclipped power scaling differed from saved scaled probabilities by at most 0.00003254368902017024 and from saved marginal quantiles by at most 0.00000013569733670060202. Prediction sets and coverage and mean set size were unchanged under that sensitivity check.

## Donor separation

No donor leakage was found. Each outer donor was absent from its training donors and from its inner validation probabilities. Each inner donor was absent from its own training fold. Inner donors partitioned the training donors for every outer fold. Fold counts matched the saved donor assignments. The cell manifest had 4667 rows and matched the saved donors and labels. The smallest Mondrian calibration count was 36 so the fallback below 20 scores never applied.

## Historical rules and hashes

Recorded logistic unchanged differences were all zero. The largest recorded Geneformer unchanged difference was 0.012739591368053471 for Kang temperatures and stayed below the preregistered bound of 0.02. Corrected coverage and corrected mean set size were not above historical values for any cohort or method or conformal variant. One corrected coverage value equalled its historical value and the rest were below historical values.

The preregistration hash recomputed from docs/preregistrations/cb023_cb009_corrected_conformal_claim_bounded.md matched the recorded hash. Every file listed in sha256sums.txt inside experiments/CB-023-cb009-corrected-conformal-claim-bounded matched its recorded hash. Historical hash records inside the CB023 folder agreed with each other. Historical CB009 files were outside the read scope so byte identity could not be checked directly in this audit.

## Claim wording

The report limits coverage to the pilot distribution and one alpha level. It states that pooled coverage near the nominal level does not prove donor exchangeability. It warns that weak donors can hide inside pooled coverage. It keeps the historical flaw and the CB020 FAIL verdict visible. It discloses the Geneformer float64 head path before the results and does not credit the Geneformer historical difference to rank correction alone. The wording stays inside the preregistered claim boundary.

Mondrian singleton and empty rates are not stored in metrics.json. They were recomputed here from saved probabilities and quantiles and are recorded in review.json.

## Conclusion

PASS. The corrected conformal numbers recompute exactly under the inferred scaling operation. Donor separation is clean. The recorded historical comparison satisfies the preregistered bounds. The claim wording is properly bounded.
