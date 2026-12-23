# CB-005 analysis report

## Question
How is Geneformer embedding variation partitioned among cell label, cohort context and donor within cohort, and does class-level context shift predict cross-cohort transfer failure?

## Method
CB-004 pilot embeddings restricted to 7 shared classes (n=4482; Megakaryocytes and Platelet excluded as non-identical labels). Multivariate linear-model variance accounting on 256-dim embeddings: marginal, sequential (label then cohort then donor-within-cohort) and unique (factor-last) shares of total sum of squares. Class centroid cross-cohort cosine and shift norm. Transfer heads both directions (Geneformer linear head and top-2000-gene logistic on shared Ensembl genes), per-class recall, correlation of centroid shift with transfer recall across 7 classes (descriptive only).

## Results
Sequential shares: label 0.395, cohort after label 0.261, donor within cohort after both 0.007, residual 0.337. Unique label share 0.395 and unique donor-within-cohort 0.007; unique cohort given donor is identically zero because donor dummies span cohort, so cohort is read from the sequential share before donor enters. Marginal cohort share 0.261 versus marginal label 0.395.

Transfer Kang to Wilk: Geneformer acc 0.8061 macro F1 0.8097; logistic acc 0.8586 macro F1 0.8590. Transfer Wilk to Kang: Geneformer acc 0.6744 macro F1 0.6416; logistic acc 0.6757 macro F1 0.6441.

Centroid shift versus transfer recall correlation: Kang to Wilk r=-0.775, Wilk to Kang r=-0.625 (7 classes; hypothesis-generating only). Median counts Kang 1230 versus Wilk 1666; PC-depth correlations in metrics.json.

## Interpretation and non-identifiability
Cohort is a bundle: 10x pooled lupus PBMCs with author labels versus Seq-Well separately prepared healthy PBMCs with harmonized labels, different depth and chemistry. With two cohorts these components cannot be separated; any claim that chemistry alone or disease alone explains the cohort share would be unsupported. What is identified: label dominates or not relative to context, donor-within-cohort contribution after label and cohort, and whether frozen representations transfer better than count logistic regression in both directions.

## Limitations
Pilot cap sampling; linear variance accounting on correlated embedding dims; 7-class correlations are unstable; pretraining overlap possible; labels annotation-derived.

## Next
CB-006 isolates one context component experimentally: IFN-beta stimulation within the same Kang donors, chemistry and label provenance, which is identifiable.
