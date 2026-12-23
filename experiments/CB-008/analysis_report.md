# CB-008 analysis report

## Question
Is annotation failure geometrically structured in Geneformer embedding space, and do geometric features identify errors beyond softmax confidence under donor shift?

## Method
CB-004 pilot cells and LODO errors in both cohorts. Per fold, reference sets exclude the test donor: kNN (k=15) predicted-label purity and mean cosine among training-donor cells, predicted-class-versus-best-other centroid cosine margin. Test-cell true labels are never used in features, so the detector is deployable, embedding norm, cosine to training-donor centroid. Error-detection AUROC per feature, plus donor-held-out logistic meta-classifiers (geometry only; geometry plus confidence) versus confidence alone. Class intrinsic dimensionality via PCA participation ratio.

## Results
Kang: confidence AUROC 0.7830, geometry only 0.8468, combined 0.8555. Wilk: confidence 0.8609, geometry only 0.8828, combined 0.8988. Per-feature AUROCs and purity-decile error rates in metrics.json; error should concentrate in low-purity deciles if failure is geometric.

## Interpretation
Geometry that adds error detection beyond confidence in both cohorts is a deployable reliability signal: cells in label-mixed neighbourhoods or closer to a rival centroid can be abstained on even when softmax is confident. Failure to add beyond confidence means confidence already encodes the geometry. Either result is reported as found.

## Limitations
Errors are defined against annotation-derived labels; geometry features use predicted label only; reference neighbour and centroid labels come from training donors. Pilot cap sampling. Meta-classifier is linear.

## Next
Abstention policy evaluation at fixed coverage using predicted-label geometry, and replication on stim arm errors from CB-006.
