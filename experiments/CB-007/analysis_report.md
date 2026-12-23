# CB-007 analysis report

## Question
Is Geneformer class structure mechanistically tied to canonical lineage markers, such that deleting a lineage's markers selectively displaces and misclassifies that lineage?

## Method
Real Kang pilot subset (n=1206, 20 per donor-label). Marker sets per lineage from canonical immunology (CD3/CD4/CD8 T, MS4A1/CD79 B, LYZ/S100A/CD14/FCGR3A monocyte, NKG7/GNLY NK, PPBP/PF4 megakaryocyte), mapped through Ensembl IDs to Geneformer tokens; found markers in metrics.json. Each variant deletes those tokens from every cell's rank-value sequence and re-runs real Geneformer inference. Control deletes a matched number of random non-marker tokens per cell. Head trained on full CB-004 pilot; baseline subset accuracy 0.9909 is in-sample for the head, so only paired within-cell deletion contrasts are interpreted.

## Results
All-marker deletion acc 0.8806, mean displacement 0.890. Random matched deletion acc 0.9710, mean displacement 0.595.

Specificity contrasts (target minus non-target recall drop):
- t_cell: target recall drop +0.075, non-target -0.002, specificity +0.077
- b_cell: target recall drop +0.056, non-target +0.022, specificity +0.034
- monocyte: target recall drop +0.100, non-target +0.006, specificity +0.094
- nk: target recall drop +0.220, non-target +0.010, specificity +0.210
- megakaryocyte: target recall drop +0.333, non-target +0.001, specificity +0.332

Per-label displacement and movement away from own-class centroid are in metrics.json.

## Interpretation
Positive specificity means marker deletion hurts the corresponding lineage more than other lineages, evidence that embedding class axes align with known marker biology rather than arbitrary token statistics. Displacement without recall drop means redundancy: remaining transcriptome compensates. Both outcomes are informative and neither is dressed up as mechanism proof; deletion is an in-silico intervention on a model, not a wet-lab perturbation.

## Limitations
Head in-sample baseline; one cohort; marker sets are canonical but incomplete; rank re-encoding after deletion also shifts positions of remaining tokens, which is part of the model's input semantics; random control matched on count, not rank position.

## Next
CB-008 failure geometry; a rank-position-matched random control and Wilk replication are the justified follow-ups if specificity is positive.
