# CB-006 analysis report

## Question
When the same donors' PBMCs are counterfactually perturbed with IFN-beta, does a control-trained annotator remain reliable, and is the Geneformer embedding shift a consistent, pathway-tracking direction rather than unstructured failure?

## Design
Kang et al. 2018 GSE96583 batch 2: 8 lupus donors pooled, control GSM2560248 versus 6h IFN-beta GSM2560249, demuxlet donor identity, author labels, singlets only. Pilot cap 50 per donor-label in each arm (ctrl n=2567, stim n=2613), seeded identically to CB-004. New Geneformer V1-10M inference on stim cells. ISG pathway score from log-normalized counts over 20 canonical interferon-stimulated genes found in the deposited panel.

## Published-evidence check
Median ISG score ctrl 0.135 versus stim 1.876, confirming the perturbation registered in counts as Kang et al. reported. If this check had failed, embedding-shift interpretation would be void.

## Results
Control-trained, tested on stim: Geneformer acc 0.7792 macro F1 0.7406 ECE 0.1336 error AUROC 0.7900; logistic acc 0.8454 macro F1 0.8321 ECE 0.0849 error AUROC 0.8557. Donor-held-out counterfactual (train ctrl other donors, test stim held donor): Geneformer acc 0.7719 macro F1 0.7290; logistic acc 0.8416 macro F1 0.8276.

Shift geometry: donor mean shift vectors pairwise cosine mean 0.984 (min 0.966); donor-label shift cosine to global shift median 0.942. Shift norm versus ISG delta across donor-label strata: Pearson r=0.819, Spearman 0.894. Cell-level shift projection versus ISG score in stim cells r=0.825.

## Interpretation
A consistent cross-donor shift direction that tracks ISG induction is mechanistic structure, not random degradation: the representation moves cells along an interferon axis. Annotator reliability under perturbation is then a question of whether class boundaries are orthogonal enough to that axis, per class in metrics.json. This is computational evidence consistent with published IFN biology, not experimental validation of a new mechanism.

## Limitations
Author labels in stim arm were annotated with knowledge of condition in the original study; label provenance is shared, which aids comparability but caps independence. Pilot cap sampling. One perturbation, one dose, one timepoint; temporal deterioration is not identified here. Pretraining overlap possible.

## Next
CB-007 tests whether deleting canonical marker genes moves embeddings along class axes specifically. CB-008 maps failure geometry.
