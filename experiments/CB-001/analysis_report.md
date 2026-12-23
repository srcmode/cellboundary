# CB-001 analysis report

## Question
Can predictive uncertainty identify where a strong classical PBMC annotation model fails, and how does failure change under reduced sequencing depth and smaller gene panels?

## Data and labels
Real 10x Genomics PBMC3k filtered counts were matched by barcode to Louvain labels in the CELLxGENE example file. Matched cells: 2638. Labels are cluster-derived silver-standard annotations, not independent ground truth. This is one donor.

## Execution
Five-fold stratified cross-validation, repeated 3 times for split stability. Gene selection and model fitting occurred inside training folds. Primary metrics are repeat-0 out-of-fold predictions. CPU only.

## Results
Logistic regression accuracy 0.9458, balanced accuracy 0.8944, macro F1 0.9128, log loss 0.2347, Brier 0.0932, ECE 0.0376. Confidence error-detection AUROC 0.8644; entropy AUROC 0.8645. Selective accuracy at 80% coverage 0.9848 and at 50% coverage 0.9909.

Centroid baseline accuracy 0.9359, macro F1 0.9084, ECE 0.6961.

Downsampling and panel results are in metrics.json. Per-class and depth-stratified failures are in per_class.csv and metrics.json.

## Failure structure
Repeat accuracy ranged 0.9401-0.9458 and macro F1 0.9041-0.9128. Bootstrap OOF 95% intervals were accuracy 0.9378-0.9538, macro F1 0.8854-0.9332, error-detection AUROC 0.8336-0.8957 and ECE 0.0305-0.0456. These intervals treat cells as resampling units and therefore do not capture donor variation.

Errors concentrated at known annotation boundaries. CD8 T-cell recall was 0.8354, with 45 of 316 CD8 cells predicted as CD4; 35 of 1144 CD4 cells were predicted as CD8. Dendritic-cell recall was 0.7297 (27/37), with 8 predicted as CD14+ monocytes. Megakaryocyte recall was 0.8000 but based on only 15 cells and mean confidence remained 0.9895, showing that rare-class errors can be confident. B-cell and CD14+ monocyte recall exceeded 0.97.

Technical downsampling reduced accuracy from 0.9458 at full counts to 0.9352 at 50% and 0.8992 at 25%; ECE rose from 0.0376 to 0.0422 and 0.0659. Error-detection AUROC remained 0.8467-0.8644. Reducing the panel from 2000 to 500 genes reduced accuracy to 0.9344; 100 genes reduced it to 0.9166.

Depth was not monotonic. Accuracy by raw-count quartile was 0.9393, 0.9560, 0.9697 and 0.9183. The highest-depth quartile contains disproportionate rare/high-count populations such as dendritic and FCGR3A+ monocytes, so depth alone does not explain failure and must not be interpreted causally.

## Interpretation
This experiment measures reproducibility of a cluster-derived annotation under held-out cells and technical stress. It does not establish biological mechanism, clinical validity, cross-donor transfer, or foundation-model superiority. Uncertainty is useful only to the extent shown by error-detection and selective-accuracy metrics.

## Limitations
One healthy donor; silver-standard labels derived from expression clustering; possible optimism from label circularity; no external cohort; binomial downsampling is a technical stress test; bootstrap over cells understates donor-level uncertainty.

## Next experiment
Repeat the identical protocol on an independent labelled PBMC cohort with donor-held-out evaluation, then compare a CPU-feasible Geneformer V1-10M embedding or scGPT blood checkpoint against this baseline under the same splits and uncertainty metrics.
