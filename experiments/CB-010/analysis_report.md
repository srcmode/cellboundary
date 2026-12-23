# CB010 analysis report

## Question
Do frozen scGPT blood embeddings beat logistic regression and Geneformer when all methods use identical pilot cells and leave one donor out folds?

## Model execution
Real CPU inference used perturblab scgpt blood revision f750d986 with checkpoint hashes in model_manifest.json. The encoder has 12 layers 8 heads embedding width 512 and vocabulary 36574. Duplicate gene symbols were summed. Vocabulary genes were total count normalized to 10000 and log transformed. Expression was binned per cell into 51 quantile bins. A CLS token was prepended and its L2 normalized final embedding was used. Gene sampling above 1199 detected vocabulary genes and bin tie spreading used seeded deterministic generators. Pilot cap was 50 cells per donor label stratum with seed 20261220. Kang used 2567 of 12315 cells. Wilk used 2100 of 14974 cells. Pilot barcodes were verified identical to CB004.

## Results
Kang scGPT accuracy 0.8617, balanced accuracy 0.8559, macro F1 0.8548, log loss 0.5895, ECE 0.0747, error AUROC 0.8201. Kang logistic same cells accuracy 0.8901, balanced accuracy 0.8670, macro F1 0.8723, log loss 0.3827, ECE 0.0597, error AUROC 0.8636. Kang Geneformer CB004 accuracy 0.8337 and ECE 0.1014. Paired scGPT minus logistic accuracy difference was -0.0284 with donor bootstrap 95 percent interval -0.0373 to -0.0208. Paired scGPT minus Geneformer accuracy difference was +0.0280.

Wilk scGPT accuracy 0.9243, balanced accuracy 0.9219, macro F1 0.9266, log loss 0.2598, ECE 0.0402, error AUROC 0.8998. Wilk logistic same cells accuracy 0.8962, balanced accuracy 0.8613, macro F1 0.8699, log loss 0.3968, ECE 0.0661, error AUROC 0.8883. Wilk Geneformer CB004 accuracy 0.8752 and ECE 0.0749. Paired scGPT minus logistic accuracy difference was +0.0281 with donor bootstrap 95 percent interval +0.0162 to +0.0400. Paired scGPT minus Geneformer accuracy difference was +0.0490.

## Interpretation
The paired same cell contrast is the interpretable result. Pilot sampling changes class balance so pilot accuracy is not comparable with full cohort accuracy. A gain would show frozen representation transfer under donor held out head training. It would not prove decontaminated generalization because scGPT blood pretraining may overlap these PBMC cohorts.

## Limitations
One checkpoint one pooling method and one linear head were tested. No fine tuning was performed. Labels remain annotation derived. Kang and Wilk differ in disease chemistry depth donor capture and label provenance. Deterministic seeded tie spreading and gene sampling differ from stochastic official inference. Runtime was 4496 seconds on CPU. Wilk had heavier sequence truncation with 614 of 2100 cells sampled down to 1199 detected vocabulary genes against 47 of 2567 Kang cells. Median detected vocabulary genes were 980.5 in Wilk and 498 in Kang. The encoder is a verified checkpoint compatible CPU reimplementation and was not compared against official package output on identical cells.

## Independent review
A second read only audit recomputed headline metrics paired contrasts calibration and error detection from saved predictions. Values matched metrics.json exactly apart from float noise below 1e minus 16. Barcode donor and label order matched CB004. Retraining the scGPT head from saved embeddings reproduced all 4667 predictions. Retraining logistic from raw counts also reproduced all saved logistic predictions. No donor leakage was found in scaler head centroid or gene selection. The probability sum warning came from float32 probability rounding with row sum deviation below 1.8e minus 7 and negligible metric impact. Saved scGPT confidence saturated at exactly 1.0 for 40 Kang cells including 5 errors and 251 Wilk cells with no errors. Audit verdict was pass with limitations.

## Next experiment
Pretraining overlap audit found Wilk inclusion likely but unverified and Kang exclusion probable but unverified. Complete metadata provenance reconstruction before full cohort embedding extraction or broader reliability claims. See docs/cb010_pretraining_overlap.md.
