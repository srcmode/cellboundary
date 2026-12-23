# Unseen cohort evaluation protocol

Frozen 2026-12-21 before AIDA download, cell sampling, embedding extraction, or performance inspection.

## Scientific question

Do frozen scGPT blood and Geneformer V1-10M representations improve donor held out PBMC annotation over a strong logistic regression baseline on a bounded AIDA Data Freeze v2 pilot with no evidence of public availability before model corpus cutoffs.

## Candidate and independence boundary

Primary candidate is Asian Immune Diversity Atlas Phase 1 Data Freeze v2 open gene cell matrix through CZ CELLxGENE collection ced320a1-29f3-47c1-a735-513c7084d508.

Safe independence claim is no evidence of public availability before scGPT blood CELLxGENE access on 2022-12-26 or Geneformer V1 corpus assembly in 2021. Private pre-release sharing cannot be excluded. Geneformer V2 is excluded from this protocol and needs separate overlap audit.

Exact dataset ID, dataset version ID, asset URL, byte size, timestamps, and checksum must be pinned from primary CELLxGENE curation API before download. Secondary identifiers are not accepted. Asset size is recorded before download.

## Inclusion and exclusion

Use open gene cell matrix only. No FASTQ, genotype, managed access, or restricted country subset.

Exclude six Lonza common controls from primary analysis. Include healthy donors only. Require donor ID, country, sample or library ID, author annotation, cell type ontology fields, primary data flag, and raw integer counts. Abort confirmatory pilot if any required field is absent or ambiguous, raw counts are normalized residuals, controls cannot be excluded, or asset provenance cannot be pinned.

Select 20 healthy donors before performance inspection. Stratify by country and population group where metadata permits. Record sex and age balance where available but do not force balance from incomplete metadata. Donor selection seed is 20261221. Selection algorithm and selected donor IDs are recorded in a dated amendment after metadata inspection and before sampling cells or viewing performance. No donor may be replaced after performance inspection.

## Labels and sampling

Harmonise author annotations to eight broad classes before sampling. Target classes are B cells, CD4 T cells, CD8 T cells, NK cells, CD14 monocytes, FCGR3A monocytes, dendritic cells, and platelet or megakaryocyte lineage if present with adequate donor support.

Exact author label to broad class map is recorded and hashed after metadata inspection and before sampling or performance inspection. Ambiguous, doublet, low quality, unassigned, and non PBMC labels are excluded. If platelet lineage lacks adequate support, the prespecified replacement is other innate lymphoid or gamma delta T cells only if author labels support a coherent class. Any other label change is an amendment and exploratory.

Cap 20 cells per donor broad label. Sampling seed is 20261221. Maximum cells 3200. Identical cells, labels, donors, and folds are used for every method. Save barcode, donor, country, sample, author label, broad label, detected genes, total counts, truncation flags, and sampling stratum for every selected cell.

## Evaluation design

Primary design is leave one donor out. Every cell from a donor is test in exactly one fold and never train in that fold. No donor, sample, or library may cross train and test within a fold.

Methods are frozen scGPT blood CLS embeddings with linear head, frozen Geneformer V1-10M mean pooled embeddings with linear head, and logistic regression on top 2000 genes selected inside each training fold only.

Linear heads use StandardScaler fitted on training donors only and LogisticRegression C 1.0 lbfgs max_iter 1000. Baseline uses log normalized counts, gene selection inside training fold only, and LogisticRegression C 1.0 lbfgs max_iter 300 tol 0.001. Solver stack versions are recorded. No hyperparameter tuning on test donors.

Preprocessing is frozen to CB010 scGPT and CB004 Geneformer pipelines. Any preprocessing change is a separate exploratory arm. Official Tier 2 preprocessing equivalence is not claimed.

## Primary and secondary endpoints

Primary endpoint is paired accuracy difference against logistic baseline for scGPT and separately Geneformer on identical cells.

Materiality threshold is absolute accuracy difference 0.01. A method advantage is material only if point estimate is at least 0.01 and donor bootstrap 95 percent interval excludes zero. A disadvantage is material only if point estimate is at most minus 0.01 and interval excludes zero. Otherwise result is inconclusive or not material under this pilot.

Secondary metrics are balanced accuracy, macro F1, log loss, Brier score, expected calibration error with 10 equal width bins, error detection AUROC and AUPRC using one minus maximum probability, selective accuracy at 80 and 90 percent coverage, confusion matrix, per donor accuracy, per country accuracy, per label recall, prediction agreement, confidence saturation, and McNemar discordant counts.

Donor bootstrap uses 10000 resamples of donors with replacement, seed 20261221. Cells from resampled donors retain paired method predictions. Report percentile 95 percent intervals.

## Leakage and confounding controls

Check duplicate barcodes within selected cells, duplicate donor sample combinations, donor overlap across folds, label leakage through preprocessing, feature selection leakage, and hyperparameter selection leakage. Gene selection and scalers fit training donors only. Embedding extraction is unsupervised and frozen but pretraining overlap uncertainty remains a limitation.

Country, site, processing batch, assay chemistry, read length, Cell Ranger pipeline, donor demultiplexing, age, sex, population group, detected genes, and total counts are confounders. Report per country and per donor results. Do not claim country or ancestry generalization from pooled accuracy.

## Runtime and abort gates

Batch size 16. Checkpoint embeddings every donor or 256 cells with fingerprint validation. Abort or reduce cap before confirmatory analysis if first 256 real AIDA cells project scGPT inference beyond 6 hours, process peak RSS exceeds 4 GiB, free storage is below source file size plus 5 GiB, raw counts or donor labels are absent, or source access is managed. Any cap reduction before performance inspection is recorded as amendment. Cap reduction after performance inspection makes analysis exploratory.

## Artifacts and audit

Required artifacts are acquisition manifest with pinned asset fields and SHA256 after approved download, data manifest, label map, donor selection record, sampling manifest, model manifests with checkpoint hashes, environment record, execution log, embeddings, full probabilities for every method, metrics JSON, statistical analysis, limitations, and independent review.

Independent reviewor recomputes headline metrics from saved probabilities, verifies donor separation, barcode identity, label map, sampling cap, checkpoint hashes, protocol hash, and claim wording. Auditor verdict is PASS, PASS WITH LIMITATIONS, or FAIL.

## Claim boundary

A positive pilot supports bounded transfer to sampled AIDA donors under this protocol only. It does not prove universal unseen cohort generalization, clinical utility, ancestry generalization, official preprocessing equivalence, or absence of private pretraining exposure. Full cohort extraction remains NO GO unless separately approved after pilot audit.
