# CB015 AIDA dataset and compute design review

Status before metadata inspection. Final gate decision is recorded after backed obs, var, and bounded raw count inspection. No model performance has been inspected.

## Frozen inputs

Protocol SHA256 8ff0f601ad9c70a54f5489e2a9ec6b4ce8699b943d166b5b1d9fd5ed445e6664. Amendment 01 SHA256 55b14538d4543d6ef660f46f6b4005c4cbfe6427ed2f643c80a54fc6c5614e83. Exact AIDA asset is dataset c838aec3-03ef-4398-b882-0e3912abfff0 version f89a12c2-7a3b-415b-ab87-bbc550fe17f4 with 14244656399 bytes. Download and pilot gates were recorded on 2026-12-21.

Safe independence wording remains no evidence of public availability before scGPT blood and Geneformer V1 corpus cutoffs. Private pre-release sharing cannot be excluded.

## Dataset gates

Download uses the exact pinned URL and resumable transfer. Final byte count must equal the pinned size. Download headers must contain the pinned multipart ETag. The ETag is provenance only and is not treated as MD5. A local SHA256 is computed after transfer and becomes the acquired copy identity.

HDF5 inspection is backed. Obs and var metadata are read without loading the full matrix. Required fields are donor ID, country, sample or library ID, author annotation, cell type ontology fields, primary data flag, and raw integer counts. Six Lonza common controls must be identifiable and excluded. Healthy donors only enter donor selection.

Bounded deterministic raw samples across the file check sparse encoding, dtype, finite nonnegative integer valued counts, index range, detected genes, and total counts. Every selected pilot cell is checked again for integer nonnegative raw counts before inference.

Abort confirmatory pilot if a required field is absent or ambiguous, controls cannot be excluded, raw counts are normalized residuals, source access is managed, or provenance differs from the pinned asset.

## Donor and label amendment gate

Donor selection and exact author label harmonisation are recorded in a hashed amendment after metadata inspection and before cell sampling or performance inspection.

Donor selection seed is 20261221. Selection stratifies by country and population group where metadata permits. Sex and age are recorded where available. No donor is replaced after performance inspection.

Eight broad classes are B cells, CD4 T cells, CD8 T cells, NK cells, CD14 monocytes, FCGR3A monocytes, dendritic cells, and platelet or megakaryocyte lineage if adequately supported. The only prespecified replacement is other innate lymphoid or gamma delta T cells if platelet lineage lacks adequate support and author labels form a coherent class. Ambiguous, doublet, low quality, unassigned, and non PBMC labels are excluded.

Sampling cap is 20 cells per donor broad label with seed 20261221. Maximum is 3200 cells. Identical cells, labels, donors, and leave one donor out folds are used for scGPT blood, Geneformer V1-10M, and logistic regression.

## Compute design

Selected raw rows are extracted through backed HDF5 in ascending source row order. This frozen extraction order bounds memory and improves sparse row locality. Selected counts are stored as a sparse checkpoint with fingerprint. Full cohort extraction is not performed.

Batch size is 16. Embedding checkpoints are written every 256 cells with fingerprint validation and atomic replacement. Original selected cell row indices are preserved in every checkpoint. scGPT seeded binning and gene sampling use seed 20261220 plus original selected row index, matching the frozen CB010 preprocessing seed rule. Resume therefore does not change seeded preprocessing.

Geneformer uses frozen CB004 V1 rank value tokenization, gc30M dictionaries, truncation at 2048, and mean pooling over non pad last hidden states. scGPT uses frozen CB010 duplicate symbol summing, vocabulary restriction, total count normalization to 10000, log1p, 51 bin per cell quantile binning, CLS token, seeded sampling above 1199 detected vocabulary genes, and L2 normalized CLS embedding.

First 256 cells in frozen extraction order form the runtime gate. Projection for each model is elapsed preprocessing plus inference seconds divided by 256 times maximum selected cells times 1.25 divided by 3600. Abort or reduce cap before performance inspection if scGPT projection exceeds 6 hours, Geneformer projection exceeds 3 hours, combined model plus measured head projection exceeds 8 hours, peak process RSS exceeds 4 GiB, or backed extraction memory cannot be bounded.

Head projection uses measured CB012 head and baseline timings scaled to 20 donor folds and recorded in the gate artifact. Actual head runtime is also recorded during pilot execution.

## Evaluation gates

Leave one donor out is primary. No donor, sample, or library crosses train and test in a fold. Linear heads use StandardScaler fitted on training donors only and LogisticRegression C 1.0 lbfgs max_iter 1000. Logistic baseline uses log normalized counts, top 2000 variance genes selected inside each training fold only, and LogisticRegression C 1.0 lbfgs max_iter 300 tol 0.001.

Primary endpoints are paired accuracy differences against logistic baseline for scGPT and separately Geneformer. Materiality requires absolute point estimate at least 0.01 and donor bootstrap 95 percent interval excluding zero. Donor bootstrap uses 10000 donor resamples with seed 20261221.

Secondary metrics are balanced accuracy, macro F1, log loss, Brier score, ECE with 10 equal width bins, error detection AUROC and AUPRC, selective accuracy at 80 and 90 percent coverage, confusion matrices, per donor accuracy, per country accuracy, per label recall, prediction agreement, confidence saturation, and McNemar discordant counts. Full probabilities are saved for every method.

## Audit and claim boundary

Independent review recomputes headline metrics from saved probabilities and verifies donor separation, barcode identity, label map, sampling cap, checkpoint hashes, protocol hashes, runtime gate arithmetic, and claim wording.

A positive pilot supports bounded transfer to sampled AIDA donors under this protocol only. It does not prove universal unseen cohort generalization, clinical utility, ancestry generalization, official preprocessing equivalence, or absence of private pretraining exposure. Full cohort extraction remains NO GO.

## Frozen donor and label rules before metadata values inspection

Recorded 2026-12-21 before AIDA metadata values were inspected. Exact obs field names, control identities, and author label strings remain to be verified from the acquired file. The rules below cannot be changed through config.

Eligible donors are healthy normal disease value, primary data, non control, with one consistent country and one consistent population group. Exactly six distinct Lonza control donors must be identified and excluded. Selected donors contain no control donor.

Author labels are mapped exactly to the eight protocol classes. Excluded author labels and author label by ontology cross tabulation are recorded. Ambiguous, doublet, low quality, unassigned, and non PBMC labels remain unmapped and excluded.

Eighth class is platelet or megakaryocyte lineage if at least 20 otherwise eligible donors have at least 1 mapped eighth class cell and at least 10 have at least 5. Otherwise the only replacement is other innate lymphoid or gamma delta T cells if it meets the same support rule. If neither meets support, confirmatory pilot aborts.

Donor quality gate is all eight broad labels present and potential capped cells at least 128 of maximum 160. Potential is sum over classes of min 20 and donor class count. This selects label complete high yield donors and is a stated limitation.

Country allocation is as equal as possible across countries with eligible donors. With five countries allocation is four donors per country. Remainder seats, if country count differs, go by eligible donor count with seeded tie break. Within country, population groups are visited round robin. Donors inside each country population stratum are sorted by donor ID then seeded shuffled with seed 20261221.

Selected donors must have disjoint sample ID sets and disjoint library or batch ID sets. Selection skips a donor whose sample or library conflicts with an already selected donor and continues through the frozen queue. If allocation cannot be filled without conflict, confirmatory pilot aborts rather than relaxing separation.

Sex and age are recorded where available and are not forced balanced because protocol permits incomplete metadata. Every class must be present in all 20 selected donors through the all eight label donor gate, so every leave one donor out training fold contains every class.

Amendment stage and sampling stage are separate. Amendment includes full config, metadata inventory hash, acquisition hash, donor summary hash, excluded label counts, control proof, class donor support, selected donors, and label map. Sampling requires amendment hash and refuses overwrite of existing sampling or performance artifacts.

## Metadata verification and final design decision

Verified 2026-12-21 after exact asset acquisition. Local bytes 14244656399 match pinned size. Local SHA256 9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e. Multipart ETag matched download headers and remains provenance only, not MD5. Obs 1265624 and var 35477 match pinned asset. Raw var index and feature_name exactly match var. Raw X is CSR shape 1265624 by 35477, indptr length and monotonicity pass, bounded deterministic sample counts are finite nonnegative integer valued, detected genes median 1961.5 in bounded sample. Inspect peak RSS 0.426 GiB.

Exact fields are donor_id, Country, self_reported_ethnicity, sample_id, library_id, author_cell_type, cell_type, cell_type_ontology_term_id, disease, sex, development_stage, assay, tissue, is_primary_data. Disease is normal for all cells. Primary data true for all cells. Tissue blood. Assay 10x 5 prime v2. Countries SG KR JP TH IN. Population groups Korean Japanese Singaporean Chinese Thai Singaporean Indian Singaporean Malay Indian and unknown. Six Lonza control donors are LONZA3038016 LONZA3038099 LONZA3038097 LONZA3038306 LONZA3061635 LONZA3030004 and are excluded.

Author label map uses author_cell_type. B cells map naive_B memory_B_unknown atypical_B B_unknown. CD4 T cells map CD4+_T_naive CD4+_T_cm CD4+_T_em Treg CD4+_T_cyt CD4+_T_unknown. CD8 T cells map CD8+_T_naive CD8+_T_GZMBhi CD8+_T_GZMKhi CD8+_T_unknown. NK cells map CD16+_NK CD56+_NK NK_unknown. CD14 monocytes map CD14+_Monocyte. FCGR3A monocytes map CD16+_Monocyte. Dendritic cells map cDC2 cDC1 pDC DC_SIGLEC6hi. Eighth class platelet or megakaryocyte lineage maps Platelet. Excluded labels are T_unknown Myeloid_unknown MAIT gdT_GZMKhi gdT_GZMBhi ILC dnT Plasma_Cell CD34_HSPC. Unknown subtype labels inside a coherent broad lineage are retained. Labels ambiguous between protocol classes or outside eight classes are excluded.

Decision PASS WITH LIMITATIONS before sampling or performance inspection. Limitations are author annotation derived from same expression data, country and institute confounding, library pooling, 5 prime chemistry shift, label complete high yield donor selection, unknown private pretraining sharing, and bounded donor sample. Runtime gate remains mandatory.

## Allocation amendment before sampling or performance

Metadata feasibility check found India author labels only B_unknown Myeloid_unknown NK_unknown Plasma_Cell Platelet T_unknown, so India donors cannot support CD4 CD8 CD14 FCGR3A or dendritic classes under exact label map. Thailand quality donors occupy four library pairs, so at most four Thailand donors can satisfy disjoint library rule. Equal five country allocation is therefore infeasible without relaxing label or library gates. No sampling or performance had been inspected.

Amended allocation is JP 5 KR 5 SG 6 TH 4, total 20. Singapore six allows population round robin across Singaporean Chinese Singaporean Indian Singaporean Malay. India exclusion and Thailand cap are limitations. Label quality, library disjointness, seed, cap, folds, models, and endpoints unchanged.
