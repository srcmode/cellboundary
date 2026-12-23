# Unseen PBMC cohort candidates after CB010

Date 2026-12-21. Branch research/cb010-validation. No data downloaded. No inference run. Nothing committed or published by this task.

## Overlap baselines

scGPT blood used 65 CELLxGENE blood and bone marrow datasets accessed 2022-12-26 with disease normal, COVID-19, or influenza.

Geneformer V1 used Genecorpus-30M assembled in 2021. Geneformer V2 used a corpus assembled in 2024 and has a different overlap risk. This ranking assumes Geneformer V1-10M as used in CB004. Do not transfer the unseen claim to Geneformer V2 without a new audit.

## Ranked candidates

### 1. Asian Immune Diversity Atlas. Private pre-release sharing cannot be excluded from public evidence. Phase 1 Data Freeze v2

Source https://cellxgene.cziscience.com/collections/ced320a1-29f3-47c1-a735-513c7084d508

Publication Kock et al. Asian diversity in human immune cells. Cell 2025. DOI 10.1016/j.cell.2025.02.017.

Version Data Freeze v2. Earlier v1 had 1,058,909 cells from 503 donors plus 5 controls.

Licence HCA downloaded data CC BY 4.0. Some country subsets have managed access or privacy restrictions. Verify exact CELLxGENE dataset licence and access before download.

Species Homo sapiens. Tissue blood PBMC. Disease normal healthy. Platform 10x Chromium Single Cell 5 prime v2 on Illumina NovaSeq 6000.

Donors 619 plus 6 controls. Cells 1,265,624.

Annotation author annotation with 8 major immune types and finer neighbourhood and subtype metadata.

Sample identifiers donor metadata and pooled sample identifiers in CELLxGENE and HCA records. Genetic demultiplexing assignments required.

scGPT blood overlap very unlikely because public atlas and preprint are 2024 to 2025 after 2022-12-26 access. Private pre-release sharing cannot be excluded.

Geneformer overlap very unlikely for V1 assembled in 2021. Unknown for V2.

Access CELLxGENE h5ad for open subsets and HCA open FASTQ for Japan and South Korea. Singapore FASTQ is managed access. Avoid restricted subsets.

Limitations pooled donors, ancestry and site batch structure, 5 prime chemistry, huge full matrix, country access differences, and label harmonisation.

CPU feasibility high for bounded pilot. Preselect 12 to 24 donors and cap cells per donor label before inference. Use backed mode.

Evidence confidence high.

### 2. Human Immune Health Atlas

Source https://cellxgene.cziscience.com/collections/77f9d7e9-5675-49c3-abed-ce02f39eef1b

Publication Gong et al. Longitudinal multi-omic immune profiling reveals age-related immune cell dynamics in healthy adults. Nature 2025. DOI 10.1038/s41586-025-09686-5.

Version CELLxGENE collection current version to pin by dataset UUID and file hash at acquisition.

Licence CELLxGENE CC BY 4.0.

Species Homo sapiens. Tissue blood PBMC. Disease normal and cytomegalovirus infection metadata. Platform 10x 3 prime v3.

Donors 108. Cells 1,821,725.

Annotation author atlas annotation across 71 immune subsets with hierarchical labels.

Sample identifiers 108 samples with donor and sample metadata. Pediatric subset includes samples previously used in Thomson et al. 2023.

scGPT blood overlap very unlikely. Atlas publication 2025 and preprint 2024 are after access date.

Geneformer overlap very unlikely for V1. Unknown for V2.

Access CELLxGENE h5ad or Allen Institute downloads.

Limitations children in age span, CMV confounding, fine labels, large file, and site structure.

CPU feasibility high for adult-only bounded pilot with donor cap and backed h5ad.

Evidence confidence high.

### 3. Terekhova healthy human blood aging atlas

Source https://explore.data.humancellatlas.org/projects/896f377c-8e88-463e-82b0-b2a5409d6fe4

Publication Terekhova et al. Immunity 2023. DOI 10.1016/j.immuni.2023.10.013.

Version Synapse syn49637038 and HCA project version to pin at acquisition.

Licence HCA CC BY 4.0. Verify Synapse terms for exact files.

Species Homo sapiens. Tissue blood PBMC. Disease normal healthy aging. Platform 10x 5 prime v2 with TotalSeq-C feature barcoding and VDJ enrichment.

Donors 166. Samples 317. Cells about 1.9 million.

Annotation author annotation of 55 blood immune subpopulations.

Sample identifiers 317 samples from 166 individuals with some longitudinal repeats.

scGPT blood overlap unlikely. Public atlas is 2023 after access date, but generation and possible pre-release sharing dates are not fully proven.

Geneformer overlap unlikely for V1. Unknown for V2.

Access Synapse syn49637038 or HCA processed matrices.

Limitations repeated donors must stay in one fold, limited ancestry and health diversity, CITE-seq design, large download, and label harmonisation.

CPU feasibility moderate to high with one sample per donor and cell cap.

Evidence confidence medium-high.

### 4. Ancestral and environmental diversity immune landscape in Indonesia

Source https://cellxgene.cziscience.com/collections/d1e0e64d-6d2a-4a3e-b7f4-43ed909a9d9c

Publication Fachrul et al. bioRxiv 2026. DOI 10.64898/2026.02.15.704933.

Version CELLxGENE collection current version to pin by dataset UUID and file hash.

Licence CELLxGENE CC BY 4.0 for expression collection. EGA genotype records may be controlled and are not needed.

Species Homo sapiens. Tissue blood PBMC. Disease normal. Platform 10x 5 prime v2.

Donors 199. Cells 462,034.

Annotation author annotation across nine immune cell types.

Sample identifiers donor metadata in CELLxGENE. Pooled design and community identifiers require inspection.

scGPT blood overlap very unlikely. Preprint and collection are 2026.

Geneformer overlap very unlikely for V1. Unknown for V2.

Access CELLxGENE all-cells h5ad. Do not use controlled EGA genotype data.

Limitations preprint, strong ancestry environment and community shift, pooled design, broad labels, and label definition differences.

CPU feasibility high for 16 to 32 donor pilot after donor metadata verification.

Evidence confidence medium-high.

### 5. Itou ALS PBMC cohort

Source https://link.springer.com/article/10.1186/s12974-024-03327-w

Publication Itou et al. Journal of Neuroinflammation 2024. DOI 10.1186/s12974-024-03327-w.

Version GEO GSE244263.

Licence GEO public processed data. No explicit dataset licence found in sources checked. Verify supplementary file terms before redistribution.

Species Homo sapiens. Tissue blood PBMC. Disease amyotrophic lateral sclerosis and healthy control. Platform 10x Genomics scRNA-seq.

Donors 40. Cells exact total not verified in sources checked.

Annotation author annotation of 23 cell types.

Sample identifiers 40 PBMC samples with 30 ALS and 10 healthy controls.

scGPT blood overlap very unlikely. Published 2024 and ALS is outside disease filter.

Geneformer overlap very unlikely for V1. Unknown for V2.

Access GEO GSE244263 processed supplementary files.

Limitations disease cohort, only 10 controls, exact cell count and annotation file structure need verification, and licence unclear.

CPU feasibility very high if raw counts and labels are present.

Evidence confidence medium.

### 6. Immunobiology of Aging Cohort PBMC Profiling

Source https://cellxgene.cziscience.com/collections/60a2676d-9f37-46cc-9b02-c7370a53be9c

Publication Gong et al. Nature 2025. DOI 10.1038/s41586-025-09686-5.

Version CELLxGENE collection current version to pin by dataset UUID and file hash. Allen all-cells file reported 87 GB.

Licence CELLxGENE CC BY 4.0.

Species Homo sapiens. Tissue blood PBMC. Disease normal and cytomegalovirus infection metadata. Platform 10x Gene Expression Flex probe-based assay.

Donors 234. Cells 3,758,514.

Annotation author immune subset annotation aligned to Human Immune Health Atlas.

Sample identifiers 234 samples with one time point per subject.

scGPT blood overlap very unlikely. Public cohort and publication are after access date.

Geneformer overlap very unlikely for V1. Unknown for V2.

Access CELLxGENE h5ad or Allen Institute subset h5ad files.

Limitations Flex probe panel is not whole transcriptome capture and creates major gene coverage shift. Huge files, older age range, and CMV confounding.

CPU feasibility low to moderate. Use Census query or subset files. Do not download the 87 GB all-cells file for pilot.

Evidence confidence high for provenance and low for assay comparability.

## Recommendation

First choice is Asian Immune Diversity Atlas Data Freeze v2 open subsets. It is post-cutoff for scGPT blood and Geneformer V1, has many healthy donors, author labels, open CELLxGENE route, and enough donors for donor-held-out pilot without full extraction.

Pilot design select 16 to 24 donors stratified by population group, sex, and age where metadata permits. Cap cells per donor and harmonised broad label. Keep all cells from a donor in one fold. Compare scGPT blood, Geneformer V1-10M, and logistic on identical cells. Save full probabilities and audit from predictions.

Second choice is Human Immune Health Atlas adult subset.

Avoid Immunobiology of Aging Flex cohort first because probe assay shift confounds foundation model comparison.
