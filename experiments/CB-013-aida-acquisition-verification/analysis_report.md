# CB013 AIDA acquisition time verification

Date 2026-12-21. No data downloaded. Full cohort extraction remains NO GO.

## Decision

Conditional go for metadata pinning only. No download yet.

AIDA Phase 1 Data Freeze v2 is the first choice unseen cohort candidate. Public evidence supports post cutoff status for scGPT blood and Geneformer V1. Exact asset identity, byte size, checksum, and publication timestamps remain unverified because the CELLxGENE curation API fetch timed out. Those fields must be pinned from the primary API before any download. Secondary UUID leads were not accepted as pinned identifiers.

## Verified

Collection ced320a1-29f3-47c1-a735-513c7084d508 is the AIDA CELLxGENE collection linked by the AIDA resource page.

Data Freeze v2 contains 1,265,624 PBMCs from 619 healthy donors across India, Japan, Singapore, South Korea, and Thailand, plus 6 common controls. Assay is 10x Chromium Single Cell 5 prime v2. Gene cell matrix and metadata route is CZ CELLxGENE. Cell annotation metadata is also listed on Cell Annotation Platform project 336 dataset 591.

Expected public CELLxGENE data licence is CC BY 4.0 with attribution, pending exact v2 asset licence field verification. Cite Kock et al., Cell 2025, DOI 10.1016/j.cell.2025.02.017. The article licence is separate.

Country restrictions apply mainly to FASTQ and genotype data. Singapore FASTQ and genotypes are not publicly available. Japan FASTQ and genotypes are managed access. South Korea and Thailand FASTQ were transiting to managed access on the AIDA page dated 19 March 2025. Pilot must use only the open gene cell matrix. No FASTQ or genotype data is needed.

No separate open country matrix was verified. Country subsets must be selected after acquisition from Country and donor metadata, or through Census slicing only if dataset version provenance matches the pinned source asset.

## Overlap

scGPT blood CELLxGENE access date was 2022-12-26. Geneformer V1 corpus was assembled in 2021. AIDA v1 was part of the first CELLxGENE Census assembled in May 2023. AIDA v2 preprint was posted 2024-07-01. Cell paper was published in 2025.

Safe claim is no evidence of public availability before model cutoffs. Private pre-release sharing cannot be excluded. Do not claim proven unseen by model developers.

Exclude the 6 Lonza common controls from the primary analysis. Commercial controls could appear in other datasets. Geneformer V2 needs a separate overlap audit.

## Required acquisition checks

Read the curation API collection response. Select the exact Data Freeze v2 dataset title. Record dataset ID, dataset version ID, cell count, schema version, asset URL, asset size, published and updated timestamps. HEAD the h5ad asset and record Content-Length, ETag, and Last-Modified if returned. Do not treat ETag as MD5 unless proven. Compute SHA256 locally after approved download.

In the pinned asset verify donor_id, Country, author annotation levels, cell_type ontology fields, sample and library identifiers, primary data flag, and counts by country and donor after excluding controls. Verify raw integer counts and gene alignment. Refuse normalized residuals as counts.

## Pilot design gate

Use 20 healthy donors stratified by country and population group where metadata permits, with sex and age balance recorded but not forced if metadata is incomplete. Exclude controls. Harmonise author labels to 8 broad classes before sampling and freeze the label map. Cap 20 cells per donor label. Maximum 3200 cells. Keep every cell from a donor in one leave-one-donor-out fold. Compare scGPT blood, Geneformer V1-10M, and top 2000 gene logistic regression on identical cells. Save full probabilities for every method. Report accuracy, balanced accuracy, macro F1, log loss, Brier score, ECE, error detection AUROC and AUPRC, selective accuracy, per donor and per country effects, paired differences, donor bootstrap intervals, and McNemar counts.

Country and processing batch are confounds. India processing differed in read length and Cell Ranger pipeline in published methods. Report per country performance and do not pool away site effects. Pooled donor demultiplexing assignments must be treated as metadata to verify, not assumed perfect.

Abort before inference if donor or label fields are ambiguous, raw counts are absent, controls cannot be excluded, donor label strata cannot support the prespecified cap without severe imbalance, or asset provenance cannot be pinned.

## Claim source mapping

AIDA page supports collection link, v1 and v2 cell donor counts, countries, controls count, matrix route, annotation platform link, and country FASTQ states. Candidate audit docs/unseen_cohort_candidates.md supports Census timing, model cutoff context, expected fields, control identity, and processing caveats as prior repository evidence, not exact asset proof. Exact licence, dataset identity, asset size, checksum, timestamps, observation columns, and raw count slot remain unknown pending primary API and asset inspection.

## Sources

AIDA resource page https://prabhakarlab.github.io/AIDA.html

CELLxGENE collection https://cellxgene.cziscience.com/collections/ced320a1-29f3-47c1-a735-513c7084d508

Kock et al. Cell 2025 DOI 10.1016/j.cell.2025.02.017

AIDA preprint DOI 10.1101/2024.06.30.601119

CELLxGENE data contribution and licence documentation https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data
