# CB010 pretraining overlap audit

Date 2026-12-21.

## Verdict
Wilk overlap is likely but not verified. Kang overlap is unlikely and probably excluded by the published disease filter, but exclusion is not proven by a dataset list.

## Corpus evidence
The original scGPT preprint describes the blood model separately from the later whole human model. It reports over 10.3 million human blood and bone marrow profiles from 65 CELLxGENE datasets. Selection allowed tissue blood or bone marrow and disease normal, COVID-19, or influenza. The CELLxGENE reference gives an access date of 26 December 2022. No dataset identifier list or Census version was published in the sources checked. Census long term support releases began after that access date, so the blood corpus should not be assigned to a named Census release without new evidence.

## Wilk assessment
Wilk GSE150728 is human peripheral blood with healthy controls and COVID-19 patients. Processed data were available on the cellxgene platform in 2020. It therefore matched the source portal, access timing, tissue filter, and disease filter. Inclusion is likely. It remains unverified because the 65 dataset identifiers were not released and undocumented assay, quality, duplicate, version, or curation exclusions remain possible.

## Kang assessment
Kang GSE96583 profiled control and interferon beta stimulated PBMCs from eight lupus patients. Lupus falls outside the published normal, COVID-19, and influenza disease filter. No CELLxGENE Discover record for Kang was found in the searches performed. Exclusion is therefore probable. It remains unverified because historical metadata could have coded control cells differently, filtering could have operated at collection level, or cells could have entered through a composite atlas under another name. No primary source found supports those routes.

## Safe claim
Frozen scGPT blood embeddings with a donor held out linear head underperformed logistic regression on Kang pilot cells and outperformed logistic regression on Wilk pilot cells under identical pilot cells and donor folds. Pretraining overlap is unresolved. Wilk plausibly overlaps the scGPT blood pretraining corpus, while Kang was probably excluded by the published disease filter. The Wilk result cannot yet be interpreted as clean unseen cohort generalization.

## Next verification
Run a metadata only CELLxGENE provenance query for Wilk and Kang collection and dataset identifiers, publication and version dates, tissue, disease, assay, and cell counts. Cross check the 2023-05-15 Census datasets table. Reconstruct eligible human blood and bone marrow datasets published before 26 December 2022 and compare dataset count and cell total with the reported 65 datasets and 10.3 million cells. Decisive evidence would be the original 65 dataset identifier list or training manifest.

## Sources
scGPT preprint version 1. http://biorxiv.org/content/10.1101/2023.04.30.538439v1.full-text

Official scGPT repository. https://raw.githubusercontent.com/bowang-lab/scGPT/main/README.md

PerturbLab scGPT blood files. https://huggingface.co/perturblab/scgpt-blood/tree/main

CZ CELLxGENE Census documentation. https://chanzuckerberg.github.io/cellxgene-census/

CZ CELLxGENE Discover collections. https://cellxgene.cziscience.com/collections

Wilk Nature Medicine paper record. https://pubmed.ncbi.nlm.nih.gov/32514174/

Wilk reporting summary. https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41591-020-0944-y/MediaObjects/41591_2020_944_MOESM1_ESM.pdf

Kang Nature Biotechnology paper record. https://pubmed.ncbi.nlm.nih.gov/29227470/
