# CB010 pretraining overlap evidence

Date 2026-12-21. Branch research/cb010-validation. CB010 artifacts unchanged.

## Verdict

Wilk GSE150728 overlap is **probable** but not confirmed. Kang GSE96583 exclusion is **probable** but not confirmed, with residual inclusion routes **unknown**. Incomplete documentation is not evidence of absence.

## Category definitions

- **confirmed**. Directly documented fact from primary source or saved artifact.
- **probable**. Strong inference from multiple primary facts or exact reconstruction.
- **weak**. Indirect plausibility evidence.
- **unknown**. Unresolved because decisive provenance is missing.

## Evidence table

| ID | Cohort | Evidence | Category | Direction | Source and date | Identifiers | Exact URL | Interpretation |
|---|---|---|---|---|---|---|---|---|
| E01 | both | CB010 checkpoint identity is perturblab/scgpt-blood short revision f750d986 with best_model.pt SHA256 56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41 | **confirmed** | checkpoint provenance | CB010 model manifest and Hugging Face model card. 2026-12-21 | perturblab/scgpt-blood, f750d986 | https://huggingface.co/perturblab/scgpt-blood | Identifies weights used. It does not identify pretraining cells. |
| E02 | both | Model card says weights were originally downloaded from bowang-lab/scGPT and reuploaded for PerturbLab use | **confirmed** | checkpoint provenance | PerturbLab model card. accessed 2026-12-21 | bowang-lab/scGPT | https://huggingface.co/perturblab/scgpt-blood | Links checkpoint to official scGPT blood release but gives no training dataset list. |
| E03 | both | Official scGPT repository lists blood checkpoint as pretrained on 10.3 million blood and bone marrow cells | **confirmed** | training corpus size | Official scGPT README. accessed 2026-12-21 | blood | https://github.com/bowang-lab/scGPT/blob/main/README.md | Confirms corpus scale and tissue scope only. |
| E04 | both | Original scGPT preprint reports over 10.3 million profiles from 65 CELLxGENE datasets filtered to Homo sapiens, blood or bone marrow, and normal or COVID-19 or influenza | **confirmed** | training corpus selection rule | scGPT bioRxiv version 1. 2023-04-30 | 10.1101/2023.04.30.538439 | http://biorxiv.org/content/10.1101/2023.04.30.538439v1.full-text | Published selection rule used for reconstruction. Dataset identifiers were not listed. |
| E05 | both | Preprint CELLxGENE reference gives access date 26 December 2022 | **confirmed** | training corpus timing | scGPT bioRxiv version 1 reference 11. 2022-12-26 | CZ CELLxGENE Discover | http://biorxiv.org/content/10.1101/2023.04.30.538439v1.full-text | Sets reconstruction cutoff. It does not prove every dataset was downloaded that day. |
| E06 | Wilk | Wilk is human peripheral blood from six healthy controls and seven hospitalized COVID-19 patients with 44721 cells | **confirmed** | matches tissue and disease filters | Wilk Nature Medicine record and CELLxGENE metadata. 2020 | GSE150728, PMID 32514174, 10.1038/s41591-020-0944-y | https://pubmed.ncbi.nlm.nih.gov/32514174/ | Matches organism tissue and allowed disease labels. |
| E07 | Wilk | CELLxGENE collection a72afd53-ab92-4511-88da-252fb0e26b9a was published 2020-09-28 and links GEO GSE150728 | **confirmed** | available in source portal before cutoff | CZ CELLxGENE Discover collection metadata queried 2026-12-21. 2020-09-28 | a72afd53-ab92-4511-88da-252fb0e26b9a, 456e8b9b-f872-488b-871d-94534090a865, GSE150728 | https://cellxgene.cziscience.com/collections/a72afd53-ab92-4511-88da-252fb0e26b9a | Dataset was in named source portal before Dec 2022 according to current metadata. Historical version identity remains unverified. |
| E08 | Wilk | Wilk dataset 456e8b9b-f872-488b-871d-94534090a865 has blood tissue, COVID-19 and normal disease labels, Seq-Well assay and 44721 current cells | **confirmed** | matches published filter | CZ CELLxGENE Discover dataset metadata queried 2026-12-21. accessed 2026-12-21 | 456e8b9b-f872-488b-871d-94534090a865, UBERON:0000178, MONDO:0100096, PATO:0000461, EFO:0008919 | https://cellxgene.cziscience.com/collections/a72afd53-ab92-4511-88da-252fb0e26b9a | Direct metadata match. Current metadata may differ from Dec 2022 version. |
| E09 | Wilk | Applying published filter to collections first published before 27 Dec 2022 returned exactly 65 datasets including Wilk | **probable** | supports inclusion | Local metadata reconstruction from public CELLxGENE curation API. 2026-12-21 | 65 datasets, 24 collections, 456e8b9b-f872-488b-871d-94534090a865 | https://cellxgene.cziscience.com/collections | Exact count match strongly supports Wilk inclusion but reconstruction uses current metadata and could coincide. |
| E10 | Wilk | No original 65 dataset identifier list or cell manifest was found in checkpoint card, official repository, or preprint | **unknown** | prevents confirmed inclusion | Primary source review. 2026-12-21 | none recorded | https://huggingface.co/perturblab/scgpt-blood | Absence of list prevents proof either way. It is not evidence of exclusion. |
| E11 | Kang | Kang profiled PBMCs from eight lupus patients in control and interferon beta stimulated conditions | **confirmed** | disease outside published filter | Kang Nature Biotechnology record. 2018 | GSE96583, PMID 29227470, 10.1038/nbt.4042 | https://pubmed.ncbi.nlm.nih.gov/29227470/ | Lupus is outside normal COVID-19 influenza filter if disease metadata and filter were applied as published. |
| E12 | Kang | No Kang collection or GSE96583 record was found among 415 current CELLxGENE collections queried 2026-12-21 | **probable** | supports exclusion | Local search of public CELLxGENE curation API metadata. 2026-12-21 | GSE96583, 415 collections | https://cellxgene.cziscience.com/collections | Supports absence from source portal. Current absence does not prove historical absence or absence through composite atlas. |
| E13 | Kang | Kang could have entered through historical normal coding of control cells, collection level filtering, or a composite atlas under another name | **unknown** | possible inclusion route | Limitation analysis with no primary source support found. 2026-12-21 | GSE96583 | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583 | Possible routes remain unresolved. Incomplete documentation must not be treated as proof of absence. |
| E14 | both | Current reconstructed 65 datasets sum to 14471513 cells, above reported over 10.3 million profiles | **weak** | cell count plausibility only | Local metadata reconstruction. 2026-12-21 | 14471513, 10.3 million | https://cellxgene.cziscience.com/collections | Gap is compatible with cell level filtering and version changes. It neither proves nor refutes exact corpus identity. |
| E15 | both | Exact train validation cell membership for Kang or Wilk donors is not documented in sources checked | **unknown** | cell level overlap unresolved | Primary source review. 2026-12-21 | none recorded | http://biorxiv.org/content/10.1101/2023.04.30.538439v1.full-text | Dataset level probability cannot be converted into donor or cell level certainty. |

## Safe claim

Frozen scGPT blood embeddings underperformed logistic regression on Kang and outperformed logistic regression on Wilk under identical pilot cells and donor folds. Wilk pretraining exposure is probable but unconfirmed. Kang exclusion is probable but unconfirmed. Wilk gain must not be claimed as clean unseen cohort generalization.

## Execution log

- 2026-12-21 inspected branch research/cb010-validation and confirmed clean status before writing.
- Read docs/cb010_pretraining_overlap.md and workspace/proactivity/cb010-provenance/metadata-reconstruction.md.
- Inspected reconstructed65.json and collections.json identifiers for Wilk and searched Kang and GSE96583.
- Checked primary sources for scGPT preprint, official repository, PerturbLab model card, Wilk record, Kang record, GEO accessions, and CELLxGENE collection metadata.
- GEO pages returned browser checking pages during text fetch, so GEO claims rely on accession links in CELLxGENE metadata and publication records rather than fetched GEO page text.
- No CB010 artifact was modified. No commit or publication was made.

## Limitations

- Original 65 dataset identifiers and cell manifest are unavailable in sources checked.
- Current CELLxGENE metadata and publication dates may reflect migration, revision, splits, merges, or version changes after Dec 2022.
- Dataset level reconstruction cannot prove donor or cell level training membership.
- Cell level disease and tissue filtering inside mixed datasets could not be reconstructed from collection metadata alone.
- Absence of Kang in current collections is not proof of historical absence.
- Checkpoint short revision and reupload provenance do not prove training corpus identity.
