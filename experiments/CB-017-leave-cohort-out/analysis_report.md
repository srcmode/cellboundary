# CB017 leave cohort out head transfer: analysis report

Preregistration: docs/preregistrations/leave_domain_out_2026-12-22.md (SHA256 4338554e7753a601b0a867f4dbf1c98910aabef8be899bf2f2457a83add95328), registered before any cross cohort performance inspection. No foundation model inference was performed; heads were fitted on saved CB004, CB010, and CB015 embeddings.

## Primary pairwise transfer, 7 shared classes

| Train to test | Model | n test | Accuracy | Macro F1 | ECE | Error AUROC | Donor mean acc |
|---|---|---|---|---|---|---|---|
| kang_to_wilk | scgpt | 2037 | 0.5110 | 0.4080 | 0.4198 | 0.7545 | 0.5103 |
| kang_to_wilk | geneformer | 2037 | 0.8061 | 0.8097 | 0.1144 | 0.7968 | 0.8059 |
| kang_to_aida | scgpt | 2674 | 0.6376 | 0.6191 | 0.2774 | 0.7850 | 0.6383 |
| kang_to_aida | geneformer | 2674 | 0.7307 | 0.6839 | 0.1945 | 0.8206 | 0.7318 |
| wilk_to_kang | scgpt | 2445 | 0.5035 | 0.4515 | 0.4262 | 0.5698 | 0.5026 |
| wilk_to_kang | geneformer | 2445 | 0.6744 | 0.6416 | 0.2463 | 0.7324 | 0.6718 |
| wilk_to_aida | scgpt | 2674 | 0.7109 | 0.7019 | 0.2634 | 0.7755 | 0.7107 |
| wilk_to_aida | geneformer | 2674 | 0.6720 | 0.6052 | 0.2970 | 0.7206 | 0.6725 |
| aida_to_kang | scgpt | 2445 | 0.4204 | 0.4005 | 0.4476 | 0.7314 | 0.4123 |
| aida_to_kang | geneformer | 2445 | 0.6503 | 0.6000 | 0.2836 | 0.7600 | 0.6487 |
| aida_to_wilk | scgpt | 2037 | 0.6456 | 0.6515 | 0.2451 | 0.6562 | 0.6458 |
| aida_to_wilk | geneformer | 2037 | 0.7320 | 0.7166 | 0.1939 | 0.7609 | 0.7326 |

Paired scGPT minus Geneformer accuracy differences with test donor bootstrap 95 percent intervals:

- kang_to_wilk: -0.2950, CI [-0.3203, -0.2688], material True
- kang_to_aida: -0.0931, CI [-0.1241, -0.0626], material True
- wilk_to_kang: -0.1710, CI [-0.2044, -0.1380], material True
- wilk_to_aida: +0.0389, CI [+0.0189, +0.0598], material True
- aida_to_kang: -0.2299, CI [-0.2687, -0.1966], material True
- aida_to_wilk: -0.0864, CI [-0.0973, -0.0754], material True

## Secondary pooled leave one cohort out, 7 classes

| Train to test | Model | Accuracy | Macro F1 | ECE |
|---|---|---|---|---|
| wilk+aida_to_kang | scgpt | 0.5370 | 0.4703 | 0.3978 |
| wilk+aida_to_kang | geneformer | 0.7190 | 0.6937 | 0.2237 |
| kang+aida_to_wilk | scgpt | 0.6932 | 0.6562 | 0.2613 |
| kang+aida_to_wilk | geneformer | 0.8208 | 0.8150 | 0.1140 |
| kang+wilk_to_aida | scgpt | 0.7902 | 0.7969 | 0.1471 |
| kang+wilk_to_aida | geneformer | 0.7764 | 0.7525 | 0.1701 |

## Sensitivity pairwise transfer, 6 classes excluding B cells

| Train to test | Model | Accuracy | Macro F1 |
|---|---|---|---|
| kang_to_wilk | scgpt | 0.5475 | 0.4609 |
| kang_to_wilk | geneformer | 0.7812 | 0.7810 |
| kang_to_aida | scgpt | 0.7251 | 0.7066 |
| kang_to_aida | geneformer | 0.7017 | 0.6660 |
| wilk_to_kang | scgpt | 0.4648 | 0.4160 |
| wilk_to_kang | geneformer | 0.6770 | 0.6412 |
| wilk_to_aida | scgpt | 0.6704 | 0.6566 |
| wilk_to_aida | geneformer | 0.6179 | 0.5351 |
| aida_to_kang | scgpt | 0.4127 | 0.3760 |
| aida_to_kang | geneformer | 0.6133 | 0.5660 |
| aida_to_wilk | scgpt | 0.6362 | 0.6349 |
| aida_to_wilk | geneformer | 0.7271 | 0.7110 |

## Interpretation and limitations

This measures linear head transfer of frozen embeddings between three pilot samples under different chemistry, disease, depth, site, sampling cap, truncation burden, and annotation protocol. Pretraining overlap differs by cohort and checkpoint (see docs/provenance/pretraining_overlap_2026-12-22.md): scGPT blood Wilk probable overlap, Kang probable exclusion, AIDA cannot determine; Geneformer V1 cannot determine for Kang and Wilk and cannot determine for AIDA with no public route evidence. Head donor disjointness does not make the foundation model cohort naive, so no arm is clean unseen cohort generalization. AIDA B cells are narrowed by the CB015 label map flaw; the 6 class arm bounds that definition. Platelet and megakaryocyte lineage were excluded as non identical labels. Labels are annotation derived, not sorted ground truth. Test donor bootstrap intervals with 6 Wilk and 8 Kang donors are coarse. Full probabilities are in predictions_full_probabilities.csv.gz, metrics in metrics.json, audit verdict PASS in audit.json. Runtime 42s on CPU.
