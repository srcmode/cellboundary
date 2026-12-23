# CellBoundary Transfer Preflight report

## Executive summary

Operation direct_embedding_comparison. Overall disposition FAIL.
Gates PASS 1. FAIL 6. UNKNOWN 6.
No numerical trust score is produced. Individual failures and unknowns remain visible.

## Inputs inspected

Reference artifact CB024-R1-scGPT-embedding.
Candidate artifact CB024-R1-Geneformer-embedding.
Input hash experiments/CB-024-R1-aida-confirmatory/data_manifest.json 697c5e52c97d02ae2468fd75c29c0df26bf2d34dcb9a593f5a7a357387be8fdd.
Input hash experiments/CB-024-R1-aida-confirmatory/embeddings.npz 5cae27625bae613d126920760bab36ea58bd756c481ec75d243fdf5944c1ef65.
Input hash experiments/CB-024-R1-aida-confirmatory/label_gate.json c75cd1f0dbafd32ace70eef4e7fd1bf29e78187ff961c86f383f4779be4c837b.
Input hash experiments/CB-024-R1-aida-confirmatory/model_manifest.json f25cb70dbfb93d42ae1ca3f08dd5451101b668b58b219779c2a34891f0bdfc16.
Input hash experiments/CB-024-R1-aida-confirmatory/probabilities_full.npz 1e596c8b82667699465161f4ede8e59a01af753dccf339e3ecd0794f2ca84332.
Input hash experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz 2ce688a1427d2527696818b2f80d63a89e8887c29bbd99902fe253e8529f293a.

## Compatibility findings

### manifest_completeness UNKNOWN

- Required provenance fields are missing and remain UNKNOWN.
- Evidence experiments/CB-024-R1-aida-confirmatory/data_manifest.json
- Missing candidate.genes.ids
- Missing candidate.genes.vocabulary_version
- Missing reference.genes.ids
- Missing reference.genes.vocabulary_version

### cell_identity PASS

- Cell identifiers are unique and identical in order.
- Evidence experiments/CB-024-R1-aida-confirmatory/embeddings.npz
- Evidence experiments/CB-024-R1-aida-confirmatory/probabilities_full.npz
- Evidence experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz
- Details {"candidate_cells": 4395, "candidate_donors": 47, "candidate_duplicate_ids": 0, "donor_mapping_mismatches": 0, "reference_cells": 4395, "reference_donors": 47, "reference_duplicate_ids": 0, "same_order": true, "same_set": true}

### gene_vocabulary FAIL

- Gene identifier namespaces differ. Similar names are not assumed equivalent.
- Evidence docs/preregistrations/cb024_r1_aida_confirmatory.md
- Missing candidate.genes.ids
- Missing candidate.genes.vocabulary_version
- Missing reference.genes.ids
- Missing reference.genes.vocabulary_version
- Details {}

### input_scale FAIL

- Documented input scales differ.
- Evidence docs/preregistrations/cb024_r1_aida_confirmatory.md
- Details {"values": {"candidate": "rank_value_encoding", "reference": "quantile_binned_log1p"}}

### checkpoint FAIL

- Checkpoint or preprocessing contract differs, so direct embedding comparison is invalid.
- Evidence experiments/CB-024-R1-aida-confirmatory/model_manifest.json
- Details {"differences": {"model.architecture": {"candidate": "Geneformer transformer mean pooled", "reference": "scGPT transformer CLS"}, "model.checkpoint_sha256": {"candidate": "a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14", "reference": "56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41"}, "model.id": {"candidate": "Geneformer V1 10M", "reference": "scGPT blood"}, "model.input_dimension": {"candidate": 2048, "reference": 1200}, "model.training_vocabulary": {"candidate": "Geneformer Ensembl identifier vocabulary", "reference": "scGPT blood gene symbol vocabulary"}, "model.version": {"candidate": "V1 10M", "reference": "recorded checkpoint"}, "preprocessing.steps": {"candidate": ["raw count rank value encoding", "rank truncation", "mean pooling"], "reference": ["normalize 10000", "log1p", "quantile binning", "seeded gene sampling", "CLS pooling"]}}}

### truncation FAIL

- reference records 3816 truncated cells.
- candidate records 2219 truncated cells.
- Truncation information loss is present and must bound reuse.
- Evidence experiments/CB-024-R1-aida-confirmatory/model_manifest.json
- Details {"candidate": {"rule": "rank truncation", "sequence_limit": 2048, "total_cells": 4395, "truncated_cells": 2219}, "reference": {"rule": "seeded gene sampling", "sequence_limit": 1200, "total_cells": 4395, "truncated_cells": 3816}}

### label_compatibility FAIL

- reference excludes recorded source labels, so unrestricted label reuse is invalid.
- candidate excludes recorded source labels, so unrestricted label reuse is invalid.
- Evidence experiments/CB-024-R1-aida-confirmatory/label_gate.json
- Details {"candidate": {"excluded_labels": ["T_unknown", "Myeloid_unknown", "MAIT", "gdT_GZMKhi", "gdT_GZMBhi", "ILC", "dnT", "Plasma_Cell", "CD34_HSPC"], "unlisted_labels": [], "vocabulary_size": 8}, "reference": {"excluded_labels": ["T_unknown", "Myeloid_unknown", "MAIT", "gdT_GZMKhi", "gdT_GZMBhi", "ILC", "dnT", "Plasma_Cell", "CD34_HSPC"], "unlisted_labels": [], "vocabulary_size": 8}}

### label_rejection UNKNOWN

- Rejection behaviour cannot be established.
- Evidence experiments/CB-024-R1-aida-confirmatory/data_manifest.json
- Missing candidate.labels.rejection.supported
- Missing reference.labels.rejection.supported

### donor_leakage UNKNOWN

- Donor separation is unverified, not confirmed absent leakage.
- Evidence experiments/CB-024-R1-aida-confirmatory/data_manifest.json
- Missing candidate.cells.partitions.train_and_test
- Missing reference.cells.partitions.train_and_test
- Details {}

### pretraining_overlap UNKNOWN

- Pretraining overlap is potential or UNKNOWN. Missing documentation is not evidence of absence.
- Evidence docs/provenance/pretraining_overlap_2026-12-22.md
- Missing candidate.pretraining_overlap.status
- Missing reference.pretraining_overlap.status
- Details {"candidate": {"evidence_refs": [{"ref": "docs/provenance/pretraining_overlap_2026-12-22.md", "sha256": "05dc7461e667f9f6b5de8db35ef6fce4b0462c6e4860a4a39d4c42b803fd789b"}], "status": "unknown"}, "reference": {"evidence_refs": [{"ref": "docs/provenance/pretraining_overlap_2026-12-22.md", "sha256": "05dc7461e667f9f6b5de8db35ef6fce4b0462c6e4860a4a39d4c42b803fd789b"}], "status": "unknown"}}

### batch_confounders UNKNOWN

- Batch and confounder structure is not fully crossed in recorded counts.
- Evidence experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz
- Details {"candidate": {"batch_by_group": {"091b1af8-3dc5-494f-a485-4b647c9f2bfa": {"Korean": 43}, "0b1175aa-350d-4e0a-8535-d667980cb949": {"Korean": 48}, "0b8994d6-7ead-4d27-913b-69cab52df357": {"Korean": 48}, "0ebbd2ac-4260-4342-af3b-ff24012e8681": {"Japanese": 59}, "10a42edf-8fd3-4e25-900c-5a8e4890bcc8": {"Japanese": 55}, "155f18d1-1754-4353-ba9d-7107adc68223": {"Singaporean Indian": 49}, "163573e7-c093-4a02-8ce4-b38e61d4d78e": {"Japanese": 49}, "1833343d-c74b-409a-a2ad-15bdfaddf876": {"Japanese": 41}, "1d7edd49-e8ab-494d-8d33-f452f138e945": {"Japanese": 35}, "215f5ef8-70d9-4efd-8564-60b05a1a1a52": {"Singaporean Indian": 43}, "2361585a-ad3d-4236-af8e-e3188a71fa26": {"Singaporean Indian": 34}, "25561afb-5a09-4eb7-aebb-be2dc52258c1": {"Korean": 55}, "25e6ef7a-298c-42d5-9be8-b09932e1fd9d": {"Japanese": 90}, "2afec21c-9b5c-43e6-9bb2-cfb41181758c": {"Korean": 42}, "2cd6ef50-de2b-450e-8c43-db151315302b": {"Thai": 41}, "354ba71c-599c-4cd0-8f31-07d7b5676ded": {"Japanese": 44}, "38f769ce-583e-4e9b-9434-2042d3649f6e": {"Singaporean Chinese": 56}, "3961d088-d775-4784-ab8e-e892d1f70166": {"Thai": 52}, "39e88fce-97eb-4e7f-977e-68d23176c372": {"Singaporean Indian": 93}, "3caa9824-a0cb-4d3c-a642-b2f374f690b5": {"Japanese": 37}, "3dfdc900-2c20-45fe-80a7-8d821f362ee5": {"Thai": 48}, "3eba0346-ae6a-4a8b-9a33-d637004f4352": {"Singaporean Indian": 46}, "40c0cad6-88ca-4e19-9ead-6f48dfca8823": {"Singaporean Chinese": 46}, "49dc02c4-bd12-4148-a760-d5631154a019": {"Singaporean Malay": 56}, "5205817f-44c5-468b-9d41-043ecacb7dbb": {"Japanese": 41}, "53539254-c074-4fc6-b902-ce2a795057ef": {"Singaporean Chinese": 42}, "537d845f-42e1-4498-b827-737cf9fd3df6": {"Korean": 56}, "5397ecce-4f99-4f7c-b833-000c8d57cdb1": {"Singaporean Chinese": 42}, "5491dd9a-e8f1-4788-8495-3deaf7b3fa4d": {"Korean": 43}, "57a6d9c9-ec4a-4591-b341-b50a4f99f8a3": {"Singaporean Chinese": 26}, "57aa8942-f88d-4b83-9888-f6f5917a84a9": {"Korean": 53}, "5b6184ee-60b3-4f4e-ad21-c8424f7a4a8b": {"Korean": 54}, "5cfc2c07-b9c5-42bf-8307-cfb51e677c3e": {"Singaporean Chinese": 86}, "60d897bb-bd81-4794-a1bd-f89200faa1c1": {"Korean": 42}, "62e4c041-4c8d-4b07-808d-e888b97ceab0": {"Korean": 40}, "688adb38-2ca3-4efa-8183-a1130f6c7801": {"Japanese": 51}, "6a2dc1c5-9a2c-4490-b720-b39c49c26d5b": {"Korean": 43}, "72c440dc-7d5c-494b-8240-6bd4fd260ea0": {"Thai": 49}, "735e1302-a6a2-49f2-9c7e-117a8706aab0": {"Singaporean Malay": 40}, "74224522-53fc-4a99-aff4-091f642f9c90": {"Singaporean Indian": 91}, "745201e8-508b-4484-b179-6a3dc332895a": {"Japanese": 56}, "78bf1fed-bf59-4a2e-a791-f7bb5737ad56": {"Singaporean Chinese": 96}, "7b848d92-f5d1-4b53-a681-889c581d5ec9": {"Japanese": 46}, "7da3c8a8-dfcf-4d98-bcdb-63281d8903f9": {"Japanese": 56}, "82dcae80-03e7-4bbb-befc-67ac9b3c4aef": {"Singaporean Malay": 49}, "87bba90e-4389-405c-adec-ca27e2c94219": {"Singaporean Indian": 57}, "89156b35-22e6-42db-80ed-72ed15b9cffc": {"Singaporean Chinese": 40}, "8eb9096b-f4be-4fbf-91a3-402621f6d7d2": {"Japanese": 45}, "902e88a3-8007-4ea4-9520-299190672fdf": {"Singaporean Chinese": 45}, "91f8d6ee-8ed5-40c8-9597-f0d87a9f9922": {"Singaporean Malay": 56}, "925ed908-cb3d-4eeb-8db9-cf8967de971d": {"Singaporean Malay": 59}, "95b09160-b9c3-4035-8263-205a4a11e118": {"Korean": 34}, "9c9d26f4-487c-46b2-98c2-51c17f1972e5": {"Singaporean Indian": 47}, "9cded2d7-90ec-4dcb-bb64-6e46ff06323a": {"Singaporean Chinese": 65}, "9f3fb493-13bd-4e80-9cd2-83948a26e01d": {"Thai": 39}, "a6c4ebc3-beac-4ebe-8e27-85afbe0d55b2": {"Japanese": 54}, "ac74f903-c5cb-42cc-a2c4-6241904081c3": {"Thai": 47}, "acc5bec2-dd3f-44c3-bc54-6746e0295f2f": {"Korean": 53}, "ad6e9dda-40b1-4ae8-9b29-2a64ddb8ab9f": {"Singaporean Chinese": 54}, "b9119f90-58cd-42ae-83f6-2f7f82827972": {"Singaporean Indian": 49}, "ba4b2831-5211-4c45-a814-467012f6c356": {"Korean": 47}, "ba7dd120-1236-43ec-ae73-1961577a71f0": {"Korean": 49}, "bb48421f-5cb1-4f12-b725-dcfa41bc700b": {"Japanese": 40}, "bc30a108-b78f-4157-93e2-90b661a3d639": {"Thai": 59}, "bc3f63cf-404c-4f5c-8e9b-15f00d830d84": {"Singaporean Indian": 47}, "bd5eaeae-ee8b-44c3-93d6-e639160df738": {"Singaporean Chinese": 49}, "c0eb5cbc-7a22-4e4a-bc48-f15219ea2d0e": {"Singaporean Malay": 39}, "c2b6c7fa-e925-4715-a0b8-cd02bd1d2469": {"Korean": 50}, "c818b1d0-12f3-4768-b395-daaf8f5fd70b": {"Singaporean Malay": 44}, "c8ee9b8a-793e-4712-bc91-0c9cd291a698": {"Singaporean Malay": 37}, "d43d2448-bf59-4267-a458-1ceb83096c67": {"Japanese": 49}, "daf47ff8-958c-4aa1-b50e-acb15f88279c": {"Singaporean Malay": 52}, "db0a8252-6f37-47d4-98d6-806b181c1520": {"Japanese": 38}, "dbb06e58-a137-4a92-bbaa-053a936de27c": {"Thai": 30}, "dc6ba966-a025-4222-a671-ffb5519a0a24": {"Korean": 42}, "de842ea6-cb26-47c3-8957-5e58c178c2a1": {"Singaporean Indian": 58}, "df470eeb-1e73-482a-a850-aa90c736f4cd": {"Singaporean Chinese": 50}, "e1c3cd5d-70b7-4eb1-8028-218da445dc3e": {"Singaporean Chinese": 44}, "e689732d-7e84-4467-ab20-b85678d81dd9": {"Singaporean Indian": 45}, "e6e2a3ba-84af-43b7-b913-0ad174393cae": {"Singaporean Indian": 42}, "ea8c3957-1abc-43b2-b412-93c104e8acbb": {"Singaporean Chinese": 52}, "ed813075-c243-46c8-bcc9-bd2f855dd332": {"Singaporean Malay": 47}, "f22affcb-67e9-458e-81e8-4f7c6fc2bcf1": {"Singaporean Indian": 38}, "f2b4f75b-4de2-4894-bdaa-3cbae7efc951": {"Korean": 49}, "f75482e2-85c9-414b-a2d3-fd6505fc3e0b": {"Korean": 53}, "f7b36e3c-39e1-4aac-88ce-12f31ef4bf33": {"Korean": 54}, "fab2de88-119e-40ea-b5c1-e7b616c8483d": {"Korean": 43}, "fef1f5a0-b108-435e-a754-3cc995daaa1f": {"Japanese": 52}, "ff9b156b-5ca7-4c1f-9a2d-32cc7d729713": {"Singaporean Chinese": 40}}, "batch_field": "library_id", "batches": 89, "group_field": "population_group", "groups": 6, "total_count": 4395, "zero_count_entries": 0}, "reference": {"batch_by_group": {"091b1af8-3dc5-494f-a485-4b647c9f2bfa": {"Korean": 43}, "0b1175aa-350d-4e0a-8535-d667980cb949": {"Korean": 48}, "0b8994d6-7ead-4d27-913b-69cab52df357": {"Korean": 48}, "0ebbd2ac-4260-4342-af3b-ff24012e8681": {"Japanese": 59}, "10a42edf-8fd3-4e25-900c-5a8e4890bcc8": {"Japanese": 55}, "155f18d1-1754-4353-ba9d-7107adc68223": {"Singaporean Indian": 49}, "163573e7-c093-4a02-8ce4-b38e61d4d78e": {"Japanese": 49}, "1833343d-c74b-409a-a2ad-15bdfaddf876": {"Japanese": 41}, "1d7edd49-e8ab-494d-8d33-f452f138e945": {"Japanese": 35}, "215f5ef8-70d9-4efd-8564-60b05a1a1a52": {"Singaporean Indian": 43}, "2361585a-ad3d-4236-af8e-e3188a71fa26": {"Singaporean Indian": 34}, "25561afb-5a09-4eb7-aebb-be2dc52258c1": {"Korean": 55}, "25e6ef7a-298c-42d5-9be8-b09932e1fd9d": {"Japanese": 90}, "2afec21c-9b5c-43e6-9bb2-cfb41181758c": {"Korean": 42}, "2cd6ef50-de2b-450e-8c43-db151315302b": {"Thai": 41}, "354ba71c-599c-4cd0-8f31-07d7b5676ded": {"Japanese": 44}, "38f769ce-583e-4e9b-9434-2042d3649f6e": {"Singaporean Chinese": 56}, "3961d088-d775-4784-ab8e-e892d1f70166": {"Thai": 52}, "39e88fce-97eb-4e7f-977e-68d23176c372": {"Singaporean Indian": 93}, "3caa9824-a0cb-4d3c-a642-b2f374f690b5": {"Japanese": 37}, "3dfdc900-2c20-45fe-80a7-8d821f362ee5": {"Thai": 48}, "3eba0346-ae6a-4a8b-9a33-d637004f4352": {"Singaporean Indian": 46}, "40c0cad6-88ca-4e19-9ead-6f48dfca8823": {"Singaporean Chinese": 46}, "49dc02c4-bd12-4148-a760-d5631154a019": {"Singaporean Malay": 56}, "5205817f-44c5-468b-9d41-043ecacb7dbb": {"Japanese": 41}, "53539254-c074-4fc6-b902-ce2a795057ef": {"Singaporean Chinese": 42}, "537d845f-42e1-4498-b827-737cf9fd3df6": {"Korean": 56}, "5397ecce-4f99-4f7c-b833-000c8d57cdb1": {"Singaporean Chinese": 42}, "5491dd9a-e8f1-4788-8495-3deaf7b3fa4d": {"Korean": 43}, "57a6d9c9-ec4a-4591-b341-b50a4f99f8a3": {"Singaporean Chinese": 26}, "57aa8942-f88d-4b83-9888-f6f5917a84a9": {"Korean": 53}, "5b6184ee-60b3-4f4e-ad21-c8424f7a4a8b": {"Korean": 54}, "5cfc2c07-b9c5-42bf-8307-cfb51e677c3e": {"Singaporean Chinese": 86}, "60d897bb-bd81-4794-a1bd-f89200faa1c1": {"Korean": 42}, "62e4c041-4c8d-4b07-808d-e888b97ceab0": {"Korean": 40}, "688adb38-2ca3-4efa-8183-a1130f6c7801": {"Japanese": 51}, "6a2dc1c5-9a2c-4490-b720-b39c49c26d5b": {"Korean": 43}, "72c440dc-7d5c-494b-8240-6bd4fd260ea0": {"Thai": 49}, "735e1302-a6a2-49f2-9c7e-117a8706aab0": {"Singaporean Malay": 40}, "74224522-53fc-4a99-aff4-091f642f9c90": {"Singaporean Indian": 91}, "745201e8-508b-4484-b179-6a3dc332895a": {"Japanese": 56}, "78bf1fed-bf59-4a2e-a791-f7bb5737ad56": {"Singaporean Chinese": 96}, "7b848d92-f5d1-4b53-a681-889c581d5ec9": {"Japanese": 46}, "7da3c8a8-dfcf-4d98-bcdb-63281d8903f9": {"Japanese": 56}, "82dcae80-03e7-4bbb-befc-67ac9b3c4aef": {"Singaporean Malay": 49}, "87bba90e-4389-405c-adec-ca27e2c94219": {"Singaporean Indian": 57}, "89156b35-22e6-42db-80ed-72ed15b9cffc": {"Singaporean Chinese": 40}, "8eb9096b-f4be-4fbf-91a3-402621f6d7d2": {"Japanese": 45}, "902e88a3-8007-4ea4-9520-299190672fdf": {"Singaporean Chinese": 45}, "91f8d6ee-8ed5-40c8-9597-f0d87a9f9922": {"Singaporean Malay": 56}, "925ed908-cb3d-4eeb-8db9-cf8967de971d": {"Singaporean Malay": 59}, "95b09160-b9c3-4035-8263-205a4a11e118": {"Korean": 34}, "9c9d26f4-487c-46b2-98c2-51c17f1972e5": {"Singaporean Indian": 47}, "9cded2d7-90ec-4dcb-bb64-6e46ff06323a": {"Singaporean Chinese": 65}, "9f3fb493-13bd-4e80-9cd2-83948a26e01d": {"Thai": 39}, "a6c4ebc3-beac-4ebe-8e27-85afbe0d55b2": {"Japanese": 54}, "ac74f903-c5cb-42cc-a2c4-6241904081c3": {"Thai": 47}, "acc5bec2-dd3f-44c3-bc54-6746e0295f2f": {"Korean": 53}, "ad6e9dda-40b1-4ae8-9b29-2a64ddb8ab9f": {"Singaporean Chinese": 54}, "b9119f90-58cd-42ae-83f6-2f7f82827972": {"Singaporean Indian": 49}, "ba4b2831-5211-4c45-a814-467012f6c356": {"Korean": 47}, "ba7dd120-1236-43ec-ae73-1961577a71f0": {"Korean": 49}, "bb48421f-5cb1-4f12-b725-dcfa41bc700b": {"Japanese": 40}, "bc30a108-b78f-4157-93e2-90b661a3d639": {"Thai": 59}, "bc3f63cf-404c-4f5c-8e9b-15f00d830d84": {"Singaporean Indian": 47}, "bd5eaeae-ee8b-44c3-93d6-e639160df738": {"Singaporean Chinese": 49}, "c0eb5cbc-7a22-4e4a-bc48-f15219ea2d0e": {"Singaporean Malay": 39}, "c2b6c7fa-e925-4715-a0b8-cd02bd1d2469": {"Korean": 50}, "c818b1d0-12f3-4768-b395-daaf8f5fd70b": {"Singaporean Malay": 44}, "c8ee9b8a-793e-4712-bc91-0c9cd291a698": {"Singaporean Malay": 37}, "d43d2448-bf59-4267-a458-1ceb83096c67": {"Japanese": 49}, "daf47ff8-958c-4aa1-b50e-acb15f88279c": {"Singaporean Malay": 52}, "db0a8252-6f37-47d4-98d6-806b181c1520": {"Japanese": 38}, "dbb06e58-a137-4a92-bbaa-053a936de27c": {"Thai": 30}, "dc6ba966-a025-4222-a671-ffb5519a0a24": {"Korean": 42}, "de842ea6-cb26-47c3-8957-5e58c178c2a1": {"Singaporean Indian": 58}, "df470eeb-1e73-482a-a850-aa90c736f4cd": {"Singaporean Chinese": 50}, "e1c3cd5d-70b7-4eb1-8028-218da445dc3e": {"Singaporean Chinese": 44}, "e689732d-7e84-4467-ab20-b85678d81dd9": {"Singaporean Indian": 45}, "e6e2a3ba-84af-43b7-b913-0ad174393cae": {"Singaporean Indian": 42}, "ea8c3957-1abc-43b2-b412-93c104e8acbb": {"Singaporean Chinese": 52}, "ed813075-c243-46c8-bcc9-bd2f855dd332": {"Singaporean Malay": 47}, "f22affcb-67e9-458e-81e8-4f7c6fc2bcf1": {"Singaporean Indian": 38}, "f2b4f75b-4de2-4894-bdaa-3cbae7efc951": {"Korean": 49}, "f75482e2-85c9-414b-a2d3-fd6505fc3e0b": {"Korean": 53}, "f7b36e3c-39e1-4aac-88ce-12f31ef4bf33": {"Korean": 54}, "fab2de88-119e-40ea-b5c1-e7b616c8483d": {"Korean": 43}, "fef1f5a0-b108-435e-a754-3cc995daaa1f": {"Japanese": 52}, "ff9b156b-5ca7-4c1f-9a2d-32cc7d729713": {"Singaporean Chinese": 40}}, "batch_field": "library_id", "batches": 89, "group_field": "population_group", "groups": 6, "total_count": 4395, "zero_count_entries": 0}}

### stability UNKNOWN

- Prediction or embedding stability cannot be established. No tolerance was invented.
- Evidence experiments/CB-024-R1-aida-confirmatory/data_manifest.json
- Missing candidate.stability
- Missing reference.stability
- Details {"candidate": {}, "reference": {}}

### artifact_compatibility FAIL

- Embedding shapes differ, so direct geometry comparison is invalid.
- Evidence experiments/CB-024-R1-aida-confirmatory/embeddings.npz
- Details {"candidate": {"kind": "embedding", "shape": [4395, 256]}, "reference": {"kind": "embedding", "shape": [4395, 512]}}

## Failed checks

- gene_vocabulary
- input_scale
- checkpoint
- truncation
- label_compatibility
- artifact_compatibility

## Unknown checks

- manifest_completeness
- label_rejection
- donor_leakage
- pretraining_overlap
- batch_confounders
- stability

## Evidence supporting findings

- docs/preregistrations/cb024_r1_aida_confirmatory.md
- docs/provenance/pretraining_overlap_2026-12-22.md
- experiments/CB-024-R1-aida-confirmatory/data_manifest.json
- experiments/CB-024-R1-aida-confirmatory/embeddings.npz
- experiments/CB-024-R1-aida-confirmatory/label_gate.json
- experiments/CB-024-R1-aida-confirmatory/model_manifest.json
- experiments/CB-024-R1-aida-confirmatory/probabilities_full.npz
- experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz

## Confounders and limitations

- Recorded compatibility is not proof of biological validity.
- Missing evidence remains UNKNOWN and blocks a PASS disposition.
- Batch association does not prove causation.
- Label names do not prove identical biological meanings.

## Recommended corrective actions

- Supply the missing fields from source evidence before claiming compatibility.
- Resolve identifiers through explicit versioned mapping provenance or restrict the claim.
- Do not reuse outputs as if input scales matched. Reprocess under a documented common contract or bound the claim to pipeline comparison.
- Use the same verified checkpoint contract for direct comparison or state a bounded pipeline comparison.
- Report truncation burden and stability, use a validated longer context route, or restrict conclusions.
- Use a versioned complete label map and state excluded or unsupported states.

## Reproducibility information

Run identifier c22be238c53a47f4cdd33c7c4e4f6daa551df1ddbebce55602569cadbf2cd613.
Schema version 1.0.
Foundation inference run false. Network used false.

## Final disposition

FAIL.
