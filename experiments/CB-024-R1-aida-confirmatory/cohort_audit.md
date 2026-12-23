# CB025 independent cohort audit

Overall verdict PASS_WITH_LIMITATIONS.

- disk_floor PASS
- asset_hash PASS
- preregistration_hash PASS
- label_gate_hash PASS
- complete_35_label_gate PASS
- 47_donor_slots PASS
- allocation PASS
- donor_uniqueness PASS
- eligibility PASS
- selection_recomputation PASS
- prior_donor_disjointness PASS
- library_disjointness PASS
- sample_disjointness PASS
- sampling_cap PASS
- barcode_identity PASS
- source_metadata_identity PASS
- raw_integer_counts PASS
- provenance_traceability PASS
- leakage_controls PASS_WITH_LIMITATIONS
- cb020_fail_preserved PASS

Sampled cohort is 47 donors and 4395 cells.
Allocation is {'JP': 10, 'KR': 11, 'SG': 22, 'TH': 4}.
Cells by country are {'JP': 938, 'KR': 1041, 'SG': 2051, 'TH': 365}.
Cells by broad label are {'B cells': 564, 'CD14 monocytes': 564, 'CD4 T cells': 564, 'CD8 T cells': 564, 'FCGR3A monocytes': 558, 'NK cells': 564, 'dendritic cells': 549, 'platelet or megakaryocyte lineage': 468}.

Leakage controls pass with limitations. Donors and samples and barcode sample pairs are disjoint from CB015 and CB018. Libraries are disjoint inside R1. Sampled library overlap with prior work is {'CB015': 37, 'CB018': 37}. New donors do not guarantee new library sets or batches.

Singapore contributes 22 of 47 donors. Country results remain descriptive only. Private pretraining exposure cannot be excluded.

No embeddings were extracted. No model was run. No performance was inspected.
Model execution is outside this audit. The cohort gate must pass first.
CB020 FAIL remains unchanged.
