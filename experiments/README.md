# Experiment index

This folder is the research record, not the tool. If you came to run
CellBoundary, you do not need anything here: go back to the
[main README](../README.md#start-here) and take the sparse checkout
described there. This folder and `results/` are most of the repository's
download size.

If you came to review the evidence, start here rather than browsing
folders. Each experiment folder normally contains an
`analysis_report.md` (read this first), `experiment_metadata.json`,
dataset and model manifests, `metrics.json`, and the saved predictions
or embeddings where size allows. Limitations and audit verdicts are
stated in the report for that experiment.

Negative results stay in this index. Flawed analyses stay too, labelled
as flawed, with the corrected rerun listed as its own experiment.
Deleting them would make the record look cleaner and mean less.

## Index

| Experiment | What it asked |
| --- | --- |
| [CB-001](CB-001/) | Uncertainty and failure structure in PBMC cell-type annotation |
| [CB-002](CB-002/) | Donor-held-out uncertainty and failure structure in an independent PBMC cohort (Kang) |
| [CB-003](CB-003/) | Donor-held-out uncertainty in healthy multi-donor PBMCs (Wilk) |
| [CB-004](CB-004/) | Geneformer V1-10M frozen embeddings vs logistic baseline under identical donor-held-out splits |
| [CB-005](CB-005/) | Context-shift decomposition in Geneformer embedding space |
| [CB-006](CB-006/) | Counterfactual IFN-beta perturbation reliability |
| [CB-007](CB-007/) | Mechanistic marker-deletion consistency |
| [CB-008](CB-008/) | Failure geometry in embedding space |
| [CB-009](CB-009/) | Calibration and conformal prediction under donor shift |
| [CB-010](CB-010/) | scGPT blood frozen embeddings versus logistic and Geneformer under identical donor-held-out splits |
| [CB-010-validation](CB-010-validation/) | Official-parity, pretraining-overlap and audit checks for CB-010 |
| [CB-011-truncation-sensitivity](CB-011-truncation-sensitivity/) | How gene truncation changes cohort accuracy and individual cell calls |
| [CB-012-runtime-benchmark](CB-012-runtime-benchmark/) | Runtime and memory benchmark before the unseen-cohort pilot |
| [CB-013-aida-acquisition-verification](CB-013-aida-acquisition-verification/) | AIDA acquisition-time verification |
| [CB-014-runtime-reproducibility](CB-014-runtime-reproducibility/) | Runtime scaling and reproducibility |
| [CB-015-aida-unseen-pilot](CB-015-aida-unseen-pilot/) | AIDA bounded unseen-cohort pilot. Audit verdict REQUIRES_REVISION: the B-cell map omitted two memory B labels. See CB-018 |
| [CB-016-cb003-clean-rerun](CB-016-cb003-clean-rerun/) | Preregistered clean rerun of the CB-003 Wilk evaluation |
| [CB-017-leave-cohort-out](CB-017-leave-cohort-out/) | Leave-cohort-out linear-head transfer of frozen scGPT and Geneformer embeddings |
| [CB-018-cb015-corrected-b-sensitivity](CB-018-cb015-corrected-b-sensitivity/) | CB-015 with the corrected B-cell map, as a post hoc sensitivity check |
| [CB-019-cb007-corrected-marker-deletion](CB-019-cb007-corrected-marker-deletion/) | Corrected CB-007 marker-deletion rerun |
| [CB-020-cb009-corrected-conformal](CB-020-cb009-corrected-conformal/) | Corrected CB-009 conformal rerun. Remains FAIL on an unchanged reproduction check |
| [CB-021-aida-reliability](CB-021-aida-reliability/) | AIDA reliability analysis of the CB-018 artifacts |
| [CB-022-cb009-corrected-conformal-rerun](CB-022-cb009-corrected-conformal-rerun/) | CB-009 conformal rerun with tighter claim wording |
| [CB-023-cb009-corrected-conformal-claim-bounded](CB-023-cb009-corrected-conformal-claim-bounded/) | Claim-bounded CB-009 conformal rerun |
| [CB-024-aida-confirmatory](CB-024-aida-confirmatory/) | Confirmatory AIDA allocation that stopped before sampling: infeasible under the frozen library rule |
| [CB-024-R1-aida-confirmatory](CB-024-R1-aida-confirmatory/) | Confirmatory AIDA donor-held-out foundation-model comparison, 47 donors |
| [CB-027-transfer-preflight](CB-027-transfer-preflight/) | Transfer Preflight run on real saved artifact pairs from CB-011, CB-014 and CB-024-R1 |
| [audit-1](audit-1/) | Clean rerun of CB-001 and CB-002 |

## Reading a result

Read the claim with its limits. The main README summarises
[what the experiments found](../README.md#what-the-experiments-found)
and the [limitations](../README.md#limitations) that apply across
cohorts, including pretraining overlap, annotation-derived labels and
bounded per-donor pilots. A result in one folder does not override a
correction in a later folder: follow the corrected rerun where one
exists.
