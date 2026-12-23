# CB011 validation report

Source artifact `experiments/CB-011-truncation-sensitivity/probabilities_full.npz` was read without modification. Reference fixed head probabilities were compared with five random truncation replicate fixed head probabilities for each cohort using saved outputs only.

Kang contained 2567 cells. Seven cells flipped label in at least one replicate. The any replicate flip rate was 0.0027269. The dataset manifest records 47 truncated Kang cells.

Wilk contained 2100 cells. Twenty four cells flipped label in at least one replicate. The any replicate flip rate was 0.0114286. The dataset manifest records 612 truncated Wilk cells.

Transfer Preflight returned FAIL for truncation and FAIL for stability in both cohorts. Overall disposition was FAIL. This recovers the established truncation related label instability.

Headline flips use the fixed head. Retrained head flips were larger, 45 Kang cells and 83 Wilk cells in any replicate, and are recorded in the validation summary. The result covers random truncation replicates only. It does not establish instability under every preprocessing route, retrained head, checkpoint or cohort. Software detection is separate from biological interpretation.

Machine readable evidence is `experiments/CB-027-transfer-preflight/validation_results.json`. Case reports are under `experiments/CB-027-transfer-preflight/cb011-kang` and `experiments/CB-027-transfer-preflight/cb011-wilk`.
