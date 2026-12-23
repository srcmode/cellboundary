# CB027 final validation report

## A. Execution summary

Transfer Preflight is a local manifest and saved artifact compatibility engine. It runs thirteen PASS, FAIL or UNKNOWN gates for manifest completeness, cell identity, gene vocabulary, input scale, checkpoint, truncation, label compatibility, label rejection, donor leakage, pretraining overlap, batch confounders, stability and artifact compatibility. It writes versioned JSON and Markdown, produces no trust score, and runs no foundation inference.

## B. Repository changes

Added `src/cellboundary/transfer_preflight.py`, `scripts/transfer_preflight.py`, `scripts/validate_cb027_transfer_preflight.py --output-dir results/cb027-validation`, `tests/test_transfer_preflight.py`, manifest and report schemas under `schemas`, CB027 documentation under `docs/transfer_preflight`, and real case outputs under `experiments/CB-027-transfer-preflight`. Historical experiment artifacts were not modified or deleted.

## C. Scientific validation

Identity validation reproduced 4395 cells and 47 donors. Embedding and probability source row identity matched the CB024-R1 sampling manifest exactly. Barcodes were unique and selected row index was contiguous. Cell identity gate passed.

CB011 fixed head random truncation flips reproduced at 7 Kang cells and 24 Wilk cells. Retrained head flips were 45 Kang cells and 83 Wilk cells. Truncation and stability gates failed in both cohorts.

CB014 repeat embeddings were exact for scGPT 24 by 512 and Geneformer 24 by 256. Stability gate passed. Overall disposition stayed UNKNOWN because historical manifests lack complete compatibility evidence.

scGPT and Geneformer direct embedding comparison failed. Pairwise mismatch gates were gene vocabulary, input scale, checkpoint and artifact compatibility. Shared burden gates were truncation and label compatibility. Unknown gates were manifest completeness, label rejection, donor leakage, pretraining overlap and stability.

## D. Failed checks

The failed real checks are intentional detections. CB011 truncation and stability failed. Cross model direct comparison failed. Identity case overall disposition failed because truncation and excluded labels bound unrestricted reuse, while cell identity itself passed.

Initial independent review failed the engine for false PASS risks. Reaudit failed remaining label order, donor remapping and schema divergence cases. Those cases were fixed and covered by adversarial fixture tests.

## E. Unknowns

Gene lists and vocabulary versions are not recorded uniformly in historical artifacts. Donor partitions are not recorded as one train and test contract in the validation manifests. Label rejection behaviour is not established. Pretraining overlap remains UNKNOWN for CB024-R1. Batch structure is not fully crossed by library and population group. CB014 stability covers only 24 Wilk pilot cells. CB011 stability covers random truncation replicates only.

## F. Independent review

Independent review challenged false PASS, false FAIL, UNKNOWN handling, leakage, traceability, reproducibility and unsupported claims. Final disposition after fixes is PASS WITH LIMITATIONS for the bounded slice. Residual limits are recorded in `review_notes.md`.

## G. Reproducibility

Run `PYTHONPATH=src .venv/bin/python -m unittest tests.test_transfer_preflight tests.test_reliability -v`.

Run `PYTHONPATH=src .venv/bin/python scripts/validate_cb027_transfer_preflight.py --output-dir results/cb027-validation`.

Run the full suite with `PYTHONPATH=src .venv/bin/python -m unittest discover -s tests`.

The full suite passed 210 tests after final fixes. Validation outputs record input hashes and deterministic run identifiers. Synthetic fixtures are software tests only and are not biological evidence.

## H. Remaining work

Before external use, add an AnnData or user dataset adapter only with explicit gene, donor, label and preprocessing provenance. Record full gene vocabularies and dictionary hashes in future manifests. Record donor partitions in a standard contract. Test with an external researcher workflow before claiming usability. Population holdout remains separate and needs authorisation.

## J. Execution boundary confirmation

No foundation inference, sampling, donor selection or population modelling ran. Nothing was pushed, published or sent externally. CB020 FAIL and frozen CB024-R1 results remain unchanged.
