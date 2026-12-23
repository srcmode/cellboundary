# CellBoundary Transfer Preflight

Transfer Preflight checks whether saved biological AI artifacts are compatible for a named reuse operation. It can build manifests automatically from local artifact metadata, or read existing versioned JSON manifests and recorded evidence. It does not run foundation models, train models, normalize data, contact external services, use telemetry or produce a trust score.

## Inspect one cohort against a known checkpoint

`cellboundary inspect cohort.h5ad --checkpoint scgpt-blood` is the
fastest entry point. The module and script equivalents are
`PYTHONPATH=src python3 -m cellboundary inspect cohort.h5ad --checkpoint scgpt-blood`
and `PYTHONPATH=src python3 scripts/cellboundary_inspect.py cohort.h5ad --checkpoint scgpt-blood`.

Inspect reads obs and var metadata, safe scalar uns metadata, and
detected genes per cell metadata. X count values are never opened.
Non scalar uns values are not read. Donor, label, batch, partition, and
n_genes columns are auto detected from common obs names and can be named
explicitly. Cell and donor identifiers are hashed. The command writes
`candidate_manifest.json`, `checkpoint_contract_manifest.json`,
`inspect_record.json`, `report.json`, and `report.md`, then exits 0 for
PASS, 10 for FAIL, or 11 for UNKNOWN.

Built in contracts are `scgpt-blood`, `scgpt-human`,
`geneformer-v1-10m`, and `geneformer-v2-104m`. Registry fields are
limited to verified contract facts with sources recorded in
`inspect_record.json`. Missing hashes, versions, or exact vocabulary
sizes stay missing and block PASS where the gate needs them.

Exact vocabulary overlap is computed only when `--checkpoint-vocab`
supplies a local vocab.json, JSON list, CSV, or text token list. No
verified vocabulary list is bundled, so overlap is UNKNOWN without that
file. HGNC alias mismatch is computed only when `--gene-mapping`
supplies a local source and target CSV. Expression scale is taken only
from scalar uns metadata or `--input-scale` and is otherwise UNKNOWN.
Total counts metadata distribution is reported as metadata only and does
not prove scale. Truncation exposure uses n_genes metadata against the
checkpoint gene token limit and is an upper bound when vocabulary
overlap is UNKNOWN, because genes outside the vocabulary would not enter
the sequence.

The reference manifest is a checkpoint contract template applied to the
same cohort identity, labels, batch, and partitions. It is not a second
measured artifact. A PASS would cover recorded contract fields only and
would not prove biological validity, correct labels, absent batch
effects, or absent pretraining overlap.

## Automatic manifest building and data boundary

One command builds both manifests and runs all thirteen gates.

`PYTHONPATH=src python3 scripts/transfer_preflight_auto.py --reference reference.h5ad --candidate candidate.h5ad --donor-column donor_id --label-column cell_type --batch-column batch --partition-column split --embedding-key X_scGPT --out-dir preflight-out`

For h5ad files the builder reads obs and var metadata only. It never reads X count values, raw values, layer values, obsm values or obsp values. Shape comes from obs and var index lengths. A selected obsm embedding entry contributes shape only. Uns values are not read. Only key names are recorded. Donor, label, batch, group, partition and detected genes per cell columns are read only when named on the command line. Known var identifier columns such as gene_ids and ensembl_id are detected from var column names. Use `--gene-id-column` to choose another column.

Cell, donor, partition and batch identifiers are HMAC hashed by default with a key generated for the run and never written to disk. A pair built in one command remains comparable. Raw cell barcodes and donor identifiers are not exported. `--identity-mode omit` exports no identity lists. `--identity-mode raw` exists only for trusted local work where raw identifiers are required. `--redacted` hashes gene and label strings and writes redacted JSON and Markdown reports beside the normal reports.

The builder derives cell order, donor assignment, train and test partitions, label vocabulary, gene identifiers, gene namespace, batch by group counts, artifact shape and truncation exposure. Truncation exposure needs `--genes-per-cell-column` and `--sequence-limit`. It uses detected genes metadata and never counts X. Optional `--gene-mapping` reads a local CSV with source and target identifier columns and records mapped, unmapped, ambiguous and Ensembl target mismatch counts. Unresolved mappings enter the manifest and fail the gene gate honestly.

Checkpoint, preprocessing scale and steps, label definitions, vocabulary versions, organism, dataset provenance and pretraining evidence cannot be derived safely from artifact metadata. Optional flags record them from source evidence. A checkpoint file can be hashed without loading weights. Anything not supplied stays unknown in the build record, is omitted from the manifest and blocks PASS. The build record lists every metadata path read, every class of data not read, available column names, unknown fields, hashes of gene and label vocabularies, donor count and partition hashes.

NPZ, CSV and parquet artifacts are supported. NPZ matrix shape comes from npy headers inside the archive. Matrix values are not loaded. Only named metadata arrays and known cell, gene and label vocabulary arrays are read. CSV parsing scans rows but retains only selected metadata, header and shape. Parquet reads schema, row count metadata and selected columns only.

This is the value beyond a short gene overlap script. The same run checks donor leakage across partitions and artifacts, label vocabulary drift, truncation burden, checkpoint and preprocessing contract, input scale, pretraining overlap evidence, batch by group confounding, stability evidence, cell order and artifact shape. Every gate returns PASS, FAIL or UNKNOWN with corrective actions. Exit codes are PASS 0, FAIL 10 and UNKNOWN 11 for CI.

## Inputs

Each manifest uses schema version 1.0 and an artifact identifier. Sections describe dataset, cells, genes, labels, preprocessing, model checkpoint, truncation, pretraining overlap, batch structure, stability, artifact shape and provenance. The schema is `schemas/transfer_preflight_manifest_v1.schema.json`. Missing scientific facts are allowed in the file and produce UNKNOWN gates. They are never filled by inference.

Gene identifiers must be explicit for a gene PASS. Similar names across namespaces are not treated as equivalent. Label definitions must be explicit for a label PASS. Identical label names alone are insufficient. Checkpoint identity requires recorded version, architecture, hash, training vocabulary, input dimension and preprocessing steps. Model name alone is insufficient.

## Install tiers

The core command line tool needs only Python 3.11 or newer standard library, with `PYTHONPATH=src`. Automatic h5ad inspection needs optional h5py from `requirements-manifest-builder.txt`. NPZ metadata inspection needs numpy. Parquet inspection needs optional pyarrow. Missing optional readers produce a clear install message and do not affect core preflight. Saved artifact validation additionally needs the minimal set in `requirements-preflight.txt` (numpy and pandas plus pandas companions including six, pinned except the tzdata lower bound, proved on Python 3.12.3). The full `requirements.txt` and foundation stack are not needed for either tier. Offline install of the minimal set still needs those wheels present locally.

## Command

Automatic flow is shown above. Build one manifest only with `scripts/build_preflight_manifest.py --input artifact.h5ad --out manifest.json --record-out build_record.json` plus the same metadata column flags.

Existing manifests run from the repository root with the repository environment.

`PYTHONPATH=src .venv/bin/python scripts/transfer_preflight.py --reference reference.json --candidate candidate.json --operation direct_embedding_comparison --json-out report.json --markdown-out report.md`

The default operation is direct embedding comparison. Recognised operations are direct_embedding_comparison, saved_probability_reuse and bounded_pipeline_comparison. Unknown operations are rejected. Checkpoint differences produce UNKNOWN for bounded operations rather than an assumed pass. Direct embedding comparison fails when checkpoint contract, input scale or embedding shape differs. Exit code is 0 for PASS, 10 for FAIL and 11 for UNKNOWN. Input and output paths must be distinct.

## Outputs

JSON follows `schemas/transfer_preflight_report_v1_2.schema.json for engine 1.2 reports. Legacy 1.1 and 1.0 reports remain readable by validate_report`. It contains deterministic run identifier, input artifact identifiers and hashes when supplied by the command, thirteen gates, evidence references, missing information, warnings and reproducibility information.

Every gate is PASS, FAIL or UNKNOWN. Overall disposition is FAIL if any gate fails, otherwise UNKNOWN if any gate is unknown, otherwise PASS. Markdown contains summary, inputs, findings, failed checks, unknown checks, evidence, limitations, corrective actions, reproducibility and overall result.

## Gate meaning

Manifest completeness checks required recorded fields. Cell identity checks unique identical ordered identifiers. Gene vocabulary checks namespace, version, explicit identifiers, duplicates, missing genes and order. Input scale checks documented scale only. Checkpoint checks recorded contract fields. Truncation fails when truncated cells or truncation label flips are recorded. Label compatibility checks vocabulary, definitions, mapping version, excluded and unlisted labels. Label rejection checks recorded abstention support. Donor leakage checks recorded partition donor and cell overlap. Pretraining overlap passes only with recorded evidence of no overlap. Batch confounding checks recorded batch by group crossing and does not prove absence of batch effects. Stability passes only for exact repeats or differences within a recorded tolerance and no label flips. Artifact compatibility checks kind and shape for the named operation.

## Limits

A PASS is limited to recorded fields and the named operation. It is not proof of biological validity, correct labels, absent batch effects, absent pretraining overlap beyond recorded evidence, or commercial value. A FAIL for direct embedding comparison does not forbid a separately bounded pipeline comparison. UNKNOWN blocks a PASS disposition.

## Reproduction

Run fixture tests with `PYTHONPATH=src .venv/bin/python -m unittest tests.test_transfer_preflight tests.test_manifest_builder tests.test_reliability -v`.

Run real saved artifact validation with `PYTHONPATH=src .venv/bin/python scripts/validate_cb027_transfer_preflight.py --output-dir results/cb027-validation`.

Outputs are written under `experiments/CB-027-transfer-preflight`. Input hashes are recorded in each case report and in `validation_results.json`. The validation script asserts 4395 cells, 47 donors, CB011 flips of 7 Kang and 24 Wilk cells, CB014 exact repeats, and cross model direct comparison FAIL.

## Performance evidence companion

The performance evidence companion adds `cellboundary.performance_evidence` as a separate companion for saved probabilities. It does not change the thirteen gate report or its schema. It requires candidate probabilities, baseline probabilities, labels, donor identifiers, cell identifiers, class names and a decision rule recorded before results. Identical rows and rule timing and split roles are recorded assertions unless an outer validation script checks them against saved artifacts. Missing evidence gives UNKNOWN. Malformed evidence raises an input error. A post hoc rule blocks PASS but does not hide a descriptive FAIL. PASS also needs at least ten donors and at least twenty cells per donor and bounded tolerances and one candidate family size. Baseline PASS requires the donor bootstrap interval to support non inferiority within the recorded material margin. Material donor mean disadvantage with an interval below zero gives FAIL. Calibration PASS requires recorded tolerances for equal width and equal count top label ECE, classwise ECE macro and per class maximum, donor ECE q90 and maximum, log loss ratio, Brier ratio, exact and near saturation error rates, balanced accuracy, per class recall and minimum class support. Calibration disposition is a point estimate disposition with no donor clustered interval. Unknown decision rule fields are rejected.

Metric definitions are named in every report. Brier sum over classes and Brier average over classes are separate fields because historical CB024-R1 Brier divides by class count. Top label ECE is reported with equal width and equal count bins. Classwise ECE and donor ECE distribution are reported because one pooled ECE value can hide class and donor structure. Scope is one candidate against one baseline. Multiple candidate familywise error needs a separate recorded multiplicity rule.

CB024-R1 scGPT and Geneformer fail baseline comparison against logistic regression. Calibration stays UNKNOWN because calibration tolerances were not frozen before results. Census hosted embedding manifests stay UNKNOWN because probabilities, labels, donor identifiers, baseline and decision rule are absent. This companion is packaged evidence completeness and refusal. Baseline checking and calibration checking are prior art and are not claimed as new methods.

The performance evidence CLI adds `scripts/performance_evidence.py` and `schemas/performance_evidence_report_v1.schema.json`. The CLI reads one strict JSON bundle with candidate and baseline probabilities, labels, donor and cell identifiers, classes, decision rule and evidence references. Duplicate keys and non standard constants and unknown keys are input errors with exit code 2. PASS exits 0, FAIL exits 10 and UNKNOWN exits 11. Output must not already exist. Structural report validation does not prove authenticity.
