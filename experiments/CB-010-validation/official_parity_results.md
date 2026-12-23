# CB010 official scGPT parity results

Started UTC 2026-12-21T12:30:53.517272+00:00. Finished UTC 2026-12-21T12:32:54.518237+00:00. Runtime seconds 121.00.

## Verdict

Identical tensor parity FAIL_OR_NOT_ESTABLISHED. Official end to end status FAILED. Full cohort extraction remains NO GO until audit and other validation gates pass.

## Fixed cells and CB010 reconstruction

Fixed real pilot cells 32. Local reconstruction versus saved CB010 embeddings median cosine 1.000000000000, minimum cosine 1.000000000000, maximum normalized absolute difference 1.13375044575e-07.
Donor fold head reproduction matched 32 of 32 saved predictions. Maximum confidence difference 0.030777096774.

## Tier 1 identical tensors

Failed with ImportError. pyarrow requires NumPy 2.0 or newer, found 1.26.4

## Tier 2 official end to end

Failed with ImportError. pyarrow requires NumPy 2.0 or newer, found 1.26.4

## Artifacts

official_parity_results.json contains tensor accounting, per cell metrics, preprocessing details, failures, and limitations.
official_parity_embeddings.npz contains CB010 tensors and embeddings plus official embeddings when execution succeeded.
official_parity_predictions.csv contains per cell prediction and confidence comparisons.
official_parity_run.log contains install and execution logs.

## Limitations

Official CPU fallback uses PyTorch TransformerEncoderLayer. Its feed forward activation differs from the flash path and CB010 encoder, so identical tensor failure can reflect official backend semantics rather than checkpoint mapping error.
Tier 2 official preprocessing does not collapse duplicate gene symbols and does not expose token IDs or binned values through embed_data.
No CB010 artifact, original encoder, or main branch file was modified by this script.

## Installation and blocker

Official repository https://github.com/bowang-lab/scGPT at commit cebd6fae655b9c585a4807daa3ac31bb764f06b4. Package version 0.2.5. Checkpoint best_model.pt SHA256 56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41.

Attempt 1 full pinned install without fa2 succeeded, then import failed because IPython was missing. Attempt 2 pinned no deps install and specified import closure install succeeded, including IPython 9.19.1. Final import failed because pyarrow 27.0.0 requires NumPy 2.0 or newer and the isolated environment reused NumPy 1.26.4. The import chain was scgpt package init to scbank to datasets to pyarrow. Both permitted installation attempts are used, so no further package change was made and no substitute implementation was used.

GELU versus ReLU was not tested. CB010 and official flash path use ReLU. Official CPU fallback uses GELU according to feasibility inspection. Activations were not changed.

Gate summary. Official import fail. Tier 1 not executed. Tier 2 not executed. CB010 tensor reconstruction pass. Donor fold head predictions reproduced 32 of 32. Full cohort extraction NO GO pending Scientific Auditor and validation gates.
