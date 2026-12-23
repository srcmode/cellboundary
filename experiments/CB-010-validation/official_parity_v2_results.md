# CB010 official scGPT parity v2 results

Started UTC 2026-12-21T13:16:13.574780+00:00. Finished UTC 2026-12-21T13:24:17.531561+00:00. Runtime seconds 483.96.

## Verdict

Identical tensor parity PASS. Official end to end status EXECUTED. Full cohort extraction remains NO GO until audit and other validation gates pass.

## Fixed cells and CB010 reconstruction

Fixed real pilot cells 32. Local reconstruction versus saved CB010 embeddings median cosine 1.000000000000, minimum cosine 1.000000000000, maximum normalized absolute difference 1.13375044575e-07.
Donor fold head reproduction matched 32 of 32 saved predictions. Maximum confidence difference 0.0281670689839.

## Tier 1 identical tensors

Gate pass True. Encoder tensors exact 153 of 153.
Median cosine 1.000000000000. Minimum cosine 1.000000000000. Maximum normalized absolute difference 1.80209036915e-07. Median normalized relative L2 1.42346588825e-07.
Prediction agreement 32 of 32. Maximum confidence difference 0.0281679630536. Median confidence difference 2.61962058655e-05.

## Tier 2 official end to end

Median cosine versus CB010 0.997822419206. Minimum cosine 0.992480092442. Maximum normalized absolute difference 0.0330670187124.
Prediction agreement 30 of 32. Maximum confidence difference 0.214744031461. Median confidence difference 0.000961780564526.

## Artifacts

official_parity_v2_results.json contains tensor accounting, per cell metrics, preprocessing details, failures, and limitations.
official_parity_v2_embeddings.npz contains CB010 tensors and embeddings plus official embeddings when execution succeeded.
official_parity_v2_predictions.csv contains per cell prediction and confidence comparisons.
official_parity_second_run.log contains install and execution logs.

## Limitations

Official CPU fallback uses PyTorch TransformerEncoderLayer with ReLU activation in torch 2.8.0+cpu, matching CB010 and flash path activation. Earlier GELU concern was not borne out in executed official model inspection. Activation was not changed.
Tier 2 uses official get_batch_cell_embeddings with captured token IDs and binned values. Duplicate gene symbols are not collapsed by official helper, unlike CB010.
No CB010 artifact, original encoder, or main branch file was modified by this script.

## Protocol decision environment and activation finding

One new bounded official parity environment was used on 2026-12-21. One disposable isolated environment was created at .cb010-official-parity-v2-venv with no system site packages. Official repository https://github.com/bowang-lab/scGPT commit cebd6fae655b9c585a4807daa3ac31bb764f06b4 package 0.2.5. Checkpoint best_model.pt SHA256 56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41.

Pinned stack Python 3.12.3, torch 2.8.0+cpu, NumPy 2.3.5, pyarrow 22.0.0, pandas 2.3.3, SciPy 1.17.1, scikit-learn 1.9.1, anndata 0.12.19, scanpy 1.11.5, datasets 2.21.0, numba 0.68.1. Prior NumPy and pyarrow clash is fixed by NumPy 2 stack. Full declared official dependencies plus IPython were installed with constraints. First torch wheel download timed out and was retried in same environment with longer timeout.

Tensor accounting checkpoint 163 tensors, official state 169 tensors, encoder checkpoint tensors 153, present 153, shape match 153, exact after load 153. All checkpoint tensors present and exact 159. Missing non encoder tensors are flag_encoder.weight and three mvc_decoder tensors because official model was constructed without MVC and flag encoder. Official extra tensors are ten cls_decoder tensors.

Tier 1 raw CLS norms ranged about 21.758 to 21.808 in both implementations. Raw maximum absolute difference 3.81469726563e-06. Raw relative L2 median 1.51432628885e-07 and maximum 2.48794106369e-07. Normalized median cosine 1.000000000000, minimum cosine 1.000000000000, maximum normalized absolute difference 1.80209036915e-07.

Head reproduction in pinned v2 solver stack matched 32 of 32 saved predictions. Maximum reproduced confidence difference against saved was 0.0281670689839, above prespecified 0.000002 tolerance and consistent with solver stack difference from original CB010. Tier 1 official predictions matched saved and reproduced predictions 32 of 32. Tier 1 maximum confidence difference against reproduced was 1.49011611944e-06. Tier 2 official predictions matched saved and reproduced predictions 30 of 32. Tier 2 maximum confidence difference against reproduced was 0.209570407867.

Tier 2 captured official token IDs, binned values, retained tokens, and padding for both cohorts. Kang captured batch shape 16 by 1200 with 4442 padding tokens. Wilk captured batch shape 16 by 1200 with 2816 padding tokens. Tier 2 differences reflect official preprocessing, duplicate gene handling, stochastic tie spreading and truncation sampling, and gene order, not encoder tensor mismatch. Tier 1 identical tensors isolate encoder parity and pass.

Full cohort extraction remains NO GO until truncation sensitivity, unseen cohort provenance, runtime benchmark, and independent review gates pass.
