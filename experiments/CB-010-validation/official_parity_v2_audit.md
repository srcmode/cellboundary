# CB010 official parity v2 independent review

## Verdict

PASS_WITH_LIMITATIONS

Tier 1 identical tensor encoder parity is established. Tier 2 official helper execution is established, but end to end preprocessing equivalence is not established. Truncation sensitivity may proceed under the prespecified CB010 pipeline design. Full cohort extraction remains NO GO.

## Scope

Audited branch research/cb010-validation at commit 4dab803. Inspected parity v2 report, JSON, execution log, embeddings, predictions CSV, runner script, backlog, operational status, prior parity artifacts, and historical CB010 artifacts. No inference was rerun. No packages were installed. Only this audit report and its JSON companion were written.

## Independent recomputation

Local reconstruction versus saved CB010 embeddings recomputed median cosine 0.9999999999999999, minimum cosine 0.9999999999999886, maximum normalized absolute difference 1.1337504457475944e-07.

Tier 1 raw CLS recomputed median cosine 0.9999999999999901, minimum cosine 0.9999999999999759, raw maximum absolute difference 3.814697265625e-06, median relative L2 1.405918672862946e-07, maximum relative L2 2.1981842431925052e-07. Raw norm ranges matched report at about 21.758 to 21.808 in both implementations.

Tier 1 normalized CLS recomputed median cosine 0.9999999999999898, minimum cosine 0.9999999999999717, maximum normalized absolute difference 1.8020903691517987e-07, median relative L2 1.4234658882475769e-07. This passes prespecified median cosine at least 0.999 and maximum normalized absolute difference at most 0.001 by wide margins.

Tier 2 versus CB010 local normalized embeddings recomputed median cosine 0.9978224192064826, minimum cosine 0.9924800924422378, maximum normalized absolute difference 0.03306701871237938, median relative L2 0.06598349502123207, maximum relative L2 0.12263692394839625. Reported Tier 2 values reproduce.

CSV fixed cell order matches JSON fixed cells. CSV Tier 1 and Tier 2 cosine columns match recomputation from saved embeddings within float32 rounding, maximum absolute discrepancies 2.2543089861493115e-07 and 1.2126481097052277e-07.

## Prediction and confidence audit

Reproduced donor fold heads matched saved predictions 32 of 32. Maximum reproduced confidence difference against saved was 0.02816706898388066, median 2.619620586546967e-05. This exceeds prespecified 0.000002 tolerance and remains a solver stack limitation, not encoder parity failure.

Tier 1 matched saved predictions 32 of 32 and reproduced predictions 32 of 32. Maximum Tier 1 confidence difference against saved was 0.028167963053552292. Against reproduced heads in same solver stack, maximum was 1.4901161194402768e-06 and median was 1.1102230246251565e-16. Same stack comparison isolates encoder effect and passes confidence tolerance.

Tier 2 matched saved and reproduced predictions 30 of 32. Maximum confidence difference against saved was 0.21474403146070553, median 0.0009617805645263933. Against reproduced heads, maximum was 0.20957040786743164. Both mismatches were truncated Kang CD14 positive monocytes where saved prediction was FCGR3A positive monocytes and Tier 2 prediction was true label CD14 positive monocytes. Tier 2 non truncated cells matched 16 of 16. Tier 2 truncated cells matched 14 of 16. Kang matched 14 of 16 and Wilk matched 16 of 16.

## Tensor accounting and activation

JSON accounting contains 163 checkpoint tensors. Of these, 159 are present, shape matched, and exact after official load. All 153 encoder tensors are present, shape matched, and exact. Four missing non encoder tensors are flag_encoder.weight and three mvc_decoder tensors because official model was constructed without those paths. Ten official cls_decoder tensors are extra. This accounting is internally consistent and sufficient for CLS encoder parity.

Executed official model inspection recorded TransformerEncoderLayer activation as relu in torch 2.8.0+cpu, use_fast_transformer false, activation_changed false. Earlier GELU concern is corrected for this executed stack. No activation patching is evidenced in script. Claim must stay bounded to pinned official commit cebd6fae655b9c585a4807daa3ac31bb764f06b4, scGPT 0.2.5, torch 2.8.0+cpu, and CPU fallback path.

## Preprocessing explanation audit

Tier 1 isolates encoder because identical CB010 gene IDs, binned values, and padding mask were supplied to both encoders. Encoder parity conclusion is strong.

Tier 2 is not pure official preprocessing from raw counts. Script custom scales original columns by collapsed vocabulary total to 10000, applies log1p, filters vocabulary columns, retains duplicate gene columns and original order, then calls official get_batch_cell_embeddings. Recording wrapper only observes tensors passed to official _encode and calls original method unchanged. Seeds were fixed before each cohort call and captured tensors preserved.

Tier 2 differences cannot be attributed only to stochastic tie spreading and truncation sampling from saved evidence. Non truncated cells still had median cosine 0.9975480269768591. Shared token binned values differed materially. Exact bin fraction was 0.15215206833026293 for non truncated shared tokens and 0.1601363881079141 for truncated shared tokens. Median absolute bin difference was 6 for non truncated and 6 for truncated shared tokens. Duplicate handling, binning population, tie spreading, gene order, and truncation sampling remain jointly confounded. Report wording that Tier 2 differences reflect official preprocessing is directionally plausible but not fully decomposed.

This limitation does not block truncation sensitivity inside CB010 pipeline because Tier 1 proves encoder implementation parity on identical tensors and sensitivity question concerns CB010 sequence sampling arms. Sensitivity must not claim official end to end equivalence. It should prespecify whether official helper preprocessing is a separate arm or outside scope.

## Historical artifact integrity

All nine historical CB010 artifacts and five prior parity artifacts checked by SHA256 against commit fa317f6 were unchanged. Parity v2 commit diff contains no CB010 historical artifact, original encoder, or prior parity artifact modification. Checkpoint best_model.pt SHA256 recorded in JSON and log matches known value 56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41.

## Backlog and status


## Tests

Full test suite command PYTHONPATH=src .venv/bin/python -m unittest discover -s tests passed 58 tests.

## Limitations

Only 32 fixed real pilot cells were tested. Tier 2 preprocessing effects are not decomposed. Solver stack confidence reproduction against saved CB010 exceeds prespecified tolerance, although same stack Tier 1 comparison passes. Official parity is bounded to pinned commit, package, torch version, CPU fallback, checkpoint, and CLS encoder path. Pretraining overlap, truncation sensitivity, unseen cohort provenance, runtime benchmark, and full cohort extraction gates remain separate.

## Decision

PASS_WITH_LIMITATIONS. Truncation sensitivity may proceed. Full cohort extraction remains NO GO until truncation sensitivity, acquisition verification, runtime benchmark, and independent review gates pass.
