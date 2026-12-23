# CB010 official scGPT parity feasibility

Date: 2026-12-21  
Branch: `research/cb010-validation`  
Repository head inspected: `73fb497a3ccbdb29e85e2bda5572a958204ad0e0`

## Verdict

**CONDITIONAL GO for bounded official CPU parity execution. NO-GO for claiming parity yet.**

FlashAttention is not required for the official CPU route. Current official code supports `TransformerModel(use_fast_transformer=False)` and `load_pretrained` renames checkpoint `self_attn.Wqkv.*` tensors to PyTorch `MultiheadAttention` `self_attn.in_proj_*` tensors. That makes a small real-cell CPU comparison feasible in principle.

Execution was not completed in this feasibility pass. The cloned official code triggered an execution-risk gate, so it was not installed, imported, patched, or executed pending a separate protocol decision. The current repository environment also lacks the official package import closure. This report therefore proves the route and blockers, not numerical parity.

A major semantic caveat must be tested rather than assumed away. The official flash layer and CB010 encoder use ReLU feed-forward activation. The official non-flash fallback uses PyTorch `TransformerEncoderLayer`, whose default activation is GELU. CPU fallback may therefore differ materially from both the flash path and CB010 even when every checkpoint tensor loads correctly.

## Official source inspected

- Repository: https://github.com/bowang-lab/scGPT
- Pinned commit: `cebd6fae655b9c585a4807daa3ac31bb764f06b4`
- `pyproject.toml` version: `0.2.5`
- PyPI version identified: `0.2.4`
- Recommended source: pinned git commit, not PyPI 0.2.4, because the inspected commit contains the current flash-attention compatibility and vocabulary fallback code.
- Official README states flash-attention is optional and pretrained weights can load on PyTorch CPU, GPU, and flash-attn backends through `load_pretrained`.
- Official `embed_data` defaults to CUDA and fast transformer, but accepts `device="cpu"` and `use_fast_transformer=False`. If CUDA is requested and unavailable, it falls back to CPU with a warning.
- Official `TransformerModel` warns and falls back to PyTorch transformer when fast transformer is requested but flash-attn is unavailable.

## Checkpoint compatibility

Checkpoint directory: `data/raw/cb010`

| File | SHA256 |
|---|---|
| `args.json` | `1e7f50dd1229e9901a330e6ca1b6d1810748bfe37bca396a30407f742f50942c` |
| `vocab.json` | `9b8df99caf1da1d58f0b7c7f871c64b75f2c5fba256d1f18fe14b29c4529e64c` |
| `best_model.pt` | `56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41` |

The checkpoint has 163 tensors and 38,979,073 parameters. Attention tensors use direct flash layout, for example `transformer_encoder.layers.0.self_attn.Wqkv.weight` with shape `1536 x 512` and `out_proj.weight` with shape `512 x 512`.

Relevant config values are 12 layers, 8 heads, embedding width 512, feed-forward width 512, dropout 0.2, 51 bins, maximum sequence length 1200, continuous input embedding, fast transformer true, pre-norm false, pad token `<pad>`, pad value -2, and vocabulary size 36574.

Official non-flash loading renames direct or wrapped `Wqkv` keys to `in_proj_` and wrapped `out_proj` keys to `out_proj`. The parity script must explicitly verify all 153 encoder tensors used by CB010 load with matching shapes. Official `load_pretrained` is non-strict by default and silently filters missing or shape-mismatched tensors, so its return alone is not evidence.

Official `embed_data` hardcodes `do_mvc=True` and constructs a classification decoder. Checkpoint args record `MVC=false`, and the checkpoint has no `cls_decoder` tensors. Those modules should not affect `_encode`, but missing and unexpected key accounting must disclose them.

## Local environment

- Python 3.12.3 on Linux x86_64
- PyTorch 2.4.1+cpu
- NumPy 1.26.4
- SciPy 1.11.4
- pandas 2.1.4
- scikit-learn 1.9.1
- tqdm 4.70.2
- CUDA unavailable
- 4 CPU threads
- 7.8 GiB RAM
- `/tmp` free space about 482 MiB

Missing packages include anndata, scanpy, scvi-tools, datasets, numba, umap-learn, leidenalg, scib, cell-gears, orbax, flash-attn, and einops. No Python 3.10 or 3.11 interpreter was found.

## Dependency and install assessment

Declared core dependencies at the pinned commit are pandas, pyarrow at least 22, scvi-tools at least 0.16 and below 1.0, scanpy at least 1.9.1 and below 2.0, torch at least 1.13, numba, scikit-misc, umap-learn, leidenalg, datasets at least 2.20 and below 3, typing-extensions, scib, cell-gears below 0.0.3, and orbax below 0.1.8. The optional `fa2` extra adds torch at least 2.2, flash-attn at least 2.8, and einops.

Do not install the `fa2` extra for CPU parity. FlashAttention requires CUDA. The official CPU fallback is the correct route.

Dependency risks are substantial:

1. Full installation pulls old capped scvi-tools, datasets, cell-gears, and orbax beside pyarrow at least 22. Resolver or binary-wheel failure on Python 3.12 is plausible and remains untested.
2. Package `__init__` eagerly imports model, tokenizer, scbank, utils, tasks, and trainer. Even a direct model import therefore needs scanpy, anndata, datasets, numba, matplotlib, IPython, networkx, seaborn, requests, and typing-extensions in the import closure.
3. `/tmp` has only about 482 MiB free. A full isolated install there is not credible. Use a workspace-backed ignored environment or a system-site-packages venv that reuses the existing CPU torch stack.
4. PyPI 0.2.4 is older than the inspected git code and should not be substituted silently.

### Exact bounded route after protocol decision

1. Create an isolated workspace-backed environment with `--system-site-packages` to reuse torch 2.4.1+cpu, NumPy, SciPy, pandas, scikit-learn, and tqdm.
2. Attempt 1, maximum 20 minutes: install the pinned official commit without the `fa2` extra using `pip install --no-cache-dir git+https://github.com/bowang-lab/scGPT.git@cebd6fae655b9c585a4807daa3ac31bb764f06b4`. Record resolver output and `pip freeze`.
3. Attempt 2 only if Attempt 1 fails: install the same pinned commit with `--no-deps`, then install only the import closure: anndata, scanpy, datasets, numba, typing-extensions, matplotlib, ipython, networkx, seaborn, and requests. Record every resolved version. This changes peripheral dependencies only and does not patch official model code.
4. Stop after the second failure. Preserve both logs. Do not keep retrying or silently patch official code.
5. Construct the official model on CPU with `use_fast_transformer=False`, load through official `load_pretrained`, set eval mode, disable gradients, and verify tensor mapping explicitly.

## Commands and failures in this pass

Commands run:

- `git clone --depth 1 https://github.com/bowang-lab/scGPT.git build/scgpt_official_parity`
- Official clone head verified as `cebd6fae655b9c585a4807daa3ac31bb764f06b4`
- Repository venv module probe for the current scientific stack and official dependencies
- Checkpoint tensor, shape, parameter, and SHA256 inspection using `torch.load(..., weights_only=True)`
- Deterministic fixed-cell selection from CB010 predictions and the real Kang and Wilk loaders

Failures and blockers:

- Official install and import were not attempted after the execution-risk gate required a separate protocol decision.
- Current repository environment cannot import official scGPT because the import closure is missing.
- FlashAttention cannot run locally because CUDA is unavailable and flash-attn is not installed.
- No CB010 artifact, original encoder, or main branch file was modified.

## Parity script design

### Tier 1: identical tensors

Feed identical CB010 gene ID, binned value, and padding-mask tensors to the CB010 encoder and official `TransformerModel._encode`. This isolates architecture and checkpoint loading from preprocessing.

Record loaded, missing, and unexpected tensors; CLS cosine similarity; maximum absolute difference; relative L2 difference; and differences before and after L2 normalization.

Proposed gate: all 153 encoder tensors load, median CLS cosine at least 0.999, and maximum absolute normalized embedding difference at most 0.001. Failure is a valid result. Do not patch GELU to ReLU or otherwise alter official code to force a pass.

### Tier 2: official end to end

Run official `embed_data` or `get_batch_cell_embeddings` on real AnnData with `device="cpu"` and `use_fast_transformer=False`. Record AnnData normalization state, gene order, duplicate handling, token IDs, binned values, retained genes, sampled genes, padding, and CLS embeddings.

Preprocessing differences to record:

- CB010 sums duplicate gene symbols and sorts retained genes by vocabulary ID. Official `embed_data` filters vocabulary genes in AnnData column order and does not collapse duplicates.
- CB010 total-count normalizes to 10000 and applies log1p before quantile binning. Official `embed_data` does not normalize or log transform, so caller-supplied AnnData state must be fixed.
- Both use per-cell quantile binning into 51 bins. Official tie spreading and truncation sampling use global torch randomness. CB010 uses seeded per-cell generators.
- Official sampling permutes retained gene order. CB010 sorts sampled indices. No positional encoding is used, so order should not affect CLS output in eval mode apart from numerical effects.
- Official DataLoader uses pin memory and CUDA autocast context even in the embedding helper. CPU behavior and warnings must be logged.

For prediction differences, reproduce each selected cell donor-fold linear head from saved CB010 embeddings, apply that head to the official embedding, and compare prediction and confidence with saved CB010 predictions. Do not retrain on selected test cells.

## Fixed real pilot cells

Selection is fixed at 32 real CB010 pilot cells: 16 Kang and 16 Wilk. Each cohort has 8 non-truncated and 8 truncated cells, where truncated means detected vocabulary genes above 1199 before sampling. Deterministic SHA256 ordering with greedy donor and label coverage represents all 8 Kang donors, all 6 Wilk donors, and 8 labels per cohort.

| Cohort | Barcode | Donor | Label | Full row | Detected vocab genes | Truncated |
|---|---|---|---|---:|---:|---|
| kang | ATACGGACAATCGC-1 | 101 | B cells | 2850 | 451 | false |
| kang | TAAGAGGAGTCGTA-1 | 1015 | CD14+ Monocytes | 9585 | 1082 | false |
| kang | GCCCAGGAGAAGGC-1 | 107 | CD4 T cells | 7918 | 537 | false |
| kang | ACCATTACTCTCGC-1 | 1256 | CD8 T cells | 1171 | 344 | false |
| kang | ATGCGCCTATTTCC-1 | 1244 | Megakaryocytes | 3363 | 466 | false |
| kang | TCACCGTGTTCAGG-1 | 1016 | NK cells | 10515 | 496 | false |
| kang | ATCACGGAGCGATT-1 | 1488 | FCGR3A+ Monocytes | 3024 | 904 | false |
| kang | AGGATAGATGCTAG-1 | 1039 | Dendritic cells | 2345 | 870 | false |
| kang | GAATTAACAGATGA-1 | 1015 | Dendritic cells | 6870 | 1355 | true |
| kang | TCGATACTGAGGCA-1 | 1256 | CD14+ Monocytes | 10822 | 1346 | true |
| kang | CAGTGTGAGAGCAG-1 | 101 | Megakaryocytes | 4378 | 1778 | true |
| kang | TTTAGCTGTGTCAG-1 | 1016 | FCGR3A+ Monocytes | 12263 | 1312 | true |
| kang | CAGGTTGATTTGGG-1 | 1488 | B cells | 4359 | 1906 | true |
| kang | TGGATGACTGTGGT-1 | 1244 | Dendritic cells | 11522 | 1257 | true |
| kang | TATCTCGACAGTCA-1 | 1039 | CD14+ Monocytes | 10336 | 1275 | true |
| kang | GTGACCCTATCACG-1 | 107 | CD14+ Monocytes | 9198 | 1408 | true |
| wilk | Wilk-HIP002.471 | H1 | B cells | 1258 | 665 | false |
| wilk | Wilk-HIP044.787 | H5 | Dendritic cells | 13121 | 623 | false |
| wilk | Wilk-HIP043.1539 | H4 | CD14+ Monocytes | 6034 | 772 | false |
| wilk | Wilk-HIP045.1679 | H6 | FCGR3A+ Monocytes | 13765 | 810 | false |
| wilk | Wilk-HIP023.1642 | H3 | CD8 T cells | 3882 | 987 | false |
| wilk | Wilk-HIP015.1471 | H2 | CD4 T cells | 2139 | 1179 | false |
| wilk | Wilk-HIP002.574 | H1 | NK cells | 1346 | 694 | false |
| wilk | Wilk-HIP002.1411 | H1 | Platelet | 367 | 1046 | false |
| wilk | Wilk-HIP044.3512 | H5 | CD14+ Monocytes | 12248 | 1204 | true |
| wilk | Wilk-HIP015.1893 | H2 | CD4 T cells | 2530 | 1530 | true |
| wilk | Wilk-HIP043.5273 | H4 | CD8 T cells | 9790 | 1783 | true |
| wilk | Wilk-HIP023.2441 | H3 | B cells | 4413 | 1235 | true |
| wilk | Wilk-HIP002.1556 | H1 | Dendritic cells | 495 | 1263 | true |
| wilk | Wilk-HIP045.2353 | H6 | FCGR3A+ Monocytes | 14334 | 1234 | true |
| wilk | Wilk-HIP023.2602 | H3 | NK cells | 4530 | 1327 | true |
| wilk | Wilk-HIP023.3342 | H3 | Platelet | 5095 | 1258 | true |

## Decision

**GO** to one bounded official CPU parity execution after a separate protocol decision to install and import the pinned official code and provision dependencies.

**NO-GO** for any official parity claim until identical-tensor and end-to-end results are executed and independently audited.

**NO-GO** for full-cohort extraction based on feasibility alone.
