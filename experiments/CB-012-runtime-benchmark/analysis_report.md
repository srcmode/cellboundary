# CB012 runtime and memory benchmark

## Verdict

Bounded unseen pilot fits available CPU if capped at 20 donors, 8 harmonised labels, and 20 cells per donor label. Maximum cells 3200. Full cohort extraction remains NO GO.

## Fresh real inference

96 real Wilk CB010 pilot cells were selected evenly across detected gene count. Detected raw genes ranged 272 to 1917, median 1000.5. Batch size 16. CPU only.

scGPT wall time 262.24 seconds, 2.732 seconds per cell. Median cosine to saved CB010 embeddings 0.997446. All subset cells can differ because seeded binning tie spreading uses subset row index. Truncated cells additionally differ through seeded gene sampling. Checkpoint resume must preserve original row indices or fixed extraction order.

Geneformer V1-10M tokenization plus inference wall time 79.67 seconds, 0.830 seconds per cell. Median cosine to saved CB004 embeddings 1.000000.

Peak process RSS 1.439 GiB. Other work was running on the machine, so wall times are conservative.

## Historical bound

CB010 processed 4667 real pilot cells end to end in 4496.2 seconds, 0.963 seconds per cell including heads and baseline. Conservative scGPT design rate is 2.732 seconds per cell.

## Recommended pilot runtime

20 donors, cap 20 per donor label, maximum 3200 cells. Estimated scGPT 3.04 hours and Geneformer 0.92 hours with 25 percent overhead. Embedding storage below 10 MiB per model. Full probabilities for 3 methods below 1 MiB. Source h5ad size is the dominant storage item and is gated in CB-013.

Checkpoint embeddings every donor or 256 cells with fingerprint validation. Abort or reduce cap if first 256 real AIDA cells project scGPT beyond 6 hours, process RSS exceeds 4 GiB, raw integer counts or donor labels are absent, or source access is managed.

## Limitations

Wilk sequence lengths may not match AIDA 5 prime data. Benchmark does not authorize download or extraction. Dataset and compute design review still required before bounded pilot.

## Scenario scope

Scenario hours and storage exclude download, backed extraction, harmonisation, checkpoint writing, subset count storage, model loading, and head fitting. Peak RSS is cumulative process peak, not isolated per model memory. Extraction memory for the full AIDA asset is unmeasured and remains a gate. First 256 cell rule. Projected scGPT hours equals elapsed inference seconds divided by 256 times maximum cells times 1.25 divided by 3600. Abort or reduce cap above 6 hours.
