# Study 03 unseen cohort protocol amendment 01

Dated 2026-12-21 before AIDA download, sampling, embedding extraction, or performance inspection.

Independent review found first 256 cell gate projected scGPT only. AIDA mean genes per cell is 2011 from primary CELLxGENE API, so Geneformer token length and total time may rise materially.

Amendment adds Geneformer and total projection gates. After first 256 AIDA pilot cells in frozen extraction order, projected hours for each model equals elapsed model preprocessing plus inference seconds divided by 256 times maximum cells times 1.25 divided by 3600. Abort or reduce cap before performance inspection if scGPT projection exceeds 6 hours, Geneformer projection exceeds 3 hours, combined scGPT plus Geneformer plus measured head projection exceeds 8 hours, process peak RSS exceeds 4 GiB, or backed extraction memory cannot be bounded.

Checkpoint resume must preserve original selected cell row indices and frozen extraction order because scGPT seeded binning and gene sampling depend on row index.

Exact AIDA asset is pinned in unseen_cohort_pinned_asset.json. Download still requires  Full cohort extraction remains NO GO.
