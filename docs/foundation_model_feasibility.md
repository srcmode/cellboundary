# Foundation model feasibility

## Geneformer
The Hugging Face repository `ctheodoris/Geneformer` is Apache-2.0. Variants include V1-10M with 2048-token input, V2-104M and V2-316M with 4096-token input. Upstream documentation states GPU resources are required for efficient usage. V1-10M is the only plausible CPU pilot on 4 CPUs and about 7.8 GiB RAM, but rank-value tokenization, Ensembl identifier mapping, model download size and inference time must be benchmarked on a small cell subset before claiming feasibility. It was not executed in CB-001.

## scGPT
The official `bowang-lab/scGPT` code is MIT licensed and checkpoints include whole-human and blood models. Published architecture is about 51-53M parameters. Upstream materials recommend CUDA and flash-attention, although weights can be loaded on CPU backends. Checkpoint provenance and weights licence should be verified from the exact checkpoint source before redistribution or commercial claims. It was not executed in CB-001.

## Decision
CB-001 establishes a transparent classical baseline and uncertainty protocol first. A foundation model should be compared only under identical donor-aware splits, labels, preprocessing disclosures and uncertainty metrics. Running a large model without that protocol would produce a weaker scientific claim.
