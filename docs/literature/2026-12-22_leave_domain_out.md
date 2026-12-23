# Literature verification and leave-domain-out position, 2026-12-22

Scope: literature verification only, for the queued leave-domain-out
preregistration. No new domain performance was inspected, no experiment was
run, and no claim below upgrades any CellBoundary result. Sources are dated;
anything not checked against a primary source in this pass is marked
UNVERIFIED. Access date for all URLs: 2026-12-22.

## Verified sources

### Chen et al., arXiv:2607.17227 (preprint, not peer reviewed)

- "Harmonised benchmarking of foundation models for single-cell and spatial
  transcriptomics reveals context-dependent generalisation." Submitted
  2026-07-19; version 2 dated 2026-09-17. Preprint; peer-review status
  UNVERIFIED beyond arXiv listing.
- URL (v2 PDF): https://arxiv.org/pdf/2607.17227v2
- Six models benchmarked: Nicheformer, CellPLM, scGPT-spatial, GenePT,
  scELMo, Novae. Note scGPT-spatial, not the scGPT blood checkpoint used in
  CB-010/CB-015, and no Geneformer V1-10M arm.
- Verified gaps relevant to CellBoundary: no leave-one-donor-out (LODO)
  evaluation, no leave-cohort-out / leave-domain-out evaluation, no simple
  baseline arm (no logistic regression, HVG, PCA, scVI, or Harmony comparator
  of the kind CellBoundary uses), and no pretraining-overlap audit. Rankings
  are therefore foundation-model against foundation-model only.
- The paper recommends judging models by biological generalisation under
  domain shift rather than leaderboard performance, i.e. it recommends the
  leave-domain-out style of evaluation it does not itself perform. That is
  support for the design direction, not evidence for any CellBoundary
  number.

### Kedzierska et al., Genome Biology 2025

- "Zero-shot evaluation reveals limitations of single-cell foundation
  models." Genome Biology 26:101, published 2025-04-18. DOI
  10.1186/s13059-025-03574-x.
- URL: https://pmc.ncbi.nlm.nih.gov:443/articles/PMC12007350/
- Zero-shot Geneformer and scGPT embeddings were beaten on cell-type
  clustering / average BIO score by highly variable gene (HVG) selection,
  scVI, and Harmony across the tested datasets; batch integration showed the
  same direction. Caveat carried from the paper itself: scVI and Harmony
  were trained on each target dataset while the foundation models were
  zero-shot, so the comparison is practical-setting, not training-matched.
- Pretraining-overlap confound is explicit: some evaluation datasets were
  used in scGPT pretraining (Immune, Tabula Sapiens), so apparent gains
  there cannot be read as clean generalisation. This is the same confound
  class as CB-010 Wilk (overlap likely, unverified).
- Relevance: independent peer-reviewed support that simple baselines can
  beat frozen foundation embeddings, consistent in direction with CB-004
  and with exploratory CB-015. It does not validate CB-015's narrowed
  B-cell label definition and does not make CB-015 confirmatory.

### Wu et al., Genome Biology 2025

- "Biology-driven insights into the power of single-cell foundation
  models." Genome Biology 26:334, 2025. DOI 10.1186/s13059-025-03781-6.
- URL: https://link.springer.com/content/pdf/10.1186/s13059-025-03781-6.pdf
- Benchmark of six single-cell foundation models (Geneformer, scGPT, UCE,
  scFoundation, LangCell, scCello) against established baselines, with a
  leakage-controlled design that includes AIDA v2, released after the
  models' training periods, as an evaluation dataset.
- Headline direction: no single foundation model dominates; simpler machine
  learning models adapt more efficiently to specific datasets, particularly
  under resource constraints.
- Relevance: AIDA as a post-cutoff, leakage-controlled evaluation cohort is
  already used in the peer-reviewed literature, so CellBoundary cannot claim
  first use of AIDA for this purpose. Exact per-task AIDA numbers and their
  label definitions were not re-derived here: UNVERIFIED for direct numeric
  comparison with CB-015, whose B-cell definition is narrowed in any case.

### Boiarsky et al., Nature Machine Intelligence 2024

- "Deeper evaluation of a single-cell foundation model." Nature Machine
  Intelligence 6:1443-1446, 2024. Article identifier s42256-024-00949-w.
- URL: https://www.nature.com/articles/s42256-024-00949-w
- Simple logistic regression matched or beat fine-tuned scBERT on cell-type
  annotation in two datasets, including the few-shot setting; removing
  pretraining did not meaningfully change downstream annotation performance.
- Relevance: the logistic-baseline parity result predates CellBoundary by
  two years and covers a different model (scBERT). CellBoundary's
  contribution cannot be "first to show logistic matches a foundation
  model"; at most it is donor-held-out, overlap-audited, calibration-aware
  replication on specific checkpoints and cohorts, with CB-015 exploratory.

### scContam, arXiv:2607.20572 (preprint)

- Ali, "Auditing pretraining contamination in single-cell foundation model
  benchmarks." arXiv:2607.20572, submitted 2026-07-21. Preprint;
  peer-review status UNVERIFIED.
- URL: https://arxiv.org/abs/2607.20572
- Introduces scContam, a per-cell pretraining-contamination audit
  (MinHash gene-set fingerprint against the explicit pretraining corpus
  plus a loss-based membership-inference signal), applied to scIB
  benchmarks and three foundation models. PBMC 3k and the CELLxGENE human
  pancreatic islet atlas show extensive overlap evidence against
  Genecorpus-30M; post-cutoff AIDA v2 and Tahoe-100M show no overlap
  evidence (0% flagged) and AIDA serves as a negative control.
- Consequence: the contamination-audit niche, including AIDA as the clean
  post-cutoff control, is already occupied in public preprint form.
  CellBoundary must make **no first claim** for pretraining-contamination
  auditing, per-cell overlap auditing, or AIDA-as-clean-control. CB-010's
  metadata-reconstruction overlap work is a different, weaker-evidence
  method (probable/likely, not proven) and must be described as such.

## What this means for leave-domain-out preregistration

1. The design gap is real but narrow. Chen et al. recommend leave-domain-out
   style generalisation testing without performing LODO, leave-cohort-out,
   simple-baseline, or overlap analysis. Kedzierska, Wu, and Boiarsky show
   simple baselines matching or beating foundation models, and scContam
   occupies contamination auditing including AIDA. A CellBoundary
   leave-domain-out study therefore cannot claim novelty for the question,
   the baseline result, the AIDA cohort, or the overlap audit. Its only
   defensible contribution is a preregistered, donor-separated,
   label-map-complete, overlap-bounded execution with full probabilities,
   calibration, and independent review on named checkpoints.
2. Preregistration must be frozen before any new domain performance
   inspection and must define: the domain being left out (donor, cohort,
   country/site, assay, or study, with the independence unit stated);
   donor separation with no donor in both train and test; a label-map
   completeness gate that fails if any unambiguous broad-lineage author
   label is unmapped (the CB-015 memory B omission,
   `memory_B_IGHMhi`/`memory_B_IGHMlo`, is the motivating failure);
   the simple baseline (logistic regression on stated genes) as a primary
   comparator, not an afterthought; endpoints including accuracy, balanced
   accuracy, macro F1, log loss, Brier, ECE, and error-detection AUROC;
   a prespecified materiality threshold and donor-level bootstrap;
   runtime and memory gates; pretraining-overlap evidence level per cohort
   with safe-claim wording; and the independent-audit step before any
   headline is promoted.
3. CB-015 cannot be retrofitted into this design. It remains exploratory
   (REQUIRES_REVISION, both models materially worse than logistic under a
   narrowed B-cell definition). A corrected-label rerun on the same donors
   would be post-performance sensitivity only. Confirmatory evidence needs
   a new preregistered cohort or donor sample under the frozen protocol.
4. Claim wording until then: directionally consistent with Kedzierska
   (2025), Wu (2025), and Boiarsky (2024); design direction endorsed but
   not executed by Chen et al. (arXiv:2607.17227v2, 2026-09-17);
   contamination-audit priority belongs to scContam
   (arXiv:2607.20572, 2026-07-21). No first claim of any of these.

## UNVERIFIED items

- Peer-review status of Chen et al. and scContam beyond arXiv listing:
  UNVERIFIED.
- Wu et al. per-task AIDA v2 numbers and label definitions for numeric
  comparison with CB-015: UNVERIFIED in this pass.
- Whether any of these groups has published a true leave-cohort-out /
  leave-domain-out foundation-model benchmark after the versions above:
  UNVERIFIED; absence here is absence from this verified set, not proof of
  absence from the literature.
