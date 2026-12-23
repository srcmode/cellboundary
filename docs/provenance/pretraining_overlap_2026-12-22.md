# Pretraining overlap update: scGPT blood and Geneformer V1 against Kang, Wilk, and AIDA

Date 2026-12-22. This update consolidates docs/cb010_pretraining_overlap.md,
experiments/CB-010-validation/pretraining_overlap_evidence.md, the CB015
AIDA provenance record, and two external audit studies. It does not modify
any historical artifact. Checkpoint scope is exact: scGPT blood
(perturblab/scgpt-blood revision f750d986, as used in CB010 and CB015) and
Geneformer V1-10M (ctheodoris/Geneformer revision
1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5, as used in CB004 and CB015).
Statements about scGPT whole human, Geneformer V2, or other checkpoints do
not transfer to these weights.

## Classification definitions

- probable_overlap: strong indirect evidence that the cohort was in the
  pretraining corpus, short of a dataset or cell manifest.
- probable_exclusion: strong indirect evidence that the cohort was not in
  the pretraining corpus, short of a dataset or cell manifest.
- cannot_determine: available evidence is compatible with both inclusion
  and exclusion, or a decisive manifest exists in principle but has not
  been audited here. Cannot determine is not evidence of absence.

## Summary table

| Checkpoint | Cohort | Classification | Basis in one line |
|---|---|---|---|
| scGPT blood | Wilk GSE150728 | probable_overlap | Matches published CELLxGENE filter and timing, and metadata reconstruction returned exactly 65 datasets including Wilk |
| scGPT blood | Kang GSE96583 | probable_exclusion | Lupus disease outside the published normal, COVID-19, influenza filter, and no Kang record found in current CELLxGENE collections |
| scGPT blood | AIDA Data Freeze v2 | cannot_determine | No evidence of public availability before the 26 December 2022 corpus access date, but private or pre release sharing and freeze to freeze cell identity are unresolved |
| Geneformer V1-10M | Wilk GSE150728 | cannot_determine | Public blood data from 2020 predates Genecorpus-30M assembly, but no audited dataset list places GSE150728 inside or outside the corpus, and Seq-Well assay eligibility is unverified |
| Geneformer V1-10M | Kang GSE96583 | cannot_determine | Public 10x PBMC data from 2018 predates Genecorpus-30M assembly and is the kind of data the corpus collected, but no audited dataset list places GSE96583 inside or outside the corpus |
| Geneformer V1-10M | AIDA Data Freeze v2 | cannot_determine | No evidence of public availability before Genecorpus-30M assembly through about mid 2021, and scContam found no fingerprint overlap evidence for AIDA v2 against Genecorpus-30M, but private sharing cannot be excluded and scContam is a preprint audit of a subsample |

## scGPT blood evidence

The original scGPT preprint reports the blood model was pretrained on over
10.3 million human blood and bone marrow profiles from 65 CELLxGENE
datasets, filtered to Homo sapiens, blood or bone marrow tissue, and
disease normal, COVID-19, or influenza, with a CELLxGENE access date of
26 December 2022. No list of the 65 dataset identifiers and no cell
manifest was published in the sources checked for CB010 validation.

Wilk is human peripheral blood with healthy controls and COVID-19
patients, was on the cellxgene platform in 2020, and matches every
published filter term. Applying the published filter to CELLxGENE
collections first published before the access date returned exactly 65
datasets including the Wilk dataset, which is the strongest available
evidence and supports probable_overlap. It is not confirmation: the
reconstruction uses current metadata that may reflect later migration,
revision, splitting, or merging, the reconstructed cell total exceeds
the reported corpus size, and undocumented assay, quality, duplicate, or
version exclusions remain possible. Dataset level probability also does
not prove that the six healthy donors or the exact pilot cells used in
CB010 were training cells rather than held out cells.

Kang profiled PBMCs from eight lupus patients in control and interferon
beta stimulated conditions. Lupus is outside the published disease
filter, and no Kang or GSE96583 record was found among the 415 current
CELLxGENE collections queried during CB010 validation. That supports
probable_exclusion. Residual routes keep it short of confirmation:
historical metadata could have coded control cells as normal, filtering
could have operated at collection level, or cells could have entered
through a composite atlas under another name. No primary source found
supports those routes, and incomplete documentation is not evidence for
them.

AIDA Data Freeze v2, the pinned CB015 asset, has no evidence of public
availability before 26 December 2022. AIDA Phase 1 Data Freeze v1 was
released pre publication and was part of the first CZ CELLxGENE Census
assembled in May 2023, which is still after the scGPT blood access date,
so the public route supports exclusion for this checkpoint. The
classification remains cannot_determine because private pre release
sharing cannot be excluded from public records, and donor or cell
identity between Data Freeze v1 and v2 has not been audited here. The
safe claim is unchanged from CB015: no evidence of public availability
before the scGPT blood corpus cutoff, private sharing not excluded. Note
that a later Census based checkpoint such as scGPT whole human could
have seen AIDA Data Freeze v1 cells; that does not apply to the blood
checkpoint used here and must not be conflated with it.

## Geneformer V1 evidence

Geneformer V1 was pretrained on Genecorpus-30M, about 30 million human
single cell transcriptomes assembled from publicly available data through
about mid 2021 (Theodoris et al., Nature 2023; assembly timing as reported
by Ali 2026). The corpus itself is published, so a decisive audit is
possible in principle by fingerprinting candidate cells against the
explicit corpus, which is exactly the scContam Signal A design. That
audit has not been run for Kang or Wilk cells in this repository, and no
dataset accession list naming GSE96583 or GSE150728 inside or outside
Genecorpus-30M was found in the sources checked for this update.

Kang (2018, 10x PBMC) and Wilk (2020, Seq-Well PBMC) both predate corpus
assembly and are public human blood data of the broad kind Genecorpus-30M
collected, so inclusion is plausible for both. Plausibility is not
probability: corpus construction involved dataset selection, quality and
mutational burden exclusions, and platform restrictions whose application
to these two studies is unverified here, in particular whether Seq-Well
libraries were eligible. Both are therefore cannot_determine, with
inclusion plausible and exclusion not evidenced. CB004 wording stands:
Genecorpus-30M may contain PBMC datasets overlapping these cohorts, and
donor held out head training does not remove pretraining exposure.

For AIDA, public availability after Genecorpus-30M assembly and the
scContam result below support exclusion through the public route. The
classification remains cannot_determine for the same private sharing
reason as scGPT, and because scContam audited a 50000 cell subsample of
AIDA v2 with a fingerprint statistic, not the exact CB015 pilot cells
with a cell manifest.

## External audit literature

Ali, Auditing pretraining contamination in single cell foundation model
benchmarks (scContam), arXiv 2607.20572, 2026, is a preprint. It combines
a MinHash gene set fingerprint against the explicit pretraining corpus
with a loss based membership inference attack. Against Genecorpus-30M it
reports extensive overlap evidence for PBMC 3k (80.4 percent of cells
with fingerprint p below 0.05) and the CELLxGENE human pancreatic islet
atlas (77.0 percent), and no overlap evidence (0 percent) for the post
cutoff datasets AIDA v2 and Tahoe-100M. Its controlled re pretraining
experiment shows membership inference AUROC rising with capacity to data
ratio while production models resist instance level memorization, and its
donor matched analysis finds contaminated cells embedding more tightly
than clean cells with a null AIDA negative control. Use here: it is
direct evidence that benchmark and pretraining corpora drawn from the
same public repositories do overlap in practice, that a per cell audit
against an explicit corpus is tractable for Geneformer, and that AIDA v2
shows no fingerprint overlap evidence against Genecorpus-30M. Limits: it
does not audit Kang or Wilk, its fingerprint reference is Genecorpus-30M
rather than the unpublished scGPT blood corpus, overlap evidence is a
statistical flag rather than a cell manifest, and it does not quantify
how much contamination biases any CellBoundary metric.

Kedzierska, Crawford, Amini and Lu, Zero shot evaluation reveals
limitations of single cell foundation models, Genome Biology 26:101,
2025, DOI 10.1186/s13059-025-03574-x, evaluated Geneformer and scGPT
zero shot against highly variable gene, scVI, and Harmony baselines.
Highly variable gene embeddings outperformed both foundation models on
cell type separation across their datasets, and the authors report that
models did not perform well even on datasets seen during pretraining,
indicating an unclear relationship between the pretraining objective and
cell type clustering. Use here: pretraining exposure does not guarantee
strong embeddings, so overlap status alone neither explains a good result
nor rescues a poor one, and zero shot weakness is a separate question
from the frozen embedding plus trained linear head protocol CellBoundary
uses. Limits: Kedzierska et al. did not evaluate Kang, Wilk, or AIDA
under the CB004, CB010, or CB015 head protocol, and their seen versus
unseen dataset labels inherit the same manifest incompleteness described
above.

## Consequences for CellBoundary claims

- CB010 Wilk scGPT gain over logistic regression cannot be claimed as
  clean unseen cohort generalization, because Wilk exposure is
  probable_overlap. CB010 Kang scGPT deficit is the cleaner of the two
  contrasts for this checkpoint, with Kang probable_exclusion, but it is
  still not proven decontaminated.
- CB004 Geneformer deficits on Kang and Wilk cannot be attributed to or
  excused by pretraining exposure, because both are cannot_determine.
  Kedzierska et al. further warn against assuming exposure would have
  helped.
- CB015 AIDA deficits for both models are bounded transfer evidence on a
  cohort with no evidence of public availability before either corpus
  cutoff, subject to the CB015 narrowed B cell definition, private
  sharing caveat, and pilot design. That is the strongest available
  unseen cohort evidence in this repository and it is negative for both
  frozen representations against logistic regression.
- Any leave cohort out head transfer among Kang, Wilk, and AIDA mixes
  these overlap classes by direction. Head donor disjointness does not
  make the foundation model itself cohort naive. Direction level claims
  must carry the table above.
- Decisive next evidence, in order: the original scGPT blood 65 dataset
  identifier list or training manifest; a scContam style fingerprint
  audit of the exact Kang and Wilk pilot cells against the published
  Genecorpus-30M; and a freeze to freeze AIDA donor and cell identity
  audit. None of these is assumed in current claims.

## Sources

- Cui et al., scGPT preprint version 1, bioRxiv 10.1101/2023.04.30.538439,
  blood corpus selection rule and 26 December 2022 CELLxGENE access date.
- Official scGPT repository README, blood checkpoint corpus size.
  https://github.com/bowang-lab/scGPT/blob/main/README.md
- Perturblab scGPT blood model card, checkpoint provenance.
  https://huggingface.co/perturblab/scgpt-blood
- Theodoris et al., Transfer learning enables predictions in network
  biology, Nature 618, 616 to 624, 2023, Genecorpus-30M and Geneformer V1.
- Genecorpus-30M dataset card. https://huggingface.co/datasets/ctheodoris/Genecorpus-30M
- Ali, Auditing pretraining contamination in single cell foundation model
  benchmarks, arXiv 2607.20572, 2026. https://arxiv.org/pdf/2607.20572.pdf
- Kedzierska et al., Genome Biology 26:101, 2025,
  DOI 10.1186/s13059-025-03574-x.
- Kock et al., Asian diversity in human immune cells, Cell, 2025,
  DOI 10.1016/j.cell.2025.02.017, AIDA Phase 1.
- AIDA project page, Data Freeze v1 in first CELLxGENE Census May 2023
  and Data Freeze v2 release. https://prabhakarlab.github.io/AIDA.html
- Wilk et al., Nature Medicine, 2020, DOI 10.1038/s41591-020-0944-y,
  GEO GSE150728.
- Kang et al., Nature Biotechnology, 2018, DOI 10.1038/nbt.4042,
  GEO GSE96583.
- Local evidence: docs/cb010_pretraining_overlap.md,
  experiments/CB-010-validation/pretraining_overlap_evidence.md,
  experiments/CB-015-aida-unseen-pilot/analysis_report.md and
  audit_revision_note.md.
