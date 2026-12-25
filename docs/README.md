# Documentation index

Tool documentation and research documentation are grouped separately, so
using CellBoundary does not require reading the research record first.

## Use the tool

- [Installation](installation.md), extras, pinned requirements, and
  building distributions. The core install has no third-party
  dependencies.
- [The one buyer workflow](use_cases.md), the receiving side
  audit decision for a client side scientist accepting a
  contested CRO deliverable. Hypothetical, no invented outcome,
  no organization claimed as a user and no customer claim made.
- [Independent reuse audit](reuse_audit.md), the single buyable
  pilot, for a client side scientist accepting a contested CRO
  deliverable. Fixed fee of 2,500 dollars as a test ask. No
  customers, no revenue, no paid pilot, gate validity unproven.
- [Transfer Preflight guide](transfer_preflight/guide.md), the full
  guide to comparing two saved artifacts.
- [AnnData tutorial](tutorial_anndata.md), inspect a real cohort,
  the public PBMC3k file or your own, and read what each UNKNOWN
  is asking for.
- [External usability protocol](external_validation.md), the
  tester protocol built on a real PBMC3k run and own cohort runs.
  The synthetic kit is a secondary mechanics check only. It is
  not biological proof.
- [External evaluator feedback template](external_evaluator_feedback.md),
  the questions a tester answers when returning a run. The same
  fields are in the GitHub issue template.
- [Ecosystem readiness drafts](ecosystem_readiness.md), the conda
  recipe draft and scverse listing text. Neither has been
  submitted and there is no PyPI package yet.
- [PBMC3k pilot inspect report](../samples/inspect_report.md), output format only, not gate validation, what a report
  looks like before you run anything. The sample supports explain
  only. Its evidence manifests are not shipped beside it, so
  verify needs a fresh inspect run with its evidence directory.
- [Real cohort run](real_cohort_run.md), current inspect, preflight,
  explain and verify on the public PBMC3k file, truncation exposure
  UNKNOWN as an unmapped upper bound, twelve UNKNOWN gates and one passing gate, and
  what supplied evidence changed.
- [Main README](../README.md#start-here), quickstart, the thirteen
  gates, checkpoint registry, and the sparse checkout that skips the
  experiment archive.

## Understand the checks

- [Transfer Preflight validation summary](transfer_preflight/validation_summary.md)
- [Identity check](transfer_preflight/identity_check.md)
- [Truncation validation](transfer_preflight/truncation_validation.md)
- [scGPT and Geneformer compatibility](transfer_preflight/scgpt_geneformer_compatibility.md)
- [Runtime validation](transfer_preflight/runtime_validation.md)
- [Review notes](transfer_preflight/review_notes.md)
- [Acceptance test report](acceptance_test_report.md)
- [Gate validity protocol](gate_validity_protocol.md), the prospective
  test of whether gate verdicts predict transfer failure. No result is
  claimed yet.
- [Release checklist](release_checklist.md), what remains before a
  tagged package release. Prepared CI matrix and PyPI publish
  workflows sit in `prepared_workflows/` for the owner to copy
  into `.github/workflows/`. They are not active and no CI matrix
  or PyPI package is claimed.

## Review the research

The experiment archive, preregistrations, literature notes and
provenance records live in the repository only. They are not in
the source distribution, which carries the documents linked
below and prunes the archive on purpose.

- [Experiment index](https://github.com/srcmode/cellboundary/blob/main/experiments/README.md), one line per
  experiment, including negative, flawed and corrected results.
  Repository only.
- [Research program](research_program.md)
- [Scientific reproducibility audit](scientific_reproducibility_audit.md)
- [Provenance reconciliation](provenance_reconciliation.md), hash
  mismatches, the CB-024-R1 Brier definition, split verdicts and the
  AIDA recomputation, each classified
- [Defect register](defect_register.md)
- [Foundation model feasibility](foundation_model_feasibility.md)
- [CB-010 pretraining overlap](cb010_pretraining_overlap.md)
- [Unseen cohort candidates](unseen_cohort_candidates.md)
- `preregistrations/`, registered protocols, written before the runs
  they govern.
- `literature/`, the literature position.
- `provenance/`, pretraining-overlap evidence and unseen-cohort
  limitations.
