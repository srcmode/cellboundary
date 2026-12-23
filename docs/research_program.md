# CellBoundary research program

## Central question

Where and why do biological AI predictions become unreliable under context
shift, and can the structure of that failure be measured before deployment?

CB-001 to CB-003 established that confidence identifies annotation errors
under random and donor-held-out splits in three PBMC cohorts. That finding
is not repeated. The program now tests mechanisms:

| Experiment | Mechanism | Design |
|---|---|---|
| CB-004 | Frozen foundation representation vs count baseline | Geneformer V1-10M embeddings, identical donor folds and pilot cells, Kang + Wilk |
| CB-005 | Context-shift decomposition | Label / cohort / donor variance accounting, centroid shift, bidirectional transfer. Cohort bundles chemistry, disease, depth, label provenance; components not separately identifiable with two cohorts |
| CB-006 | Counterfactual perturbation reliability | Kang IFN-beta vs control, same donors and provenance; shift direction consistency and ISG pathway tracking |
| CB-007 | Mechanistic pathway consistency | Canonical marker deletion from real cells with matched random control, re-inference |
| CB-008 | Failure geometry | kNN purity, centroid margins, density as error detectors beyond confidence, both cohorts |

## Identifiability discipline

- Donor shift within pooled capture (CB-002) is a lower bound on donor shift
  across separately prepared libraries (CB-003).
- Cohort contrasts confound chemistry, disease, depth and label provenance.
  Decomposition is descriptive until a design isolates one component
  (CB-006 isolates perturbation; future work needs same-chemistry healthy
  versus disease or same-donor split-library designs).
- Foundation-model pretraining corpora may overlap evaluation cohorts.
  Frozen-representation results are transfer results, not decontaminated
  generalization, until overlap is audited.
- Labels are annotation-derived in every cohort. Agreement measures
  annotation reproducibility under shift, not biological truth.
- In-silico deletion is a model intervention, not wet-lab evidence.

## Next justified experiments

1. Full-cohort Geneformer embedding extraction (runtime benchmarked in
   CB-004) and scGPT blood checkpoint comparison under identical splits,
   exact revision and licence recorded.
2. Temporal deterioration: a real time-course dataset (for example
   longitudinal PBMC or differentiation series from GEO/CELLxGENE) testing
   error and calibration decay with horizon.
3. Deployable abstention: predicted-label geometry plus conformal sets
   fitted on training donors only, evaluated at fixed coverage.
4. Pretraining-overlap audit against Genecorpus-30M metadata.
5. Rank-position-matched deletion controls and Wilk replication of CB-007.
6. Calibration under perturbation: temperature and conformal fitted on
   control, tested on IFN-beta arm.

## Collaboration readiness

Each experiment ships config, code, tests, manifests with checksums and
licences, metrics, predictions, execution log, environment and an analysis
report with limitations. Raw data and model weights are not redistributed;
download scripts and pinned revisions reproduce them.
