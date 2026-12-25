# Gate validity preparation record

Status on 2026-12-25. Prepared, not registered, not run. Gate
validity is unproven. Nothing here claims the gates predict
transfer failure.

## What is frozen

One real verdict, recorded before any outcome exists for it.

- Cohort. Public PBMC3k h5ad, 2,638 cells, 1,838 genes.
- Cohort SHA-256.
  0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38
- Command. cellboundary inspect on the cohort against scgpt-blood
  in redacted mode, metadata only.
- Verdict. Overall UNKNOWN, 1 gate passing, 0 failing, 12 unknown.
- Report. samples/inspect_report.json
- Report SHA-256.
  387224d07f7a7aaca89b4e923512a03cb314907a1c6b04eb79a2338c071bb3f6
- Engine base. Main commit 339758b plus the fixes in the pull
  request that carries this record.

This is a frozen verdict record, not a study pair. PBMC3k has one
donor and silver labels, so it cannot carry the donor held out
outcome the protocol in docs/gate_validity_protocol.md requires.
It proves the freeze mechanics on a real file. It is not validity
evidence.

## What still has to happen, in order

1. Build a real sampling frame of candidate cohorts and artifacts
   with donor identifiers, label provenance and a measurable
   transfer outcome. Replace the synthetic frame template. Do not
   reuse pairs whose outcomes were already inspected.
2. Freeze the frame, the protocol hash and the outcome script
   hash in the registry format the validator checks.
3. Register the bundle at a public venue that issues a timestamp
   and an identifier, then record that identifier in the registry.
   Registration is an owner action. No registration exists today.
4. Sample pairs under the frozen quotas, freeze each verdict hash
   before measuring its outcome, and run the outcome script
   unchanged.
5. Report every prespecified analysis, including null results,
   under the decision regions the protocol already states.

Until step 3 is done and sampling starts under it, every public
claim stays at the current line. PASS certifies recorded, parsed
and cross checked evidence only. It is not biological safety, and
gate validity is unproven.
