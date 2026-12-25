# Real cohort run, PBMC3k against scGPT blood

This page records one run of the current tool on a real public
cohort file. It is not synthetic. It is also not gate validation,
not an external user result, and not proof that any verdict predicts
transfer failure. It shows what the tool says on real metadata and
what evidence it asks for next.

## Source

The cohort is the public CELLxGENE example `pbmc3k.h5ad`, the
10x Genomics PBMC3k cohort with Louvain cluster labels. The file
was fetched on 2026-12-25 from the CELLxGENE example dataset in
the `chanzuckerberg/cellxgene` repository. Its SHA-256 was
`0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38`.
It holds 2638 cells and 1838 genes. Labels are cluster derived
silver standard annotations from one donor. They are not
independent ground truth.

Inspect read `obs` and `var` metadata only. X count values were
not read. No model weights were loaded. The run used redacted
mode, so gene, label and source identity strings in the outputs
are keyed tokens. Pseudonymization is not anonymization.

## Commands

Download the exact file used here, then check it against the
SHA-256 above before running anything. Run this inside the
checkout and virtual environment from the README first run. The
install line below adds the h5ad extra to that environment. Do
not run the sequence under `set -e`. Inspect, explain and
preflight exit 11 on this cohort because the verdict is UNKNOWN.
That exit code is the result, not a crash, and a shell that stops
on the first non zero code will stop before you can compare
anything.

```bash
curl -L -o pbmc3k.h5ad https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad
sha256sum pbmc3k.h5ad
python3 -m pip install ".[h5ad]"
cellboundary inspect pbmc3k.h5ad --checkpoint scgpt-blood \
  --redacted --out-dir inspect-out
echo "inspect exit $?"
cellboundary explain inspect-out/report.json
echo "explain exit $?"
cellboundary preflight \
  --reference inspect-out/checkpoint_contract_manifest.json \
  --candidate inspect-out/candidate_manifest.json \
  --operation checkpoint_to_cohort \
  --json-out preflight-report.json \
  --markdown-out preflight-report.md \
  --evidence-base inspect-out
echo "preflight exit $?"
cellboundary verify-report inspect-out/report.json \
  --evidence-base inspect-out
echo "verify exit $?"
```

Expected exits, in order. Inspect 11, explain 11, preflight 11,
verify-report 12. Verify-report exits 12 because the report is
unsigned. Its verdict is CONSISTENT_UNAUTHENTICATED. The evidence
files match the digests recorded in the report, and their parsed
values match the recorded claims. That does not authenticate the
report itself. A forged report with forged evidence would look
the same, which is why verify does not call this VERIFIED and
does not exit 0. Exit 12 here is the expected result, not a
failed run. Passing `--consistency-only` exits 0 on the same
internal consistency while still printing
CONSISTENT_UNAUTHENTICATED, and still does not claim the report
is authentic. A VERIFIED verdict with exit 0 needs
`--expected-report-sha256` with a trusted digest of the report
file obtained out of band. The first lines of
`inspect-out/report.md` and
of the explain output should read like this, so you can compare
your run against this page without reading the whole report.

```text
## Immediate decision

NOT APPROVED. Proof is missing. UNKNOWN is not a soft pass, so reuse is not approved yet.

Do these three things next:
1. Supply the checkpoint vocabulary file from your own copy of the model. Owner: you, the candidate cohort or artifact holder.
2. Record the cohort input scale from preprocessing provenance. Owner: you, the candidate cohort or artifact holder.
3. Add checkpoint identity evidence from your own copy of the model. Owner: you, the candidate cohort or artifact holder.

12 UNKNOWN gates are provenance gaps. They are the blocker. Supplying the named evidence is what moves this decision. Completing the actions above will not by itself approve reuse. 5 reference side field(s), 1 third party field(s), 1 artifact producer field(s) in this queue are not fixable from your cohort file. Reference side fields on a built in contract are a maintainer limit with no date promised, and pretraining evidence may stay UNKNOWN permanently if no training record exists. PASS is not reachable from your side alone on this report. The deliverable today is the work queue and the risk record, not approval.
```

The executive summary below it should say operation
checkpoint_to_cohort, overall UNKNOWN, gates PASS 1, FAIL 0,
UNKNOWN 12. The recorded sample in `samples/inspect_report.md`
is this same run, so your report and the sample should agree on
the verdict and the three actions. Run identifiers, redaction
tokens and timestamps will differ. Those are per run values, not
verdicts.

The recorded sample in `samples/` supports explain only. Its
evidence manifests are not shipped beside it, so verify-report
on the sample alone reports the evidence as missing. That is a
limit of the sample bundle, not corruption. Verify needs a
fresh inspect run with its evidence directory, as above.

Operation checkpoint_to_cohort is the current name for checking
one cohort against a checkpoint contract. The older sample used
bounded_pipeline_comparison, which meant cohort to cohort and
asked the contract for cohort evidence it cannot have. That name
change is part of why the old FAIL headline is gone.

## Result

Overall UNKNOWN, exit code 11 from inspect, preflight and explain.
One gate passed, artifact compatibility, no gate failed, and
twelve gates were UNKNOWN under the current operation semantics.
An earlier run under the old semantics headlined FAIL on
truncation, and an earlier version of this page said thirteen
UNKNOWN gates. Both were wrong against the current engine. The
counts here were rerun and match the sample report.
Evidence digests matched the digests recorded in the report on
independent recomputation, and the parsed evidence values matched
the recorded claims. The report is unsigned, so verify-report
reported CONSISTENT_UNAUTHENTICATED and exited 12, not VERIFIED,
because consistency inside an unsigned report does not
authenticate it. Checkpoint compatibility stayed UNKNOWN.

The report and the explain output open with an immediate
decision section. It states that proof is missing, the three things
to do next, and that the UNKNOWN gates are provenance gaps that
block PASS. Each UNKNOWN also carries a waiver disposition in the verbose
explain output and in markdown and JSON formats. The default
text explain queue names each missing field once. The evidence owner named above each gate is who can
supply the proof. The waiver owner is a different thing, a person
who accepts the gap, and the default is waiver owner unassigned,
no waiver, blocking. A waiver records acceptance until its
expiry. It never turns UNKNOWN into PASS. Reference side fields
on this built in contract are a known limit of the contract
today. The maintainer has not supplied them and no date is
promised, so treat them as permanent until the contract is
updated.
The full evidence work queue follows below it.

Truncation exposure is UNKNOWN. 240 of 2638 cells record more
detected genes than the 1199 gene token limit in the scGPT blood
contract, counted in the 1838 gene cohort panel before vocabulary
mapping. Genes outside the checkpoint vocabulary never enter the
sequence, so that count is an upper bound on exposure, not measured
truncation. An upper bound cannot support FAIL. Measured truncation
after vocabulary mapping, against a prespecified materiality bound
for truncated fraction and label flips, is what could fail this
gate. Neither was supplied.

The twelve UNKNOWN gates were manifest completeness, cell
identity, gene vocabulary, input scale, checkpoint, truncation,
label compatibility, label rejection, donor leakage, pretraining
overlap, batch confounders and stability. Artifact compatibility
passed because the recorded artifact kind and shape fit the named
operation. That pass covers shape and kind only. It does not
approve reuse while twelve gates lack proof.
Each one names missing proof. Gene vocabulary overlap is UNKNOWN
because no checkpoint vocabulary file was supplied, and none is
bundled or invented. Pretraining overlap is UNKNOWN because this
public cohort may sit inside public pretraining corpora and no
cohort specific evidence either way was supplied. Donor leakage
is UNKNOWN because the file records no donor column and no train
test partitions. Input scale is UNKNOWN because the file does not
record it and the tool will not infer it from counts.

## Supplying sourced evidence

The explain output names the exact evidence each UNKNOWN needs.
A second inspect run supplied two sourced items from the file.
The label column is `louvain` and the detected genes column is
`n_genes`.

```bash
cellboundary inspect pbmc3k.h5ad --checkpoint scgpt-blood \
  --redacted --label-column louvain \
  --genes-per-cell-column n_genes --out-dir inspect-out2
echo "inspect exit $?"
```

Expect exit 11 again. The verdict did not move. Overall stayed
UNKNOWN, with one gate passing and twelve unknown, because the
remaining proof is still missing and truncation exposure is
still an unmapped upper bound. What changed is the size of the
ask. Counting candidate side fields only, missing manifest
completeness fields fell from 15 to 14. Counting candidate side
fields only, missing label compatibility fields fell from 8 to
6, because the label column supplied both the label vocabulary
and the label counts. Counting both sides, label compatibility
missing fields fell from 9 to 7. An earlier version of this page
mixed those counting rules and said 14 to 13 and 8 to 7. That
was wrong. Supplied evidence shrinks the unknown list. It does
not buy a PASS.

## What this does and does not show

This run shows the inspect, preflight, explain and verify path
working end to end on a real cohort file with current code, and
it shows the remediation loop shrinking missing evidence on real
metadata. It does not show that the gates predict downstream
failure. That needs the prospective gate validity protocol with
verdicts frozen before outcomes are measured. It does not show
external adoption. No external tester report has been received
yet. One
donor with silver labels cannot carry a cross donor claim.

The next evidence that would change this report is a checkpoint
vocabulary file from a local copy of the model, recorded input
scale and preprocessing steps, donor and partition records, label
definitions with a mapping version, and pretraining overlap
evidence for this cohort. Until those exist, UNKNOWN is the
honest answer, including for truncation exposure.
