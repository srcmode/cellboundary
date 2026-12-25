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
SHA-256 above before running anything.

```bash
curl -L -o pbmc3k.h5ad https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad
sha256sum pbmc3k.h5ad
pip install ".[h5ad]"
cellboundary inspect pbmc3k.h5ad --checkpoint scgpt-blood \
  --redacted --out-dir inspect-out
cellboundary explain inspect-out/report.json
cellboundary preflight \
  --reference inspect-out/checkpoint_contract_manifest.json \
  --candidate inspect-out/candidate_manifest.json \
  --operation checkpoint_to_cohort \
  --json-out preflight-report.json \
  --markdown-out preflight-report.md \
  --evidence-base inspect-out
cellboundary verify-report inspect-out/report.json \
  --evidence-base inspect-out
```

## Result

Overall UNKNOWN, exit code 11 from inspect, preflight and explain.
Zero gates passed and thirteen gates were UNKNOWN under the current
operation semantics. An earlier run under the old semantics headlined
FAIL on truncation. That headline was wrong, for the reason below.
Evidence integrity was VERIFIED by independent recomputation, and
verify-report exited 0. Checkpoint compatibility stayed UNKNOWN.

The report and the explain output open with an immediate
decision section. It states that proof is missing, the three things
to do next, and that the UNKNOWN gates are provenance gaps that
block PASS. Each UNKNOWN also carries a disposition in the explain
output, with owner, waiver status and expiry. The default is
unassigned, no waiver, blocking. A waiver records acceptance until
its expiry. It never turns UNKNOWN into PASS.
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

The thirteen UNKNOWN gates were manifest completeness, cell
identity, gene vocabulary, input scale, checkpoint, label
compatibility, label rejection, donor leakage, pretraining
overlap, batch confounders, truncation, stability and artifact compatibility.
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
A second inspect run supplied three sourced items from the file
and its public record. The label column is `louvain`, the
detected genes column is `n_genes`, and the organism is
Homo sapiens.

```bash
cellboundary inspect pbmc3k.h5ad --checkpoint scgpt-blood \
  --redacted --label-column louvain \
  --genes-per-cell-column n_genes \
  --organism "Homo sapiens" --out-dir inspect-out2
```

The verdict did not move. Overall stayed UNKNOWN, because the
remaining proof is still missing and truncation exposure is still
an unmapped upper bound. What changed is the size of the ask.
Missing manifest completeness fields fell from 18 to 14, and
missing label compatibility fields fell from 10 to 8. Supplied
evidence shrinks the unknown list. It does not buy a PASS.

## What this does and does not show

This run shows the inspect, preflight, explain and verify path
working end to end on a real cohort file with current code, and
it shows the remediation loop shrinking missing evidence on real
metadata. It does not show that the gates predict downstream
failure. That needs the prospective gate validity protocol with
verdicts frozen before outcomes are measured. It does not show
external adoption. No external tester has run the kit yet. One
donor with silver labels cannot carry a cross donor claim.

The next evidence that would change this report is a checkpoint
vocabulary file from a local copy of the model, recorded input
scale and preprocessing steps, donor and partition records, label
definitions with a mapping version, and pretraining overlap
evidence for this cohort. Until those exist, UNKNOWN is the
honest answer, including for truncation exposure.
