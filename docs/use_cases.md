# Use cases

These are synthetic worked examples of the free tool. They show
producer side workflows, where a team checks its own artifact,
promotion or handoff before someone else relies on it. No
organization named by type here has used CellBoundary, and no
customer, user or adoption claim is made. There are no external
users yet, and gate validity is still unproven.

These examples are not the commercial offer and they are not three
markets. The single buyable pilot is the
[independent reuse audit](reuse_audit.md), for one buyer, a client
side scientist accepting a contested CRO deliverable. It has no
customers, no revenue and no paid pilot yet, and its fixed fee is a
test ask. A producer running the free tool on its own work is a
different thing from that buyer paying for an independent
disposition. The examples below make no commercial claim.

The decision in each example is the same. Can this saved artifact be
reused for this named operation on this new cohort, and what
evidence supports that decision?

UNKNOWN is the work queue in each example. It tells the team exactly
what evidence must be supplied, and who owns supplying it, before
the artifact can be approved for reuse. Reference side and third
party items are not fixable from the cohort file. The proof is not there. It is not a soft pass, and it
blocks approval until the named evidence is supplied from source
records.

## Example A. CRO client deliverable

Free tool workflow, producer side. No commercial claim.

Synthetic example. A CRO receives a saved embedding from an earlier
study and a new client cohort, and is asked whether the embedding
can be reused for direct comparison on the new cohort.

Inputs are the saved artifact manifest, the new cohort manifest, and
the named operation. Both manifests record what is known and leave
missing facts missing. Nothing is filled by inference.

```bash
cellboundary preflight --reference saved_embedding_manifest.json \
  --candidate new_cohort_manifest.json \
  --operation direct_embedding_comparison \
  --json-out deliverable-preflight-report.json \
  --markdown-out deliverable-preflight-report.md
cellboundary explain deliverable-preflight-report.json
```

Example result, synthetic. Overall UNKNOWN, exit code 11. No gate
found recorded incompatibility, but gene vocabulary and donor
partition evidence are missing, so reuse is not approved.

Why it matters. The report attaches to the client deliverable as
the evidence record for the reuse decision. It separates missing
evidence from evidence of incompatibility, so the conversation with
the client is about specific records, not opinion. It does not make
the report independent. The CRO produced the deliverable and ran
the check. A client who does not want to take that on trust is the
pilot buyer described in the audit page, and the pilot is not sold
to the CRO as a way to obtain a PASS.

When the result is UNKNOWN, `explain` lists the highest priority
actions first, for example supply the checkpoint vocabulary file and
record donor separated partitions. The team supplies what it can
source, reruns preflight, and the work queue shrinks. Anything it
cannot source stays UNKNOWN and keeps blocking approval. That is
the honest answer to give the client, with the exact evidence that
would change it.

## Example B. Biotech platform promotion

Free tool workflow, producer side. No commercial claim.

Synthetic example. A platform team wants to promote a checkpoint or
embedding for reuse across disease programs. Promotion is a named
operation on a named new cohort, not a general claim that the model
is good.

The promotion step runs preflight in CI against the target cohort
manifest. Exit codes carry the decision. 0 is PASS, 10 is FAIL, 11
is UNKNOWN and 2 is invalid input. FAIL and UNKNOWN both block
promotion.

```bash
cellboundary preflight --reference promoted_artifact_manifest.json \
  --candidate target_cohort_manifest.json \
  --operation direct_embedding_comparison \
  --json-out promotion-preflight-report.json \
  --markdown-out promotion-preflight-report.md
echo "preflight exit code $?"
cellboundary explain promotion-preflight-report.json
```

Example result, synthetic. Overall FAIL, exit code 10, because
recorded input scale differs between the artifact contract and the
target cohort. Promotion stops before downstream analysis spends
time on an unsupported comparison.

The JSON and Markdown reports become part of the release record for
that promotion attempt, alongside the manifests they were computed
from. A later PASS is a new report on new evidence, not an edit of
the old one. The record shows what was known, what was missing, and
why the decision was made.

## Example C. Research infrastructure or biobank

Free tool workflow, producer side. No commercial claim.

Synthetic example. A biobank or atlas team distributes a cohort or a
derived artifact to downstream groups. Each receiving group needs to
know whether reuse on its own cohort is admissible, without the
distributor sending raw data around for checking.

The distributor runs inspect locally in redacted mode and shares the
compatibility and provenance report, not the underlying records.
Identifiers in redacted exports are keyed pseudonyms for that run.
Pseudonymization is not anonymization, and the report says so.

```bash
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood \
  --redacted --out-dir handoff-report
cellboundary explain handoff-report/report.json
```

Example result, synthetic. Overall UNKNOWN, exit code 11, with
pretraining overlap and label definition evidence missing. The
handoff report names both, so downstream users know the limits
before they build on the artifact.

Why it matters. The receiving group gets a machine readable
evidence record it can check, rerun against its own cohort
manifest, and file with its analysis. Missing provenance stays
visible instead of being smoothed over in a handoff email.

## What these examples do not show

CellBoundary does not prove biological truth or clinical validity.
It does not prove a model is generally better than a baseline, does
not automatically resolve missing provenance, does not establish
absence of pretraining overlap without evidence, and does not
replace expert scientific review. Coverage today is single cell,
with four built in checkpoint contracts. Wider biomedical AI or
omics coverage is not claimed.
