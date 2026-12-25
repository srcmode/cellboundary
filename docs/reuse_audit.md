# Independent reuse audit pilot

One fixed fee pilot, for one buyer. The buyer is a client side
scientist who must accept a contested CRO deliverable that reuses a
saved embedding, checkpoint or cohort artifact on a new cohort.

The pilot covers one artifact, one cohort and one named operation.
The fixed fee is 2,500 dollars. That figure is a first price, not
market evidence. There are no customers, no revenue and no paid
pilot yet. There are also no external users of the tool yet, and
gate validity is still unproven. Nobody has paid this fee, so it
proves nothing about willingness to pay until somebody does, or
refuses to.

## Who this is for, and who it is not for

It is for the scientist on the client side who has to sign off on
the deliverable, push back on the CRO, or accept a named risk in
writing. The reuse is contested, the decision has a date on it, and
the cost of getting it wrong lands on the client.

It is not sold to the CRO or to any producer of the artifact as a
way to obtain a PASS. The producer usually wants approval. The
client wants to know what proof is missing before relying on the
result. Other receiving side roles may read this page, but they are
not the pilot buyer. Diligence review and internal governance are
different budgets and different decisions, and this pilot does not
pretend to serve all three at once.

## Scope

Fixed scope, agreed in writing before work starts.

- One named artifact. A saved embedding, checkpoint or cohort
  artifact, identified by the record the client and the CRO agree
  is the thing being reused.
- One named cohort. The new cohort the artifact is being reused on.
- One named operation, using the current operation names.
  `checkpoint_to_cohort` checks one cohort against a checkpoint
  contract. `cohort_to_cohort` checks transfer to a genuinely
  new cohort. `same_cells` compares two artifacts on the same
  cells. A verdict covers that operation only. It is not a
  general claim that the model is good.

Anything outside that scope is new work. It needs a new written
agreement before it starts, not a quiet expansion of this one.

## What you receive

Three deliverables.

1. The report. The CellBoundary preflight or inspect report for the
   named artifact, cohort and operation, in JSON and Markdown. Each
   of the thirteen gates reads PASS, FAIL or UNKNOWN on the recorded
   evidence.
2. The explain output. The UNKNOWN work queue from
   `cellboundary explain`, with the owner of each missing field and
   whether it is resolvable, third party, or may stay UNKNOWN
   permanently because no source record exists.
3. The written disposition. A short document that states the
   recommendation in plain words. Proceed. Proceed only with
   recorded risk acceptance by a named owner. Remediate first. Or
   abandon the reuse. It gives the per gate result, the missing
   proof that matters most, what narrowing the operation would
   change, and what evidence would change the answer.

The paid work is evidence assembly, chasing records from the
parties who hold them, and judgement about what the missing proof
means for the acceptance decision. The tool itself is free. See
below.

## Price and timing

The fixed fee for the pilot scope above is 2,500 dollars. It is a
first price set before any buyer has paid, so treat it as the question
being tested, not as a market price. The fee does not depend on the
verdict. A FAIL or an UNKNOWN costs the same as a PASS, and no part
of the fee buys a PASS.

Turnaround is 10 working days from complete inputs. Complete inputs
means the artifact record, the cohort record, the named operation,
the CRO claim being accepted, and access to the source records the
client holds. That list is agreed in writing at the start. The
clock pauses while waiting for records from the client, the CRO or
a checkpoint publisher, and it restarts when they arrive. If a
third party never replies, the affected gates stay UNKNOWN and the
disposition says so. Chasing a record is included. Getting one is
not guaranteed, because a checkpoint publisher owes this audit
nothing.

## How to start

Write privately to guynnglen9@gmail.com asking about the reuse
audit pilot. That address is already public in the README and
the security policy. Use it for first contact on a contested
deliverable. A public GitHub issue is the wrong place for that
conversation. If you prefer an issue for a general question,
keep sensitive material out of it. No patient data, no raw
cohort files, no unpublished results, no contract terms and
nothing under a confidentiality agreement, in either route.

Say what kind of artifact is involved, which operation is
contested and what date the acceptance decision carries. Do not
send the artifact, the cohort or source records in first
contact.

No data moves until written terms are agreed. Those terms cover
scope, fee, timing, what data is sent and in what form, where
the work runs, retention and deletion, confidentiality, who
sees the report and disposition, conflicts of interest, the
named signatory, and the limits below. They also state how the
fee is invoiced and paid, and what contracting entity and tax
details apply. There is no payment link, card checkout or
standard contract to click through today. If the payment or
contracting route in the written terms does not work for your
organisation, the pilot does not start. If those terms cannot
be agreed, the pilot does not start and no data has changed
hands.

## What independent and signed mean here

Independent means the auditor is not the producer of the artifact,
is not paid by the producer, and is not paid more for a PASS. The
client pays the fixed fee. The producer cannot edit, suppress or
withdraw the report or the disposition. Any conflict of interest
is stated in the written terms before work starts. That is the
whole claim. There is no institution behind it, no professional
body, no certification scheme and no track record of prior audits.
A buyer who needs a signature their investment committee already
recognises should not buy this pilot.

Signed means a named person signs the written disposition and
stands behind the judgement in it. The disposition names the
artifact, cohort, operation and report it rests on. The
signature is a statement of accountability by that person. It
is not a cryptographic signature, not a professional
certification and not a warranty. The signatory is not named on
this public page. The written terms name the signatory before
any data moves, and you can ask for the name by private email
before sharing anything at all. Check who you are dealing with
and walk away if the answer is not good enough. That check is
part of what the terms are for.

## What this does not prove

PASS is never sold. PASS means the recorded evidence supports the
named operation. It does not prove biological truth, clinical
validity, that the labels are true, or that a model will perform
well on the new cohort.

Gate validity is unproven. Whether these verdicts predict transfer
failure has not been measured yet. So the audit is disciplined
evidence accounting with an independent signature. It is not a
prediction that reuse will fail, and a buyer who needs a
performance guarantee should not buy it.

The code is MIT licensed and runs locally with no telemetry. A
competent team can run it free, fork it, or copy checks into a
platform they already pay for. That is fine, and the workflow in [use_cases.md](use_cases.md) describes the one
buyer decision this pilot serves. The pilot fee buys evidence
assembly, record chasing, judgement and a signature from outside
the producing team. It does not buy the software.

## Waivers and the governance record

UNKNOWN is the deliverable, not a defect to be talked away. If the
client still wants to proceed, the risk acceptance goes in a waiver
record, one record per UNKNOWN gate, in a JSON sidecar file passed
to `cellboundary explain --dispositions`. An approved record looks
like this, with real names and identifiers in place of the example
values.

```json
{
  "pretraining_overlap": {
    "owner": "client quality owner",
    "requester": "client side scientist",
    "approver": "client quality director",
    "waiver_status": "approved",
    "waiver_reason": "No training record exists. Results will be read as an upper bound.",
    "decided_on": "2026-12-20",
    "expiry": "2027-03-31",
    "artifact_id": "saved-embedding-v3",
    "cohort_id": "client-cohort-2026",
    "operation": "same_cells",
    "report_run_id": "the run_id from the report"
  }
}
```

Owner, requester and approver must all differ from each other.
The person who owns the gap cannot approve accepting it, and
the person who asks cannot approve their own request. A record
that breaks either rule does not cover the gate, and explain
says why. The reason, decision date and expiry are required.
Owner, requester and approver must be non trivial identity
strings, not placeholders such as test, admin or x. The decision date must not be in the future and
expiry must be at most 180 days after it. A year 9999 expiry is
rejected. An expired record does not cover the gate and shows
blocking in explain. The artifact, cohort, operation and report
fields must match the report the record is filed with.

A waiver never turns UNKNOWN into PASS. The gate stays UNKNOWN, the
headline stays NOT APPROVED, and the exit code stays 11. The waiver
records who accepted the gap, why, and until when. Nothing more.

Know the limits of this record before filing it as governance. It
is a sidecar file, not part of the report schema. It is not hashed
into evidence integrity and it is not signed. The names are free
text. Explain checks the fields, the dates, that owner,
requester and approver all differ, and that the scope matches
the report. It cannot
verify who those people are, and CI cannot tell a reviewed and
accepted UNKNOWN from an unreviewed one by exit code alone. A team
that needs role based approvers and an immutable audit log should
keep that control in its own platform and file this record inside
it.

## Beside the platforms you already use

This pilot is not a platform and does not compete with one. Lamin
already gives teams artifact schemas, validation, versioning and
lineage. CELLxGENE already gives a free schema validator for h5ad
files. MLflow and Databricks already give model registry approval
gates and audit logs. A team on those systems should keep using
them for what they do well.

The audit sits beside those systems. It answers one question for
the party who did not produce the artifact. Can this saved artifact
be reused for this named operation on this new cohort, and what
evidence supports that decision? The report and disposition are
files the client can file in Lamin, attach to an MLflow gate, or
keep with the deliverable record. No integration with Lamin,
CELLxGENE or MLflow is built or claimed today. If a buyer wants the
check to report into one of those systems, that is future work to
agree in writing, not a feature to assume.

The honest comparison also runs the other way. Schema validation is
free and installable in one line. This tool has no PyPI package yet
and installs from a checkout. A buyer who only needs schema
validation should use the free validator and not pay this fee.

## How the pilot will be judged

Written down before the run, so the result cannot be redefined
afterwards.

- Did the verdict change the acceptance decision, or the terms on
  which reuse proceeded.
- How many UNKNOWN items were resolvable inside the engagement
  window, and how many were third party or permanent.
- How long disposition took, and whether a waiver was needed.
- Whether the buyer brings a second artifact without being chased.
  Repeat use initiated by the buyer is the earliest real signal. A
  first use can be novelty or politeness.
- The kill criterion. If real runs end in permanent UNKNOWN for
  reasons outside the buyer's control and no decision changes, the
  pilot fails in this segment. The honest response is to stop or
  narrow it, not to add features until it looks alive.

A pilot that reports zero decision changes is a successful
experiment and a failed product hypothesis. Both halves get
recorded. A refusal to pay the test fee is also a result, and it
will be recorded as one.

## Status

Buyable as a pilot on the terms above, by private email first
contact and written terms agreed before data moves. Not yet
bought. No customers, no revenue, no paid pilot, no external
users and no organisation claimed as a user, customer or design
partner. The workflow in [use_cases.md](use_cases.md) is
hypothetical, invents no outcome and is not evidence that
anyone will pay for this.
