# The one buyer workflow

There is one commercial hypothesis and it is untested. The buyer
is a client side scientist who must accept a contested CRO
deliverable that reuses a saved embedding, checkpoint or cohort
artifact on a new cohort. The offer is one fixed scope
[independent reuse audit](reuse_audit.md). It has no customers,
no revenue and no paid pilot yet. No organization is claimed as
a user, customer or design partner. Gate validity is unproven.

This page describes that one workflow as a hypothetical. It
invents no outcome. Earlier versions of this page carried three
synthetic producer side examples with invented results. They
diluted the one buyer and taught outcomes the tool has never
produced on real data, so they were removed. The real run in
this repository is the [PBMC3k cohort run](real_cohort_run.md).
Read that for what the tool actually says on real metadata.

## The receiving side decision

The client scientist did not produce the deliverable and cannot
rerun the producer work from trust alone. The decision is
whether this saved artifact can be reused for this named
operation on this new cohort, and what evidence supports that
decision. The operation is named with the current operation
names. `checkpoint_to_cohort` checks one cohort against a
checkpoint contract. `cohort_to_cohort` checks transfer to a
genuinely new cohort. `same_cells` compares two artifacts on the
same cells.

The audit assembles the artifact record, the cohort record and
the source records the client holds, then runs the free tool on
that evidence. The client receives the report, the explain
output and a written disposition signed by a named person. The
disposition recommends one of proceed, proceed only with
recorded risk acceptance by a named owner, remediate first, or
abandon the reuse.

No result is promised. PASS is never sold. UNKNOWN is the work
queue. It names the missing proof and who owns supplying it.
Reference side and third party items are not fixable from the
cohort file and may stay UNKNOWN permanently if no source
record exists. With a built in checkpoint contract today, PASS
is usually not reachable from the client side alone. The
deliverable in that case is the work queue and the risk record,
not approval. A buyer who needs approval, a performance
guarantee or a signature an investment committee already
recognises should not buy this pilot.

## What this is not

It is not sold to the CRO or to any producer as a way to obtain
a PASS. A producer running the free tool on its own work is a
different thing from a client paying for an independent
disposition. Platform promotion gates and biobank handoffs may
use the free tool, but they are not the pilot buyer and this
page does not present them as markets. Academia is an adoption
and validation audience, not the primary paying market.

CellBoundary does not prove biological truth or clinical
validity. It does not prove a model is generally better than a
baseline, does not resolve missing provenance by inference, does
not establish absence of pretraining overlap without evidence
and does not replace expert scientific review. Coverage today is
single cell, with four built in checkpoint contracts. Wider
biomedical AI or omics coverage is not claimed.
