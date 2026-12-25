# External evaluator feedback template

Use this when returning a run under the external usability
protocol in [external_validation.md](external_validation.md).
Copy the headings into your reply and write your answer under
each one. The same fields are in the GitHub issue template at
https://github.com/srcmode/cellboundary/issues/new?template=external-validation.yml
so either route returns the same record. If you would rather not
use a public issue, send the completed headings by email to the
address in the README contact section.

Answer in your own words. A short honest answer is worth more
than a polished one, and a failed step is useful evidence, not a
tester failure. Do not attach raw patient data, your cohort file
or anything under a confidentiality agreement. Attach only a
redacted report you have reviewed. Redacted mode pseudonymizes
identity strings with keyed tokens. That is pseudonymization, not
anonymization, so review the report before sending it.

## Your setup

Operating system and version, Python version, and how you
installed CellBoundary. Name the commit or version you ran if
you know it. Say whether you had used or seen the project
before this run.

## Install

How long install took, where you got stuck, and whether you
needed maintainer help. Help is allowed. It changes what the run
proves, so record it plainly, including what the help was.

## Public PBMC3k run

The checksum you measured, the inspect exit code, the explain
exit code, and the gate counts you saw, meaning how many gates
passed, failed and were unknown. The protocol page states the
expected values. If your run differed, give your values exactly
as produced and say which step differed.

## Your own cohort, if you ran one

Say what kind of cohort it was in general terms, without
identifying it, and which checkpoint contract you inspected
against. Give the overall result and exit code. Then, for each
gate that did not pass, say in your own words what you
understood it to mean and who you understood owns supplying the
missing evidence. Say whether PASS looked reachable from your
side alone, and why.

If you did not run your own cohort, say so and say why. That is
a complete answer to this section.

## Reading the result

Did UNKNOWN read as proof missing, or as a soft pass? Name any
gate result that surprised you or looked wrong, and the evidence
that supports a different result if you have it.

## Would it change a decision

Say whether the result would change a real decision of yours,
yes or no, with the reason. A plain no with a reason is as
useful as a yes.

## What is missing for real use

What you would need before running this in a real pipeline.
Name the adapter, checkpoint contract, documentation or other
piece that is missing, in the order it blocks you.

## Synthetic kit, if you ran it

The line the kit ended with and its exit code. The kit is a
mechanics check on invented fixtures. Matching it proves the
software behaved as recorded on your machine and nothing about
your cohort. If you did not run it, say so.

## Quoting your report

Say whether the project may quote your report with attribution,
quote it anonymously, or not quote it. Returned reports are
committed to the repository only in the redacted form you
reviewed and sent.
