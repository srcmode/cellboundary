# CB024 R1 sampling report

A fresh disk gate and sampling were recorded. Sampling followed the frozen
CB024 R1 protocol with no substitutions and no protocol change.

## Gate recheck

Free disk before sampling was 117196525568 bytes. Frozen floor is
107374182400 bytes. Free disk after independent review was 117161422848
bytes. The floor remained met.

Pinned AIDA asset SHA256 is
9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e.
Preregistration SHA256 is
c184c106e1f57bfd780aede6ce8667cab5299c3c91b18cf494257756903abf68.
Label gate SHA256 is
c75cd1f0dbafd32ace70eef4e7fd1bf29e78187ff961c86f383f4779be4c837b.
All frozen model file hashes in the sampling execution manifest matched.

Complete label gate passed. Observed author labels numbered 35. Mapped
labels numbered 26. Excluded labels numbered 9. Unlisted labels numbered
zero. Every broad class passed the cell and donor support gates.

## Cohort

Selected donors numbered 47. Allocation was Japan 10 and Korea 11 and
Singapore 22 and Thailand 4. No replacement or substitution was used.

Sampled cells numbered 4395 of a 4512 maximum. Cells by country were
Japan 938 and Korea 1041 and Singapore 2051 and Thailand 365.

Cells by broad label were B cells 564 and CD14 monocytes 564 and CD4 T
cells 564 and CD8 T cells 564 and FCGR3A monocytes 558 and NK cells 564
and dendritic cells 549 and platelet or megakaryocyte lineage 468.

Cells per donor ranged from 86 to 96. Cells per donor class ranged from
5 to 12 under the frozen cap of 12.

Eligible donor pool numbered 409 from 589 donors in scope. Eligible pool
by country was Japan 88 and Korea 155 and Singapore 121 and Thailand 45.
Reserve donors numbered 362.

Ineligible donors numbered 180. Prior CB015 and CB018 donors numbered
20. Donors below five cells in at least one class numbered 167. Metadata
inconsistent donors numbered zero. Metadata missing donors numbered
zero. Exclusion reasons overlap and are not additive.

## Leakage and provenance

Selected donors are disjoint from CB015 and CB018 donors. Selected
samples are disjoint from prior samples. Barcode and sample pairs are
disjoint from prior work. Full library sets are disjoint inside R1 across
89 library IDs. Sample IDs numbered 47 and are disjoint inside R1.

Sampled library overlap with prior work is 37 library IDs against CB015
and 37 against CB018. This is allowed by the frozen design and remains a
limitation. New donors do not guarantee new library sets or batches
relative to prior work.

Singapore contributes 22 of 47 donors. The estimand remains allocation
specific and pooled. Country results remain descriptive only. Private
pretraining exposure cannot be excluded.

Sampling manifest SHA256 is
2ce688a1427d2527696818b2f80d63a89e8887c29bbd99902fe253e8529f293a.
Donor selection gate SHA256 is
63785bd81ce6418a23e82bb664b20daa577bbfaf728b14f7beffeeec0eefaf26.
Selected counts SHA256 is
a00536fcf1ca0bb209bb34d79c5e4fbbd97b0e5bd0553991d1f7d909dcacbeda.
Selected counts shape is 4395 cells by 35477 genes with 9573417 nonzero
entries. Licence record is CC BY 4.0 public matrix with attribution.

## Independent review

Separate audit code recomputed the eligible pool and frozen selection
from source metadata. It verified donor summary identity and selection
order and reserve order and source row metadata and barcode identity and
raw integer counts and detected genes and total counts and provenance
hashes.

Overall cohort audit verdict is PASS_WITH_LIMITATIONS. Leakage controls
pass with limitations for the reasons above. Every other named check
passed. CB020 FAIL remains unchanged.

## Resource use and boundaries

Selection logic tests used 4.438 seconds. Sampling elapsed time was
325.954 seconds with peak RSS 1.143 GiB. Independent review elapsed time
was 308.434 seconds with peak RSS 1.228 GiB. Heavy model time was zero.


Known same day CellBoundary compute minimum after this stage is
2824.821 seconds or 0.785 hours. The opening balance remains incomplete
because other same day work has no unified resource record. This known minimum is
below the 8 hour daily compute cap and is not presented as complete
cumulative use.

No embeddings were extracted. No model
was run. No performance was inspected. Nothing was pushed or published.
No file was deleted during sampling. Full cohort extraction remains NO
GO.

## Next authorization

Request Model execution gate under the frozen CB024 R1
protocol. Sampling readiness does not authorize embeddings or models.
