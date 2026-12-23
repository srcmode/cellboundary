# CB024 infeasibility audit

## Verdict

The registered allocation is mathematically infeasible under the registered library rule. The JP result is not a greedy algorithm bug. JP and KR and TH each ask for more library disjoint donors than the number of distinct library sets in that country. SG is not ruled out by its upper bound alone. The four country upper bounds sum to 47 donors. The registered target is 60 donors. No performance was inspected.

## Sources read

The audit read `docs/preregistrations/cb024_aida_confirmatory.md` and `experiments/CB-024-aida-confirmatory/label_gate.json` and `experiments/CB-024-aida-confirmatory/infeasible.json` and `scripts/prepare_cb024_aida.py` and `experiments/CB-015-aida-unseen-pilot/donor_summary.csv.gz`. Only metadata and counts and identifiers were used.

## Complete label gate

The observed author label count is 35. The mapped label count is 26. The excluded label count is 9. Mapped and excluded labels do not overlap. Their union equals the observed label set. The unlisted list is empty. The listed absent list is empty. Each of JP and KR and SG and TH has 35 country label rows. Every country label row has a positive cell count.

The map in the script equals the map in `label_gate.json`. The excluded list in the script equals the excluded list in `label_gate.json`. Every mapped and excluded label appears in the preregistration. The preregistration SHA256 recomputed from the file equals the value stored in `label_gate.json`. That value is e0f80aed7cae0f7ae0a922e50b4b93997912ea9d83626890c528cfcc1f5595c0.

The eight mapped class cell totals recomputed from country label counts match the class gate in `infeasible.json`. The smallest class cell total is 13796 for platelet or megakaryocyte lineage. The smallest donor count with at least five cells in a class is 439 for the same class. Both values pass the registered floors of 500 cells and 30 donors by a wide margin. Every class gate entry passes.

Excluded cell fractions by country recomputed from `label_gate.json` are JP 0.083164 and KR 0.098242 and SG 0.068090 and TH 0.111653. The overall excluded fraction is 0.086488. The infeasible artifact does not report excluded fraction by donor. That reporting gap does not change the allocation result.

## Reconciliation with CB015 donor metadata

The CB015 donor summary has 589 donors in JP and KR and SG and TH combined. The country donor counts are JP 149 and KR 165 and SG 216 and TH 59. All 589 donors have consistent metadata in that summary. Each donor has one sample identifier.

The CB015 B cell counts omit memory_B_IGHMhi and memory_B_IGHMlo cells. The mapped cell increase from the CB015 summary to the CB024 label gate is JP 7231 and KR 9663 and SG 9032 and TH 2957. Those increases exactly equal the memory_B_IGHMhi plus memory_B_IGHMlo counts in `label_gate.json` for the same countries. Donor counts with at least five cells match exactly between the CB015 summary and the CB024 class gate for the other seven classes. The B cell donor count rises from 579 to 584 after the complete B cell map is applied.

Using the older CB015 label counts, donors with at least five cells in every class number JP 91 and KR 160 and SG 123 and TH 47. No JP donor and no KR donor fails only the older B cell count. One SG donor and one TH donor fail only the older B cell count. The CB024 eligible count before prior donor exclusion is therefore JP 91 and KR 160 from this reconciliation. SG is at most 124 and TH is at most 48 from this reconciliation. The script reports JP eligible pool 88 after prior donor exclusion. The difference from 91 is 3 donors. Prior donor removal can only lower a maximum. It cannot raise an upper bound.

## Library structure

JP has 19 unique libraries in 10 distinct library sets. Nine JP sets contain two libraries. One JP set contains one library. JP has 134 donors with two libraries and 15 donors with one library.

KR has 22 unique libraries in 11 distinct library sets. Every KR set contains two libraries. Every KR donor has two libraries.

SG has 40 unique libraries in 22 distinct library sets. Eighteen SG sets contain two libraries. Four SG sets contain one library. SG has 168 donors with two libraries and 48 donors with one library.

TH has 8 unique libraries in 4 distinct library sets. Every TH set contains two libraries. Every TH donor has two libraries.

No library appears in more than one distinct library set. No library spans more than one country. Donors with the same library set share every library in that set. The registered rule allows at most one selected donor from each library set. The number of distinct library sets is therefore an upper bound on library disjoint donors in each country. This bound holds before eligibility and prior donor restrictions are applied. Every library set in each country contains at least one donor who passes the older CB015 five cell rule in every class.

## Allocation against upper bounds

JP target is 18. JP upper bound is 10. JP shortfall is at least 8.

KR target is 18. KR upper bound is 11. KR shortfall is at least 7.

SG target is 16. SG upper bound is 22. The SG bound alone does not rule out 16.

TH target is 8. TH upper bound is 4. TH shortfall is at least 4.

The total target is 60. The total upper bound is 47. The total shortfall is at least 13.

## Greedy algorithm check

The script sorts eligible donors inside each country by SHA256 of the seed plus donor identifier. It then moves round robin across population group and sex strata. It permanently skips a donor whose libraries intersect libraries already used. In a general conflict graph that greedy rule gives a maximal set and need not give a maximum set.

This metadata has a special structure. Conflict groups are the distinct library sets. Those sets are mutually disjoint. Any maximal library disjoint set therefore contains one donor from every library set that still has an eligible donor. Greedy choice inside a set cannot block a donor in another set. The greedy result is maximum for JP under this structure.

Replaying the script selection rule on the JP donors who pass the older CB015 five cell rule reproduces the exact chosen sequence in `infeasible.json`. The chosen count is 10. The chosen donors cover all 10 JP library sets with one donor per set. The alternating female and male order also matches the two JP sex strata. There is no evidence of a greedy bug causing the JP stop.

The script processes JP first and stops there. `infeasible.json` alone therefore does not prove the KR and SG and TH results. The library set upper bounds in this audit supply that proof for KR and TH and the total. Exact maxima after prior donor exclusion for KR and SG and TH were not computed from the listed artifacts. Exact values are not needed to prove that the registered allocation fails. SG exact feasibility after prior donor exclusion remains unsettled by the upper bound alone.

## Decision boundary

A rescue would need a changed allocation or a changed library rule or a changed donor scope. The preregistration says allocation is not silently moved. Any such change needs a protocol amendment and a new preregistration before sampling. This audit made no sampling decision and inspected no performance.
