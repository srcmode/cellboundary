# CB019 audit revision: why the correction changed no headline number

Written after execution and audit PASS. No CB019 number was changed.

Corrected baseline accuracy, every variant accuracy, and every
specificity contrast are exactly equal to historical CB-007.
Mean displacement differs by at most 1.2e-07, which is the disclosed
float64 displacement calculation against the historical float32
calculation, not an embedding difference.

The marker audit restored exactly two omitted tokens, both in the
B cell set: token 24034 from the second CD79A gene column
ENSG00000272985, and token 20034 from duplicate HLA-DRA gene columns.
All marker tokens rise from 29 historical to 31 corrected. No other
lineage token set changed.

A post execution count on the identical tokenized subset sequences
found token 20034 in 0 of 1206 cells and token 24034 in 0 of 1206
cells, against token 3078, the first CD79A token, in 133 cells and
token 17585, the first HLA-DRA token, in 660 cells. The omitted
tokens therefore never occurred in any CB-007 subset sequence, so
corrected deletion removed exactly the same tokens from every cell as
historical deletion, and the matched random control deleted the same
count from the same non marker pool. Fresh Geneformer inference on
those identical sequences reproduced the historical accuracies and
specificity contrasts exactly.

Claim boundary after this revision: the historical CB-007 flaw was
real in code and could matter on other cells where those duplicate
symbol genes are detected and tokenized, but on this frozen subset it
had zero effect. CB019 validates the historical headline numbers for
this subset under the corrected deletion rule. It does not show the
flaw is harmless in general.
