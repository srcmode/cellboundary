# CB014 Runtime scaling and reproducibility

Real Wilk CB010 pilot cells. Nested subsets 12, 24, 48 evenly spaced by detected raw genes. Twenty four cell subset repeated three times per model. Batch size 16. CPU only.

scGPT preprocess plus inference median 2.216 seconds per cell across repeats. Coefficient of variation 0.096. Scaling seconds per cell {'12': 2.7102779559166756, '24': 2.215758643749998, '48': 2.308820813708332}.

Geneformer inference median 0.596 seconds per cell across repeats. Coefficient of variation 0.023. Scaling seconds per cell {'12': 0.7833439723333223, '24': 0.5959595065833317, '48': 0.880083878000003}. Collapse and tokenization measured separately in CSV.

Peak process RSS 1.551 GiB. Reproducibility comparisons are in metrics JSON. Hash equality, maximum absolute difference, and cosine are reported separately. Similar embeddings are not called identical unless hash equal.

AIDA mean genes per cell is 2011 from primary CELLxGENE API. Wilk benchmark therefore does not directly estimate AIDA Geneformer tokenization or inference, and scGPT truncation rate will be higher. Frozen protocol first 256 cell runtime gate remains required after approved download.

No historical artifact modified. No AIDA download. Full cohort extraction NO GO.
