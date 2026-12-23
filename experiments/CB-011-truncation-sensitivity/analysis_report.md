# CB011 truncation sensitivity

Real CB010 pilot cells only. New inference only for 659 actually truncated cells, 612 Wilk and 47 Kang. Non truncated embeddings reused unchanged. Historical CB010 artifacts unchanged by SHA256.

Runtime seconds 7745.4. CPU only. Full probabilities saved.

## Headline results

kang reference accuracy 0.8617, truncated accuracy 0.6809, reference reproduced prediction agreement 1.0000.

| Arm | Head | Accuracy | Truncated accuracy | Accuracy diff | Donor bootstrap 95 CI | Truncated flips | Flip rate | ECE | Truncated ECE | Log loss | Brier | Error AUROC | Cosine median | Material |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| top_expression | fixed_head | 0.8625 | 0.7234 | 0.0008 | [-0.0007, 0.0023] | 6 | 0.1277 | 0.0740 | 0.1770 | 0.5910 | 0.2127 | 0.8178 | 0.9995 | True |
| top_expression | retrained_head | 0.8633 | 0.7021 | 0.0016 | [-0.0012, 0.0047] | 5 | 0.1064 | 0.0734 | 0.1976 | 0.5766 | 0.2131 | 0.8163 | 0.9995 | True |
| random_replicate_1 | fixed_head | 0.8617 | 0.6809 | 0.0000 | [-0.0011, 0.0012] | 4 | 0.0851 | 0.0747 | 0.2156 | 0.5897 | 0.2126 | 0.8206 | 0.9996 | True |
| random_replicate_1 | retrained_head | 0.8629 | 0.7021 | 0.0012 | [-0.0022, 0.0048] | 5 | 0.1064 | 0.0734 | 0.1886 | 0.5882 | 0.2117 | 0.8188 | 0.9996 | True |
| random_replicate_2 | fixed_head | 0.8629 | 0.7447 | 0.0012 | [0.0004, 0.0023] | 3 | 0.0638 | 0.0733 | 0.1378 | 0.5878 | 0.2115 | 0.8182 | 0.9996 | True |
| random_replicate_2 | retrained_head | 0.8637 | 0.7447 | 0.0019 | [-0.0018, 0.0050] | 3 | 0.0638 | 0.0729 | 0.1412 | 0.5750 | 0.2112 | 0.8191 | 0.9996 | True |
| random_replicate_3 | fixed_head | 0.8625 | 0.7234 | 0.0008 | [-0.0011, 0.0025] | 6 | 0.1277 | 0.0738 | 0.1736 | 0.5851 | 0.2122 | 0.8205 | 0.9996 | True |
| random_replicate_3 | retrained_head | 0.8648 | 0.7447 | 0.0031 | [-0.0007, 0.0067] | 5 | 0.1064 | 0.0732 | 0.1591 | 0.5729 | 0.2118 | 0.8196 | 0.9996 | True |
| random_replicate_4 | fixed_head | 0.8625 | 0.7234 | 0.0008 | [-0.0007, 0.0022] | 4 | 0.0851 | 0.0740 | 0.1923 | 0.5904 | 0.2123 | 0.8193 | 0.9997 | True |
| random_replicate_4 | retrained_head | 0.8648 | 0.7447 | 0.0031 | [-0.0016, 0.0079] | 5 | 0.1064 | 0.0717 | 0.2024 | 0.5891 | 0.2121 | 0.8136 | 0.9997 | True |
| random_replicate_5 | fixed_head | 0.8625 | 0.7234 | 0.0008 | [-0.0007, 0.0022] | 4 | 0.0851 | 0.0739 | 0.2025 | 0.5877 | 0.2122 | 0.8195 | 0.9996 | True |
| random_replicate_5 | retrained_head | 0.8672 | 0.7447 | 0.0055 | [0.0000, 0.0106] | 5 | 0.1064 | 0.0692 | 0.1613 | 0.5739 | 0.2113 | 0.8127 | 0.9996 | True |
| expression_stratified | fixed_head | 0.8637 | 0.7872 | 0.0019 | [0.0008, 0.0030] | 6 | 0.1277 | 0.0728 | 0.1554 | 0.5887 | 0.2118 | 0.8164 | 0.9996 | True |
| expression_stratified | retrained_head | 0.8637 | 0.7872 | 0.0019 | [0.0000, 0.0036] | 5 | 0.1064 | 0.0727 | 0.1608 | 0.5774 | 0.2125 | 0.8176 | 0.9996 | True |
| full_length_exploratory | fixed_head | 0.8629 | 0.7447 | 0.0012 | [-0.0004, 0.0026] | 5 | 0.1064 | 0.0734 | 0.1723 | 0.5884 | 0.2121 | 0.8181 | 0.9998 | True |
| full_length_exploratory | retrained_head | 0.8640 | 0.7447 | 0.0023 | [-0.0018, 0.0063] | 5 | 0.1064 | 0.0722 | 0.1605 | 0.5788 | 0.2117 | 0.8174 | 0.9998 | True |

wilk reference accuracy 0.9243, truncated accuracy 0.9542, reference reproduced prediction agreement 1.0000.

| Arm | Head | Accuracy | Truncated accuracy | Accuracy diff | Donor bootstrap 95 CI | Truncated flips | Flip rate | ECE | Truncated ECE | Log loss | Brier | Error AUROC | Cosine median | Material |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| top_expression | fixed_head | 0.9233 | 0.9510 | -0.0010 | [-0.0061, 0.0039] | 14 | 0.0229 | 0.0410 | 0.0244 | 0.2612 | 0.1207 | 0.9023 | 0.9992 | True |
| top_expression | retrained_head | 0.9267 | 0.9559 | 0.0024 | [-0.0023, 0.0072] | 11 | 0.0180 | 0.0406 | 0.0220 | 0.2606 | 0.1179 | 0.8952 | 0.9992 | False |
| random_replicate_1 | fixed_head | 0.9224 | 0.9477 | -0.0019 | [-0.0043, 0.0005] | 12 | 0.0196 | 0.0411 | 0.0274 | 0.2666 | 0.1220 | 0.9010 | 0.9994 | False |
| random_replicate_1 | retrained_head | 0.9176 | 0.9428 | -0.0067 | [-0.0114, -0.0028] | 17 | 0.0278 | 0.0463 | 0.0261 | 0.2707 | 0.1253 | 0.9076 | 0.9994 | True |
| random_replicate_2 | fixed_head | 0.9248 | 0.9559 | 0.0005 | [0.0000, 0.0015] | 11 | 0.0180 | 0.0398 | 0.0224 | 0.2662 | 0.1203 | 0.8967 | 0.9993 | False |
| random_replicate_2 | retrained_head | 0.9229 | 0.9542 | -0.0014 | [-0.0066, 0.0038] | 13 | 0.0212 | 0.0413 | 0.0249 | 0.2720 | 0.1222 | 0.8962 | 0.9993 | True |
| random_replicate_3 | fixed_head | 0.9238 | 0.9526 | -0.0005 | [-0.0042, 0.0030] | 7 | 0.0114 | 0.0403 | 0.0222 | 0.2657 | 0.1204 | 0.8994 | 0.9994 | False |
| random_replicate_3 | retrained_head | 0.9233 | 0.9510 | -0.0010 | [-0.0042, 0.0043] | 10 | 0.0163 | 0.0405 | 0.0254 | 0.2658 | 0.1215 | 0.8990 | 0.9994 | False |
| random_replicate_4 | fixed_head | 0.9229 | 0.9493 | -0.0014 | [-0.0033, 0.0009] | 11 | 0.0180 | 0.0413 | 0.0259 | 0.2653 | 0.1222 | 0.8982 | 0.9994 | False |
| random_replicate_4 | retrained_head | 0.9262 | 0.9510 | 0.0019 | [-0.0024, 0.0074] | 16 | 0.0261 | 0.0399 | 0.0202 | 0.2648 | 0.1212 | 0.8902 | 0.9994 | True |
| random_replicate_5 | fixed_head | 0.9238 | 0.9526 | -0.0005 | [-0.0042, 0.0044] | 13 | 0.0212 | 0.0407 | 0.0227 | 0.2643 | 0.1198 | 0.8990 | 0.9993 | True |
| random_replicate_5 | retrained_head | 0.9224 | 0.9559 | -0.0019 | [-0.0043, 0.0005] | 13 | 0.0212 | 0.0416 | 0.0212 | 0.2677 | 0.1210 | 0.9003 | 0.9993 | True |
| expression_stratified | fixed_head | 0.9243 | 0.9542 | 0.0000 | [-0.0028, 0.0024] | 10 | 0.0163 | 0.0402 | 0.0274 | 0.2657 | 0.1212 | 0.8961 | 0.9994 | False |
| expression_stratified | retrained_head | 0.9248 | 0.9542 | 0.0005 | [-0.0047, 0.0054] | 10 | 0.0163 | 0.0380 | 0.0264 | 0.2675 | 0.1220 | 0.8910 | 0.9994 | False |
| full_length_exploratory | fixed_head | 0.9238 | 0.9526 | -0.0005 | [-0.0029, 0.0019] | 7 | 0.0114 | 0.0408 | 0.0239 | 0.2620 | 0.1201 | 0.9003 | 0.9997 | False |
| full_length_exploratory | retrained_head | 0.9233 | 0.9542 | -0.0010 | [-0.0048, 0.0038] | 6 | 0.0098 | 0.0436 | 0.0217 | 0.2643 | 0.1210 | 0.8986 | 0.9997 | False |

## Interpretation boundary

Materiality rule was prespecified as absolute cohort accuracy change at least 0.01, truncated prediction flips at least 2 percent, or donor bootstrap interval excluding zero.

Full length arm is exploratory and exceeds checkpoint max sequence length. It is not official inference.

Tier 2 official preprocessing equivalence remains not established. This experiment tests gene selection inside CB010 pipeline only.

Wilk pretraining overlap remains probable and Kang exclusion probable. Sensitivity results do not establish unseen cohort generalization and do not authorize full cohort extraction.

Reference raw CLS magnitude is unavailable because CB010 saved normalized embeddings only. New arm raw CLS norms are in metrics and diagnostics.

Per donor and per label effects, balanced accuracy, macro F1, selective accuracy, entropy error detection, McNemar counts, and truncated subgroup intervals are in metrics.json. Full probabilities are in probabilities_full.npz and predictions_full_probabilities.csv.gz.

## Execution interruption record

First execution attempt was terminated by service restart during Wilk random replicate 2 at 400 of 612 cells. Completed arm embedding caches were preserved. Resumed execution reused those caches and completed all arms. Interrupted log is first_run_interrupted.log. Runtime in metadata is resumed run runtime and excludes first attempt inference already cached.

## Scientific conclusion

Cohort accuracy was stable under every arm. Maximum absolute cohort accuracy change was 0.0055 in Kang and 0.0067 in Wilk, below prespecified 0.01 threshold. Median embedding cosine to reference was at least 0.9992 in every cohort arm. Prediction flips nevertheless triggered materiality in all Kang head arms because only 47 truncated cells make 3 flips equal 6.38 percent, and in several Wilk arms where flips reached at least 2 percent or donor interval excluded zero. Truncation gene selection therefore does not explain cohort level CB010 conclusions, but individual truncated cell predictions are not fully stable, especially Kang truncated cells and retrained Wilk heads.
