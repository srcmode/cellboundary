# CB010 head confidence discrepancy explained

Date 2026-12-21. Real saved CB010 embeddings and real saved predictions only. No CB010 artifact was changed. Nothing was published.

## Question

The Scientific Auditor found that donor fold head predictions matched 32 of 32 saved predictions in the parity environment but maximum confidence difference was 0.030777096774. Earlier audit work in the original environment had reproduced confidence closely. The parity report did not explain the gap.

## Check run

The same 32 fixed real pilot cells were retrained from saved embeddings in both environments. Training used training donors only. StandardScaler was fit on training donors. LogisticRegression used C 1.0 and solver lbfgs and max_iter 1000 in both environments. This matches the CB010 head design.

Original CB010 environment used Python 3.12.3 and scikit-learn 1.9.1 and SciPy 1.11.4 and NumPy 1.26.4. It reproduced 32 of 32 predictions. Maximum confidence difference against saved confidence was 0.000000953669714. That small remainder fits saved confidence rounding and float32 probability storage.

Parity environment used Python 3.12.3 and scikit-learn 1.9.1 and SciPy 1.17.1 and NumPy 1.26.4. It also reproduced 32 of 32 predictions. Maximum confidence difference was exactly 0.03077709677395024. That matches the parity artifact value digit for digit.

## Cause

The only recorded solver stack difference is SciPy version. The lbfgs optimizer inside scikit-learn comes from SciPy. Iteration counts differed in every donor fold. Kang donor 1244 used 189 iterations in the original environment and 179 iterations in the parity environment. That fold produced the largest confidence gap on barcode ATGCGCCTATTTCC-1 with saved confidence 0.6766060591 and parity reproduced confidence 0.6458289623260498 and original reproduced confidence 0.6766067147254944.

The head tolerance was the scikit-learn default. With a loose stopping tolerance the two SciPy versions stop at slightly different coefficient points. Predictions stayed the same on all 32 cells. Confidence moved most where the class margin was softer.

## Meaning

This closes the unexplained discrepancy. It is an environment solver version effect. It is not evidence that CB010 embeddings changed. It is not evidence that saved predictions were wrong. It is not official scGPT parity evidence either.

Future head reproduction must pin SciPy beside scikit-learn and NumPy and must state a confidence tolerance before comparison. A tolerance of 0.000002 would pass the original environment result on these 32 cells and would correctly flag the parity environment result as a different solver stack.

## Remaining gates

Official scGPT parity is still unproven because the official package never imported. Tier 1 and Tier 2 and GELU versus ReLU remain untested. Truncation sensitivity on 659 cells has not run. Full cohort extraction remains NO GO for Wilk and Kang until the Scientific Auditor gates pass.
