# AUDIT-1 clean rerun of CB-001 and CB-002

Method: git archive of HEAD into a clean directory, raw data and venv linked,
original experiment artifacts untouched. Ran scripts/run_cb001.py and
scripts/run_cb002.py end to end, then compared headline metrics against the
committed originals.

Result: exact reproduction, zero difference at 10 decimal places on every
compared metric.

CB-001 logistic OOF: accuracy 0.9457922669, balanced accuracy 0.8943855233,
macro F1 0.9128080647, log loss 0.2346663986, ECE 0.0375517768, error AUROC
0.8644477767, selective accuracy at 80% coverage 0.9848341232. Dimensions
2638 cells x 32738 genes, label counts unchanged.

CB-002 LODO pooled: accuracy 0.9456760049, balanced accuracy 0.8511898084,
macro F1 0.8670555618, log loss 0.2525658684, ECE 0.0369167933, error AUROC
0.9120106931, selective accuracy at 80% coverage 0.9897482745. Transfer
CB-001 to Kang 0.8866 and Kang to CB-001 0.9230 reproduced.

Runtimes: CB-001 63.6s, CB-002 356.9s, CPU only. No discrepancies found.
CB-003 rerun remains queued.
