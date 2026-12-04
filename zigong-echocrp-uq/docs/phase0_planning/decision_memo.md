# Decision memo (Phase 0) - PROVISIONAL, not locked

Locking requires the feasibility counts (see data_feasibility_report.md).

## Recommended design if feasibility passes
- Data: MIMIC-IV v3.1 labevents + MIMIC-IV-Echo v1.0.1 structured measurements, linked by `subject_id`.
- Cohort: one analysed echo-CRP pair per patient (or all pairs with grouped splits), pairing window chosen and justified before looking at model results; sensitivity analysis at other windows.
- Label: elevated CRP, threshold fixed in the preregistration from assay type, units and literature (not tuned on results). Continuous CRP as secondary.
- Models: logistic regression (regularized), random forest, gradient boosting. No deep learning.
- Comparison: demographics + basic clinical baseline vs baseline + echo measurements (LVEF first, then a small justified set).
- Evaluation: patient-grouped train/validation/test, locked test set, AUROC, AUPRC, sensitivity, specificity, balanced accuracy, Brier score, calibration error and plots; cluster bootstrap CIs; no threshold tuning on the test set.
- Uncertainty: calibration, cluster-bootstrap CIs, optional split-conformal sets; label any Bayesian model as such.
- Clustering: only if it answers a stated question (e.g. echo phenotypes vs CRP); otherwise skip and say why.
- Claims: no clinical usefulness, no causality. All pre-specified results are reported.

## If feasibility fails
Do not widen windows arbitrarily or fabricate pairs. Options in order: another inflammatory marker in the same cohort, a descriptive association study, another dataset (not yet audited).

## Next phase trigger
Run the counts, fill the feasibility report, then write `preregistration.md` and lock this memo. Phase 1 (repo infrastructure) starts after that.
