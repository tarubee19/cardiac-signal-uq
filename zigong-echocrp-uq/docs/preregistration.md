# EchoCRP-UQ preregistration (written before any modelling on Zigong HF v1.3)

**Question.** Among hospitalized heart-failure patients with an admission CRP, do routine echocardiographic measurements add predictive information for elevated CRP beyond demographics, vitals, severity class and comorbidities? Exploratory; associational, not causal or clinical.

**Data.** Zigong HF v1.3 (PhysioNet, Restricted licence). Processed locally only; no raw rows leave the machine; only aggregate metrics are shared. 2,008 patients, one row per patient (unique `inpatient.number`); simple stratified splits are leakage-safe at patient level.

**Outcome.** `high.sensitivity.protein` (mg/L). Primary: CRP > 10 mg/L. Sensitivity: > 5 mg/L (dictionary reference upper limit). 3 mg/L dropped (prevalence too high). Cohort: patients with CRP observed.

**Feature sets.** A = demographics, vitals, NYHA/Killip, type of HF, prior admissions, comorbidities. B = A + routine labs (≤90% missing, non-constant). Echo = the 7 echo columns. Excluded: CRP, all discharge/death/readmission/emergency-return variables, GCS, empty/constant columns. Timing of CRP vs echo is not documented.

**Analyses.**
- P1 (primary): A and B models for CRP>10 in all CRP-observed patients.
- P2 (echo add-on): among CRP + any echo: A vs A+echo; B vs B+echo; A + echo-present flags only (informative missingness).
- P2b: A vs A + echo-present flags, all CRP-observed.
- P3 (exploratory): complete-case 3-echo subset, A vs A+echo.
- IPW sensitivity: weights from P(CRP observed | A), clipped at the 1st percentile.

**Models (fixed, not tuned).** Logistic regression (L2, C=0.1, median imputation + missing indicators); histogram gradient boosting (depth 3, lr 0.05, 150 iters, min leaf 20, L2=1). Seed 20261210. No deep learning.

**Evaluation.** Repeated stratified 5-fold CV (out-of-fold predictions averaged over repeats). Locked 25% test set for P1 (never used for any choice). Metrics: AUROC, AUPRC, Brier, ECE, reliability plot. Uncertainty: patient bootstrap CIs, paired bootstrap for ΔAUROC; split-conformal sets (alpha=0.1) on the locked test set with coverage and set size.

**Decision rules.** Echo "adds information" only if the ΔAUROC 95% CI excludes 0 in P2 for both model types and the sign holds in the 5 mg/L analysis. Otherwise report as no demonstrated added value. Null results are reported as such.

**Known limits.** Single centre; selection by clinical suspicion (CRP drawn in ~47%); echo missing = not ordered; no timing; ΔAUROC CIs wide at n≈300.
