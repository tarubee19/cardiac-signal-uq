# EchoCRP-UQ: echo measurements and elevated CRP in heart failure (Zigong HF v1.3)

## Research question
Among hospitalised heart-failure patients with an admission CRP, do routine echocardiographic measurements add predictive information about elevated CRP beyond demographics, vitals, severity class and comorbidities, and are the predictions calibrated and valid on unseen patients?

## Idea and design
Build CRP-prediction models from routine clinical data (feature set A), add routine labs (B) and the seven echo measurements, and compare them in the same patients with patient-level validation. Design, models and decision rule were fixed before modelling ([`docs/preregistration.md`](docs/preregistration.md)). Outputs: AUROC with bootstrap CIs, calibration, conformal prediction sets, and a selection-bias check.

## Summary of findings
- Routine clinical variables give AUROC 0.64 (A) for CRP > 10 mg/L; adding routine labs lifts it to 0.85 (B), confirmed on a locked test set (n = 236). Calibration (ECE 0.03 to 0.07) and conformal coverage (92% to 95%) are reported below.
- Adding seven echo measurements did not change AUROC consistently: 7 of 8 A-versus-A+echo intervals include zero, and the one exception (boosting at 10 mg/L, +0.030) did not appear with logistic regression or at 5 mg/L. The preregistered rule (positive gain for both models at both thresholds) was therefore not met. This analysis is underpowered for effects near 0.03.

## Data
Zigong Fourth People's Hospital heart-failure admissions (Dec 2016 to Jun 2019), PhysioNet v1.3, restricted licence ([DATA.md](../DATA.md)). 2,008 rows = 2,008 unique patients, so patient-level splits are leakage-safe. Outcome `high.sensitivity.protein` (mg/L, reference 0 to 5) observed in 941 patients (46.9%). Processed locally; only aggregates are published.

| Cohort | n | CRP > 10 mg/L (events / non-events) | CRP > 5 mg/L |
|---|---|---|---|
| CRP observed | 941 | 451 / 490 | 631 / 310 |
| CRP + any echo feature | 688 | 319 / 369 | 451 / 237 |
| CRP + LV diameter, mitral E, tricuspid velocity | 311 | 132 / 179 | 194 / 117 |
| CRP + all 7 echo features | 0 | none | none |

Feature sets: **A** = demographics, vitals, NYHA/Killip, HF type, prior admissions, comorbidities. **B** = A + routine labs (includes other inflammatory markers, so its gain is partly circular). **Echo** = 7 echo columns, left missing when absent. Excluded: CRP, all death/readmission/emergency-return/discharge variables, GCS components.

## Method
Design fixed before modelling ([`docs/preregistration.md`](docs/preregistration.md)). Models fixed and untuned: L2 logistic regression (C=0.1, median imputation + missing indicators); histogram gradient boosting (depth 3, 150 iterations). Repeated stratified 5-fold CV (3 repeats), locked 25% test set (n=236), patient bootstrap (500), paired bootstrap for AUROC differences, split-conformal sets (alpha=0.1), inverse-probability weighting for selective CRP ordering (selection model AUROC 0.612). The dry run exposed four readmission columns in the lab group and a missing age-category column; both were fixed in the column grouping before any model ran on real data.

## Results
**Routine-data model, CRP > 10 mg/L (n = 941), AUROC (95% CI)**
| Model | Features | CV AUROC | Locked-test AUROC | Brier (CV) | ECE (CV) |
|---|---|---|---|---|---|
| Logistic regression | A | 0.640 (0.610 to 0.674) | 0.655 (0.585 to 0.725) | 0.238 | 0.049 |
| Logistic regression | B | 0.847 (0.823 to 0.870) | 0.850 (0.804 to 0.897) | 0.162 | 0.053 |
| Gradient boosting | A | 0.612 (0.582 to 0.649) | 0.634 (0.566 to 0.704) | 0.243 | 0.073 |
| Gradient boosting | B | 0.862 (0.841 to 0.885) | 0.858 (0.812 to 0.900) | 0.151 | 0.031 |

**Echo add-on: change in AUROC vs. baseline A (95% CI)** (see `../figures/zigong_echo_delta_auroc.png`)
| Comparison | n | Logreg 10 | Boosting 10 | Logreg 5 | Boosting 5 |
|---|---|---|---|---|---|
| A + echo (any echo) | 688 | -0.009 (-0.029, +0.008) | **+0.030 (+0.005, +0.054)** | -0.004 (-0.021, +0.013) | +0.014 (-0.008, +0.039) |
| A + echo-present flags only | 688 | -0.008 (-0.022, +0.005) | -0.002 (-0.013, +0.009) | -0.013 (-0.023, -0.002) | +0.004 (-0.006, +0.013) |
| A + 3 echo, complete case | 311 | -0.006 (-0.018, +0.006) | -0.012 (-0.047, +0.021) | +0.010 (-0.010, +0.031) | -0.009 (-0.038, +0.020) |
| A + echo-present flags, all CRP | 941 | -0.011 (-0.020, -0.003) | +0.004 (-0.005, +0.013) | -0.008 (-0.017, -0.0003) | -0.006 (-0.012, -0.0001) |

On top of the full lab model (B) at 10 mg/L, adding echo moved AUROC from 0.817 to 0.809 (logistic) and from 0.846 to 0.844 (boosting).

**Conformal prediction (locked test, target coverage 90%)**
| Model | Features | Coverage | Mean set size | Single-label sets |
|---|---|---|---|---|
| Logistic regression | A | 0.949 | 1.79 | 21% |
| Logistic regression | B | 0.936 | 1.49 | 51% |
| Gradient boosting | A | 0.928 | 1.74 | 26% |
| Gradient boosting | B | 0.924 | 1.41 | 59% |

## Interpretation
- Routine clinical variables carry little CRP information (AUROC 0.61 to 0.66); labs lift it to ~0.85, but they include other inflammatory markers, so that says nothing about echo.
- Echo shows no robust gain: one positive interval among eight does not replicate across model or threshold; about 0.4 nominal hits are expected by chance.
- "Echo was ordered" does not predict CRP, so informative missingness is not driving the results.
- Conformal sets are valid but uninformative for the baseline (74% to 79% two-label sets).
- Power is limited: in the 311-patient set, AUROC-change intervals are about 0.03 to 0.05 wide on each side.

## Limitations
Single centre, elderly Chinese HF inpatients, no external validation; CRP drawn in only 47% (selection); no patient has all 7 echo features; timing of CRP vs echo undocumented; associational only; age is categorical; hyperparameters untuned; 8 comparisons without multiplicity correction; calibration plot generated but not reviewed for this write-up.

## Next experiment
The echo sample here is sparse and CRP timing is undocumented. A stronger test needs same-day CRP, structured echo (LVEF, volumes, E/e', strain) in the same patients, a few thousand patients and a second site for external validation. See the [root README](../README.md#next-experiment-what-an-ideal-dataset-needs).

## Reproduce (requires PhysioNet access)
```
python scripts/zigong_audit.py --csv dat.csv        # counts only
python scripts/zigong_gaps.py --dir <folder with dat.csv and dataDictionary.csv>
python scripts/run_pipeline.py --dir <folder> --out results --dry-run
python scripts/run_pipeline.py --dir <folder> --out results
```
`docs/phase0_planning/` holds the earlier MIMIC-IV-based planning notes (not used for results; MIMIC credentialing was not obtained).
