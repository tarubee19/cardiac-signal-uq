# CalibPPG-VitalDB

![results](../figures/calibppg_results.png)
Calibrated, subject-disjoint prediction of cardiac stroke volume (SV) from finger PPG on open VitalDB data, plus a test of whether device-derived SV carries information about inflammation (CRP).
Open data only (VitalDB, CC BY 4.0). No credentialed data. Aggregate results only; no patient-level files are published.

## Results (250 subjects, 7,496 10-s windows; locked test = 50 subjects)
**Part A - PPG to SV (MAE, mL)**
| Model (dev CV, subject-grouped) | MAE |
|---|---|
| Mean baseline | 18.46 |
| Demographics, ridge | 15.86 |
| PPG only, ridge | 17.67 |
| Demographics + PPG, ridge | **14.25** |
| Demographics + PPG, HGB | 15.12 |
- H2 supported: adding PPG to demographics lowered MAE by 1.6 mL (95% CI 0.8 to 2.3; ridge) and 2.0 mL (1.3 to 2.7; HGB). On the locked test: ridge 14.72 -> 13.17 mL. PPG alone was no better than the mean baseline on the locked test. The gain is modest and comes from combining PPG with demographics.
- H1 supported: random-window splitting gave MAE 10.55 (r 0.81) versus 15.12 (r 0.53) subject-disjoint, so window-level leakage understates error by about 30%.
- H3 partly supported: global conformal coverage 90.5% (target 90%), but intervals are wide (+/- 30 mL) and coverage varied by signal quality (Mondrian: 94.8%, 93.1%, 84.3% across SQI terciles). Reported as is.
- H4 not supported: abstaining on the lowest-SQI half changed MAE by 0.75 mL (95% CI -0.02 to 1.58), which includes zero.
- SVI (SV / BSA) gives the same conclusion: demographics + PPG ridge improves MAE by 0.97 (0.53 to 1.41).

**Part B - SV and CRP (535 cases with preop CRP within 30 days; 147 above 0.5 mg/dL, 101 above 1.0)**
- Adding SV/SVI to clinical features did not improve AUROC for CRP > 0.5 mg/dL (logreg A 0.734 -> 0.730; delta -0.004, CI -0.011 to 0.004; with labs 0.791 -> 0.790). All intervals include zero or are negligible.
- CRP > 1.0 mg/dL: delta AUROC up to +0.010 (HGB, with labs, CI 0.000 to 0.022); not robust across models.
- SVI vs log10 CRP adjusted slope -0.74 (95% CI -1.92 to 0.44); unadjusted Spearman 0.003. No association detected.
- Conclusion: **null** - consistent with the earlier Zigong echo-CRP null.

## Limitations
- Stroke volume is device-estimated (FloTrac/EV1000 from the arterial waveform) not echo; it depends on age, sex and body size, which is why the demographics baseline is strong.
- Finger PPG under anaesthesia, not earlobe; one hospital; 250 subjects; windows from one case are correlated (handled by subject-level splits and bootstrap).
- CRP timing varies (median 1.6 days before surgery); CRP is not causal evidence; no novelty claim (PPG for cardiac function is an active literature).

## Reproduce
From this folder: `export PYTHONPATH=$PWD`, download VitalDB `cases`, `trks`, `labs` CSVs to a folder (`https://api.vitaldb.net/cases`, `/trks`, `/labs`, gzip-compressed CSV), then run `python scripts/01_extract.py --vdb <folder> --out results` -> `02_partA_ppg_sv.py` -> `03a_build_crp_table.py` -> `03b_partB_crp.py`. `pytest tests` runs 6 unit tests (synthetic signals).

## CV bullet
Built an open-data (VitalDB) pipeline predicting stroke volume from finger PPG with subject-disjoint validation, split-conformal intervals and signal-quality abstention; showed random-window splits understate error ~30% and PPG improves on a demographics baseline by 1.6 mL MAE (CI 0.8-2.3); a preregistered test found device-derived SV adds no information on CRP (null, reported).
