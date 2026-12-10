# Cardiac signal ML with honest uncertainty

Two small, pre-specified, leakage-safe studies on whether **heart-function signals** can be predicted from wearable-style sensors and whether they carry information about **inflammation (CRP)**. Both report their null results as nulls.

| | Project | Data | Question | Headline |
|---|---|---|---|---|
| 1 | [`zigong-echocrp-uq`](zigong-echocrp-uq) | Zigong heart-failure EHR (PhysioNet, restricted), 941 patients with CRP | Do routine echo measurements add information on elevated CRP beyond clinical variables? | **Null**: 7 of 8 AUROC-change intervals include zero |
| 2 | [`calibppg-vitaldb`](calibppg-vitaldb) | VitalDB open data (CC BY 4.0), 250 subjects, 7,496 PPG windows | (A) How well and how reliably can finger PPG predict stroke volume on unseen patients? (B) Does stroke volume carry CRP information? | **A**: PPG + demographics beats demographics by 1.6 mL MAE (95% CI 0.8 to 2.3); random-window splits understate error ~30%. **B**: null |

## In simple terms
Hospitals measure how well the heart pumps (echo, stroke volume) and, separately, how inflamed the body is (CRP blood test). Wearables such as an earlobe or finger light sensor (PPG) could in principle track heart function cheaply. Two questions follow: *can a sensor signal estimate heart function reliably on new patients?* and *does heart function relate to inflammation?* The work here tests both with a design written down **before** modelling, strict patient-level splits (the same person never appears in both train and test), and uncertainty reported on every number.

## Plan and what happened
| Planned step | Status | Result |
|---|---|---|
| Write the design before fitting any model (decision rules, fixed hyperparameters, seed) | Done, both projects | `docs/preregistration.md` in each project |
| Patient/subject-level splits and a locked test set | Done | Random-window splitting inflated apparent accuracy by ~30% (project 2) |
| Echo to CRP (project 1) | Done on real data | Null, underpowered; only 1 of 8 comparisons had an interval excluding zero, and it did not replicate across model or threshold |
| PPG to stroke volume (project 2A) | Done on real data | Small real gain over demographics; PPG alone is not enough |
| Calibrated uncertainty (conformal) and quality-based abstention | Done | Conformal coverage ~90% but wide intervals (about ±30 mL); abstention gain CI includes zero |
| Stroke volume to CRP (project 2B) | Done on real data | Null (AUROC 0.734 vs 0.730) |
| Earlobe PPG and real echo with CRP in one dataset | **Not possible with open data** | No open dataset pairs echo, PPG and CRP; next step would use MIMIC-IV-Echo under credentialing |

## Figures
![Zigong forest plot](figures/zigong_echo_delta_auroc.png)
![CalibPPG results](figures/calibppg_results.png)
![VitalDB CRP null](figures/vitaldb_crp_null.png)

## Methods in one paragraph
Subject/patient-grouped repeated k-fold cross-validation plus a locked test split; fixed, untuned models (L2 logistic regression or ridge; histogram gradient boosting); subject-level bootstrap confidence intervals and paired bootstrap for AUROC/MAE differences; calibration (Brier, ECE); split-conformal prediction (Mondrian by signal-quality tercile in project 2); selection-bias sensitivity (inverse-probability weighting, project 1). Hyperparameters and decision rules are fixed in each `preregistration.md`.

## Limitations (applies to both)
Single-centre cohorts; associational only, no causal or clinical claims; no novelty claim (PPG-based cardiac-function estimation is an active literature); stroke volume in project 2 is device-estimated (FloTrac/EV1000), not echo, and depends on age, sex and body size; finger PPG under anaesthesia, not earlobe.

## Data and reproducibility
See [`DATA.md`](DATA.md): no patient-level data, splits or models are included. Project 2 reproduces from open data with four scripts; project 1 requires the PhysioNet agreement. Python 3.10+, `pip install -r requirements.txt`.

Code: MIT. Results are research outputs, not medical advice.
