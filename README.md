# Cardiac Signal ML: heart function from PPG, calibrated uncertainty, and links to inflammation

Applied machine learning on clinical and wearable-type signals. The work asks how well heart function can be estimated from a simple optical sensor (photoplethysmography, PPG), how far the estimates can be trusted on new patients, and whether heart-function measures relate to inflammation (CRP).

## Research questions
1. **Estimation.** Can finger PPG, together with basic patient information, estimate cardiac stroke volume (blood pumped per beat) on patients the model has never seen?
2. **Trust.** Can the estimate come with a calibrated uncertainty range, and can low-quality signals be flagged automatically?
3. **Evaluation.** How much does the choice of validation split change the reported accuracy?
4. **Inflammation link.** Do echocardiographic measures (Zigong cohort) or stroke volume (VitalDB cohort) add predictive information about elevated CRP beyond routine clinical data?

## Project idea in simple terms
A light sensor on a finger or earlobe records a pulse waveform. The shape of that waveform carries information about how the heart is pumping. We extract 13 waveform features per 10-second window (heart rate, variability, pulse amplitude, rise time, width, skewness and others, plus a signal-quality score), combine them with age, sex, height and weight, and train simple models to predict stroke volume. Every number is evaluated on held-out *patients*, never on held-out windows from patients seen in training. Separately, the same careful design is applied to the question of whether cardiac measures relate to CRP, a blood marker of inflammation.

## Plan and pipeline
| Step | What is done |
|---|---|
| 1. Design | Questions, hypotheses, models, hyperparameters, seed and decision rules written down before fitting (`preregistration.md` in each project) |
| 2. Data | VitalDB (open): finger PPG at 500 Hz paired with monitor stroke volume; Zigong HF (PhysioNet): echo and CRP in heart-failure admissions |
| 3. Features | Band-pass filtering, beat detection, 13 waveform features and a template-correlation quality score per 10-s window |
| 4. Models | Ridge / logistic regression and histogram gradient boosting, fixed hyperparameters |
| 5. Validation | Subject-grouped repeated cross-validation, locked test set, subject-level bootstrap confidence intervals |
| 6. Uncertainty | Split-conformal prediction intervals (Mondrian by signal quality), calibration, abstention by signal quality |
| 7. Reporting | Tables, figures and limitations in each project folder |

## Key results
**PPG to stroke volume (VitalDB, 250 subjects, 7,496 windows)**
- Adding PPG features to demographics lowered stroke-volume error by **1.6 mL MAE (95% CI 0.8 to 2.3)** with ridge and **2.0 mL (1.3 to 2.7)** with gradient boosting. Best model: demographics + PPG, ridge, MAE 14.25 mL versus 15.86 mL for demographics alone and 18.46 mL for predicting the mean. On the locked test set the same model improved from 14.72 to 13.17 mL. The result holds for stroke-volume index (-0.97 mL/m2, CI -1.41 to -0.53).
- **Validation matters:** splitting by random window instead of by subject made the same model look about 30% more accurate (MAE 10.6 versus 15.1 mL).
- **Calibrated uncertainty:** split-conformal 90% intervals reached 90.5% coverage on the locked test set.

**Echo, stroke volume and CRP**
- Zigong HF (941 patients with CRP): routine clinical variables gave AUROC 0.64 (A) and 0.85 with routine labs (B); calibration and conformal sets are reported. Adding seven echo measures did not change AUROC in a consistent direction (see `zigong-echocrp-uq`).
- VitalDB (535 cases with preop CRP): adding stroke volume to clinical variables left AUROC unchanged (0.734 to 0.730).

## Projects
| | Folder | Data | Main outputs |
|---|---|---|---|
| 1 | [`calibppg-vitaldb`](calibppg-vitaldb) | VitalDB open data (CC BY 4.0) | PPG-to-stroke-volume models, leakage check, conformal intervals, stroke volume vs CRP |
| 2 | [`zigong-echocrp-uq`](zigong-echocrp-uq) | Zigong heart-failure EHR (PhysioNet, restricted) | CRP prediction models, echo add-on analysis with confidence intervals, calibration, conformal sets, selection-bias check |

## Figures
![CalibPPG results](figures/calibppg_results.png)
![Zigong echo forest plot](figures/zigong_echo_delta_auroc.png)
![VitalDB CRP](figures/vitaldb_crp_link.png)

## Methods
Subject- or patient-grouped repeated k-fold cross-validation plus a locked test split; fixed, untuned models; subject-level bootstrap and paired bootstrap for differences; calibration (Brier, ECE); split-conformal prediction (Mondrian by signal-quality tercile); inverse-probability weighting for selective CRP ordering (Zigong). Hyperparameters and decision rules are fixed in each `preregistration.md`.

## Limitations and reporting notes
- **Stroke volume is device-estimated** (FloTrac/EV1000 from the arterial waveform), not echo. It depends on age, sex and body size, so the demographics baseline is strong and the PPG gain is modest. PPG alone did not beat the baseline.
- **Uncertainty is wide:** conformal intervals are about ±30 mL, and coverage was lower (84%) in the group with the strongest signal-quality scores. Quality-based abstention did not give a clear gain (0.75 mL, CI -0.02 to 1.58).
- **CRP link:** echo and stroke volume added little beyond routine variables (Zigong; 7 of 8 AUROC-change intervals include zero, the one exception did not replicate across model or threshold) or from stroke volume (VitalDB). Both analyses are underpowered for small effects; the echo sample is sparse and CRP timing is undocumented.
- Single-centre cohorts, finger PPG under anaesthesia rather than earlobe PPG, 250 subjects; associational only, no causal or clinical claims; no novelty claim (PPG-based cardiac-function estimation is an active literature).
- The datasets used are proxies: no open dataset has earlobe PPG, reference stroke volume, echo and same-day CRP together. See the next-experiment section below.

## Next experiment: what an ideal dataset needs
The main limitation is that no single open dataset contains every signal of interest together. Each question here was therefore tested on the closest available proxy. The follow-up experiments should be run on a dataset that measures the real quantities directly:

| Requirement | Why it matters | In this repo (proxy) |
|---|---|---|
| Raw PPG waveform (ideally earlobe and finger) | Features and models are built on the waveform itself | Finger PPG under anaesthesia (VitalDB) |
| Reference cardiac output or stroke volume from echo, thermodilution or cardiac MRI | Gives ground truth that is independent of the sensor | Device-estimated SV from the arterial waveform |
| Measured CRP, time-stamped relative to the cardiac measurement (same day) | Needed to test the cardiac-to-inflammation link properly | Pre-operative CRP, median 1.6 days before surgery; Zigong CRP timing undocumented |
| Structured echo measures (LVEF, volumes, E/e', strain) in the same patients | Links the signal, the echo and the biomarker | Zigong echo (sparse); VitalDB has no echo |
| Several hundred to a few thousand patients with repeated visits | Detecting small effects needs power and within-patient change | 250 subjects (VitalDB); 311 complete cases (Zigong) |
| Awake, ambulatory or ward recordings with clinical context (medication, infection status) | Removes anaesthesia and acute illness as confounders | Surgical patients under anaesthesia |
| External site for validation | Shows the model generalises beyond one hospital | Single-centre cohorts |

Planned next steps: (1) rerun the PPG-to-stroke-volume pipeline on a dataset with echo or thermodilution reference values and earlobe or finger PPG; (2) rerun the echo-and-CRP analysis on a larger cohort with same-day CRP and structured echo (for example MIMIC-IV-Echo, credentialed); (3) validate on a second centre.

## Data and reproducibility
See [`DATA.md`](DATA.md). No patient-level data, splits or trained models are included. The VitalDB project reproduces from open data with four scripts; the Zigong project requires the PhysioNet agreement. Python 3.10+, `pip install -r requirements.txt`.

Code: MIT. Research outputs, not medical advice.
