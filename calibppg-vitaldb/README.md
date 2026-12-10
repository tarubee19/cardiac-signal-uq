# CalibPPG-VitalDB: estimating stroke volume from finger PPG with calibrated uncertainty

![results](../figures/calibppg_results.png)

## Research question
Can finger PPG, together with age, sex, height and weight, estimate cardiac stroke volume (SV) on patients the model has not seen, with a calibrated uncertainty range? A second question asks whether device-derived stroke volume carries information about preoperative CRP.

## Idea and design
- **Data:** VitalDB (open, CC BY 4.0). Cohort: surgical cases with 500 Hz finger PPG and a monitor stroke-volume track (EV1000 or Vigileo): 872 cases, 863 subjects. 250 subjects sampled (one case each), 30 ten-second PPG windows per case, 7,496 windows.
- **Features:** 13 waveform features per window (heart rate, SDNN, RMSSD, pulse amplitude, amplitude variability, rise time, rise fraction, width at 50%, normalised area, maximum slope, skewness, kurtosis, signal-quality index).
- **Models:** ridge and histogram gradient boosting against a demographics-only baseline and a mean baseline; fixed hyperparameters.
- **Validation:** locked 20% subject test set (50 subjects); repeated 5-fold subject-grouped CV on the rest; subject-level bootstrap CIs. Design note: [`docs/preregistration.md`](docs/preregistration.md).
- **Uncertainty:** split-conformal 90% intervals (Mondrian by signal-quality tercile) and abstention ranked by signal quality.

## Main results (250 subjects, 7,496 windows)
**PPG to stroke volume (MAE, mL, subject-grouped CV)**
| Model | MAE |
|---|---|
| Mean baseline | 18.46 |
| Demographics, ridge | 15.86 |
| PPG only, ridge | 17.67 |
| **Demographics + PPG, ridge** | **14.25** |
| Demographics + PPG, boosting | 15.12 |

- **PPG improves on the demographics baseline:** -1.6 mL MAE (95% CI -2.3 to -0.8) with ridge, -2.0 mL (-2.7 to -1.3) with boosting. Locked test: 14.72 to 13.17 mL (ridge). Stroke-volume index shows the same pattern (-0.97, CI -1.41 to -0.53).
- **Validation split matters:** random-window splitting gave MAE 10.55 mL (r 0.81) versus 15.12 mL (r 0.53) subject-disjoint, so window-level leakage makes the model look about 30% more accurate than it is.
- **Conformal intervals:** overall coverage 90.5% against a 90% target (Mondrian coverage 94.8%, 93.1%, 84.3% by signal-quality tercile; half-widths about 27 to 34 mL).
- **Abstention by signal quality:** MAE at 50% retained 14.37 versus 15.12 at full coverage (gain 0.75 mL, 95% CI -0.02 to 1.58).

**Stroke volume and CRP (535 cases with preop CRP within 30 days; 147 above 0.5 mg/dL, 101 above 1.0 mg/dL)**
- Adding stroke volume/index to clinical variables: AUROC 0.734 to 0.730 (change -0.004, CI -0.011 to 0.004); with preop labs 0.791 to 0.790. At 1.0 mg/dL the largest change was +0.010 (boosting, with labs, CI 0.000 to 0.022).
- Adjusted association of SVI with log10 CRP: slope -0.74 (95% CI -1.92 to 0.44); unadjusted Spearman 0.003.
- ![CRP](../figures/vitaldb_crp_link.png)

## Limitations
- Stroke volume is device-estimated (FloTrac/EV1000 from the arterial waveform), not echo, and depends on age, sex and body size; this is why the demographics baseline is strong and the PPG gain is modest. PPG alone did not beat it.
- Conformal intervals are wide (about ±30 mL), coverage varies with signal quality, and quality-based abstention gave no clear gain.
- Stroke volume added little to CRP prediction here; the analysis is underpowered for small effects, and CRP timing varies (median 1.6 days before surgery).
- Finger PPG under anaesthesia (not earlobe), one hospital, 250 subjects; windows from one case are correlated (handled by subject-level splits and bootstrap). Associational only; no novelty claim.

## Next experiment
The pipeline should be rerun on a dataset with raw PPG (earlobe and finger), a reference stroke volume or cardiac output from echo or thermodilution, and same-day CRP in the same patients, with several hundred or more subjects, awake recordings and an external site. Details in the [root README](../README.md#next-experiment-what-an-ideal-dataset-needs).

## Reproduce
From this folder: `export PYTHONPATH=$PWD`, download VitalDB `cases`, `trks`, `labs` (`https://api.vitaldb.net/cases`, `/trks`, `/labs`; gzip-compressed CSV) into a folder, then:
```
python scripts/01_extract.py --vdb <folder> --out results
python scripts/02_partA_ppg_sv.py --vdb <folder> --out results
python scripts/03a_build_crp_table.py --vdb <folder> --out results
python scripts/03b_partB_crp.py --out results
pytest tests
```
Seeds, models and decision rules are fixed in `docs/preregistration.md`.
