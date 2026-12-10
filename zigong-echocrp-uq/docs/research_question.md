# Research question (provisional, Phase 0)

## Provisional question
Do routinely recorded echocardiographic measurements add predictive information about elevated CRP beyond age, sex and basic clinical variables, and does that prediction hold up for unseen patients and stay calibrated?

## Why this matches the SURF project
The SURF description (Ranftl) asks for: paired CRP + structured echo measurements in MIMIC-IV, starting with LVEF, visualization, clustering, simple models for elevated CRP, comparison with demographic-only baselines, patient-level separation, AUROC/sensitivity/specificity, and an honest reading of weak results. This question is that task, made precise.

## Professor background: what transfers and what does not
Source: his publications page. Listed work is Bayesian uncertainty quantification, surrogates, aortic hemodynamics and impedance-cardiography simulation. The page does not mention clinical data, biomarkers or CRP, so no claim is made that he works on CRP prediction.
- Transfers: reporting predictive uncertainty honestly, calibration, uncertainty on performance estimates, treating weak results as informative.
- Forced connection to avoid: aortic simulation, surrogate modeling, or claiming this project is Bayesian.
- UQ method suited to small tabular clinical data: probability calibration, cluster (patient-level) bootstrap CIs, and optionally split-conformal prediction sets. A Bayesian logistic regression with weakly informative priors is a defensible, modest add-on if labelled as such; plain bootstrap or calibration must not be called Bayesian.

## Novelty
Not claimed. A limited search (6 queries) found echo-CRP association studies and an ECG-to-CRP deep-learning model, but no study of this exact question in MIMIC-IV-Echo. Absence is not proven; run a PubMed search before stating novelty.

## Scientific cautions (my own reasoning, to be checked against the data)
- CRP is ordered selectively in hospitals, so the cohort is not the general population (selection / confounding by indication).
- Acute infection can dominate CRP regardless of cardiac state; an echo signal may be weak or reflect illness severity.
- Echo and CRP must be time-paired and the pairing window justified, not widened to inflate n.
- Predictors must be available at the prediction time; CRP drawn after echo is acceptable only if defined in the preregistration.

## Open decisions (locked only after feasibility counts)
Label definition and threshold (a 5 mg/L cut was used in one ECG-CRP study; confirm assay type and units in `d_labitems` first), pairing window, predictor set, split design.
