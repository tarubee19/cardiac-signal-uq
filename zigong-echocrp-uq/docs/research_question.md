# Research question

## Question
Do routinely recorded echocardiographic measurements add predictive information about elevated CRP beyond age, sex and basic clinical variables, and does that prediction hold up for unseen patients and stay calibrated?

## Scope
Paired CRP and structured echo measurements (starting with LVEF), visualisation, simple models for elevated CRP, comparison with demographics-only baselines, patient-level separation, AUROC, sensitivity and specificity, and calibrated uncertainty (split-conformal prediction sets, bootstrap CIs).

## Uncertainty methods
Probability calibration, patient-level bootstrap confidence intervals and split-conformal prediction sets suit small tabular clinical data.

## Novelty
Not claimed. A limited literature search found echo-CRP association studies and an ECG-to-CRP deep-learning model, but no study of this exact question. A systematic PubMed search is still needed before any novelty statement.

## Scientific cautions
- CRP is ordered selectively in hospitals, so the cohort is not the general population (selection and confounding by indication).
- Acute infection can dominate CRP regardless of cardiac state; an echo signal may be weak or reflect illness severity.
- Echo and CRP must be time-paired and the pairing window justified, not widened to inflate n.
- Predictors must be available at prediction time; CRP drawn after echo is acceptable only if defined in the preregistration.

## Decisions locked after feasibility counts
Label definition and threshold (CRP > 10 mg/L primary, 5 mg/L sensitivity), pairing window, predictor set and split design are fixed in `preregistration.md`.
