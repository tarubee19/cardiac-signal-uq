# CalibPPG-VitalDB: design (written after feasibility counts, before any model was fitted)
Disclosure: cohort counts (872 eligible cases, 535 with preop CRP) were inspected before this was written; no model was fitted before it.
Data: VitalDB open API (CC BY 4.0). Cohort: cases with SNUADC/PLETH plus EV1000/SV or Vigileo/SV.
Part A: PPG window features (+demographics) -> stroke volume (SV; SVI secondary). Subject-disjoint: locked 20% test subjects, repeated 5-fold GroupKFold on dev.
 H1 random-window split understates error vs subject-disjoint. H2 PPG adds beyond demographics (dMAE, subject-bootstrap CI). H3 SQI-Mondrian conformal (alpha=0.1) reaches nominal coverage. H4 SQI-ranked abstention lowers error.
Part B: Does device SV/SVI add to predicting preop CRP > 0.5 mg/dL (sensitivity > 1.0) beyond clinical features (A) or + preop labs (B)? dAUROC with bootstrap CI; HC3 regression of SVI on log10 CRP.
Fixed: models, hyperparameters, seeds (20261210), 250 subjects x 30 windows. All pre-specified analyses are reported.
