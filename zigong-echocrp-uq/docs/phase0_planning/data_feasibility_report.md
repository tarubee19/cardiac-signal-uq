# Data feasibility report (Phase 0) - STATUS: counts not yet run

I could not compute feasibility numbers: MIMIC-IV and MIMIC-IV-Echo are credentialed, and the project rule forbids sending credentialed data to an external LLM. The counts must be produced on the student's own machine with `scripts/feasibility_counts.py`, which prints aggregate counts only.

## Prerequisites (student actions)
1. PhysioNet account, complete CITI "Data or Specimens Only Research" training, get credentialed, sign the Credentialed Health Data Use Agreement 1.5.0.
2. Request/download only: MIMIC-IV `hosp/labevents.csv.gz`, `hosp/d_labitems.csv.gz`, `hosp/patients.csv.gz`, and from MIMIC-IV-Echo `structured_measurement.csv` and `echo-study-list.csv`. Do not download DICOMs.
3. Keep data off GitHub, Colab public links and any LLM chat.

## Procedure
1. `items` step: list CRP-like items in `d_labitems`; record item ids, whether standard or high-sensitivity, and units.
2. `peek` step: read real column names of the echo files locally (not assumed here).
3. `pairs` step: count CRP rows/patients, echo studies/patients, patients with both, and pairs within 24 h, 72 h, 168 h.
4. Extra counts to add after step 3: echo studies per patient, CRP per patient, missingness of LVEF and other measures, class balance at the chosen threshold, number of unique patients after keeping one study per patient.

## Decision gates
| Gate | Proceed if | Otherwise |
|---|---|---|
| Unique patients with a pair inside a justified window | Large enough for patient-level held-out test (decide the number from the class balance; do not choose it to fit the data) | Consider another biomarker or reframe as a descriptive association study |
| LVEF available for most pairs | Yes | Restrict predictors to those available |
| Positive class share | Not extreme | Use AUPRC/Brier emphasis, report imbalance |

Fill results here after running: _pending_.
