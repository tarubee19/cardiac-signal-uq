# Dataset inventory (Phase 0)

Audited from official pages on 2026-12-10. Items marked NOT AUDITED were not verified.

## 1. MIMIC-IV v3.1 (primary clinical source)
- URL: https://physionet.org/content/mimiciv/
- Version: 3.1 (published 2024-10-11)
- Modality: tabular EHR. `hosp` module includes `labevents` (CRP would be here) and `d_labitems`.
- Scale: 546,028 hospitalizations, 223,452 individuals in hosp module.
- `labevents` includes some outpatient/ED tests, so CRP can exist outside admissions.
- Access: credentialed only. CITI "Data or Specimens Only Research" training + PhysioNet Credentialed Health Data Use Agreement 1.5.0.
- License: PhysioNet Credentialed Health Data License 1.5.0.
- Derived datasets/models: treat as sensitive; share only on PhysioNet under the same agreement.
- External LLM APIs: the page does not address this. Rule for this project: no MIMIC rows, text or per-patient values go to any external LLM or service.
- Open check (local): which `d_labitems` entries are CRP (standard vs high-sensitivity), units, and how many patients have any.

## 2. MIMIC-IV-Echo v1.0.1 (primary echo source)
- URL: https://physionet.org/content/mimic-iv-echo/
- Published 2026-08-25.
- Structured measurements: 206,488 studies (179,928 transthoracic, 16,389 stress, 10,171 transesophageal), 91,372 patients, 2008-2022. File `structured_measurement.csv`, long format. Hidden test subset: 769 studies / 437 patients withheld.
- DICOM: 524,137 files, 7,228 transthoracic studies, 4,572 patients, 2017-2019 (not needed for this project).
- Cardiologist reports: not in this module (planned for MIMIC-IV-Note).
- Linkage: shares `subject_id` with MIMIC-IV. `echo-study-list.csv` links DICOM studies to structured measurements within two days. Echo timestamps may not match any hospital encounter.
- Access: same credentialing and DUA as MIMIC-IV.
- Echo and CRP paired? UNKNOWN until counted locally.
- Patient-level splits: possible via `subject_id`.
- Storage: not stated. The structured CSV alone should be small; do NOT download DICOMs.

## 3. MIMIC-IV Demo v2.2
- URL: https://physionet.org/content/mimic-iv-demo/
- Open access, ODbL v1.0, 100 patients, labevents included.
- Echo data: page does not say. Use only to test extraction code, not for results.

## 4. EchoNet-LVH / EchoNet-Dynamic (Stanford)
- EchoNet-LVH: 12,000 parasternal-long-axis videos, research-use agreement, non-commercial. EchoNet-Dynamic: 10,030 apical-4-chamber videos with labeled measurements (e.g. ejection fraction).
- Neither is described as containing CRP. Not suitable for the CRP question. Could only support an auxiliary imaging task, which is out of scope.

## 5. NOT AUDITED
- Other PhysioNet cardiovascular datasets, other open cohorts with echo plus CRP, and alternative biomarkers (to be searched only if the CRP-echo cohort is too small).
