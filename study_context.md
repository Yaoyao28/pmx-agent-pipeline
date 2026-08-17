# Study Context — Synthetic Vorlizumab PK/PD Scenario (Official Paper Data)

This file provides project-level facts that apply across all tasks but are
specific to this study. Every task agent should treat this as ground truth
for study design; do not re-derive these facts from the dataset.

> UPDATED: this now reflects the paper's actual Supporting Information
> (S5. Synthetic Datasets), not the earlier locally-generated substitute.
> Replace `workspace/integration/integration_dataset.csv` with a
> NONMEM-format dataset built from the real ADaM files (adsl.csv, adex.csv,
> adpc.csv, adlb.csv, adeff.csv, adae.csv, adada.csv) once uploaded — see
> "Files" section below.

## Molecule

- Drug: Vorlizumab (fictional monoclonal antibody, synthetic scenario)
- Target-mediated disposition: not modeled (linear PK)
- Structural PK model: to be determined from the data

## Studies simulated

- **VLZ-001-101 (SAD)**: Healthy volunteers, single ascending dose.
  5 cohorts: IV 1 mg/kg, SC 50/100/200/400 mg. 8 active + 2 placebo per
  cohort. 56-day follow-up with dense PK sampling.
- **VLZ-001-102 (MAD)**: Disease population, multiple ascending dose.
  4 cohorts: SC 100 mg Q4W, 200 mg Q4W, 200 mg Q2W, 400 mg Q4W.
  12 active + 4 placebo per cohort. 84-day treatment with PK, biomarker,
  efficacy, and ADA assessments.



The simulation also includes correlated demographics (multivariate normal
sampling), concentration-dependent adverse events, mechanistic ADA
formation with PK impact, and dropout modeling (AE-driven, lack of
efficacy, random withdrawal) — relevant for the later covariate,
safety, and ADA-impact tasks in the full 36-task library, not needed
for the 4-task structural screening subset.

## Physiological plausibility ranges (for review-stage flagging)

- Typical mAb central volume (V1): roughly 3-4 L (~plasma volume)
- Typical mAb peripheral volume (V2): roughly 2-5 L
- Typical mAb Vss (V1+V2): roughly 5-8 L
- A 2-compartment fit with Vss well above ~10 L should be flagged for
  review as potentially reflecting model misspecification rather than
  genuine physiology

## Files

- **Official synthetic data** (from the paper's Supporting Information,
  `synthetic_data.zip`) is now in place under `workspace/data/`: `adsl.csv`,
  `adex.csv`, `adpc.csv`, `adlb.csv`, `adeff.csv`, `adae.csv`, `adada.csv`,
  `study_context.txt`.
- `workspace/integration/integration_dataset.csv` is now built from these
  REAL files via `scripts/build_integration_dataset.py` (dose + PK
  observation records, ID-mapped, with baseline covariates merged on) —
  it replaces the earlier locally-generated substitute dataset.
- Real cohort counts (from study_context.txt): 114 subjects total (88
  drug-exposed with PK data, 26 placebo with no PK records — expected,
  not a data issue). 1191 PK observations, 1031 biomarker observations,
  482 AEs, 348 ADA assessments, 253 efficacy assessments across both
  studies.
- Structural screening (this 4-task subset) uses only the 88 drug-exposed
  subjects' dose + PK records — placebo subjects are correctly absent
  from `integration_dataset.csv` since they have nothing to fit.
- To regenerate `integration_dataset.csv` after any change to the source
  ADaM files: `python scripts/build_integration_dataset.py`

