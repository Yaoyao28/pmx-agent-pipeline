"""
Build a NONMEM-format integration_dataset.csv from the REAL ADaM files
(paper's official synthetic_data.zip), replacing the earlier locally
-generated substitute dataset.

This is a simplified, single-script stand-in for what the full 36-task
library does across four separate tasks (dose_processing, pk_processing,
covariate_extraction, integration) — reasonable for driving the 4-task
structural-screening subset (structural_1cpt_fit / structural_2cpt_fit /
structural_comparison / structural_model_review), not a substitute for
running the full pipeline if you later expand to all 36 tasks.

Only PK data + dosing + baseline covariates are used here (structural
screening doesn't need biomarker/efficacy/AE/ADA records — those feed
later tasks in the full 36-task library: biomarker_processing,
efficacy_processing, pkpd_model, er_efficacy, er_safety, ada_impact).

TIME convention: hours relative to first dose (EXSTDY=1 -> TIME=0),
consistent with the nominal sample-time columns (PCTPTNU) already present
in adpc.csv — confirmed by cross-checking EXSTDY=29 (Day 29 dose) against
(29-1)*24 = 672h, which matches the ADA/efficacy nominal timepoints in
study_context.txt for the Q4W regimen.

BLQ handling: adpc.csv marks below-LLOQ records with PCORRES == "BLQ"
(PCSTRESN is NaN for these). Per the task library's own convention
(M3 method): BLQ -> DV=0, MDV=1, BLQ=1.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def build_id_mapping(adsl: pd.DataFrame) -> pd.DataFrame:
    mapping = (
        adsl[["USUBJID"]]
        .drop_duplicates()
        .sort_values("USUBJID")
        .reset_index(drop=True)
    )
    mapping["ID"] = range(1, len(mapping) + 1)
    return mapping


def build_dose_records(adex: pd.DataFrame, id_map: pd.DataFrame) -> pd.DataFrame:
    df = adex.merge(id_map, on="USUBJID", how="left")
    df["TIME"] = (df["EXSTDY"].astype(float) - 1) * 24.0
    df["AMT"] = df["EXDOSE"].astype(float)
    df["EVID"] = 1
    df["MDV"] = 1
    df["DV"] = np.nan
    df["BLQ"] = 0
    # CMT=1 for SC/depot (first-order absorption into central via ka),
    # CMT=2 for IV bolus directly into central — matches the task
    # library's dose_processing convention.
    df["CMT"] = np.where(df["EXROUTE"].str.upper() == "SC", 1, 2)
    df["ROUTE"] = df["EXROUTE"]
    return df[
        ["ID", "USUBJID", "TIME", "DV", "AMT", "EVID", "CMT", "MDV", "BLQ", "ROUTE"]
    ]


def build_pk_observations(adpc: pd.DataFrame, id_map: pd.DataFrame) -> pd.DataFrame:
    df = adpc.merge(id_map, on="USUBJID", how="left")
    df["TIME"] = df["PCTPTNU"].astype(float)
    is_blq = df["PCORRES"].astype(str).str.upper().eq("BLQ") | df["PCSTRESN"].isna()
    df["BLQ"] = is_blq.astype(int)
    # M3 method: BLQ -> DV=0, MDV=1
    df["DV"] = np.where(is_blq, 0.0, df["PCSTRESN"].astype(float))
    df["MDV"] = is_blq.astype(int)
    df["AMT"] = np.nan
    df["EVID"] = 0
    df["CMT"] = 2  # central compartment observation
    df["ROUTE"] = np.nan
    return df[
        ["ID", "USUBJID", "TIME", "DV", "AMT", "EVID", "CMT", "MDV", "BLQ", "ROUTE"]
    ]


def build_covariates(adsl: pd.DataFrame, id_map: pd.DataFrame) -> pd.DataFrame:
    df = adsl.merge(id_map, on="USUBJID", how="left")
    out = df[
        [
            "ID",
            "USUBJID",
            "STUDYID",
            "WEIGHTBL",
            "AGE",
            "SEX",
            "ALBBL",
            "EGFRBL",
            "HEALTHY",
            "ROUTE",
            "DOSE_MG",
            "DOSE_MGKG",
            "REGIMEN",
        ]
    ].rename(columns={"WEIGHTBL": "WT", "ROUTE": "PLANNED_ROUTE"})
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=str, default="workspace/data")
    parser.add_argument(
        "--output", type=str, default="workspace/integration/integration_dataset.csv"
    )
    args = parser.parse_args()

    data_dir = Path(args.data_dir)

    adsl = pd.read_csv(data_dir / "adsl.csv")
    adex = pd.read_csv(data_dir / "adex.csv")
    adpc = pd.read_csv(data_dir / "adpc.csv")

    id_map = build_id_mapping(adsl)
    id_map.to_csv(data_dir.parent / "integration" / "id_mapping.csv", index=False)

    doses = build_dose_records(adex, id_map)
    pk_obs = build_pk_observations(adpc, id_map)
    covariates = build_covariates(adsl, id_map)

    records = pd.concat([doses, pk_obs], ignore_index=True)
    records = records.merge(covariates, on=["ID", "USUBJID"], how="left")

    # Sort by ID, TIME, EVID descending so dose records (EVID=1) come
    # before observation records (EVID=0) at the same TIME.
    records = records.sort_values(
        ["ID", "TIME", "EVID"], ascending=[True, True, False]
    ).reset_index(drop=True)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    records.to_csv(out_path, index=False)

    n_subjects = records["ID"].nunique()
    n_doses = int((records["EVID"] == 1).sum())
    n_obs = int((records["EVID"] == 0).sum())
    n_blq = int(records["BLQ"].sum())

    print(f"Wrote {out_path}")
    print(f"  {n_subjects} subjects, {n_doses} dose records, {n_obs} PK observations")
    print(f"  {n_blq} BLQ ({100*n_blq/max(n_obs,1):.1f}% of observations)")
    print(f"  Studies: {sorted(records['STUDYID'].dropna().unique())}")
    print(f"  Routes (dosing): {sorted(records.loc[records.EVID==1,'ROUTE'].unique())}")


if __name__ == "__main__":
    main()
