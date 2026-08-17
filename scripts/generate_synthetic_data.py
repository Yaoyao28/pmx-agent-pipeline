"""
Generate a synthetic monoclonal-antibody PK dataset for the structural
model selection worked example.

Ground truth is a 2-compartment model (see study_context.md). This
substitutes for mrgsolve (R package used in the source paper) since this
environment has no R installed. If you have R + mrgsolve locally, you can
replace this script's output with a real mrgsolve simulation using the
same ground-truth parameters below and the pipeline downstream is
unaffected, since every downstream task only reads
workspace/integration/integration_dataset.csv.

Ground-truth parameters (2-compartment, linear PK):
    CL  = 0.200 L/day   (clearance)
    V1  = 3.500 L       (central volume)
    Q   = 0.300 L/day   (inter-compartmental clearance)
    V2  = 3.000 L       (peripheral volume)
    ka  = 0.200 /day    (SC absorption rate constant)
    F   = 0.700         (SC bioavailability; F=1 for IV)

Vss = V1 + V2 = 6.5 L -> within the "typical mAb" plausibility range
stated in study_context.md. This lets the structural_model_review task
demonstrate the NON-flagged path; you can perturb parameters to also
exercise the flagged path (see --inflate-v2).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

RNG = np.random.default_rng(42)

# ---- Ground-truth 2-compartment micro-constants ----
CL = 0.200   # L/day
V1 = 3.500   # L
Q = 0.300    # L/day
V2 = 3.000   # L
KA = 0.200   # /day (SC only)
F_SC = 0.700
F_IV = 1.000

DOSE_IV_MG_PER_KG = 3.0
BODY_WEIGHT_KG = 70.0
DOSE_IV = DOSE_IV_MG_PER_KG * BODY_WEIGHT_KG  # mg
DOSE_SC = 150.0  # mg fixed dose

LLOQ = 0.05  # mg/L


def two_compartment_iv_bolus(t, dose, v1, v2, cl, q):
    """Analytical solution for a 2-compartment IV bolus (macro-constant form)."""
    k10 = cl / v1
    k12 = q / v1
    k21 = q / v2

    a = k10 + k12 + k21
    b = k10 * k21
    root = np.sqrt(a**2 - 4 * b)
    alpha = (a + root) / 2
    beta = (a - root) / 2

    A = (dose / v1) * (alpha - k21) / (alpha - beta)
    B = (dose / v1) * (k21 - beta) / (alpha - beta)

    return A * np.exp(-alpha * t) + B * np.exp(-beta * t)


def two_compartment_sc_first_order(t, dose, f, ka, v1, v2, cl, q):
    """
    2-compartment with first-order absorption into the central compartment.
    Superposition of the absorption term onto the IV bolus solution via
    convolution is avoided here by using the standard closed-form
    Bateman-extended 2-compartment absorption solution.
    """
    k10 = cl / v1
    k12 = q / v1
    k21 = q / v2

    a = k10 + k12 + k21
    b = k10 * k21
    root = np.sqrt(a**2 - 4 * b)
    alpha = (a + root) / 2
    beta = (a - root) / 2

    dose_eff = f * dose
    ka_term = ka / v1

    A = dose_eff * ka_term * (k21 - alpha) / ((ka - alpha) * (beta - alpha))
    B = dose_eff * ka_term * (k21 - beta) / ((ka - beta) * (alpha - beta))
    C = dose_eff * ka_term * (k21 - ka) / ((alpha - ka) * (beta - ka))

    return A * np.exp(-alpha * t) + B * np.exp(-beta * t) + C * np.exp(-ka * t)


def simulate_subject(subject_id, route, sampling, rng):
    if route == "IV":
        times = (
            np.array([0.02, 0.08, 0.25, 0.5, 1, 2, 4, 7, 10, 14, 21, 28])
            if sampling == "rich"
            else rng.choice(
                [1, 2, 4, 7, 10, 14, 21, 28], size=2, replace=False
            )
        )
        times = np.sort(np.atleast_1d(times).astype(float))
        conc = two_compartment_iv_bolus(times, DOSE_IV, V1, V2, CL, Q)
        dose = DOSE_IV
    else:
        times = (
            np.array([0.25, 0.5, 1, 2, 4, 7, 10, 14, 21, 28, 35, 42])
            if sampling == "rich"
            else rng.choice(
                [4, 7, 10, 14, 21, 28, 35, 42], size=2, replace=False
            )
        )
        times = np.sort(np.atleast_1d(times).astype(float))
        conc = two_compartment_sc_first_order(
            times, DOSE_SC, F_SC, KA, V1, V2, CL, Q
        )
        dose = DOSE_SC

    # Proportional + additive residual error
    prop_err = rng.normal(0, 0.15, size=conc.shape)
    add_err = rng.normal(0, 0.01, size=conc.shape)
    observed = conc * (1 + prop_err) + add_err
    observed = np.clip(observed, 0, None)

    rows = []
    # Dosing record
    rows.append(
        {
            "subject_id": subject_id,
            "time_day": 0.0,
            "dv": np.nan,
            "amt": dose,
            "route": route,
            "mdv": 1,
            "sampling": sampling,
            "bloq": 0,
        }
    )
    for t, c in zip(times, observed):
        bloq = int(c < LLOQ)
        rows.append(
            {
                "subject_id": subject_id,
                "time_day": float(t),
                "dv": float(c) if not bloq else LLOQ / 2,
                "amt": np.nan,
                "route": route,
                "mdv": 0,
                "sampling": sampling,
                "bloq": bloq,
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--n-per-arm",
        type=int,
        default=12,
        help="Number of subjects per route (IV/SC)",
    )
    parser.add_argument(
        "--rich-fraction",
        type=float,
        default=0.34,
        help="Fraction of subjects per arm with rich sampling",
    )
    parser.add_argument(
        "--output",
        type=str,
        default="workspace/integration/integration_dataset.csv",
    )
    args = parser.parse_args()

    n_rich = max(1, round(args.n_per_arm * args.rich_fraction))

    all_rows = []
    subject_id = 1
    for route in ["IV", "SC"]:
        for i in range(args.n_per_arm):
            sampling = "rich" if i < n_rich else "sparse"
            all_rows.extend(
                simulate_subject(subject_id, route, sampling, RNG)
            )
            subject_id += 1

    df = pd.DataFrame(all_rows)
    df = df.sort_values(["subject_id", "time_day"]).reset_index(drop=True)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)

    n_obs = int((df["mdv"] == 0).sum())
    n_subj = df["subject_id"].nunique()
    print(f"Wrote {out_path} ({len(df)} rows, {n_subj} subjects, {n_obs} observations)")
    print(
        "Ground truth: CL=0.200 L/d, V1=3.5 L, Q=0.300 L/d, V2=3.0 L, "
        "ka=0.200 /d, F_SC=0.70 (Vss=6.5 L)"
    )


if __name__ == "__main__":
    main()
