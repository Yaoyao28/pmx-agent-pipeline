# Structural Model Selection — Review and Sign-off

**Task:** `structural_model_review` (category: `review`)
**Molecule / studies:** Vorlizumab PK — VLZ-001-101 (SAD) + VLZ-001-102 (MAD)
**Evidence package:** `structural_model_review_report.pdf` (26 pages, this folder)
**Upstream source:** `workspace/structural_comparison/` — no model was re-fitted in this task
**Status:** ⚠️ **AWAITING HUMAN SIGN-OFF** — `workspace/ESCALATE.txt` written; outer loop halted

---

## 1. Decision

> **RECOMMENDED DECISION: adopt the 2-COMPARTMENT model** (depot with first-order
> SC absorption + central + peripheral; IV bolus into central) as the structural
> base model for all downstream Vorlizumab PK work, **subject to conditions C1–C4
> in §5**.

This is a **proposal for countersignature, not a decision already in force.** The
task's category is `review`; a human pharmacometrician selects the model. The
recommendation and its full rationale are recorded here so the reviewer has
something concrete to concur with, amend, or override — see §7.

---

## 2. Candidates compared

| | 1-compartment | 2-compartment |
|---|---|---|
| Structure | depot + central | depot + central + peripheral |
| Parameters (incl. sigma) | 5 (CL, V, KA, F_SC, sigma) | 7 (adds Q, V2) |
| Observations fitted | 1103 | 1103 |
| Subjects | 88 drug-exposed | 88 drug-exposed |
| BLQ excluded (M1) | 88 (7.4%) | 88 (7.4%) |
| Converged | yes (nls.lm info = 1) | yes (nls.lm info = 3) |

Both were fitted to the identical dataset under an identical naive-pooled
log-scale least-squares objective with identical BLQ handling and the same
estimator. `structural_comparison` verified this with 15 explicit comparability
checks, **all passing** — which is what licenses comparing OFV/AIC/BIC across the
two fits at all. The 2-compartment model nests the 1-compartment model as Q → 0.

---

## 3. Evidence presented (rule 1: AIC, BIC, OFV, parameter estimates, GoF plots)

### 3.1 Fit statistics

| Metric | 1-cpt | 2-cpt | Δ (2−1) | Favours |
|---|---|---|---|---|
| OFV (−2LL) | 2383.549 | 2345.743 | **−37.806** | 2-cpt |
| AIC | 2393.549 | 2359.743 | **−33.806** | 2-cpt |
| BIC | 2418.578 | 2394.784 | **−23.794** | 2-cpt |
| SSR (log scale) | 560.529 | 541.642 | −18.887 | 2-cpt |
| sigma_log | 0.7129 | 0.7008 | −0.0121 | — (not discriminating) |

Likelihood ratio test: **dOFV = −37.806 on 2 df, χ² p = 6.17e−09.** Akaike weight
for the 2-cpt model = 1 − 4.56e−08; AIC evidence ratio 2.19e+07 : 1.

**Sensitivity derived in this review.** BIC upstream uses n = 1103 *observations*,
but those come from only 88 subjects and are correlated within subject, so n = 1103
overstates the information content. Recomputing at the conservative bound
n = 88 *subjects*:

| BIC penalty basis | Penalty (2 extra params) | dBIC | Conclusion |
|---|---|---|---|
| n = 1103 observations | log(1103) × 2 = 14.012 | −23.794 | favours 2-cpt |
| n = 88 subjects | log(88) × 2 = 8.955 | **−28.851** | still favours 2-cpt |

The information-criterion preference does not depend on the effective-sample-size
assumption.

### 3.2 Parameter estimates

| Parameter | Units | 1-cpt (SE, RSE%) | 2-cpt (SE, RSE%) |
|---|---|---|---|
| CL | L/day | 0.2117 (0.0164, 7.8%) | 0.2402 (0.0113, 4.7%) |
| V1 | L | 4.6624 (0.3767, 8.1%) | 3.5102 (0.4112, 11.7%) |
| Q | L/day | — (absent by construction) | 0.2462 (0.0708, **28.8%**) |
| V2 | L | — (absent by construction) | 3.1073 (0.6275, **20.2%**) |
| KA | 1/day | 0.7525 (0.0575, 7.6%) | 0.4366 (0.0599, 13.7%) |
| F_SC | fraction | 0.3939 (0.0318, 8.1%) | 0.4878 (0.0071, 1.5%) |

| Derived | 1-cpt | 2-cpt |
|---|---|---|
| Vss | 4.662 L | 6.617 L |
| Terminal t½ | 15.269 d | 24.181 d |
| Distribution (α) t½ | — | 3.665 d |
| Absorption t½ | 0.921 d | 1.588 d |

The 1-cpt `V` is not a like-for-like counterpart to the 2-cpt `V1`: it is the
model's only volume and therefore a Vss. Compared correctly (4.66 L vs 6.62 L),
the 1-cpt model finds 30% less distribution volume. **Terminal half-life differs
by a factor of 1.58**, so the structural choice materially changes every
accumulation and washout prediction downstream — it is not a cosmetic decision.

### 3.3 Goodness-of-fit diagnostics

All 15 GoF pages compiled by `structural_comparison` are carried through into
`structural_model_review_report.pdf` (pages 12–26) **pixel-identical**, not
re-plotted: observed vs predicted (linear, log-log, by dose group), weighted
residuals vs prediction and vs time, Q-Q and histogram, |WRES| vs prediction,
bias by route × time bin, paired per-observation improvement, concentration-time
profiles with both models overlaid, parameter correlation heatmaps, and the
comparability-check page.

---

## 4. Parameter identifiability per candidate (rule 2)

| Metric | 1-cpt | 2-cpt | Favours |
|---|---|---|---|
| Condition number (corr-matrix eigenvalue ratio) | 59.87 | **48.10** | 2-cpt |
| Max abs. off-diagonal parameter correlation | 0.952 (CL–F_SC) | **0.916** (KA–V1) | 2-cpt |
| Worst RSE across structural parameters | **8.08%** | 28.77% (Q) | 1-cpt |
| Best RSE across structural parameters | 7.64% | 1.45% (F_SC) | — |
| Grid starts reaching the global optimum | **57.4%** | 38.9% | 1-cpt |
| Converged starts at Vss > 10 L (implausible) | 0 | **75 of 486** | 1-cpt |

**Adding the compartment does not destabilise the model.** Conditioning *improves*
on both measures, and the dominant confounded pair moves from CL–F_SC to KA–V1.
Both models are well-conditioned by the usual rule of thumb.

**The real cost is precision on Q and V2**, not conditioning. Both remain
nominally estimable (RSE < 30%; Wald z for Q = 3.48), but they are the weakest
part of the model and are informed almost entirely by 8 IV subjects.

**Every RSE above is optimistic.** They come from a naive-pooled fit that treats
1103 observations from 88 subjects as independent; ignoring within-subject
correlation understates standard errors. Q's Wald test would survive SE inflation
up to ×1.77 before losing significance at α = 0.05 — reassuring, not decisive.
Treat RSE(Q) = 28.8% as a **lower bound** on the true uncertainty.

Two caveats on the identifiability numbers, both disclosed upstream and repeated
here: the 1-cpt correlation matrix is stored on the natural parameter scale and
the 2-cpt matrix on the estimation (log/logit) scale — for the 1-cpt fit the two
scales agree to 12 significant figures, so the comparison is not distorted, but
the matrices are not on identical scales. Grid-start *counts* (54 vs 486) differ
by design because the grid carries one axis per structural parameter, and
wall-clock runtimes are not comparable (different parallelism); neither is used
as a quality comparison.

---

## 5. Rationale for the recommendation

In descending order of the weight each argument carries:

**1. Physiological coherence — independent of the fitted objective.** The 2-cpt
model puts V1 = 3.51 L inside the 3–4 L plasma-volume expectation and
Vss = 6.62 L inside the 5–8 L mAb expectation (`study_context.md`). The 1-cpt
V = 4.66 L is outside **both**: too large for a central volume, too small for a
mAb Vss. That two-sided failure is exactly what one compartment does when the
truth is two — it settles on a compromise and matches neither. OFV/AIC/BIC are
all functions of the same, knowingly misspecified objective and can be wrong
together; this criterion is external, and it agrees.

**2. A localised, mechanistically coherent misfit that only the 2-cpt model can
represent.** The 1-cpt IV residuals swing +0.11 → −0.49 → +0.13 log units through
the distribution window — a sign reversal of ~0.6 log units, i.e. from
over-predicting to under-predicting by roughly 40% and back. That is the textbook
signature of an omitted peripheral compartment, and it collapses to a monotone
drift within ±0.20 under the 2-cpt model. This is a *shape* failure, not a scale
failure, so it is not something a random effect or a covariate added later would
fix.

**3. All three information criteria agree**, and the ranking survives the harshest
penalty (§3.1), including under the conservative subject-level BIC. Corroboration,
not the load-bearing argument.

### Costs accepted knowingly

- Q (RSE 28.8%) and V2 (RSE 20.2%) are the least precise parameters in either model.
- The peripheral compartment is anchored by **88 IV observations from 8 subjects —
  8.0% of the data.**
- Across the 1015 SC observations (92.0% of data) the bin-level bias comparison is
  **mixed**: 3 of 8 SC bins favour the 2-cpt model, 5 favour the 1-cpt model. The
  2-cpt model is materially better in the (1,3] and (3,7] day bins and slightly
  *worse* in (7,14] and (14,28]. Worst-case SC bias still improves (0.312 → 0.200)
  because the worst bin improves, but there is no uniform SC win.
- Per observation the split is 578 (52.4%) better under 2-cpt vs 525 (47.6%) better
  under 1-cpt. A 37.8-unit dOFV comes from a **modest majority improving slightly,
  plus large gains concentrated in the IV distribution phase** — not a uniform win.
- The 2-cpt objective surface is rougher: only 38.9% of grid starts reach the global
  optimum, and 75 of 486 converged starts land at Vss > 10 L.

The attribution matters, and it cuts **for** the recommendation rather than against
it: the improvement sits exactly where the mechanism predicts it should, and is
absent where the design cannot resolve a distribution phase (SC absorption is still
ongoing while distribution completes). An improvement scattered at random would be
far weaker evidence.

---

## 6. Conditions attached (C1–C4)

- **C1 — Multi-start is mandatory** in every subsequent fit of this structure.
  75 of 486 converged 2-cpt grid starts land at Vss > 10 L (all at worse SSR than
  the selected global optimum), and only 38.9% of starts reach the global optimum.
  A single naive-start refit could silently adopt an implausible optimum. Carry the
  grid-search requirement into the BSV and covariate tasks.
- **C2 — Q and V2 must be re-examined** once random effects are estimated. Their
  RSEs are optimistic (naive pooling). If either becomes unidentifiable under NLME,
  revisit by **constraining** the peripheral compartment (e.g. fixing or informing
  Q from literature), *not* by reverting to 1-compartment — the physiological and
  IV-bias arguments would be unaffected by a precision problem.
- **C3 — None of the parameter values in §3.2 are reportable.** They are
  naive-pooled point estimates with no BSV, and `sigma_log` is not a residual error
  model. Nothing from this stage should reach a report or a downstream simulation
  until re-estimated with random effects.
- **C4 — If the 8 IV subjects are excluded or re-weighted** at any later point,
  this decision must be revisited, because the peripheral compartment is anchored
  by them.

### Explicitly NOT settled by this sign-off

| Open item | Status |
|---|---|
| BSV / random effects | **Not estimated at all** — largest gap, immediate next step |
| SAD vs MAD bias split | 0.320 → 0.268 log units; reduced 16%, **not eliminated** by either structure |
| F_SC below mAb 0.5–0.8 range | 0.394 → 0.488; moved toward but **not into** the range in either model |
| Absorption model | First-order depot assumed throughout; delayed/saturable never tested; a residual wave persists through the SC absorption window in **both** candidates |
| BLQ handling | M1 (88 records, 7.4%) with a heavy lower Q-Q tail in both models; evaluate M3 once the error model is specified |
| Residual error model | `sigma_log` ≈ 0.70 in both is an artefact of naive pooling, not a RUV |
| ADA impact, dropout, exposure-response | Untouched by this decision; scoped to their own tasks |

The SAD/MAD split, low F_SC, and heavy lower tail are present in **both**
candidates and therefore do not discriminate between them — but they are real and
unresolved, and are recorded here so this sign-off is not over-read as closing them.

---

## 7. Reviewer action — to be completed by a human pharmacometrician

```
[x  ] CONCUR — adopt the 2-compartment model with conditions C1-C4 as written
[  ] CONCUR WITH AMENDMENT — adopt 2-compartment, conditions amended below
[  ] OVERRIDE — adopt the 1-compartment model (consequences noted below)
[  ] RETURN FOR MORE WORK — specify the additional evidence required below
```

**If the reviewer overrides and selects the 1-compartment model**, that is a
defensible call on parsimony and precision grounds, and it accepts: (i) terminal
half-life drops from 24.2 to 15.3 days, changing every accumulation and washout
prediction downstream; (ii) the IV distribution-phase bias of up to 0.49 log units
is carried as unmodelled and will propagate into any IV-informed analysis;
(iii) Vss = 4.66 L must be reported as physiologically atypical for a mAb. If
parsimony is the concern, the better middle path is to keep the 2-cpt structure and
constrain its peripheral parameters (C2) rather than drop the compartment.

**Reviewer comments / amendments:**

_____Two compartment____________________________________________________________________

_________________________________________________________________________

_________________________________________________________________________

| | |
|---|---|
| Reviewer name (print) | ..Yao Zhang.............................................. |
| Role / qualification | ...Scientist............................................. |
| Signature | ................................................ |
| Date | ........08/15/2026........................................ |
| Decision recorded | ................................................ |

---

## 8. On sign-off

1. Record the outcome in §7 of this file.
2. If the decision is OVERRIDE or RETURN FOR MORE WORK, update the downstream task
   definitions before proceeding — conditions C1–C4 assume the 2-compartment model.
3. Delete `workspace/ESCALATE.txt` to release the outer loop.
4. `task_library/tasks.json` → `structural_model_review.passes` remains `false`
   until a human has signed. Per protocol, this agent has **not** marked it passed.

---

*Prepared by task `structural_model_review`. All fit statistics, parameter
estimates, identifiability metrics and GoF plots are read from
`workspace/structural_comparison/` outputs on disk; the BIC effective-sample-size
sensitivity, the route-level attribution tallies and the Q Wald-robustness bound
are derived in this task with the arithmetic recorded in
`structural_model_review_provenance.txt`. No model was re-fitted.*
