# PMX Agentic Task Library — Reference Implementation

An end-to-end reproduction of the **structural model selection** worked
example from a published agentic-AI framework for pharmacometric analysis,
run against the paper's own synthetic clinical trial data.

The pipeline uses an LLM coding agent (Claude Code) to autonomously fit and
compare population PK structural models, with domain rules and verification
criteria embedded in each task definition, and a mandatory human review
checkpoint before the modeling decision is finalized.

**Status: complete.** All four tasks executed, the human review gate fired
as designed, the decision was signed off, and `ANALYSIS_COMPLETE.txt` was
written.

---

## Scope

This is a **scoped reproduction**, not the full 36-task library. It
implements the four-task chain that constitutes the paper's Section 4
worked example:

```
structural_1cpt_fit  →  structural_2cpt_fit  →  structural_comparison  →  structural_model_review
```

This is the smallest self-contained loop that exercises every core design
idea in the framework:

- task definitions with embedded domain rules and verification criteria
- a fresh agent instance per task (no shared conversation memory)
- file-based state transfer between tasks
- a human review checkpoint enforced via `ESCALATE.txt`

The complete 36-task library and workflow protocol from the paper's
Supporting Information are preserved under `reference/` for future
expansion.

---

## Repository layout

```
pmx-agent-project/
├── README.md                       <- this file
├── protocol.md                     <- universal rules every task agent reads first
├── study_context.md                <- study-level facts + ground-truth parameters
├── task_library/
│   └── tasks.json                  <- the 4 task definitions (paper's exact schema)
├── scripts/
│   ├── build_integration_dataset.py  <- builds NONMEM-format dataset from real ADaM files
│   ├── generate_synthetic_data.py    <- fallback synthetic generator (superseded)
│   └── outer_loop.py                 <- dependency resolution, agent spawning, sentinel control flow
├── reference/
│   ├── full_task_library.json      <- the paper's complete 36-task library
│   └── full_protocol_prompt.md     <- the paper's complete workflow protocol
├── examples/modeling/
│   ├── fit_1cpt.R                  <- reusable script promoted by the agent during the run
│   ├── fit_2cpt.R
│   └── index.txt
└── workspace/
    ├── data/                       <- official ADaM datasets (adsl, adex, adpc, adlb, adeff, adae, adada)
    ├── integration/
    │   └── integration_dataset.csv <- NONMEM-format analysis dataset
    ├── progress.md                 <- append-only findings log read by every task
    ├── structural_1cpt_fit/        <- per-task outputs (results CSV, .rds, R script, GoF plots)
    ├── structural_2cpt_fit/
    ├── structural_comparison/      <- comparison summary + diagnostics PDF
    ├── structural_model_review/    <- review report PDF + signoff
    └── ANALYSIS_COMPLETE.txt
```

---

## Data

The analysis runs on the **paper's official synthetic vorlizumab datasets**
(ADaM-compliant: ADSL, ADEX, ADPC, ADLB, ADEFF, ADAE, ADADA), taken from the
Supporting Information. Because these were simulated from known parameters,
the scenario functions as a **known-answer benchmark** — recovered estimates
can be compared directly against truth.

**Cohort as analyzed:** 88 drug-exposed subjects (26 placebo subjects
correctly excluded — they have no PK records), 220 dose records, 1191 PK
observations, 88 BLQ (7.4%), pooled across two studies:

- **VLZ-001-101 (SAD)** — healthy volunteers, single ascending dose, IV + SC
- **VLZ-001-102 (MAD)** — disease population, multiple ascending dose, SC Q4W/Q2W

**Ground-truth parameters** (for post-hoc evaluation only — not visible to
the modeling tasks):

| Parameter | Value |
|---|---|
| TVCL | 0.25 L/day |
| TVV1 | 3.5 L |
| TVQ | 0.4 L/day |
| TVV2 | 2.8 L |
| TVKA | 0.3 /day |
| TVF | 0.70 |

Vss = V1 + V2 = 6.3 L.

`scripts/build_integration_dataset.py` converts the raw ADaM files into a
NONMEM-format analysis dataset (dose records with route-specific compartment
assignment, PK observations with M3 BLQ flagging, baseline covariates merged
on, sorted by ID/TIME/EVID). This single script stands in for four separate
tasks in the full 36-task library.

---

## Requirements

- **R (≥ 4.1)** with `mrgsolve` and `minpack.lm`
  ```r
  installed <- rownames(installed.packages())
  needed <- c("mrgsolve", "minpack.lm")
  missing <- setdiff(needed, installed)
  if (length(missing) > 0) install.packages(missing)
  ```
- **Rtools** (Windows only) — `mrgsolve` compiles models to C++ at runtime.
  Without it, `mcode()` fails and the pipeline silently falls back to
  `mrgsolve`'s pre-compiled 1-compartment `house()` model, which has no
  2-compartment equivalent.
- **Claude Code CLI**, installed and authenticated. Without it, run with
  `--dry-run` to inspect the generated prompts and paste them into any
  coding agent manually.
- **Python 3** with `pandas` and `numpy`

---

## How to run

```bash
cd pmx-agent-project

# Build the analysis dataset from the ADaM source files
python scripts/build_integration_dataset.py

# Inspect the first task's prompt without executing anything
python scripts/outer_loop.py --dry-run

# Run for real — spawns one fresh agent instance per eligible task
python scripts/outer_loop.py
```

The loop halts automatically when `structural_model_review` writes
`workspace/ESCALATE.txt` — that is the human checkpoint working as designed,
not an error. Review the report, complete the signoff, then:

```bash
rm workspace/ESCALATE.txt
python scripts/outer_loop.py   # resumes, writes ANALYSIS_COMPLETE.txt
```

---

## Results

### Structural model fits

**1-compartment** (54-start grid, 32/54 reached the global optimum):

| Parameter | Estimate | RSE |
|---|---|---|
| CL | 0.2117 L/day | 7.8% |
| V | 4.662 L | 8.1% |
| KA | 0.7525 /day | 7.6% |
| F_SC | 0.3939 | 8.1% |

OFV 2383.55 · AIC 2393.55 · BIC 2418.58 · t½ 15.3 d

**2-compartment** (486-start grid, 201/486 reached the global optimum).

### Model comparison

All three information criteria agree, and none is marginal:

```
ΔOFV  −37.81 (2 df)
ΔAIC  −33.81
ΔBIC  −23.79
```

Akaike weight 1.0000, Schwarz weight 1.0000 within this two-candidate set.

**Physiological plausibility provides an independent line of evidence.** The
1-compartment model's single volume (4.66 L) must serve as both the central
and steady-state volume, and satisfies neither typical mAb window — it sits
in the *gap* between them, the compromise signature of a collapsed
2-compartment system. The 2-compartment Vss (6.62 L, 95% CI 5.51–8.17) falls
inside the typical 5–8 L range with probability 0.96.

**Robustness.** Resampling the 88 *subjects* rather than the 1103
observations: P(2-cpt preferred) = 0.9999 by AIC, 0.9931 by BIC. Nineteen of
88 subjects (22%) would have to be removed, most-favourable first, to
overturn ΔAIC.

**The strongest counter-argument, surfaced by the agent itself:** within the
target disease population's own data (MAD study), BIC would favour the
1-compartment model (ΔBIC +1.82). Sixty percent of the observations
contribute only thirty percent of the evidence — the pooled verdict is
driven by the healthy-volunteer study, which holds the dense early sampling
and the entire IV arm. This does not overturn the decision, but it is why
the review conditions the adoption on a mixed-effects re-fit.

### Decision

**2-compartment model adopted**, subject to four conditions carried into
downstream stages:

| # | Condition |
|---|---|
| C1 | Re-fit as a mixed-effects model (IIV on at least CL and V1) before any parameter is quoted with an RSE or used for a dose recommendation |
| C2 | Any re-fit must use a multi-start grid |
| C3 | Do not absorb the SAD/MAD offset or time-on-treatment drift structurally — they belong to the covariate and ADA stages |
| C4 | F_SC is a fitted constant, not an absolute bioavailability estimate |

Signed off at the human review gate; `ANALYSIS_COMPLETE.txt` written.

---

## Notable agent behaviours observed

Three moments during the run illustrate what the framework's verification
design is actually for:

- **Data quality challenged before fitting.** The agent flagged that one
  subject's IV profile looked non-monotonic and implausibly noisy, and
  stopped to inspect the source data before modeling. It concluded the
  group-level data was coherent (dose-proportional, sensible SC Tmax) and
  the individual noise was ordinary residual error — then proceeded. No rule
  instructed it to perform this check.

- **A structural defect identified from residuals, not fit statistics.**
  After the 1-compartment fit, binned mean log-residuals oscillated
  systematically with time (under-predict early, over-predict mid,
  under-predict late) — the signature of a missing distribution phase. The
  agent wrote this out as a dedicated hand-off file for the comparison task,
  and flagged that the comparison should weigh residual structure alongside
  AIC rather than selecting on information criteria alone.

- **An inconsistency caught by independent recomputation.** During the
  comparison task, the agent recomputed the basin-clustering statistics from
  the frozen grid files rather than trusting the upstream CSV, and found the
  two models' convergence counts had been computed on incompatible bases
  (rounded SSR vs. relative SSR tolerance). It re-clustered both under a
  single 0.5% relative rule and documented the discrepancy.

---

## Engineering challenges & debugging log

Getting this pipeline running end-to-end on Windows surfaced six real issues
in the agent execution path. None are exotic — they are exactly the class of
problem any team deploying LLM agents to production encounters.

### 1. CLI hung on interactive permission confirmation

**Symptom.** Agent execution froze indefinitely at "I need approval to run
Python."

**Root cause.** Headless mode has no interactive terminal to click "allow"
on — the agent was waiting for a confirmation that could never arrive.

**Fix.** Added `--dangerously-skip-permissions`.

**Lesson.** Unattended agent pipelines need a permission strategy designed
in from the start; you cannot assume a human is present to confirm at
runtime.

### 2. `subprocess.run(["claude", ...])` failed although the same command worked when typed manually

**Symptom.** `claude --version` worked typed directly; the identical call via
Python raised `FileNotFoundError`.

**Root cause.** Windows executable resolution differs between a Python
subprocess and an interactive PowerShell session.

**Fix.** Generate a temporary `.ps1` script and invoke `claude` through
PowerShell, reusing the resolution path already proven to work
interactively.

**Lesson.** "Works when I type it" and "works when a program calls it" are
different guarantees. Cross-language system calls are a common hidden
failure point, especially on Windows.

### 3. Prompt text exceeded the Windows command-line length limit

**Symptom.** Once `progress.md` had accumulated several tasks' worth of
findings, runs failed with "The filename or extension is too long."

**Root cause.** The prompt was passed as a command-line argument, and
Windows' `CreateProcess` caps total command-line length.

**Fix.** Pipe the prompt via stdin (`Get-Content | claude -p`), and add a
truncation safeguard so `progress.md` cannot grow without bound.

**Lesson.** Any design that puts dynamically-growing content into a
command-line argument will eventually hit this wall. Pipes and files scale
where argv does not.

### 4. `UnicodeDecodeError` silently destroyed completed output

**Symptom.** The agent finished its analysis, but Python crashed while
printing the result, leaving `result.stdout` as `None`.

**Root cause.** Windows defaulted to `cp1252` decoding; the agent's output
contained Unicode characters (arrows, Δ) that cp1252 cannot represent.

**Fix.** Set `encoding="utf-8", errors="replace"` in `subprocess.run`, and
force UTF-8 output at the PowerShell layer.

**Lesson.** Always specify encoding explicitly across system and language
boundaries. Never rely on the platform default.

### 5. Agent reported "complete" without persisting that state

**Symptom.** The transcript said "Task complete. Status: PASS," but
`tasks.json` still had `passes: false`, causing the same task to re-run
several times.

**Root cause.** An earlier crash (issue 4) interrupted execution before the
`tasks.json` update ran — the narrated summary and the actual file writes
had diverged.

**Fix.** Cross-checked `tasks.json` against the real artifacts on disk and
corrected the mismatch directly.

**Lesson.** This is the most important finding of the whole exercise. An
agent's self-report ("I finished") and the system's actual state (what is
written to disk) can diverge. Any reliable agentic system must verify
against real artifacts and never trust the narrated summary alone — which is
precisely why the framework embeds a `verify` field in every task
definition.

### 6. Race condition on the signoff file

**Symptom.** The agent's first read of the signoff file found the signature
fields blank; a re-read minutes later found them filled in.

**Not a bug — the agent handled this correctly.** It declined to act on a
first-read snapshot of a file a human might be actively editing, and
re-verified before reporting. Had it trusted the opening snapshot, it would
have incorrectly reported an unsigned sign-off.

---

## Possible extensions

- **Complete condition C1** — re-fit the selected structure as a population
  model (`nlmixr2`, IIV on CL and V1), which is what the review requires
  before any parameter is quoted with uncertainty.
- **Ablation against an unstructured baseline** — run the same analysis as a
  single open-ended prompt, with no task decomposition, rules, or
  verification, and compare reliability across repeated runs. This tests the
  framework's central claim directly.
- **Cross-run consistency analysis** — the paper's own diagnostic: where
  rules are adequate, runs converge; where rules have gaps, runs diverge and
  point at the missing specification.
- **Expand toward the full 36-task library** using `reference/`.

---

## References

Pritchard-Bell, A., Lin, C.-W., Holmes, W., & Doshi, S. (2026). Context
engineering for AI-assisted pharmacometrics: A practical tutorial.
*CPT: Pharmacometrics & Systems Pharmacology, 15*, e70317.
https://doi.org/10.1002/psp4.70317

---

## Attribution

The task schema, protocol design, four-task worked example, and synthetic
vorlizumab datasets are adapted from Pritchard-Bell et al. (2026) and used
here for personal educational reproduction. This project is not affiliated
with, endorsed by, or reviewed by Amgen Inc. or the paper's authors.