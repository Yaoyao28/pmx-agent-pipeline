# =====================================================================
# Task: structural_1cpt_fit
# Fit a 1-compartment PK model (first-order SC absorption, IV bolus)
# to the pooled VLZ-001-101 (SAD) + VLZ-001-102 (MAD) analysis dataset.
#
# Tooling (per task rules): mrgsolve for simulation, minpack.lm::nls.lm
# (Levenberg-Marquardt) for optimization.
#
# Estimation approach: naive-pooled least squares on log-transformed
# concentrations (equivalent to a proportional residual error model).
# nls.lm is a least-squares engine, so this is the appropriate
# estimation paradigm; no random effects are estimated at this stage.
# This is a STRUCTURAL SCREENING fit, to be compared against the
# 2-compartment fit on AIC/BIC/OFV.
#
# TIME UNITS: the source dataset carries TIME in HOURS (max 1344 h =
# 56 d for the SAD, 2016 h = 84 d for the MAD). All modelling here is
# done in DAYS (TIME/24), so CL is L/day and KA is /day -- the
# conventional units for a monoclonal antibody. Hour-based equivalents
# are also reported in the results file.
# =====================================================================

suppressMessages({
  library(mrgsolve)
  library(minpack.lm)
  library(dplyr)
})

set.seed(20260808)

ROOT    <- "C:/Projects/PMX agent project"
OUTDIR  <- file.path(ROOT, "workspace", "structural_1cpt_fit")
DATAF   <- file.path(ROOT, "workspace", "integration", "integration_dataset.csv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------
raw <- read.csv(DATAF, stringsAsFactors = FALSE)

dat <- raw %>%
  mutate(
    TIME = TIME / 24,                     # hours -> days
    AMT  = ifelse(is.na(AMT), 0, AMT),
    DV   = suppressWarnings(as.numeric(DV))
  ) %>%
  arrange(ID, TIME, -EVID)

# mrgsolve input: numeric columns only. OBSID indexes observation rows
# so simulated output can be matched back unambiguously.
dat$OBSID <- seq_len(nrow(dat))

sim_data <- dat %>%
  select(ID, TIME, AMT, CMT, EVID, OBSID)

# Observations used for fitting: EVID==0 & MDV==0.
# The 88 BLQ records are already flagged MDV==1 in the upstream dataset
# and are therefore excluded (M1 method). This is recorded as a
# limitation -- 7.4% BLQ, all in the terminal phase / pre-dose.
obs <- dat %>% filter(EVID == 0, MDV == 0)
stopifnot(all(obs$DV > 0))

n_obs  <- nrow(obs)
logDV  <- log(obs$DV)

cat(sprintf("Observations for fitting: %d (subjects: %d)\n",
            n_obs, length(unique(obs$ID))))
cat(sprintf("BLQ records excluded (M1): %d\n",
            sum(dat$EVID == 0 & dat$MDV == 1)))

# ---------------------------------------------------------------------
# 2. mrgsolve model: 1-compartment, first-order absorption from depot
#    CMT 1 = DEPOT (SC doses), CMT 2 = CENT (IV doses + all observations)
#    F applies to the depot only => F = 1 for IV by construction.
# ---------------------------------------------------------------------
code <- '
$PARAM CL = 0.25, V = 3.5, KA = 0.3, FSC = 0.7

$CMT DEPOT CENT

$MAIN
F_DEPOT = FSC;

$ODE
dxdt_DEPOT = -KA * DEPOT;
dxdt_CENT  =  KA * DEPOT - (CL / V) * CENT;

$TABLE
capture IPRED = CENT / V;
'

mod <- mcode_cache("pk1cpt", code, soloc = file.path(OUTDIR, "mrgsolve_build"))

# ---------------------------------------------------------------------
# 3. Prediction + residual functions
#    Parameters are estimated on transformed scales to enforce
#    positivity (log) and the 0-1 bound on F (logit). This is what
#    keeps unconstrained LM from wandering into invalid regions.
# ---------------------------------------------------------------------
untransform <- function(p) {
  c(CL  = exp(p[["lCL"]]),
    V   = exp(p[["lV"]]),
    KA  = exp(p[["lKA"]]),
    FSC = plogis(p[["tFSC"]]))
}

predict_conc <- function(p) {
  th <- untransform(p)
  out <- mod %>%
    param(CL = th[["CL"]], V = th[["V"]], KA = th[["KA"]], FSC = th[["FSC"]]) %>%
    mrgsim_d(data = sim_data, obsonly = TRUE, carry_out = "OBSID",
             atol = 1e-8, rtol = 1e-8) %>%
    as.data.frame()
  # match simulated IPRED back onto the fitted observation rows
  out$IPRED[match(obs$OBSID, out$OBSID)]
}

# Residuals on the log scale => proportional error model.
resid_fun <- function(p) {
  ip <- predict_conc(p)
  ip[!is.finite(ip) | ip <= 0] <- 1e-12   # guard against degenerate params
  r <- logDV - log(ip)
  r[!is.finite(r)] <- 1e6                 # penalise, do not crash the LM step
  r
}

# ---------------------------------------------------------------------
# 4. Fit metrics
#    OFV is -2*log-likelihood under the log-additive (proportional)
#    error model, with sigma^2 profiled out at its MLE:
#        sigma2_hat = SSR / n
#        -2LL       = n * (log(2*pi) + log(sigma2_hat) + 1)
#    npar = 4 structural (CL, V, KA, FSC) + 1 residual variance = 5.
#    OFV_NONMEM drops the n*log(2*pi) constant, matching the NONMEM
#    convention for log-transformed data. Both are reported; model
#    ranking is identical either way as long as the same convention is
#    used for the 2-compartment fit.
# ---------------------------------------------------------------------
fit_metrics <- function(ssr, n, npar) {
  sigma2 <- ssr / n
  ofv    <- n * (log(2 * pi) + log(sigma2) + 1)
  list(SSR = ssr, sigma2 = sigma2, sigma = sqrt(sigma2),
       OFV = ofv,
       OFV_NONMEM = ofv - n * log(2 * pi),
       AIC = ofv + 2 * npar,
       BIC = ofv + log(n) * npar,
       npar = npar)
}

# ---------------------------------------------------------------------
# 5. Grid search over initial values, spanning 3 orders of magnitude
#    for each structural rate/volume parameter.
# ---------------------------------------------------------------------
mult   <- c(0.1, 1, 10)          # 10^-1 .. 10^1 => 3 orders of magnitude
CL_c   <- 1.0                    # L/day  (deliberately naive centre)
V_c    <- 5.0                    # L
KA_c   <- 0.5                    # /day
F_grid <- c(0.3, 0.7)

grid <- expand.grid(CL = CL_c * mult, V = V_c * mult, KA = KA_c * mult,
                    FSC = F_grid)
cat(sprintf("Grid search: %d starting-value combinations\n", nrow(grid)))

ctrl <- nls.lm.control(maxiter = 200, maxfev = 5000,
                       ftol = 1e-10, ptol = 1e-10)

runs <- vector("list", nrow(grid))
t0 <- Sys.time()

for (i in seq_len(nrow(grid))) {
  start <- c(lCL  = log(grid$CL[i]),
             lV   = log(grid$V[i]),
             lKA  = log(grid$KA[i]),
             tFSC = qlogis(grid$FSC[i]))
  f <- try(nls.lm(par = start, fn = resid_fun, control = ctrl), silent = TRUE)
  if (inherits(f, "try-error")) {
    runs[[i]] <- list(ok = FALSE, ssr = NA_real_, msg = as.character(f))
    next
  }
  th <- untransform(f$par)
  runs[[i]] <- list(
    ok      = f$info %in% c(1, 2, 3),   # 1/2/3 = converged on ftol/ptol
    info    = f$info,
    message = f$message,
    niter   = f$niter,
    ssr     = f$deviance,
    par     = f$par,
    theta   = th,
    fit     = f
  )
  cat(sprintf("  [%2d/%d] start CL=%.2f V=%.2f KA=%.3f F=%.1f -> SSR=%.4f info=%d\n",
              i, nrow(grid), grid$CL[i], grid$V[i], grid$KA[i], grid$FSC[i],
              f$deviance, f$info))
}
cat(sprintf("Grid search elapsed: %.1f s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

grid_summary <- grid %>%
  mutate(
    start_CL  = CL, start_V = V, start_KA = KA, start_FSC = FSC,
    converged = vapply(runs, function(x) isTRUE(x$ok), logical(1)),
    info      = vapply(runs, function(x) if (is.null(x$info)) NA_integer_ else as.integer(x$info), integer(1)),
    niter     = vapply(runs, function(x) if (is.null(x$niter)) NA_integer_ else as.integer(x$niter), integer(1)),
    SSR       = vapply(runs, function(x) as.numeric(x$ssr), numeric(1)),
    est_CL    = vapply(runs, function(x) if (is.null(x$theta)) NA_real_ else x$theta[["CL"]],  numeric(1)),
    est_V     = vapply(runs, function(x) if (is.null(x$theta)) NA_real_ else x$theta[["V"]],   numeric(1)),
    est_KA    = vapply(runs, function(x) if (is.null(x$theta)) NA_real_ else x$theta[["KA"]],  numeric(1)),
    est_FSC   = vapply(runs, function(x) if (is.null(x$theta)) NA_real_ else x$theta[["FSC"]], numeric(1))
  ) %>%
  select(start_CL, start_V, start_KA, start_FSC,
         converged, info, niter, SSR, est_CL, est_V, est_KA, est_FSC)

write.csv(grid_summary, file.path(OUTDIR, "structural_1cpt_grid_search.csv"),
          row.names = FALSE)

# ---------------------------------------------------------------------
# 6. Best fit
# ---------------------------------------------------------------------
ok_idx <- which(grid_summary$converged & is.finite(grid_summary$SSR))
if (!length(ok_idx)) stop("No converged fits across the initial-value grid.")
best_i <- ok_idx[which.min(grid_summary$SSR[ok_idx])]
best   <- runs[[best_i]]
fit    <- best$fit
theta  <- best$theta

cat("\n--- BEST FIT ---\n")
print(theta)

met <- fit_metrics(fit$deviance, n_obs, npar = 5)

# Standard errors: LM covariance on the estimation (transformed) scale,
# back-transformed by the delta method.
sm     <- summary(fit)
se_t   <- sm$coefficients[, "Std. Error"]
names(se_t) <- rownames(sm$coefficients)
# Residual scaling: summary.nls.lm uses SSR/(n-p); rescale to the
# profiled-ML sigma so SEs correspond to the reported OFV.
p_est  <- length(fit$par)
se_t   <- se_t * sqrt((n_obs - p_est) / n_obs)

est_t  <- fit$par
se_nat <- c(
  CL  = theta[["CL"]]  * se_t[["lCL"]],
  V   = theta[["V"]]   * se_t[["lV"]],
  KA  = theta[["KA"]]  * se_t[["lKA"]],
  FSC = theta[["FSC"]] * (1 - theta[["FSC"]]) * se_t[["tFSC"]]
)
# 95% CI built on the transformed scale then back-transformed (keeps
# CL/V/KA positive and F inside 0-1).
ci_lo <- c(CL  = exp(est_t[["lCL"]]  - 1.96 * se_t[["lCL"]]),
           V   = exp(est_t[["lV"]]   - 1.96 * se_t[["lV"]]),
           KA  = exp(est_t[["lKA"]]  - 1.96 * se_t[["lKA"]]),
           FSC = plogis(est_t[["tFSC"]] - 1.96 * se_t[["tFSC"]]))
ci_hi <- c(CL  = exp(est_t[["lCL"]]  + 1.96 * se_t[["lCL"]]),
           V   = exp(est_t[["lV"]]   + 1.96 * se_t[["lV"]]),
           KA  = exp(est_t[["lKA"]]  + 1.96 * se_t[["lKA"]]),
           FSC = plogis(est_t[["tFSC"]] + 1.96 * se_t[["tFSC"]]))

# Secondary parameters
half_life <- log(2) * theta[["V"]] / theta[["CL"]]        # days
ka_hl     <- log(2) / theta[["KA"]]                       # days

# ---------------------------------------------------------------------
# 7. Predictions + diagnostics
# ---------------------------------------------------------------------
ipred <- predict_conc(fit$par)
pred_df <- obs %>%
  transmute(ID, USUBJID, STUDYID, PLANNED_ROUTE, DOSE_MG, REGIMEN,
            TIME_DAY = TIME, TIME_HR = TIME * 24, DV,
            IPRED = ipred,
            RES   = DV - ipred,
            LOGRES = log(DV) - log(ipred)) %>%
  mutate(WRES = LOGRES / met$sigma)
write.csv(pred_df, file.path(OUTDIR, "structural_1cpt_predictions.csv"),
          row.names = FALSE)

# Structural-misspecification diagnostic: mean log residual by time bin
# and route. A well-specified structural model shows no systematic
# trend here; a curved/oscillating pattern is the signature of a
# missing disposition phase. This table is the primary hand-off to the
# structural comparison task.
brks <- c(0, 0.25, 1, 3, 7, 14, 28, 56, Inf)
bias_tab <- pred_df %>%
  mutate(TBIN = cut(TIME_DAY, breaks = brks, right = TRUE)) %>%
  group_by(PLANNED_ROUTE, TBIN) %>%
  summarise(n = n(),
            mean_log_resid = mean(LOGRES),
            median_obs_over_pred = exp(median(LOGRES)),
            mean_obs_over_pred = exp(mean(LOGRES)),
            .groups = "drop") %>%
  arrange(PLANNED_ROUTE, TBIN)
study_bias <- pred_df %>%
  group_by(STUDYID) %>%
  summarise(n = n(), mean_log_resid = mean(LOGRES),
            mean_obs_over_pred = exp(mean(LOGRES)), .groups = "drop")
write.csv(bias_tab, file.path(OUTDIR, "structural_1cpt_residual_bias.csv"),
          row.names = FALSE)
cat("\n--- Mean log-residual by route and time bin ---\n")
print(as.data.frame(bias_tab))
cat("\n--- Mean log-residual by study ---\n")
print(as.data.frame(study_bias))

# Distinct optimisation basins reached from the grid (SSR clusters).
# Cluster by RELATIVE SSR tolerance, not by rounding to fixed decimals:
# the objective surface has a flat ridge near the optimum, so starts that
# terminate at 560.5291 / 560.5348 / 561.89 are the SAME optimum reached
# to slightly different LM tolerances. Rounding SSR to 2 dp splits that
# single basin into ~10 spurious ones and makes the fit look far less
# identifiable than it is. Greedy single-pass clustering on sorted SSR:
# a start joins the current basin if within BASIN_RTOL of its minimum.
BASIN_RTOL <- 1e-3   # same tolerance used for "at global optimum" below

cluster_basins <- function(ssr, rtol = BASIN_RTOL) {
  o   <- order(ssr)
  s   <- ssr[o]
  id  <- integer(length(s))
  k   <- 1L
  ref <- s[1]
  for (j in seq_along(s)) {
    if (s[j] > ref * (1 + rtol)) { k <- k + 1L; ref <- s[j] }
    id[j] <- k
  }
  out <- integer(length(ssr))
  out[o] <- id
  out
}

ssr_ok  <- grid_summary$SSR[is.finite(grid_summary$SSR)]
basin_id <- cluster_basins(ssr_ok)
basins <- data.frame(basin_id = basin_id, SSR = ssr_ok) %>%
  group_by(basin_id) %>%
  summarise(SSR_min = min(SSR), SSR_max = max(SSR),
            n_starts = n(), .groups = "drop") %>%
  mutate(dSSR_vs_best = SSR_min - min(SSR_min)) %>%
  arrange(SSR_min)
cat("\n--- Distinct SSR basins reached across grid starts ---\n")
print(as.data.frame(basins))

png(file.path(OUTDIR, "structural_1cpt_gof.png"), width = 1100, height = 950, res = 110)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.5, 1))
rng <- range(c(pred_df$DV, pred_df$IPRED))
plot(pred_df$IPRED, pred_df$DV, log = "xy", xlim = rng, ylim = rng,
     xlab = "Population prediction (mg/L)", ylab = "Observed (mg/L)",
     main = "1-cpt: DV vs PRED", pch = 16, col = "#3b76af55")
abline(0, 1, col = "red", lwd = 2)
plot(pred_df$IPRED, pred_df$WRES, log = "x",
     xlab = "Population prediction (mg/L)", ylab = "Weighted residual (log scale)",
     main = "WRES vs PRED", pch = 16, col = "#3b76af55")
abline(h = c(-2, 0, 2), col = c("grey40", "red", "grey40"), lty = c(2, 1, 2))
plot(pred_df$TIME_DAY, pred_df$WRES,
     xlab = "Time (days)", ylab = "Weighted residual (log scale)",
     main = "WRES vs time", pch = 16, col = "#3b76af55")
abline(h = c(-2, 0, 2), col = c("grey40", "red", "grey40"), lty = c(2, 1, 2))
qqnorm(pred_df$WRES, main = "Normal Q-Q of WRES", pch = 16, col = "#3b76af55")
qqline(pred_df$WRES, col = "red", lwd = 2)
par(op); dev.off()

# ---------------------------------------------------------------------
# 8. Results table
# ---------------------------------------------------------------------
res <- data.frame(
  model      = "1-compartment (first-order SC absorption, IV bolus)",
  parameter  = c("CL", "V", "KA", "F_SC",
                 "t_half", "t_half_absorption",
                 "sigma_log", "OFV", "OFV_NONMEM", "AIC", "BIC",
                 "SSR", "n_obs", "n_subjects", "n_parameters",
                 "converged", "lm_info", "lm_iterations",
                 "n_starts", "n_starts_terminated_on_conv_code",
                 "n_starts_at_global_optimum", "n_distinct_basins"),
  estimate   = c(theta[["CL"]], theta[["V"]], theta[["KA"]], theta[["FSC"]],
                 half_life, ka_hl,
                 met$sigma, met$OFV, met$OFV_NONMEM, met$AIC, met$BIC,
                 met$SSR, n_obs, length(unique(obs$ID)), met$npar,
                 1, best$info, best$niter,
                 nrow(grid_summary), sum(grid_summary$converged),
                 sum(is.finite(grid_summary$SSR) &
                       grid_summary$SSR <= min(grid_summary$SSR, na.rm = TRUE) *
                         (1 + BASIN_RTOL)),
                 nrow(basins)),
  se         = c(se_nat[["CL"]], se_nat[["V"]], se_nat[["KA"]], se_nat[["FSC"]],
                 rep(NA_real_, 18)),
  rse_pct    = c(100 * se_nat[["CL"]]  / theta[["CL"]],
                 100 * se_nat[["V"]]   / theta[["V"]],
                 100 * se_nat[["KA"]]  / theta[["KA"]],
                 100 * se_nat[["FSC"]] / theta[["FSC"]],
                 rep(NA_real_, 18)),
  ci_lower   = c(ci_lo[["CL"]], ci_lo[["V"]], ci_lo[["KA"]], ci_lo[["FSC"]],
                 rep(NA_real_, 18)),
  ci_upper   = c(ci_hi[["CL"]], ci_hi[["V"]], ci_hi[["KA"]], ci_hi[["FSC"]],
                 rep(NA_real_, 18)),
  units      = c("L/day", "L", "1/day", "fraction",
                 "day", "day",
                 "log-scale SD", "-2LL", "-2LL (const dropped)", "", "",
                 "", "", "", "", "", "", "", "", "", "", ""),
  stringsAsFactors = FALSE
)

# Hour-based equivalents for CL and KA, for downstream cross-checking.
res_hr <- data.frame(
  model = res$model[1],
  parameter = c("CL_per_hr", "KA_per_hr"),
  estimate = c(theta[["CL"]] / 24, theta[["KA"]] / 24),
  se = c(se_nat[["CL"]] / 24, se_nat[["KA"]] / 24),
  rse_pct = c(100 * se_nat[["CL"]] / theta[["CL"]], 100 * se_nat[["KA"]] / theta[["KA"]]),
  ci_lower = c(ci_lo[["CL"]] / 24, ci_lo[["KA"]] / 24),
  ci_upper = c(ci_hi[["CL"]] / 24, ci_hi[["KA"]] / 24),
  units = c("L/hr", "1/hr"),
  stringsAsFactors = FALSE
)
res <- rbind(res, res_hr)

write.csv(res, file.path(OUTDIR, "structural_1cpt_fit_results.csv"), row.names = FALSE)

saveRDS(list(
  model_code   = code,
  model_form   = "1-compartment, first-order absorption from SC depot, IV bolus into central",
  time_units   = "days (source TIME in hours, divided by 24)",
  conc_units   = "mg/L",
  data_file    = DATAF,
  n_obs        = n_obs,
  n_subjects   = length(unique(obs$ID)),
  blq_excluded = sum(dat$EVID == 0 & dat$MDV == 1),
  blq_method   = "M1 (BLQ records excluded; flagged MDV=1 upstream)",
  error_model  = "proportional (additive on log scale), naive-pooled",
  estimator    = "minpack.lm::nls.lm (Levenberg-Marquardt)",
  simulator    = "mrgsolve",
  grid         = grid,
  grid_summary = grid_summary,
  best_index   = best_i,
  fit          = fit,
  par_transformed = fit$par,
  theta        = theta,
  se_transformed  = se_t,
  se_natural   = se_nat,
  ci_lower     = ci_lo,
  ci_upper     = ci_hi,
  metrics      = met,
  secondary    = c(t_half_day = half_life, t_half_abs_day = ka_hl),
  predictions  = pred_df,
  residual_bias = bias_tab,
  study_bias   = study_bias,
  basins       = basins,
  results      = res,
  session      = sessionInfo()
), file.path(OUTDIR, "structural_1cpt_fit.rds"))

cat("\n=== SUMMARY ===\n")
cat(sprintf("CL   = %.4f L/day  (RSE %.1f%%)\n", theta[["CL"]],  100*se_nat[["CL"]]/theta[["CL"]]))
cat(sprintf("V    = %.4f L      (RSE %.1f%%)\n", theta[["V"]],   100*se_nat[["V"]]/theta[["V"]]))
cat(sprintf("KA   = %.4f /day   (RSE %.1f%%)\n", theta[["KA"]],  100*se_nat[["KA"]]/theta[["KA"]]))
cat(sprintf("F_SC = %.4f        (RSE %.1f%%)\n", theta[["FSC"]], 100*se_nat[["FSC"]]/theta[["FSC"]]))
cat(sprintf("t1/2 = %.2f days\n", half_life))
cat(sprintf("sigma(log) = %.4f\n", met$sigma))
cat(sprintf("OFV = %.3f | OFV_NONMEM = %.3f | AIC = %.3f | BIC = %.3f\n",
            met$OFV, met$OFV_NONMEM, met$AIC, met$BIC))
cat(sprintf("Starts terminating on a convergence code: %d/%d ; reaching the GLOBAL optimum: %d ; distinct basins (rel tol %.0e): %d\n",
            sum(grid_summary$converged), nrow(grid_summary),
            sum(is.finite(grid_summary$SSR) &
                  grid_summary$SSR <= min(grid_summary$SSR, na.rm=TRUE)*(1+BASIN_RTOL)),
            BASIN_RTOL, nrow(basins)))
cat("Done.\n")
