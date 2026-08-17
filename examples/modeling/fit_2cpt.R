# =====================================================================
# Task: structural_2cpt_fit
# Fit a 2-compartment PK model (first-order SC absorption, IV bolus)
# to the pooled VLZ-001-101 (SAD) + VLZ-001-102 (MAD) analysis dataset.
#
# Tooling (per task rules): mrgsolve for simulation, minpack.lm::nls.lm
# (Levenberg-Marquardt) for optimization.
#
# Estimation approach: naive-pooled least squares on log-transformed
# concentrations (equivalent to a proportional residual error model) --
# IDENTICAL objective, data subset, and time units to the 1-compartment
# fit, so that OFV / AIC / BIC are directly comparable in the downstream
# structural_comparison task.
#
# TIME UNITS: source TIME is in HOURS; all modelling is done in DAYS
# (TIME/24), so CL/Q are L/day and KA is /day. Hour-based equivalents
# are also written to the results file.
# =====================================================================

suppressMessages({
  library(mrgsolve)
  library(minpack.lm)
  library(dplyr)
})

set.seed(20260808)

ROOT   <- "C:/Projects/PMX agent project"
OUTDIR <- file.path(ROOT, "workspace", "structural_2cpt_fit")
DATAF  <- file.path(ROOT, "workspace", "integration", "integration_dataset.csv")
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

dat$OBSID <- seq_len(nrow(dat))
sim_data <- dat %>% select(ID, TIME, AMT, CMT, EVID, OBSID)

# Observations used for fitting: EVID==0 & MDV==0.
# BLQ records are flagged MDV==1 upstream and are excluded (M1 method).
obs <- dat %>% filter(EVID == 0, MDV == 0)
stopifnot(all(obs$DV > 0))

n_obs <- nrow(obs)
n_sub <- length(unique(obs$ID))
logDV <- log(obs$DV)

cat(sprintf("Observations for fitting: %d (subjects: %d)\n", n_obs, n_sub))
cat(sprintf("BLQ records excluded (M1): %d\n", sum(dat$EVID == 0 & dat$MDV == 1)))

# ---------------------------------------------------------------------
# 2. mrgsolve model: 2-compartment, first-order absorption from depot
#    CMT 1 = DEPOT (SC doses), CMT 2 = CENT (IV doses + all
#    observations), CMT 3 = PERIPH. F applies to the depot only, so
#    F = 1 for IV by construction and only F_SC is estimated.
# ---------------------------------------------------------------------
code <- '
$PARAM CL = 0.25, V1 = 3.5, Q = 0.4, V2 = 2.8, KA = 0.3, FSC = 0.7

$CMT DEPOT CENT PERIPH

$MAIN
F_DEPOT = FSC;

$ODE
dxdt_DEPOT  = -KA * DEPOT;
dxdt_CENT   =  KA * DEPOT - (CL / V1) * CENT - (Q / V1) * CENT + (Q / V2) * PERIPH;
dxdt_PERIPH =  (Q / V1) * CENT - (Q / V2) * PERIPH;

$TABLE
capture IPRED = CENT / V1;
'

mod <- mcode_cache("pk2cpt", code, soloc = file.path(OUTDIR, "mrgsolve_build"))

# ---------------------------------------------------------------------
# 3. Prediction + residual functions
#    Estimated on transformed scales: log for the positive structural
#    parameters, logit for F (bounded 0-1). Keeps unconstrained LM
#    inside the valid parameter space.
# ---------------------------------------------------------------------
PNAMES <- c("lCL", "lV1", "lQ", "lV2", "lKA", "tFSC")

untransform <- function(p) {
  c(CL  = exp(p[["lCL"]]),
    V1  = exp(p[["lV1"]]),
    Q   = exp(p[["lQ"]]),
    V2  = exp(p[["lV2"]]),
    KA  = exp(p[["lKA"]]),
    FSC = plogis(p[["tFSC"]]))
}

predict_conc <- function(p) {
  th <- untransform(p)
  out <- mod %>%
    param(CL = th[["CL"]], V1 = th[["V1"]], Q = th[["Q"]],
          V2 = th[["V2"]], KA = th[["KA"]], FSC = th[["FSC"]]) %>%
    mrgsim_d(data = sim_data, obsonly = TRUE, carry_out = "OBSID",
             atol = 1e-8, rtol = 1e-8) %>%
    as.data.frame()
  out$IPRED[match(obs$OBSID, out$OBSID)]
}

resid_fun <- function(p) {
  ip <- try(predict_conc(p), silent = TRUE)
  if (inherits(ip, "try-error")) return(rep(1e6, n_obs))   # stiff/failed solve
  ip[!is.finite(ip) | ip <= 0] <- 1e-12
  r <- logDV - log(ip)
  r[!is.finite(r)] <- 1e6
  r
}

# ---------------------------------------------------------------------
# 4. Fit metrics -- same convention as the 1-compartment fit.
#    sigma^2 profiled out at its MLE: sigma2_hat = SSR / n
#        -2LL = n * (log(2*pi) + log(sigma2_hat) + 1)
#    npar = 6 structural (CL, V1, Q, V2, KA, FSC) + 1 residual = 7.
#    OFV_NONMEM drops the n*log(2*pi) constant.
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
#    (0.1x, 1x, 10x) for every structural parameter, x2 starting values
#    for F. 3^5 * 2 = 486 starts.
#    With 5 structural parameters a multi-start search is not optional:
#    the 1-compartment fit already showed 23 distinct SSR basins, and
#    Q/V2 add a well-known flat-ridge / label-switching (V1 <-> V2)
#    failure mode.
# ---------------------------------------------------------------------
mult   <- c(0.1, 1, 10)          # 3 orders of magnitude
CL_c   <- 1.0                    # L/day (deliberately naive centres)
V1_c   <- 5.0                    # L
Q_c    <- 1.0                    # L/day
V2_c   <- 5.0                    # L
KA_c   <- 0.5                    # /day
F_grid <- c(0.3, 0.7)

grid <- expand.grid(CL = CL_c * mult, V1 = V1_c * mult, Q = Q_c * mult,
                    V2 = V2_c * mult, KA = KA_c * mult, FSC = F_grid)
cat(sprintf("Grid search: %d starting-value combinations\n", nrow(grid)))

ctrl <- nls.lm.control(maxiter = 200, maxfev = 5000,
                       ftol = 1e-10, ptol = 1e-10)

runs <- vector("list", nrow(grid))
t0 <- Sys.time()

for (i in seq_len(nrow(grid))) {
  start <- c(lCL  = log(grid$CL[i]),
             lV1  = log(grid$V1[i]),
             lQ   = log(grid$Q[i]),
             lV2  = log(grid$V2[i]),
             lKA  = log(grid$KA[i]),
             tFSC = qlogis(grid$FSC[i]))
  f <- try(nls.lm(par = start, fn = resid_fun, control = ctrl), silent = TRUE)
  if (inherits(f, "try-error")) {
    runs[[i]] <- list(ok = FALSE, ssr = NA_real_, msg = as.character(f))
    next
  }
  runs[[i]] <- list(
    ok      = f$info %in% c(1, 2, 3),   # terminated on ftol/ptol
    info    = f$info,
    message = f$message,
    niter   = f$niter,
    ssr     = f$deviance,
    par     = f$par,
    theta   = untransform(f$par),
    fit     = f
  )
  if (i %% 25 == 0 || i == 1) {
    cat(sprintf("  [%3d/%d] SSR=%.4f info=%d (%.0f s elapsed)\n",
                i, nrow(grid), f$deviance, f$info,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}
cat(sprintf("Grid search elapsed: %.1f s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

gv <- function(fun, type) vapply(runs, fun, type)
grid_summary <- grid %>%
  mutate(
    start_CL = CL, start_V1 = V1, start_Q = Q, start_V2 = V2,
    start_KA = KA, start_FSC = FSC,
    converged = gv(function(x) isTRUE(x$ok), logical(1)),
    info  = gv(function(x) if (is.null(x$info))  NA_integer_ else as.integer(x$info),  integer(1)),
    niter = gv(function(x) if (is.null(x$niter)) NA_integer_ else as.integer(x$niter), integer(1)),
    SSR   = gv(function(x) as.numeric(x$ssr), numeric(1)),
    est_CL  = gv(function(x) if (is.null(x$theta)) NA_real_ else x$theta[["CL"]],  numeric(1)),
    est_V1  = gv(function(x) if (is.null(x$theta)) NA_real_ else x$theta[["V1"]],  numeric(1)),
    est_Q   = gv(function(x) if (is.null(x$theta)) NA_real_ else x$theta[["Q"]],   numeric(1)),
    est_V2  = gv(function(x) if (is.null(x$theta)) NA_real_ else x$theta[["V2"]],  numeric(1)),
    est_KA  = gv(function(x) if (is.null(x$theta)) NA_real_ else x$theta[["KA"]],  numeric(1)),
    est_FSC = gv(function(x) if (is.null(x$theta)) NA_real_ else x$theta[["FSC"]], numeric(1))
  ) %>%
  select(start_CL, start_V1, start_Q, start_V2, start_KA, start_FSC,
         converged, info, niter, SSR,
         est_CL, est_V1, est_Q, est_V2, est_KA, est_FSC)

write.csv(grid_summary, file.path(OUTDIR, "structural_2cpt_grid_search.csv"),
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

cat("\n--- BEST FIT ---\n"); print(theta)

met <- fit_metrics(fit$deviance, n_obs, npar = 7)

# Standard errors: LM covariance on the estimation (transformed) scale,
# rescaled from SSR/(n-p) to the profiled-ML sigma so that the SEs match
# the reported OFV, then delta-method back-transformed.
sm   <- summary(fit)
se_t <- sm$coefficients[, "Std. Error"]
names(se_t) <- rownames(sm$coefficients)
p_est <- length(fit$par)
se_t  <- se_t * sqrt((n_obs - p_est) / n_obs)

# Parameter correlation matrix + condition number (identifiability
# diagnostic for the review stage). Condition number = ratio of the
# largest to smallest eigenvalue of the correlation matrix; > ~1000 is
# the conventional flag for over-parameterisation.
V_t <- try(vcov(fit), silent = TRUE)
if (!inherits(V_t, "try-error")) {
  V_t <- V_t * ((n_obs - p_est) / n_obs)
  cor_t <- cov2cor(V_t)
  dimnames(cor_t) <- list(PNAMES, PNAMES)
  eig <- eigen(cor_t, symmetric = TRUE, only.values = TRUE)$values
  cond_num <- max(eig) / min(eig)
  max_offdiag_cor <- max(abs(cor_t[upper.tri(cor_t)]))
} else {
  cor_t <- NULL; cond_num <- NA_real_; max_offdiag_cor <- NA_real_
}

est_t <- fit$par
se_nat <- c(
  CL  = theta[["CL"]]  * se_t[["lCL"]],
  V1  = theta[["V1"]]  * se_t[["lV1"]],
  Q   = theta[["Q"]]   * se_t[["lQ"]],
  V2  = theta[["V2"]]  * se_t[["lV2"]],
  KA  = theta[["KA"]]  * se_t[["lKA"]],
  FSC = theta[["FSC"]] * (1 - theta[["FSC"]]) * se_t[["tFSC"]]
)
ci_lo <- c(CL  = exp(est_t[["lCL"]] - 1.96 * se_t[["lCL"]]),
           V1  = exp(est_t[["lV1"]] - 1.96 * se_t[["lV1"]]),
           Q   = exp(est_t[["lQ"]]  - 1.96 * se_t[["lQ"]]),
           V2  = exp(est_t[["lV2"]] - 1.96 * se_t[["lV2"]]),
           KA  = exp(est_t[["lKA"]] - 1.96 * se_t[["lKA"]]),
           FSC = plogis(est_t[["tFSC"]] - 1.96 * se_t[["tFSC"]]))
ci_hi <- c(CL  = exp(est_t[["lCL"]] + 1.96 * se_t[["lCL"]]),
           V1  = exp(est_t[["lV1"]] + 1.96 * se_t[["lV1"]]),
           Q   = exp(est_t[["lQ"]]  + 1.96 * se_t[["lQ"]]),
           V2  = exp(est_t[["lV2"]] + 1.96 * se_t[["lV2"]]),
           KA  = exp(est_t[["lKA"]] + 1.96 * se_t[["lKA"]]),
           FSC = plogis(est_t[["tFSC"]] + 1.96 * se_t[["tFSC"]]))

# Secondary parameters: hybrid rate constants and phase half-lives.
k10 <- theta[["CL"]] / theta[["V1"]]
k12 <- theta[["Q"]]  / theta[["V1"]]
k21 <- theta[["Q"]]  / theta[["V2"]]
b   <- k10 + k12 + k21
disc  <- sqrt(max(b^2 - 4 * k10 * k21, 0))
alpha <- (b + disc) / 2
beta  <- (b - disc) / 2
t_half_alpha <- log(2) / alpha
t_half_beta  <- log(2) / beta
t_half_abs   <- log(2) / theta[["KA"]]
Vss <- theta[["V1"]] + theta[["V2"]]

# ---------------------------------------------------------------------
# 7. Predictions + diagnostics
# ---------------------------------------------------------------------
ipred <- predict_conc(fit$par)
pred_df <- obs %>%
  transmute(ID, USUBJID, STUDYID, PLANNED_ROUTE, DOSE_MG, REGIMEN,
            TIME_DAY = TIME, TIME_HR = TIME * 24, DV,
            IPRED  = ipred,
            RES    = DV - ipred,
            LOGRES = log(DV) - log(ipred)) %>%
  mutate(WRES = LOGRES / met$sigma)
write.csv(pred_df, file.path(OUTDIR, "structural_2cpt_predictions.csv"),
          row.names = FALSE)

# Same binned residual diagnostic as the 1-cpt fit, so the two are
# directly comparable in structural_comparison.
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
write.csv(bias_tab, file.path(OUTDIR, "structural_2cpt_residual_bias.csv"),
          row.names = FALSE)
cat("\n--- Mean log-residual by route and time bin ---\n")
print(as.data.frame(bias_tab))
cat("\n--- Mean log-residual by study ---\n")
print(as.data.frame(study_bias))

basins <- grid_summary %>%
  filter(is.finite(SSR)) %>%
  mutate(basin = round(SSR, 2)) %>%
  count(basin, name = "n_starts") %>%
  arrange(basin)
cat("\n--- Distinct SSR basins reached across grid starts (top 10) ---\n")
print(head(as.data.frame(basins), 10))

if (!is.null(cor_t)) {
  cat("\n--- Parameter correlation matrix (estimation scale) ---\n")
  print(round(cor_t, 3))
  cat(sprintf("Condition number: %.1f | max |off-diagonal correlation|: %.3f\n",
              cond_num, max_offdiag_cor))
  write.csv(data.frame(parameter = PNAMES, cor_t, check.names = FALSE),
            file.path(OUTDIR, "structural_2cpt_correlation.csv"), row.names = FALSE)
}

png(file.path(OUTDIR, "structural_2cpt_gof.png"), width = 1100, height = 950, res = 110)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.5, 1))
rng <- range(c(pred_df$DV, pred_df$IPRED))
plot(pred_df$IPRED, pred_df$DV, log = "xy", xlim = rng, ylim = rng,
     xlab = "Population prediction (mg/L)", ylab = "Observed (mg/L)",
     main = "2-cpt: DV vs PRED", pch = 16, col = "#3b76af55")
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
# 8. Results table  (same column schema as the 1-compartment results)
# ---------------------------------------------------------------------
row_ <- function(parameter, estimate, se = NA_real_, ci_lower = NA_real_,
                 ci_upper = NA_real_, units = "") {
  data.frame(parameter = parameter, estimate = estimate, se = se,
             rse_pct = if (is.na(se)) NA_real_ else 100 * se / abs(estimate),
             ci_lower = ci_lower, ci_upper = ci_upper, units = units,
             stringsAsFactors = FALSE)
}

res <- rbind(
  row_("CL",   theta[["CL"]],  se_nat[["CL"]],  ci_lo[["CL"]],  ci_hi[["CL"]],  "L/day"),
  row_("V1",   theta[["V1"]],  se_nat[["V1"]],  ci_lo[["V1"]],  ci_hi[["V1"]],  "L"),
  row_("Q",    theta[["Q"]],   se_nat[["Q"]],   ci_lo[["Q"]],   ci_hi[["Q"]],   "L/day"),
  row_("V2",   theta[["V2"]],  se_nat[["V2"]],  ci_lo[["V2"]],  ci_hi[["V2"]],  "L"),
  row_("KA",   theta[["KA"]],  se_nat[["KA"]],  ci_lo[["KA"]],  ci_hi[["KA"]],  "1/day"),
  row_("F_SC", theta[["FSC"]], se_nat[["FSC"]], ci_lo[["FSC"]], ci_hi[["FSC"]], "fraction"),
  row_("Vss",               Vss,          units = "L"),
  row_("t_half_alpha",      t_half_alpha, units = "day"),
  row_("t_half_beta",       t_half_beta,  units = "day"),
  row_("t_half_absorption", t_half_abs,   units = "day"),
  row_("k10", k10, units = "1/day"),
  row_("k12", k12, units = "1/day"),
  row_("k21", k21, units = "1/day"),
  row_("sigma_log",   met$sigma,      units = "log-scale SD"),
  row_("OFV",         met$OFV,        units = "-2LL"),
  row_("OFV_NONMEM",  met$OFV_NONMEM, units = "-2LL (const dropped)"),
  row_("AIC",         met$AIC),
  row_("BIC",         met$BIC),
  row_("SSR",         met$SSR),
  row_("n_obs",       n_obs),
  row_("n_subjects",  n_sub),
  row_("n_parameters", met$npar),
  row_("converged",   1),
  row_("lm_info",     best$info),
  row_("lm_iterations", best$niter),
  row_("condition_number", cond_num),
  row_("max_abs_param_correlation", max_offdiag_cor),
  row_("n_starts", nrow(grid_summary)),
  row_("n_starts_terminated_on_conv_code", sum(grid_summary$converged)),
  row_("n_starts_at_global_optimum",
       sum(is.finite(grid_summary$SSR) &
             grid_summary$SSR < min(grid_summary$SSR, na.rm = TRUE) * 1.001)),
  row_("n_distinct_basins", nrow(basins)),
  # hour-based equivalents for downstream cross-checking
  row_("CL_per_hr", theta[["CL"]] / 24, se_nat[["CL"]] / 24,
       ci_lo[["CL"]] / 24, ci_hi[["CL"]] / 24, "L/hr"),
  row_("Q_per_hr",  theta[["Q"]]  / 24, se_nat[["Q"]]  / 24,
       ci_lo[["Q"]]  / 24, ci_hi[["Q"]]  / 24, "L/hr"),
  row_("KA_per_hr", theta[["KA"]] / 24, se_nat[["KA"]] / 24,
       ci_lo[["KA"]] / 24, ci_hi[["KA"]] / 24, "1/hr")
)
res <- cbind(model = "2-compartment (first-order SC absorption, IV bolus)",
             res, stringsAsFactors = FALSE)

write.csv(res, file.path(OUTDIR, "structural_2cpt_fit_results.csv"), row.names = FALSE)

saveRDS(list(
  model_code   = code,
  model_form   = "2-compartment, first-order absorption from SC depot, IV bolus into central",
  time_units   = "days (source TIME in hours, divided by 24)",
  conc_units   = "mg/L",
  data_file    = DATAF,
  n_obs        = n_obs,
  n_subjects   = n_sub,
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
  cor_matrix   = cor_t,
  condition_number = cond_num,
  metrics      = met,
  secondary    = c(Vss = Vss, t_half_alpha_day = t_half_alpha,
                   t_half_beta_day = t_half_beta, t_half_abs_day = t_half_abs,
                   k10 = k10, k12 = k12, k21 = k21,
                   alpha = alpha, beta = beta),
  predictions  = pred_df,
  residual_bias = bias_tab,
  study_bias   = study_bias,
  basins       = basins,
  results      = res,
  session      = sessionInfo()
), file.path(OUTDIR, "structural_2cpt_fit.rds"))

cat("\n=== SUMMARY ===\n")
cat(sprintf("CL   = %.4f L/day  (RSE %5.1f%%)\n", theta[["CL"]],  100*se_nat[["CL"]]/theta[["CL"]]))
cat(sprintf("V1   = %.4f L      (RSE %5.1f%%)\n", theta[["V1"]],  100*se_nat[["V1"]]/theta[["V1"]]))
cat(sprintf("Q    = %.4f L/day  (RSE %5.1f%%)\n", theta[["Q"]],   100*se_nat[["Q"]]/theta[["Q"]]))
cat(sprintf("V2   = %.4f L      (RSE %5.1f%%)\n", theta[["V2"]],  100*se_nat[["V2"]]/theta[["V2"]]))
cat(sprintf("KA   = %.4f /day   (RSE %5.1f%%)\n", theta[["KA"]],  100*se_nat[["KA"]]/theta[["KA"]]))
cat(sprintf("F_SC = %.4f        (RSE %5.1f%%)\n", theta[["FSC"]], 100*se_nat[["FSC"]]/theta[["FSC"]]))
cat(sprintf("Vss = %.3f L | t1/2 alpha = %.3f d | t1/2 beta = %.2f d\n",
            Vss, t_half_alpha, t_half_beta))
cat(sprintf("sigma(log) = %.4f\n", met$sigma))
cat(sprintf("OFV = %.3f | OFV_NONMEM = %.3f | AIC = %.3f | BIC = %.3f\n",
            met$OFV, met$OFV_NONMEM, met$AIC, met$BIC))
cat(sprintf("Condition number = %.1f\n", cond_num))
cat(sprintf("Starts terminating on a convergence code: %d/%d ; at the GLOBAL optimum: %d ; distinct basins: %d\n",
            sum(grid_summary$converged), nrow(grid_summary),
            sum(is.finite(grid_summary$SSR) &
                  grid_summary$SSR < min(grid_summary$SSR, na.rm = TRUE) * 1.001),
            nrow(basins)))
cat("Done.\n")
