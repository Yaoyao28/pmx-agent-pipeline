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
#
# Derived from examples/modeling/fit_2cpt.R with one deliberate change,
# the caveat that examples/modeling/index.txt itself records: grid-search
# basins are clustered by RELATIVE SSR tolerance, not by rounding SSR to
# 2 dp. Rounding splits the flat ridge at the optimum into spurious
# "distinct optima". The same rule and tolerance (1e-3) are used for
# n_starts_at_global_optimum, and match what the 1-compartment fit used,
# so basin counts are comparable across the two models.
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
SOLOC  <- file.path(OUTDIR, "mrgsolve_build")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

BASIN_TOL <- 1e-3   # relative SSR tolerance for basin clustering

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
n_blq <- sum(dat$EVID == 0 & dat$MDV == 1)

cat(sprintf("Observations for fitting: %d (subjects: %d)\n", n_obs, n_sub))
cat(sprintf("BLQ records excluded (M1): %d\n", n_blq))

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

mod <- mcode_cache("pk2cpt", code, soloc = SOLOC)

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

predict_conc <- function(p, model = mod) {
  th <- untransform(p)
  out <- model %>%
    param(CL = th[["CL"]], V1 = th[["V1"]], Q = th[["Q"]],
          V2 = th[["V2"]], KA = th[["KA"]], FSC = th[["FSC"]]) %>%
    mrgsim_d(data = sim_data, obsonly = TRUE, carry_out = "OBSID",
             atol = 1e-8, rtol = 1e-8) %>%
    as.data.frame()
  out$IPRED[match(obs$OBSID, out$OBSID)]
}

resid_fun <- function(p, model = mod) {
  ip <- try(predict_conc(p, model), silent = TRUE)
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
#    Q/V2 add a well-known flat-ridge / label-switching (V1 <-> V2)
#    failure mode, and physiologically implausible high-Vss solutions
#    are reachable from naive starting values.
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

start_of <- function(i) {
  c(lCL  = log(grid$CL[i]),
    lV1  = log(grid$V1[i]),
    lQ   = log(grid$Q[i]),
    lV2  = log(grid$V2[i]),
    lKA  = log(grid$KA[i]),
    tFSC = qlogis(grid$FSC[i]))
}

# One grid start. Returns only what the summary table needs plus the
# transformed parameter vector -- the winning start is re-fitted in the
# master process below, so worker fit objects are not relied upon.
run_start <- function(i, model = mod) {
  f <- try(nls.lm(par = start_of(i), fn = resid_fun, model = model,
                  control = ctrl), silent = TRUE)
  if (inherits(f, "try-error")) {
    return(list(ok = FALSE, info = NA_integer_, niter = NA_integer_,
                ssr = NA_real_, par = NULL, theta = NULL,
                msg = as.character(f)))
  }
  list(ok    = f$info %in% c(1, 2, 3),   # terminated on ftol/ptol
       info  = as.integer(f$info),
       niter = as.integer(f$niter),
       ssr   = f$deviance,
       par   = f$par,
       theta = untransform(f$par),
       msg   = f$message)
}

# Parallel walk over the grid where possible. Each start is an
# independent, deterministic nls.lm call with no RNG in the objective,
# so this is a WALL-CLOCK change only and does not affect any estimate.
# Workers reuse the shared object the master already compiled into
# SOLOC, so there is no compile race. Falls back to a serial walk if the
# cluster cannot be created or a smoke test fails.
n_workers <- max(1L, min(6L, parallel::detectCores() - 2L))
cl <- NULL
if (n_workers > 1L) {
  cl <- try(parallel::makePSOCKcluster(n_workers), silent = TRUE)
  if (inherits(cl, "try-error")) cl <- NULL
}

t0 <- Sys.time()
if (!is.null(cl)) {
  ok_setup <- try({
    parallel::clusterExport(
      cl,
      varlist = c("sim_data", "obs", "logDV", "n_obs", "grid", "ctrl",
                  "SOLOC", "code", "untransform", "predict_conc",
                  "resid_fun", "start_of", "run_start"),
      envir = environment()
    )
    parallel::clusterEvalQ(cl, {
      suppressMessages({ library(mrgsolve); library(minpack.lm); library(dplyr) })
      mod <- mrgsolve::mcode_cache("pk2cpt", code, soloc = SOLOC)
      invisible(TRUE)
    })
    # smoke test: worker must reproduce the master's residual sum
    probe <- c(lCL = log(0.25), lV1 = log(3.5), lQ = log(0.4),
               lV2 = log(2.8), lKA = log(0.3), tFSC = qlogis(0.7))
    master_ssr <- sum(resid_fun(probe)^2)
    worker_ssr <- unlist(parallel::clusterCall(cl, function(p) sum(resid_fun(p)^2), probe))
    stopifnot(all(abs(worker_ssr - master_ssr) < 1e-8 * max(1, master_ssr)))
    TRUE
  }, silent = TRUE)
  if (inherits(ok_setup, "try-error")) {
    cat("Parallel setup failed; falling back to serial grid.\n")
    cat(as.character(ok_setup), "\n")
    try(parallel::stopCluster(cl), silent = TRUE)
    cl <- NULL
  } else {
    cat(sprintf("Parallel grid over %d workers (smoke test passed).\n", n_workers))
  }
}

if (!is.null(cl)) {
  runs <- parallel::parLapplyLB(cl, seq_len(nrow(grid)), run_start)
  parallel::stopCluster(cl)
  grid_mode <- sprintf("parallel (%d PSOCK workers)", n_workers)
} else {
  runs <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    runs[[i]] <- run_start(i)
    if (i %% 50 == 0 || i == 1) {
      cat(sprintf("  [%3d/%d] SSR=%.4f info=%s (%.0f s elapsed)\n",
                  i, nrow(grid), runs[[i]]$ssr, runs[[i]]$info,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
  grid_mode <- "serial"
}
grid_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("Grid search elapsed: %.1f s (%s)\n", grid_secs, grid_mode))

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
  mutate(est_Vss = est_V1 + est_V2) %>%
  select(start_CL, start_V1, start_Q, start_V2, start_KA, start_FSC,
         converged, info, niter, SSR,
         est_CL, est_V1, est_Q, est_V2, est_KA, est_FSC, est_Vss)

write.csv(grid_summary, file.path(OUTDIR, "structural_2cpt_grid_search.csv"),
          row.names = FALSE)

# ---------------------------------------------------------------------
# 6. Best fit -- re-run in the master process from the winning start so
#    that the reported fit object, SEs and covariance are computed here,
#    not imported from a worker.
# ---------------------------------------------------------------------
ok_idx <- which(grid_summary$converged & is.finite(grid_summary$SSR))
if (!length(ok_idx)) stop("No converged fits across the initial-value grid.")
best_i <- ok_idx[which.min(grid_summary$SSR[ok_idx])]

fit <- nls.lm(par = start_of(best_i), fn = resid_fun, control = ctrl)
stopifnot(abs(fit$deviance - grid_summary$SSR[best_i]) <
            1e-8 * max(1, grid_summary$SSR[best_i]))
theta <- untransform(fit$par)

cat("\n--- BEST FIT (re-run in master from grid start ", best_i, ") ---\n", sep = "")
print(theta)
cat(sprintf("info=%d  iterations=%d  SSR=%.6f\n", fit$info, fit$niter, fit$deviance))
cat(sprintf("message: %s\n", fit$message))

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
  wc <- which(abs(cor_t) == max_offdiag_cor & upper.tri(cor_t), arr.ind = TRUE)[1, ]
  max_cor_pair <- paste(PNAMES[wc[["row"]]], PNAMES[wc[["col"]]], sep = "-")
} else {
  cor_t <- NULL; cond_num <- NA_real_; max_offdiag_cor <- NA_real_
  max_cor_pair <- NA_character_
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
stopifnot(all(is.finite(ipred)), all(ipred > 0))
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

# --- Basin clustering by RELATIVE SSR tolerance -----------------------
# Greedy: walk the converged SSRs in ascending order and open a new
# basin whenever SSR exceeds the current basin's representative by more
# than BASIN_TOL in relative terms. Rounding SSR (as the reference
# script does) fragments the flat ridge into spurious optima.
gs_ok <- grid_summary %>% filter(converged, is.finite(SSR)) %>% arrange(SSR)
basin_id <- integer(nrow(gs_ok))
if (nrow(gs_ok)) {
  rep_ssr <- gs_ok$SSR[1]; k <- 1L
  for (j in seq_len(nrow(gs_ok))) {
    if (gs_ok$SSR[j] > rep_ssr * (1 + BASIN_TOL)) {
      k <- k + 1L; rep_ssr <- gs_ok$SSR[j]
    }
    basin_id[j] <- k
  }
}
gs_ok$basin <- basin_id
basins <- gs_ok %>%
  group_by(basin) %>%
  summarise(n_starts = n(),
            SSR_min = min(SSR), SSR_max = max(SSR),
            CL = median(est_CL), V1 = median(est_V1), Q = median(est_Q),
            V2 = median(est_V2), KA = median(est_KA), FSC = median(est_FSC),
            Vss = median(est_Vss), .groups = "drop") %>%
  arrange(SSR_min)
write.csv(basins, file.path(OUTDIR, "structural_2cpt_basins.csv"), row.names = FALSE)

ssr_min <- min(gs_ok$SSR)
n_at_global <- sum(gs_ok$SSR <= ssr_min * (1 + BASIN_TOL))
n_within_1pct <- sum(gs_ok$SSR <= ssr_min * 1.01)
n_singleton_basins <- sum(basins$n_starts == 1)
n_vss_gt10 <- sum(gs_ok$est_Vss > 10, na.rm = TRUE)

cat(sprintf("\n--- Basins (relative tol %.0e): %d basins, %d singletons ---\n",
            BASIN_TOL, nrow(basins), n_singleton_basins))
print(head(as.data.frame(basins), 10))
cat(sprintf("Starts within %.1f%% of global SSR: %d ; within 1%%: %d\n",
            100 * BASIN_TOL, n_at_global, n_within_1pct))
cat(sprintf("Converged starts landing at Vss > 10 L (implausible): %d\n", n_vss_gt10))
if (n_vss_gt10 > 0) {
  cat("  example implausible solutions:\n")
  print(head(as.data.frame(gs_ok %>% filter(est_Vss > 10) %>%
      select(SSR, est_CL, est_V1, est_Q, est_V2, est_KA, est_FSC, est_Vss) %>%
      arrange(SSR)), 5))
}

if (!is.null(cor_t)) {
  cat("\n--- Parameter correlation matrix (estimation scale) ---\n")
  print(round(cor_t, 3))
  cat(sprintf("Condition number: %.1f | max |off-diagonal correlation|: %.3f (%s)\n",
              cond_num, max_offdiag_cor, max_cor_pair))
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
  row_("alpha", alpha, units = "1/day"),
  row_("beta",  beta,  units = "1/day"),
  row_("sigma_log",   met$sigma,      units = "log-scale SD"),
  row_("OFV",         met$OFV,        units = "-2LL"),
  row_("OFV_NONMEM",  met$OFV_NONMEM, units = "-2LL (const dropped)"),
  row_("AIC",         met$AIC),
  row_("BIC",         met$BIC),
  row_("SSR",         met$SSR),
  row_("n_obs",       n_obs),
  row_("n_subjects",  n_sub),
  row_("n_blq_excluded", n_blq),
  row_("n_parameters", met$npar),
  row_("converged",   1),
  row_("lm_info",     fit$info),
  row_("lm_iterations", fit$niter),
  row_("condition_number", cond_num),
  row_("max_abs_param_correlation", max_offdiag_cor),
  row_("n_starts", nrow(grid_summary)),
  row_("n_starts_terminated_on_conv_code", sum(grid_summary$converged)),
  row_("n_starts_at_global_optimum", n_at_global),
  row_("n_starts_within_1pct_of_global", n_within_1pct),
  row_("n_distinct_basins", nrow(basins)),
  row_("n_singleton_basins", n_singleton_basins),
  row_("n_starts_Vss_gt_10L", n_vss_gt10),
  row_("basin_rel_tolerance", BASIN_TOL),
  row_("grid_search_seconds", grid_secs, units = paste0("wall clock, ", grid_mode,
                                                        " -- run log, NOT a model metric")),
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
  blq_excluded = n_blq,
  blq_method   = "M1 (BLQ records excluded; flagged MDV=1 upstream)",
  error_model  = "proportional (additive on log scale), naive-pooled",
  estimator    = "minpack.lm::nls.lm (Levenberg-Marquardt)",
  simulator    = "mrgsolve",
  grid         = grid,
  grid_summary = grid_summary,
  grid_mode    = grid_mode,
  grid_seconds = grid_secs,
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
  max_abs_param_correlation = max_offdiag_cor,
  max_cor_pair = max_cor_pair,
  metrics      = met,
  secondary    = c(Vss = Vss, t_half_alpha_day = t_half_alpha,
                   t_half_beta_day = t_half_beta, t_half_abs_day = t_half_abs,
                   k10 = k10, k12 = k12, k21 = k21,
                   alpha = alpha, beta = beta),
  predictions  = pred_df,
  residual_bias = bias_tab,
  study_bias   = study_bias,
  basins       = basins,
  basin_tol    = BASIN_TOL,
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
cat(sprintf("Vss = %.3f L | t1/2 alpha = %.3f d | t1/2 beta = %.2f d | t1/2 abs = %.2f d\n",
            Vss, t_half_alpha, t_half_beta, t_half_abs))
cat(sprintf("sigma(log) = %.4f\n", met$sigma))
cat(sprintf("OFV = %.3f | OFV_NONMEM = %.3f | AIC = %.3f | BIC = %.3f | SSR = %.3f\n",
            met$OFV, met$OFV_NONMEM, met$AIC, met$BIC, met$SSR))
cat(sprintf("Condition number = %.1f | max |cor| = %.3f (%s)\n",
            cond_num, max_offdiag_cor, max_cor_pair))
cat(sprintf("Starts terminating on a convergence code: %d/%d ; at the GLOBAL optimum: %d ; basins: %d (%d singletons)\n",
            sum(grid_summary$converged), nrow(grid_summary),
            n_at_global, nrow(basins), n_singleton_basins))
cat("Done.\n")
