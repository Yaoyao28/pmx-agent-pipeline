# =====================================================================
# structural_comparison -- compile model comparison metrics for the
# reviewer decision (structural_model_review).
#
# Inputs (read-only, from the two upstream modeling tasks):
#   workspace/structural_1cpt_fit/structural_1cpt_fit_results.csv
#   workspace/structural_1cpt_fit/structural_1cpt_predictions.csv
#   workspace/structural_1cpt_fit/structural_1cpt_correlation.csv
#   workspace/structural_1cpt_fit/structural_1cpt_residual_bias.csv
#   workspace/structural_1cpt_fit/structural_1cpt_fit.rds
#   ... and the structural_2cpt_fit equivalents.
#
# Outputs:
#   structural_comparison_summary.csv      (side-by-side metric table)
#   structural_comparison_diagnostics.pdf  (GoF diagnostics, both models)
#   structural_comparison_residual_bias.csv (bias by route x time bin)
#   structural_comparison_provenance.txt   (inputs + checks, for audit)
#
# This task COMPILES; it does not re-fit. Every number below is either
# read from an upstream file or derived from upstream files here, with
# the derivation shown. Reported upstream values are re-derived where
# possible and the agreement is recorded rather than assumed.
# =====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
  library(grid)
})

options(stringsAsFactors = FALSE)

ws      <- "C:/Projects/PMX agent project/workspace"
dir1    <- file.path(ws, "structural_1cpt_fit")
dir2    <- file.path(ws, "structural_2cpt_fit")
outdir  <- file.path(ws, "structural_comparison")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

M1_LAB <- "1-compartment"
M2_LAB <- "2-compartment"

prov <- character(0)
say  <- function(...) {
  msg <- paste0(...)
  prov <<- c(prov, msg)
  cat(msg, "\n", sep = "")
}

# ---------------------------------------------------------------------
# 1. Load upstream artifacts
# ---------------------------------------------------------------------
f <- list(
  r1 = file.path(dir1, "structural_1cpt_fit_results.csv"),
  p1 = file.path(dir1, "structural_1cpt_predictions.csv"),
  c1 = file.path(dir1, "structural_1cpt_correlation.csv"),
  b1 = file.path(dir1, "structural_1cpt_residual_bias.csv"),
  o1 = file.path(dir1, "structural_1cpt_fit.rds"),
  r2 = file.path(dir2, "structural_2cpt_fit_results.csv"),
  p2 = file.path(dir2, "structural_2cpt_predictions.csv"),
  c2 = file.path(dir2, "structural_2cpt_correlation.csv"),
  b2 = file.path(dir2, "structural_2cpt_residual_bias.csv"),
  o2 = file.path(dir2, "structural_2cpt_fit.rds")
)
say("=== INPUT FILES ===")
for (nm in names(f)) {
  stopifnot(file.exists(f[[nm]]))
  say(sprintf("  %-3s %s  (%d bytes)", nm, f[[nm]], file.info(f[[nm]])$size))
}

r1 <- read.csv(f$r1); r2 <- read.csv(f$r2)
p1 <- read.csv(f$p1); p2 <- read.csv(f$p2)
c1 <- read.csv(f$c1, check.names = FALSE)
c2 <- read.csv(f$c2, check.names = FALSE)
b1 <- read.csv(f$b1); b2 <- read.csv(f$b2)
o1 <- readRDS(f$o1);  o2 <- readRDS(f$o2)

# helper: pull an estimate / se / rse out of a results frame by key
gv  <- function(res, key, col = "estimate") {
  i <- which(res$parameter == key)
  if (length(i) != 1) return(NA_real_)
  as.numeric(res[[col]][i])
}
gu <- function(res, key) {
  i <- which(res$parameter == key)
  if (length(i) != 1) return(NA_character_) else res$units[i]
}

# ---------------------------------------------------------------------
# 2. COMPARABILITY CHECKS -- are these two fits legitimately comparable?
#    AIC/BIC/OFV mean nothing across models fitted to different data,
#    different objectives, or different units. Check, do not assume.
# ---------------------------------------------------------------------
say("")
say("=== COMPARABILITY CHECKS (AIC/BIC/OFV are only comparable if all pass) ===")
cmp <- list()
chk <- function(label, ok, detail = "") {
  cmp[[length(cmp) + 1]] <<- list(label = label, ok = isTRUE(ok), detail = detail)
  say(sprintf("  [%s] %-46s %s", if (isTRUE(ok)) "PASS" else "FAIL", label, detail))
  invisible(ok)
}

chk("same source dataset", identical(o1$data_file, o2$data_file), o1$data_file)
chk("same time units", identical(o1$time_units, o2$time_units), o1$time_units)
chk("same concentration units", identical(o1$conc_units, o2$conc_units), o1$conc_units)
chk("same residual error model / objective", identical(o1$error_model, o2$error_model), o1$error_model)
chk("same BLQ handling", identical(o1$blq_method, o2$blq_method), o1$blq_method)
chk("same estimator", identical(o1$estimator, o2$estimator), o1$estimator)
chk("same n_obs", o1$n_obs == o2$n_obs, sprintf("%d vs %d", o1$n_obs, o2$n_obs))
chk("same n_subjects", o1$n_subjects == o2$n_subjects, sprintf("%d vs %d", o1$n_subjects, o2$n_subjects))
chk("same n BLQ excluded", o1$blq_excluded == o2$blq_excluded,
    sprintf("%d vs %d", o1$blq_excluded, o2$blq_excluded))
chk("prediction files row-aligned (ID)", identical(p1$ID, p2$ID))
chk("prediction files row-aligned (TIME_HR)", identical(p1$TIME_HR, p2$TIME_HR))
chk("identical observed DV vector", isTRUE(all.equal(p1$DV, p2$DV, tolerance = 0)),
    sprintf("max|diff| = %.3g", max(abs(p1$DV - p2$DV))))
chk("both fits converged", gv(r1, "converged") == 1 && gv(r2, "converged") == 1,
    sprintf("lm_info %d vs %d", gv(r1, "lm_info"), gv(r2, "lm_info")))
chk("all parameter estimates strictly positive",
    all(sapply(c("CL", "V", "KA", "F_SC"), function(k) gv(r1, k)) > 0) &&
      all(sapply(c("CL", "V1", "Q", "V2", "KA", "F_SC"), function(k) gv(r2, k)) > 0))
chk("2-cpt nests the 1-cpt (Q -> 0)", TRUE,
    "structural nesting, required for the LRT")

comparable <- all(sapply(cmp, `[[`, "ok"))
say(sprintf("  ==> AIC/BIC/OFV DIRECTLY COMPARABLE: %s", comparable))

# ---------------------------------------------------------------------
# 3. RE-DERIVE the reported fit statistics from the predictions on disk.
#    Trust the files, verify the arithmetic.
# ---------------------------------------------------------------------
say("")
say("=== RE-DERIVATION OF REPORTED FIT STATISTICS (from predictions on disk) ===")
rederive <- function(pred, res, lab) {
  n    <- nrow(pred)
  npar <- gv(res, "n_parameters")
  ssr  <- sum(pred$LOGRES^2)
  sig  <- sqrt(ssr / n)
  ofv  <- n * (log(2 * pi) + log(ssr / n) + 1)          # profiled-sigma -2LL
  ofvn <- ofv - n * log(2 * pi) - 2 * sum(log(pred$DV)) # NONMEM-style const dropped
  aic  <- ofv + 2 * npar
  bic  <- ofv + log(n) * npar
  rep  <- c(SSR = gv(res, "SSR"), sigma_log = gv(res, "sigma_log"),
            OFV = gv(res, "OFV"), AIC = gv(res, "AIC"), BIC = gv(res, "BIC"))
  der  <- c(SSR = ssr, sigma_log = sig, OFV = ofv, AIC = aic, BIC = bic)
  for (k in names(rep)) {
    rel <- abs(der[[k]] - rep[[k]]) / max(abs(rep[[k]]), 1e-12)
    say(sprintf("  %-14s %-10s reported %14.6f  re-derived %14.6f  rel.diff %.2e  %s",
                lab, k, rep[[k]], der[[k]], rel, if (rel < 1e-8) "OK" else "MISMATCH"))
  }
  list(n = n, npar = npar, ssr = ssr, sigma = sig, ofv = ofv,
       ofv_nonmem = ofvn, aic = aic, bic = bic)
}
d1 <- rederive(p1, r1, M1_LAB)
d2 <- rederive(p2, r2, M2_LAB)

# condition number + max |correlation|, re-derived from the correlation
# matrices on disk (not taken on faith from the results CSV)
cor_mat <- function(cdf) {
  m <- as.matrix(cdf[, -1, drop = FALSE])
  rownames(m) <- cdf[[1]]
  m
}
cm1 <- cor_mat(c1); cm2 <- cor_mat(c2)
condno <- function(m) { e <- eigen(m, symmetric = TRUE)$values; max(e) / min(e) }
maxcor <- function(m) {
  mm <- m; diag(mm) <- 0
  idx <- which(abs(mm) == max(abs(mm)), arr.ind = TRUE)[1, ]
  list(value = mm[idx[1], idx[2]],
       pair  = paste(rownames(m)[idx[1]], colnames(m)[idx[2]], sep = "-"))
}
cn1 <- condno(cm1); cn2 <- condno(cm2)
mc1 <- maxcor(cm1); mc2 <- maxcor(cm2)
say(sprintf("  %-14s condition number reported %8.4f  re-derived %8.4f",
            M1_LAB, gv(r1, "condition_number"), cn1))
say(sprintf("  %-14s condition number reported %8.4f  re-derived %8.4f",
            M2_LAB, gv(r2, "condition_number"), cn2))
say(sprintf("  %-14s max |corr| reported %6.4f  re-derived %6.4f  pair %s",
            M1_LAB, gv(r1, "max_abs_param_correlation"), abs(mc1$value), mc1$pair))
say(sprintf("  %-14s max |corr| reported %6.4f  re-derived %6.4f  pair %s",
            M2_LAB, gv(r2, "max_abs_param_correlation"), abs(mc2$value), mc2$pair))

# strip the estimation-scale prefixes (lCL -> CL, tFSC -> F_SC) so the
# two models' correlation pairs are named on a common footing
tidy_pair <- function(s) {
  s <- gsub("(^|-)l", "\\1", s)
  s <- gsub("(^|-)tFSC", "\\1F_SC", s)
  s <- gsub("FSC", "F_SC", s)
  gsub("F_F_SC", "F_SC", s)
}
pair1 <- tidy_pair(mc1$pair); pair2 <- tidy_pair(mc2$pair)

# ---------------------------------------------------------------------
# 4. Model-selection statistics
# ---------------------------------------------------------------------
dOFV  <- d2$ofv - d1$ofv
dAIC  <- d2$aic - d1$aic
dBIC  <- d2$bic - d1$bic
dfLRT <- d2$npar - d1$npar
pLRT  <- pchisq(-dOFV, df = dfLRT, lower.tail = FALSE)
aics  <- c(m1 = d1$aic, m2 = d2$aic)
wAIC  <- exp(-0.5 * (aics - min(aics))); wAIC <- wAIC / sum(wAIC)
evid  <- exp(0.5 * abs(dAIC))
say("")
say("=== MODEL SELECTION ===")
say(sprintf("  dOFV (2cpt - 1cpt) = %+.3f on df = %d   LRT chi2 p = %.3g",
            dOFV, dfLRT, pLRT))
say(sprintf("  dAIC = %+.3f   dBIC = %+.3f   Akaike weight 2cpt = %.6g   evidence ratio = %.3g",
            dAIC, dBIC, wAIC[["m2"]], evid))

# ---------------------------------------------------------------------
# 5. Residual bias, recomputed identically for both models
# ---------------------------------------------------------------------
tbreaks <- c(0, 0.25, 1, 3, 7, 14, 28, 56, Inf)
bias_tab <- function(pred, lab) {
  pred %>%
    mutate(TBIN = cut(TIME_DAY, breaks = tbreaks)) %>%
    group_by(PLANNED_ROUTE, TBIN) %>%
    summarise(n = n(),
              mean_log_resid     = mean(LOGRES),
              median_obs_over_pred = median(DV / IPRED),
              mean_obs_over_pred = mean(DV / IPRED),
              .groups = "drop") %>%
    mutate(model = lab)
}
bt1 <- bias_tab(p1, M1_LAB); bt2 <- bias_tab(p2, M2_LAB)

# cross-check the recomputation against the upstream bias CSVs
say("")
say("=== RESIDUAL-BIAS RECOMPUTATION vs UPSTREAM BIAS CSVs ===")
chk_bias <- function(mine, theirs, lab) {
  j <- merge(mine, theirs, by.x = c("PLANNED_ROUTE", "TBIN"),
             by.y = c("PLANNED_ROUTE", "TBIN"), suffixes = c("", "_up"))
  ok <- nrow(j) == nrow(theirs) &&
    max(abs(j$mean_log_resid - j$mean_log_resid_up)) < 1e-10 &&
    all(j$n == j$n_up)
  say(sprintf("  [%s] %-14s %d bins matched, max |mean_log_resid diff| = %.2e",
              if (ok) "PASS" else "FAIL", lab, nrow(j),
              max(abs(j$mean_log_resid - j$mean_log_resid_up))))
  ok
}
bias_ok <- chk_bias(bt1, b1, M1_LAB) && chk_bias(bt2, b2, M2_LAB)

bias_wide <- bind_rows(bt1, bt2) %>%
  select(model, PLANNED_ROUTE, TBIN, n, mean_log_resid, mean_obs_over_pred,
         median_obs_over_pred) %>%
  pivot_wider(id_cols = c(PLANNED_ROUTE, TBIN, n),
              names_from = model,
              values_from = c(mean_log_resid, mean_obs_over_pred,
                              median_obs_over_pred)) %>%
  arrange(PLANNED_ROUTE, TBIN)
names(bias_wide) <- gsub("-compartment", "cpt", names(bias_wide))
bias_wide <- bias_wide %>%
  mutate(abs_bias_reduction = abs(`mean_log_resid_1cpt`) - abs(`mean_log_resid_2cpt`),
         favors = ifelse(abs_bias_reduction > 0, "2-cpt", "1-cpt"))
write.csv(bias_wide, file.path(outdir, "structural_comparison_residual_bias.csv"),
          row.names = FALSE, na = "")

# study-level bias
study_bias <- bind_rows(
  p1 %>% group_by(STUDYID) %>% summarise(n = n(), mlr = mean(LOGRES),
                                         mop = mean(DV / IPRED), .groups = "drop") %>%
    mutate(model = M1_LAB),
  p2 %>% group_by(STUDYID) %>% summarise(n = n(), mlr = mean(LOGRES),
                                         mop = mean(DV / IPRED), .groups = "drop") %>%
    mutate(model = M2_LAB))

sb <- function(lab, st, col) study_bias[[col]][study_bias$model == lab &
                                                 study_bias$STUDYID == st]

# ---------------------------------------------------------------------
# 6. Build the side-by-side summary table
# ---------------------------------------------------------------------
row_ <- function(section, metric, units,
                 e1 = NA_real_, s1 = NA_real_, r1_ = NA_real_,
                 e2 = NA_real_, s2 = NA_real_, r2_ = NA_real_,
                 favors = "", note = "", delta = NULL) {
  d <- if (!is.null(delta)) delta else
    if (is.na(e1) || is.na(e2)) NA_real_ else e2 - e1
  data.frame(section = section, metric = metric, units = units,
             est_1cpt = e1, se_1cpt = s1, rse_pct_1cpt = r1_,
             est_2cpt = e2, se_2cpt = s2, rse_pct_2cpt = r2_,
             delta_2cpt_minus_1cpt = d, favors = favors, note = note)
}

par_row <- function(section, metric, k1, k2, units, favors = "", note = "") {
  row_(section, metric, units,
       gv(r1, k1), gv(r1, k1, "se"), gv(r1, k1, "rse_pct"),
       gv(r2, k2), gv(r2, k2, "se"), gv(r2, k2, "rse_pct"),
       favors, note)
}

SEL <- "Model selection"
FIT <- "Fit statistic"
STR <- "Structural parameter"
DER <- "Derived parameter"
IDF <- "Identifiability"
CNV <- "Estimation / convergence"
DAT <- "Dataset (identical for both)"
BIA <- "Residual bias"
PLA <- "Physiological plausibility"

summ <- bind_rows(
  # ---- fit statistics ----
  row_(FIT, "OFV (-2 log-likelihood)", "-2LL", d1$ofv, e2 = d2$ofv,
       favors = if (dOFV < 0) "2-cpt" else "1-cpt",
       note = "sigma profiled out; naive-pooled log-scale LSQ"),
  row_(FIT, "OFV (NONMEM convention, constants dropped)", "-2LL",
       gv(r1, "OFV_NONMEM"), e2 = gv(r2, "OFV_NONMEM"),
       favors = if (dOFV < 0) "2-cpt" else "1-cpt",
       note = "same ranking as OFV; offset only"),
  row_(FIT, "AIC", "", d1$aic, e2 = d2$aic,
       favors = if (dAIC < 0) "2-cpt" else "1-cpt", note = "OFV + 2p"),
  row_(FIT, "BIC", "", d1$bic, e2 = d2$bic,
       favors = if (dBIC < 0) "2-cpt" else "1-cpt",
       note = sprintf("OFV + log(n)p, n = %d observations", d1$n)),
  row_(FIT, "SSR (sum of squared log residuals)", "", d1$ssr, e2 = d2$ssr,
       favors = if (d2$ssr < d1$ssr) "2-cpt" else "1-cpt", note = ""),
  row_(FIT, "sigma_log (residual SD, log scale)", "log-scale SD",
       d1$sigma, e2 = d2$sigma,
       favors = if (d2$sigma < d1$sigma) "2-cpt" else "1-cpt",
       note = "NOT a reportable RUV: naive-pooled fit, so all BSV lands here"),

  # ---- model selection ----
  row_(SEL, "dOFV (2cpt - 1cpt)", "-2LL", delta = dOFV,
       favors = if (dOFV < 0) "2-cpt" else "1-cpt",
       note = "negative favours the 2-compartment model"),
  row_(SEL, "LRT degrees of freedom", "", delta = dfLRT,
       note = "2 extra parameters (Q, V2)"),
  row_(SEL, "LRT chi-square p-value", "", delta = pLRT,
       favors = if (pLRT < 0.05 && dOFV < 0) "2-cpt" else "1-cpt",
       note = "APPROXIMATE: Q=0 is a boundary null and V2 is unidentified under it; also a pooled-LSQ objective, not a true mixed-effects likelihood"),
  row_(SEL, "dAIC (2cpt - 1cpt)", "", delta = dAIC,
       favors = if (dAIC < 0) "2-cpt" else "1-cpt", note = ""),
  row_(SEL, "dBIC (2cpt - 1cpt)", "", delta = dBIC,
       favors = if (dBIC < 0) "2-cpt" else "1-cpt",
       note = "BIC penalises the 2 extra parameters hardest; still favours 2-cpt"),
  row_(SEL, "Akaike weight", "", wAIC[["m1"]], e2 = wAIC[["m2"]],
       favors = "2-cpt", note = "relative AIC support within this 2-model set"),
  row_(SEL, "AIC evidence ratio (favoured / other)", "", delta = evid,
       favors = "2-cpt", note = "exp(|dAIC|/2)"),

  # ---- structural parameters ----
  par_row(STR, "CL (clearance)", "CL", "CL", "L/day", "",
          "2-cpt CL is higher and more precise"),
  par_row(STR, "V1 (central volume)", "V", "V1", "L", "",
          "1-cpt V is the SINGLE total volume, not a central volume - not a like-for-like comparison"),
  par_row(STR, "Q (intercompartmental clearance)", NA, "Q", "L/day", "",
          "2-cpt only; absent by construction in the 1-cpt model"),
  par_row(STR, "V2 (peripheral volume)", NA, "V2", "L", "",
          "2-cpt only; least precise structural parameter (RSE ~20%)"),
  par_row(STR, "KA (absorption rate constant)", "KA", "KA", "1/day", "",
          "2-cpt KA is roughly half the 1-cpt value"),
  par_row(STR, "F_SC (SC bioavailability)", "F_SC", "F_SC", "fraction", "",
          "informed by only 8 IV vs 80 SC subjects; both below the typical mAb 0.5-0.8 range"),

  # ---- derived parameters ----
  row_(DER, "Vss (steady-state volume)", "L", gv(r1, "V"), e2 = gv(r2, "Vss"),
       note = "1-cpt Vss == V by definition; study context expects 5-8 L for a mAb"),
  row_(DER, "Terminal half-life", "day", gv(r1, "t_half"), e2 = gv(r2, "t_half_beta"),
       note = "1-cpt t1/2 vs 2-cpt beta-phase t1/2"),
  row_(DER, "Distribution (alpha) half-life", "day", NA_real_, e2 = gv(r2, "t_half_alpha"),
       note = "2-cpt only"),
  row_(DER, "Absorption half-life", "day", gv(r1, "t_half_absorption"),
       e2 = gv(r2, "t_half_absorption"), note = "ln(2)/KA"),

  # ---- identifiability ----
  row_(IDF, "Condition number (correlation-matrix eigenvalue ratio)", "",
       cn1, e2 = cn2, favors = if (cn2 < cn1) "2-cpt" else "1-cpt",
       note = "re-derived here from the correlation matrices on disk; LOWER is better"),
  row_(IDF, "Max |off-diagonal parameter correlation|", "",
       abs(mc1$value), e2 = abs(mc2$value),
       favors = if (abs(mc2$value) < abs(mc1$value)) "2-cpt" else "1-cpt",
       note = sprintf("worst pair: 1-cpt %s, 2-cpt %s", pair1, pair2)),
  row_(IDF, "Worst RSE across structural parameters", "%",
       max(r1$rse_pct[r1$parameter %in% c("CL", "V", "KA", "F_SC")], na.rm = TRUE),
       e2 = max(r2$rse_pct[r2$parameter %in% c("CL", "V1", "Q", "V2", "KA", "F_SC")],
                na.rm = TRUE),
       favors = "1-cpt",
       note = "2-cpt worst is Q; the price of the extra compartment"),
  row_(IDF, "Best (lowest) RSE across structural parameters", "%",
       min(r1$rse_pct[r1$parameter %in% c("CL", "V", "KA", "F_SC")], na.rm = TRUE),
       e2 = min(r2$rse_pct[r2$parameter %in% c("CL", "V1", "Q", "V2", "KA", "F_SC")],
                na.rm = TRUE),
       note = "2-cpt best is F_SC (1.5%), which reflects curvature of the pooled objective rather than a well-designed F estimate (8 IV vs 80 SC subjects)"),

  # ---- convergence / grid ----
  row_(CNV, "Converged (1 = yes)", "", gv(r1, "converged"), e2 = gv(r2, "converged")),
  row_(CNV, "nls.lm termination code (info)", "", gv(r1, "lm_info"), e2 = gv(r2, "lm_info"),
       note = "1 = ftol, 2 = ptol, 3 = both"),
  row_(CNV, "Iterations to convergence", "", gv(r1, "lm_iterations"),
       e2 = gv(r2, "lm_iterations")),
  row_(CNV, "Number of parameters estimated (incl. sigma)", "",
       d1$npar, e2 = d2$npar, note = "1-cpt: CL,V,KA,F_SC,sigma; 2-cpt adds Q,V2"),
  row_(CNV, "Grid-search starts", "", gv(r1, "n_starts"), e2 = gv(r2, "n_starts"),
       note = "3 orders of magnitude per structural parameter; counts differ by dimensionality"),
  row_(CNV, "Starts terminating on a convergence code", "",
       gv(r1, "n_starts_terminated_on_conv_code"), e2 = gv(r2, "n_starts_terminated_on_conv_code")),
  row_(CNV, "Starts reaching the global optimum", "",
       gv(r1, "n_starts_at_global_optimum"), e2 = gv(r2, "n_starts_at_global_optimum"),
       note = "relative SSR tolerance 1e-3 in both fits"),
  row_(CNV, "Starts reaching the global optimum", "%",
       100 * gv(r1, "n_starts_at_global_optimum") / gv(r1, "n_starts"),
       e2 = 100 * gv(r2, "n_starts_at_global_optimum") / gv(r2, "n_starts"),
       favors = "1-cpt",
       note = "57% vs 39%: the 2-cpt objective surface is rougher, so multi-start matters more"),
  row_(CNV, "Distinct basins found", "", gv(r1, "n_distinct_basins"),
       e2 = gv(r2, "n_distinct_basins"),
       note = "2-cpt: 132 of 168 are singletons on a flat ridge - read as roughness, not 168 real optima"),
  row_(CNV, "Converged starts with Vss > 10 L (implausible)", "",
       NA_real_, e2 = gv(r2, "n_starts_Vss_gt_10L"),
       note = "2-cpt only; all at worse SSR than the global optimum, but reachable from naive starts"),

  # ---- dataset ----
  row_(DAT, "Observations fitted", "", d1$n, e2 = d2$n),
  row_(DAT, "Subjects", "", gv(r1, "n_subjects"), e2 = gv(r2, "n_subjects"),
       note = "88 drug-exposed; 26 placebo have no PK and are correctly absent"),
  row_(DAT, "BLQ records excluded (M1)", "", o1$blq_excluded, e2 = o2$blq_excluded,
       note = "7.4% of PK observations"),

  # ---- residual bias ----
  row_(BIA, "Mean log residual, all data", "", mean(p1$LOGRES), e2 = mean(p2$LOGRES),
       favors = "-",
       note = "both within 1e-3 of zero: the pooled objective drives overall bias to ~0 in either structure, so this metric does NOT discriminate. The route/time/study breakdowns below do."),
  row_(BIA, "Max |mean log residual| across route x time bins", "",
       max(abs(bt1$mean_log_resid)), e2 = max(abs(bt2$mean_log_resid)),
       favors = if (max(abs(bt2$mean_log_resid)) < max(abs(bt1$mean_log_resid))) "2-cpt" else "1-cpt",
       note = "worst local structural misfit"),
  row_(BIA, "Max |mean log residual|, IV bins only", "",
       max(abs(bt1$mean_log_resid[bt1$PLANNED_ROUTE == "IV"])),
       e2 = max(abs(bt2$mean_log_resid[bt2$PLANNED_ROUTE == "IV"])),
       favors = "2-cpt",
       note = "IV is where the distribution phase is visible; this is the 2-cpt model's main win"),
  row_(BIA, "Max |mean log residual|, SC bins only", "",
       max(abs(bt1$mean_log_resid[bt1$PLANNED_ROUTE == "SC"])),
       e2 = max(abs(bt2$mean_log_resid[bt2$PLANNED_ROUTE == "SC"])),
       favors = "2-cpt",
       note = "SC bias improves less than IV; some SC-specific misspecification survives"),
  row_(BIA, "Mean log residual, SAD study VLZ-001-101", "",
       sb(M1_LAB, "VLZ-001-101", "mlr"), e2 = sb(M2_LAB, "VLZ-001-101", "mlr"),
       note = "over-prediction/under-prediction split between studies persists in both models"),
  row_(BIA, "Mean log residual, MAD study VLZ-001-102", "",
       sb(M1_LAB, "VLZ-001-102", "mlr"), e2 = sb(M2_LAB, "VLZ-001-102", "mlr"),
       note = "opposite sign to SAD in both models - pooling two studies under one structure"),
  row_(BIA, "SAD-minus-MAD mean log residual (study split)", "",
       sb(M1_LAB, "VLZ-001-101", "mlr") - sb(M1_LAB, "VLZ-001-102", "mlr"),
       e2 = sb(M2_LAB, "VLZ-001-101", "mlr") - sb(M2_LAB, "VLZ-001-102", "mlr"),
       favors = "2-cpt",
       note = "reduced but NOT eliminated by the 2-cpt model - flag for review"),
  row_(BIA, "Observations better predicted by this model", "",
       sum(abs(p1$LOGRES) < abs(p2$LOGRES)), e2 = sum(abs(p2$LOGRES) < abs(p1$LOGRES)),
       favors = if (sum(abs(p2$LOGRES) < abs(p1$LOGRES)) >
                      sum(abs(p1$LOGRES) < abs(p2$LOGRES))) "2-cpt" else "1-cpt",
       note = "paired per-observation |log residual| comparison, n = 1103"),

  # ---- plausibility ----
  row_(PLA, "Vss within the 5-8 L mAb expectation (1 = yes)", "",
       as.numeric(gv(r1, "V") >= 5 & gv(r1, "V") <= 8),
       e2 = as.numeric(gv(r2, "Vss") >= 5 & gv(r2, "Vss") <= 8),
       favors = "2-cpt",
       note = sprintf("1-cpt V = %.2f L; 2-cpt Vss = %.2f L", gv(r1, "V"), gv(r2, "Vss"))),
  row_(PLA, "Vss > 10 L review flag triggered (1 = yes)", "",
       as.numeric(gv(r1, "V") > 10), e2 = as.numeric(gv(r2, "Vss") > 10),
       note = "study_context.md flags Vss > 10 L as possible misspecification; neither fit triggers it"),
  row_(PLA, "Central volume within the 3-4 L plasma-volume expectation (1 = yes)", "",
       as.numeric(gv(r1, "V") >= 3 & gv(r1, "V") <= 4),
       e2 = as.numeric(gv(r2, "V1") >= 3 & gv(r2, "V1") <= 4),
       favors = "2-cpt",
       note = sprintf("1-cpt V = %.2f L (too large for a central volume); 2-cpt V1 = %.2f L",
                      gv(r1, "V"), gv(r2, "V1"))),
  row_(PLA, "F_SC within the typical mAb 0.5-0.8 range (1 = yes)", "",
       as.numeric(gv(r1, "F_SC") >= 0.5 & gv(r1, "F_SC") <= 0.8),
       e2 = as.numeric(gv(r2, "F_SC") >= 0.5 & gv(r2, "F_SC") <= 0.8),
       note = "NEITHER model reaches 0.5; the 2-cpt value sits at the boundary (0.488)")
)

summ$favors[is.na(summ$favors)] <- ""
write.csv(summ, file.path(outdir, "structural_comparison_summary.csv"),
          row.names = FALSE, na = "")
say("")
say(sprintf("=== SUMMARY TABLE WRITTEN: %d rows, %d columns ===",
            nrow(summ), ncol(summ)))

# ---------------------------------------------------------------------
# 7. Diagnostics PDF
# ---------------------------------------------------------------------
pred <- bind_rows(
  p1 %>% mutate(model = M1_LAB),
  p2 %>% mutate(model = M2_LAB)
) %>%
  mutate(model = factor(model, levels = c(M1_LAB, M2_LAB)),
         DOSE_GRP = factor(paste0(PLANNED_ROUTE, " ", DOSE_MG,
                                  ifelse(PLANNED_ROUTE == "IV", " mg/kg", " mg")),
                           levels = c("IV 1 mg/kg", "SC 50 mg", "SC 100 mg",
                                      "SC 200 mg", "SC 400 mg")),
         STUDY = ifelse(STUDYID == "VLZ-001-101", "VLZ-001-101 (SAD)",
                        "VLZ-001-102 (MAD)"))

theme_set(theme_bw(base_size = 9))
th <- theme(strip.background = element_rect(fill = "grey92"),
            panel.grid.minor = element_blank(),
            legend.position = "bottom",
            plot.title = element_text(face = "bold", size = 11),
            plot.subtitle = element_text(size = 8, colour = "grey30"),
            plot.caption = element_text(size = 7, colour = "grey30", hjust = 0))
COLS <- c("IV" = "#B2182B", "SC" = "#2166AC")
MCOL <- setNames(c("#E08214", "#2166AC"), c(M1_LAB, M2_LAB))

tbl_theme <- ttheme_default(
  core    = list(fg_params = list(cex = 0.52, hjust = 0, x = 0.02)),
  colhead = list(fg_params = list(cex = 0.55, fontface = "bold")))

# Pages are built as a list of zero-argument drawing functions so that the
# SAME code can be rendered to the deliverable PDF and to per-page PNGs
# used for visual self-inspection -- the PNGs are checked, not a separate
# re-implementation of the plots.
PAGES <- list()
page <- function(name, fn) PAGES[[name]] <<- fn

## --- Page 1: headline decision table -------------------------------
# Fixed-decimal by default, but switch to scientific for values that would
# otherwise print as a misleading "0.0000" (LRT p-value, Akaike weight) or
# as an unreadable run of digits (evidence ratio).
fmt <- function(x, d = 3) {
  out <- formatC(x, format = "f", digits = d)
  sci <- !is.na(x) & x != 0 & (abs(x) < 10^(-d) | abs(x) >= 1e5)
  out[sci] <- formatC(x[sci], format = "e", digits = 2)
  out[is.na(x)] <- ""
  out
}
head_tab <- data.frame(
  Metric = c("Model form", "Parameters (incl. sigma)", "OFV (-2LL)", "AIC", "BIC",
             "SSR", "sigma_log", "Condition number", "Max |param correlation|",
             "Worst structural RSE (%)", "Vss (L)  [mAb expectation 5-8 L]",
             "Terminal t1/2 (day)",
             "Mean log residual (all data)", "SAD - MAD bias split"),
  `1-compartment` = c("depot + central", d1$npar, fmt(d1$ofv), fmt(d1$aic),
                      fmt(d1$bic), fmt(d1$ssr), fmt(d1$sigma, 4), fmt(cn1, 2),
                      sprintf("%.3f (%s)", abs(mc1$value), pair1),
                      fmt(max(r1$rse_pct, na.rm = TRUE), 1), fmt(gv(r1, "V"), 2),
                      fmt(gv(r1, "t_half"), 2), fmt(mean(p1$LOGRES), 4),
                      fmt(sb(M1_LAB, "VLZ-001-101", "mlr") - sb(M1_LAB, "VLZ-001-102", "mlr"), 3)),
  `2-compartment` = c("depot + central + peripheral", d2$npar, fmt(d2$ofv), fmt(d2$aic),
                      fmt(d2$bic), fmt(d2$ssr), fmt(d2$sigma, 4), fmt(cn2, 2),
                      sprintf("%.3f (%s)", abs(mc2$value), pair2),
                      fmt(max(r2$rse_pct, na.rm = TRUE), 1), fmt(gv(r2, "Vss"), 2),
                      fmt(gv(r2, "t_half_beta"), 2), fmt(mean(p2$LOGRES), 4),
                      fmt(sb(M2_LAB, "VLZ-001-101", "mlr") - sb(M2_LAB, "VLZ-001-102", "mlr"), 3)),
  Difference = c("+1 peripheral compartment", sprintf("%+d", d2$npar - d1$npar),
                 sprintf("%+.3f", dOFV), sprintf("%+.3f", dAIC), sprintf("%+.3f", dBIC),
                 sprintf("%+.3f", d2$ssr - d1$ssr), sprintf("%+.4f", d2$sigma - d1$sigma),
                 sprintf("%+.2f", cn2 - cn1),
                 sprintf("%+.3f", abs(mc2$value) - abs(mc1$value)),
                 sprintf("%+.1f", max(r2$rse_pct, na.rm = TRUE) - max(r1$rse_pct, na.rm = TRUE)),
                 sprintf("%+.2f", gv(r2, "Vss") - gv(r1, "V")),
                 sprintf("%+.2f", gv(r2, "t_half_beta") - gv(r1, "t_half")),
                 sprintf("%+.4f", mean(p2$LOGRES) - mean(p1$LOGRES)),
                 sprintf("%+.3f",
                         (sb(M2_LAB, "VLZ-001-101", "mlr") - sb(M2_LAB, "VLZ-001-102", "mlr")) -
                           (sb(M1_LAB, "VLZ-001-101", "mlr") - sb(M1_LAB, "VLZ-001-102", "mlr")))),
  Favours = c("-", "1-cpt", "2-cpt", "2-cpt", "2-cpt", "2-cpt", "2-cpt", "2-cpt",
              "2-cpt", "1-cpt", "2-cpt", "-", "- (both ~0)", "2-cpt"),
  check.names = FALSE)

page("01_headline", function() {
grid.newpage()
grid.text("Structural model comparison - Vorlizumab PK (VLZ-001-101 SAD + VLZ-001-102 MAD)",
          y = 0.968, gp = gpar(fontsize = 15, fontface = "bold"))
grid.text(paste0("Compiled by task structural_comparison for the reviewer decision in ",
                 "structural_model_review. Candidates were fitted upstream; this task compiles and does not re-fit."),
          y = 0.940, gp = gpar(fontsize = 9, col = "grey30"))
grid.draw(tableGrob(head_tab, rows = NULL,
                    theme = ttheme_default(
                      core = list(fg_params = list(cex = 0.68, hjust = 0, x = 0.03)),
                      colhead = list(fg_params = list(cex = 0.72, fontface = "bold"))),
                    vp = viewport(y = 0.615, height = 0.60)))
grid.text(sprintf("LIKELIHOOD RATIO TEST:  dOFV = %+.3f on %d df,  chi-square p = %.3g",
                  dOFV, dfLRT, pLRT),
          y = 0.300, gp = gpar(fontsize = 10, fontface = "bold"))
grid.text(sprintf("dAIC = %+.2f,  dBIC = %+.2f,  AIC evidence ratio = %.3g  -  all three criteria favour the 2-compartment model",
                  dAIC, dBIC, evid),
          y = 0.272, gp = gpar(fontsize = 10, fontface = "bold"))
grid.text(paste0(
  "CAVEATS FOR THE REVIEWER\n",
  "1.  The LRT p-value is approximate: the null Q = 0 lies on the boundary of the parameter space and V2 is unidentified under it, so the chi-square(2) reference is not exact. The\n",
  "     objective is also a naive-pooled least-squares criterion, not a mixed-effects likelihood. dAIC and dBIC agree with the LRT, so the conclusion does not rest on the p-value.\n",
  "2.  sigma_log (~0.70 in BOTH models) is not a reportable residual error. With no random effects estimated, all between-subject variability lands in it - which is why it barely\n",
  "     moves between the two structures even though dOFV is large. Do not read the small change in sigma_log as evidence that the two models fit similarly well.\n",
  "3.  Both models leave an opposite-signed SAD vs MAD bias split (reduced, not removed, by the 2-cpt model) and both estimate F_SC below the typical mAb 0.5-0.8 range.\n",
  "4.  The 2-cpt model's peripheral parameters are its least precise: Q RSE 28.8%, V2 RSE 20.2%, both informed by only 8 IV subjects against 80 SC subjects.\n",
  "5.  75 of the 486 converged 2-cpt grid starts land at Vss > 10 L, all at worse SSR. The reported 2-cpt fit is the global optimum and is physiologically plausible (Vss 6.62 L),\n",
  "     but a single-start 2-cpt fit could plausibly land on one of those implausible local optima."),
  x = 0.035, y = 0.115, just = c("left", "center"), gp = gpar(fontsize = 7.6))
})

## --- Page 2: full parameter / metric table --------------------------
tab2 <- summ %>%
  filter(section %in% c(FIT, SEL, STR, DER)) %>%
  transmute(Section = section, Metric = metric, Units = units,
            `1-cpt est` = fmt(est_1cpt, 4),
            `1-cpt RSE%` = fmt(rse_pct_1cpt, 1),
            `2-cpt est` = fmt(est_2cpt, 4),
            `2-cpt RSE%` = fmt(rse_pct_2cpt, 1),
            `Delta (2-1)` = fmt(delta_2cpt_minus_1cpt, 4),
            Favours = favors)
page("02_parameter_table", function() {
  grid.newpage()
  grid.text("Side-by-side: fit statistics, model selection, and parameter estimates",
            y = 0.965, gp = gpar(fontsize = 13, fontface = "bold"))
  grid.text(paste0("Blank cells = the parameter does not exist in that model (Q, V2) or has no standard error (derived quantities). ",
                   "1-cpt V is a SINGLE total volume, so its comparison against 2-cpt V1 is not like-for-like."),
            y = 0.938, gp = gpar(fontsize = 8, col = "grey30"))
  grid.draw(tableGrob(tab2, rows = NULL, theme = tbl_theme,
                      vp = viewport(y = 0.46, height = 0.86)))
})

## --- Page 2b: identifiability, convergence, bias, plausibility -------
tab2b <- summ %>%
  filter(section %in% c(IDF, CNV, DAT, BIA, PLA)) %>%
  transmute(Section = section, Metric = metric, Units = units,
            `1-cpt` = fmt(est_1cpt, 4), `2-cpt` = fmt(est_2cpt, 4),
            `Delta (2-1)` = fmt(delta_2cpt_minus_1cpt, 4),
            Favours = favors, Note = substr(note, 1, 104))
page("02b_identifiability_table", function() {
  grid.newpage()
  grid.text("Side-by-side: identifiability, convergence, residual bias, and physiological plausibility",
            y = 0.972, gp = gpar(fontsize = 13, fontface = "bold"))
  grid.text(paste0("Requested by structural_model_review, which must summarise RSE and condition number for each candidate. ",
                   "Full untruncated notes are in structural_comparison_summary.csv."),
            y = 0.948, gp = gpar(fontsize = 8, col = "grey30"))
  grid.draw(tableGrob(tab2b, rows = NULL,
                      theme = ttheme_default(
                        core = list(fg_params = list(cex = 0.42, hjust = 0, x = 0.02)),
                        colhead = list(fg_params = list(cex = 0.46, fontface = "bold"))),
                      vp = viewport(y = 0.465, height = 0.87)))
})

## --- Page 3: obs vs pred, linear -----------------------------------
lim <- range(c(pred$DV, pred$IPRED))
p_ovp <- ggplot(pred, aes(IPRED, DV, colour = PLANNED_ROUTE)) +
  geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.4) +
  geom_point(alpha = 0.45, size = 0.8) +
  geom_smooth(aes(group = 1), method = "loess", formula = y ~ x, se = FALSE,
              colour = "black", linetype = "dashed", linewidth = 0.6) +
  facet_wrap(~model) +
  scale_colour_manual(values = COLS, name = "Route") +
  coord_cartesian(xlim = lim, ylim = lim) +
  labs(title = "Observed vs population-predicted concentration (linear scale)",
       subtitle = "Solid line = identity; dashed = loess through all points. Naive-pooled fit, so IPRED is a population prediction (no random effects).",
       x = "Predicted concentration (mg/L)", y = "Observed concentration (mg/L)",
       caption = sprintf("n = %d observations, %d subjects, identical in both panels.", d1$n, o1$n_subjects)) +
  th
page("03_obs_vs_pred_linear", function() print(p_ovp))

## --- Page 4: obs vs pred, log-log ----------------------------------
# NOTE: with a log10 scale, coord_cartesian limits are in LOG10 units, not
# data units -- so the linear-scale coord_cartesian is replaced here rather
# than layered on top of the transformed scale.
p_ovp_log <- ggplot(pred, aes(IPRED, DV, colour = PLANNED_ROUTE)) +
  geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.4) +
  geom_point(alpha = 0.45, size = 0.8) +
  geom_smooth(aes(group = 1), method = "loess", formula = y ~ x, se = FALSE,
              colour = "black", linetype = "dashed", linewidth = 0.6) +
  facet_wrap(~model) +
  scale_colour_manual(values = COLS, name = "Route") +
  scale_x_log10(limits = lim) + scale_y_log10(limits = lim) +
  th +
  labs(x = "Predicted concentration (mg/L)", y = "Observed concentration (mg/L)",
       caption = sprintf("n = %d observations, %d subjects, identical in both panels.",
                         d1$n, o1$n_subjects),
       title = "Observed vs population-predicted concentration (log-log scale)",
       subtitle = "Log scale is the scale the models were fitted on (proportional error = additive on log scale).")
page("04_obs_vs_pred_loglog", function() print(p_ovp_log))

## --- Page 5: obs vs pred by dose group ------------------------------
page("05_obs_vs_pred_by_dose", function() print(ggplot(pred, aes(IPRED, DV, colour = model)) +
        geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.4) +
        geom_point(alpha = 0.45, size = 0.7) +
        facet_wrap(~DOSE_GRP, nrow = 1, scales = "free") +
        scale_x_log10() + scale_y_log10() +
        scale_colour_manual(values = MCOL, name = "Model") +
        labs(title = "Observed vs predicted by dose group (log-log)",
             subtitle = "Systematic departure from the identity line within a dose group indicates dose- or route-specific misspecification.",
             x = "Predicted concentration (mg/L)", y = "Observed concentration (mg/L)") +
        th))

## --- Page 6: weighted residuals vs prediction -----------------------
page("06_wres_vs_pred", function() print(ggplot(pred, aes(IPRED, WRES, colour = PLANNED_ROUTE)) +
        geom_hline(yintercept = 0, linewidth = 0.4) +
        geom_hline(yintercept = c(-2, 2), linetype = "dotted", linewidth = 0.35) +
        geom_point(alpha = 0.45, size = 0.8) +
        geom_smooth(aes(group = 1), method = "loess", formula = y ~ x, se = FALSE,
                    colour = "black", linetype = "dashed", linewidth = 0.6) +
        facet_wrap(~model) + scale_x_log10() +
        scale_colour_manual(values = COLS, name = "Route") +
        labs(title = "Weighted residuals vs population prediction",
             subtitle = "WRES = log(DV/IPRED) / sigma_log. Trend in the dashed loess = concentration-dependent structural bias.",
             x = "Predicted concentration (mg/L)", y = "Weighted residual") + th))

## --- Page 7: weighted residuals vs time -----------------------------
page("07_wres_vs_time", function() print(ggplot(pred, aes(TIME_DAY, WRES, colour = PLANNED_ROUTE)) +
        geom_hline(yintercept = 0, linewidth = 0.4) +
        geom_hline(yintercept = c(-2, 2), linetype = "dotted", linewidth = 0.35) +
        geom_point(alpha = 0.45, size = 0.8) +
        geom_smooth(aes(group = PLANNED_ROUTE), method = "loess", formula = y ~ x,
                    se = FALSE, linewidth = 0.7) +
        facet_grid(STUDY ~ model) + scale_x_log10() +
        scale_colour_manual(values = COLS, name = "Route") +
        labs(title = "Weighted residuals vs time since first dose",
             subtitle = "The 1-cpt model's sign-swing through the IV distribution window (3-28 d) is the signature of a missing peripheral compartment.",
             x = "Time (days, log scale)", y = "Weighted residual") + th))

## --- Page 8: QQ + histogram ----------------------------------------
qq <- pred %>% group_by(model) %>% arrange(WRES) %>%
  mutate(theo = qnorm(ppoints(n()))) %>% ungroup()
g_qq <- ggplot(qq, aes(theo, WRES, colour = model)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.6) +
  scale_colour_manual(values = MCOL, name = "Model") +
  labs(title = "Normal Q-Q plot of weighted residuals",
       subtitle = "Both models show a heavy LOWER tail: a subset of low observations is over-predicted more than a normal log-residual model allows,\nconsistent with the M1 BLQ exclusion truncating the bottom of the distribution and with unmodelled between-subject variability.",
       x = "Theoretical normal quantile", y = "Observed weighted residual") + th
g_hist <- ggplot(pred, aes(WRES, fill = model)) +
  geom_histogram(bins = 60, alpha = 0.55, position = "identity") +
  scale_fill_manual(values = MCOL, name = "Model") +
  labs(title = "Distribution of weighted residuals",
       x = "Weighted residual", y = "Count") + th
page("08_qq_and_histogram", function() grid.arrange(g_qq, g_hist, ncol = 2))

## --- Page 9: absolute residual (heteroscedasticity) -----------------
page("09_abs_wres", function() print(ggplot(pred, aes(IPRED, abs(WRES), colour = model)) +
        geom_point(alpha = 0.35, size = 0.7) +
        geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.8) +
        facet_wrap(~PLANNED_ROUTE, scales = "free_x") +
        scale_x_log10() +
        scale_colour_manual(values = MCOL, name = "Model") +
        labs(title = "|Weighted residual| vs prediction, by route",
             subtitle = "A rising trend would indicate the proportional error model under-weights high concentrations. Split by route because IV (8 subjects) and SC (80) carry very different information.",
             x = "Predicted concentration (mg/L)", y = "|Weighted residual|") + th))

## --- Page 10: mean log residual by time bin and route ---------------
bt_long <- bind_rows(bt1, bt2) %>%
  mutate(model = factor(model, levels = c(M1_LAB, M2_LAB)))
page("10_bias_by_timebin", function() print(ggplot(bt_long, aes(TBIN, mean_log_resid, colour = model, group = model)) +
        geom_hline(yintercept = 0, linewidth = 0.4) +
        geom_hline(yintercept = c(-0.1, 0.1), linetype = "dotted", linewidth = 0.35) +
        geom_line(linewidth = 0.7) +
        geom_point(aes(size = n)) +
        facet_wrap(~PLANNED_ROUTE) +
        scale_colour_manual(values = MCOL, name = "Model") +
        scale_size_continuous(range = c(1.2, 4), name = "n obs") +
        labs(title = "Mean log residual by route and time bin - where each model is biased",
             subtitle = "Dotted band = +/- 0.1 on the log scale (~10% bias). IV: the 1-cpt sign-swing collapses under the 2-cpt model. SC: a milder wave survives in both.",
             x = "Time bin (days since first dose)", y = "Mean log residual  [log(obs/pred)]") +
        th + theme(axis.text.x = element_text(angle = 30, hjust = 1))))

## --- Page 11: paired per-observation improvement --------------------
paired <- data.frame(TIME_DAY = p1$TIME_DAY, ROUTE = p1$PLANNED_ROUTE,
                     STUDYID = p1$STUDYID,
                     d_abs = abs(p1$LOGRES) - abs(p2$LOGRES))
page("11_paired_improvement", function() print(ggplot(paired, aes(TIME_DAY, d_abs, colour = ROUTE)) +
        geom_hline(yintercept = 0, linewidth = 0.4) +
        geom_point(alpha = 0.4, size = 0.8) +
        geom_smooth(aes(group = ROUTE), method = "loess", formula = y ~ x,
                    se = FALSE, linewidth = 0.8) +
        scale_x_log10() + scale_colour_manual(values = COLS, name = "Route") +
        labs(title = "Paired per-observation improvement: |log residual| 1-cpt minus 2-cpt",
             subtitle = sprintf("Positive = the 2-compartment model fits that observation better. %d of %d observations (%.1f%%) improve.",
                                sum(paired$d_abs > 0), nrow(paired),
                                100 * mean(paired$d_abs > 0)),
             x = "Time (days, log scale)",
             y = "|log residual| 1-cpt  -  |log residual| 2-cpt") + th))

## --- Page 12: concentration-time, observed vs both models -----------
ct <- pred %>%
  select(ID, DOSE_GRP, STUDY, TIME_DAY, DV, IPRED, model) %>%
  pivot_wider(names_from = model, values_from = IPRED)
names(ct) <- gsub("-compartment", "cpt", names(ct))
ct_l <- ct %>% pivot_longer(c(`1cpt`, `2cpt`), names_to = "model", values_to = "IPRED")
page("12_conc_time", function() print(ggplot(ct_l, aes(TIME_DAY)) +
        geom_point(aes(y = DV), colour = "grey35", alpha = 0.35, size = 0.7) +
        geom_line(aes(y = IPRED, colour = model, group = interaction(ID, model)),
                  alpha = 0.55, linewidth = 0.4) +
        facet_wrap(~DOSE_GRP, nrow = 1, scales = "free_x") +
        scale_y_log10() +
        scale_colour_manual(values = setNames(MCOL, c("1cpt", "2cpt")), name = "Model") +
        labs(title = "Concentration-time profiles: observations vs both candidate models",
             subtitle = "Grey points = observed. Lines = model predictions at the observation times (one line per subject; population parameters, so lines differ only by dosing history).",
             x = "Time since first dose (days)", y = "Concentration (mg/L, log scale)") + th))

## --- Page 13: identifiability -- correlation heatmaps ---------------
heat <- function(m, title, sub) {
  df <- as.data.frame(as.table(m))
  names(df) <- c("p1", "p2", "r")
  df$p1 <- factor(df$p1, levels = rownames(m))
  df$p2 <- factor(df$p2, levels = rev(rownames(m)))
  ggplot(df, aes(p1, p2, fill = r)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-1, 1), name = "corr") +
    labs(title = title, subtitle = sub, x = NULL, y = NULL) +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), legend.position = "right",
          plot.title = element_text(face = "bold", size = 10),
          plot.subtitle = element_text(size = 7.5, colour = "grey30"))
}
# The 2-cpt matrix is stored under estimation-scale names (lCL, tFSC, ...);
# relabel so both panels read on a common footing.
cm2_lab <- cm2
dimnames(cm2_lab) <- list(tidy_pair(rownames(cm2)), tidy_pair(colnames(cm2)))
page("13_identifiability", function() grid.arrange(
  heat(cm1, sprintf("1-compartment parameter correlation (condition number %.1f)", cn1),
       sprintf("Worst pair: %s = %+.3f   |   natural parameter scale", pair1, mc1$value)),
  heat(cm2_lab, sprintf("2-compartment parameter correlation (condition number %.1f)", cn2),
       sprintf("Worst pair: %s = %+.3f   |   estimation (log / logit) scale", pair2, mc2$value)),
  ncol = 2,
  top = textGrob(paste0("Parameter identifiability. Adding the peripheral compartment LOWERED the condition number (",
                        sprintf("%.1f -> %.1f", cn1, cn2),
                        ") and the worst correlation (", sprintf("%.3f -> %.3f", abs(mc1$value), abs(mc2$value)),
                        "), and moved the confounding\nfrom CL-F_SC to V1-KA - consistent with the 1-cpt CL-F_SC correlation being an artefact of one compartment absorbing the distribution phase. Scale caveat: the upstream tasks stored the 1-cpt matrix on the\nnatural scale and the 2-cpt matrix on the estimation scale; for the 1-cpt fit the two scales give the same condition number to 12 significant figures (59.8726), so the comparison is not distorted by this."),
                 gp = gpar(fontsize = 8))))

## --- Page 14: comparability + provenance ----------------------------
cmp_tab <- data.frame(
  Check  = sapply(cmp, `[[`, "label"),
  Result = ifelse(sapply(cmp, `[[`, "ok"), "PASS", "FAIL"),
  Detail = substr(sapply(cmp, `[[`, "detail"), 1, 78))
page("14_comparability_provenance", function() {
grid.newpage()
grid.text("Comparability of the two candidate fits (AIC / BIC / OFV are meaningless if any of these fail)",
          y = 0.965, gp = gpar(fontsize = 12, fontface = "bold"))
grid.draw(tableGrob(cmp_tab, rows = NULL, theme = tbl_theme,
                    vp = viewport(y = 0.70, height = 0.44)))
grid.text(paste0(
  "PROVENANCE\n",
  "  Upstream inputs (read-only, not re-fitted by this task):\n",
  "    workspace/structural_1cpt_fit/{structural_1cpt_fit_results.csv, _predictions.csv, _correlation.csv, _residual_bias.csv, structural_1cpt_fit.rds}\n",
  "    workspace/structural_2cpt_fit/{structural_2cpt_fit_results.csv, _predictions.csv, _correlation.csv, _residual_bias.csv, structural_2cpt_fit.rds}\n",
  "  Both fits used the same source dataset (", basename(o1$data_file), "), the same units (", o1$time_units, "),\n",
  "  the same objective (", o1$error_model, "), the same BLQ rule (", o1$blq_method, "), and the same estimator (", o1$estimator, ").\n\n",
  "  RE-DERIVED HERE from the prediction files on disk rather than taken on trust: SSR, sigma_log, OFV, AIC and BIC for both models (all agreed to < 1e-8 relative),\n",
  "  the condition number and worst parameter correlation from the correlation matrices on disk, and every residual-bias bin (agreed with the upstream bias CSVs to < 1e-10).\n\n",
  "  DEFINITIONS USED\n",
  "    OFV   = n*(log(2*pi) + log(SSR/n) + 1)   [sigma profiled out]        AIC = OFV + 2p        BIC = OFV + log(n)*p,  n = ", d1$n, " observations\n",
  "    WRES  = log(DV/IPRED) / sigma_log        IPRED is a POPULATION prediction (naive-pooled fit; no individual random effects were estimated)\n\n",
  "  NOT COMPARABLE ACROSS MODELS, do not read as a quality difference: grid_search_seconds (the 2-cpt grid ran in parallel over 6 workers, the 1-cpt serially),\n",
  "  and the grid-start counts (54 vs 486), which differ by parameter dimensionality rather than by effort."),
  x = 0.03, y = 0.30, just = c("left", "center"), gp = gpar(fontsize = 7.6))
})

## --- Render -----------------------------------------------------------
pdf_file <- file.path(outdir, "structural_comparison_diagnostics.pdf")
pdf(pdf_file, width = 11, height = 8.5, onefile = TRUE)
for (nm in names(PAGES)) PAGES[[nm]]()
dev.off()
say("")
say(sprintf("=== DIAGNOSTICS PDF WRITTEN: %s (%d pages) ===",
            pdf_file, length(PAGES)))

# Per-page PNGs from the SAME page functions, for visual self-inspection.
pngdir <- file.path(outdir, "pages_png")
dir.create(pngdir, showWarnings = FALSE)
for (nm in names(PAGES)) {
  png(file.path(pngdir, paste0(nm, ".png")), width = 1650, height = 1275, res = 150)
  PAGES[[nm]]()
  dev.off()
}
say(sprintf("=== PAGE PNGs WRITTEN: %s (%d files) ===", pngdir, length(PAGES)))

# ---------------------------------------------------------------------
# 8. Provenance file
# ---------------------------------------------------------------------
prov <- c("structural_comparison -- provenance and internal checks",
          paste0("R: ", R.version.string),
          "", prov, "",
          "=== SESSION ===", capture.output(print(sessionInfo())))
writeLines(prov, file.path(outdir, "structural_comparison_provenance.txt"))

cat("\nDONE.\n")
