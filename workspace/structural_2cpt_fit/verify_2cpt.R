# =====================================================================
# Self-assessment for structural_2cpt_fit.
#
# Reads ONLY files on disk (per protocol step 7: verify against files
# that exist, not against what the fitting script held in memory).
# Re-derives OFV / AIC / BIC / SSR / sigma from first principles rather
# than trusting the numbers written into the results file, and
# cross-checks the .rds against the .csv.
#
# Verify criteria from tasks.json:
#   "convergence achieved; parameters positive; AIC/BIC/OFV computed"
# Task rules additionally require: mrgsolve + nls.lm; first-order SC
# absorption and IV bolus; F estimated for SC with F=1 for IV; grid
# search across 3 orders of magnitude; AIC/BIC/OFV reported.
# =====================================================================

suppressMessages(library(dplyr))

ROOT   <- "C:/Projects/PMX agent project"
OUTDIR <- file.path(ROOT, "workspace", "structural_2cpt_fit")
DATAF  <- file.path(ROOT, "workspace", "integration", "integration_dataset.csv")

pass <- 0L; fail <- 0L
chk <- function(label, ok, detail = "") {
  ok <- isTRUE(ok)
  if (ok) pass <<- pass + 1L else fail <<- fail + 1L
  cat(sprintf("[%s] %s%s\n", if (ok) "PASS" else "FAIL", label,
              if (nzchar(detail)) paste0("  -- ", detail) else ""))
}
near <- function(a, b, tol = 1e-6) is.finite(a) && is.finite(b) &&
  abs(a - b) <= tol * max(1, abs(b))

cat("=== A. Files listed in `produces` exist and are non-empty ===\n")
required <- c("structural_2cpt_fit_results.csv", "structural_2cpt_fit.rds")
optional <- c("structural_2cpt_predictions.csv", "structural_2cpt_residual_bias.csv",
              "structural_2cpt_grid_search.csv", "structural_2cpt_basins.csv",
              "structural_2cpt_correlation.csv", "structural_2cpt_gof.png",
              "fit_2cpt.R")
for (f in c(required, optional)) {
  p <- file.path(OUTDIR, f)
  chk(sprintf("%-38s exists & non-empty", f),
      file.exists(p) && file.info(p)$size > 0,
      if (file.exists(p)) sprintf("%d bytes", file.info(p)$size) else "MISSING")
}

res <- read.csv(file.path(OUTDIR, "structural_2cpt_fit_results.csv"),
                stringsAsFactors = FALSE)
rds <- readRDS(file.path(OUTDIR, "structural_2cpt_fit.rds"))
gv  <- function(nm) res$estimate[match(nm, res$parameter)]

cat("\n=== B. Convergence achieved ===\n")
chk("converged flag == 1", gv("converged") == 1)
chk("lm_info in {1,2,3} (terminated on ftol/ptol)",
    gv("lm_info") %in% c(1, 2, 3), sprintf("info = %g", gv("lm_info")))
chk("rds fit object info matches results file",
    rds$fit$info == gv("lm_info"))
chk("iteration count finite and < maxiter (200)",
    is.finite(gv("lm_iterations")) && gv("lm_iterations") < 200,
    sprintf("%g iterations", gv("lm_iterations")))
chk("every grid start terminated on a convergence code",
    gv("n_starts_terminated_on_conv_code") == gv("n_starts"),
    sprintf("%g / %g", gv("n_starts_terminated_on_conv_code"), gv("n_starts")))

cat("\n=== C. Parameters positive (and F in (0,1)) ===\n")
for (p in c("CL", "V1", "Q", "V2", "KA")) {
  chk(sprintf("%-4s > 0", p), is.finite(gv(p)) && gv(p) > 0, sprintf("%.6g", gv(p)))
}
chk("F_SC strictly inside (0,1)",
    gv("F_SC") > 0 && gv("F_SC") < 1, sprintf("%.6g", gv("F_SC")))
chk("all secondary parameters positive",
    all(sapply(c("Vss", "t_half_alpha", "t_half_beta", "t_half_absorption",
                 "k10", "k12", "k21"), function(p) gv(p) > 0)))
chk("sigma_log > 0", gv("sigma_log") > 0)
chk("all SEs positive where reported",
    all(res$se[is.finite(res$se)] > 0))
chk("CIs bracket their estimates",
    all(mapply(function(p) {
      lo <- res$ci_lower[match(p, res$parameter)]
      hi <- res$ci_upper[match(p, res$parameter)]
      lo < gv(p) && gv(p) < hi
    }, c("CL", "V1", "Q", "V2", "KA", "F_SC"))))

cat("\n=== D. AIC / BIC / OFV computed and internally consistent ===\n")
n    <- gv("n_obs"); npar <- gv("n_parameters"); ssr <- gv("SSR")
sig  <- gv("sigma_log")
ofv_d <- n * (log(2 * pi) + log(ssr / n) + 1)
chk("OFV present & finite", is.finite(gv("OFV")), sprintf("%.4f", gv("OFV")))
chk("AIC present & finite", is.finite(gv("AIC")), sprintf("%.4f", gv("AIC")))
chk("BIC present & finite", is.finite(gv("BIC")), sprintf("%.4f", gv("BIC")))
chk("OFV re-derived from SSR: n*(log2pi + log(SSR/n) + 1)",
    near(gv("OFV"), ofv_d), sprintf("reported %.6f vs derived %.6f", gv("OFV"), ofv_d))
chk("AIC == OFV + 2*npar", near(gv("AIC"), gv("OFV") + 2 * npar))
chk("BIC == OFV + log(n)*npar", near(gv("BIC"), gv("OFV") + log(n) * npar))
chk("OFV_NONMEM == OFV - n*log(2pi)",
    near(gv("OFV_NONMEM"), gv("OFV") - n * log(2 * pi)))
chk("sigma_log == sqrt(SSR/n)", near(sig, sqrt(ssr / n)))
chk("npar == 7 (6 structural + residual)", npar == 7)
chk("SSR matches the rds fit deviance", near(ssr, rds$fit$deviance))
chk("AIC penalises 2-cpt correctly vs its own OFV (AIC > OFV)", gv("AIC") > gv("OFV"))

cat("\n=== E. Data subset / units -- comparability with the 1-cpt fit ===\n")
raw <- read.csv(DATAF, stringsAsFactors = FALSE)
n_fit_raw <- sum(raw$EVID == 0 & raw$MDV == 0)
n_blq_raw <- sum(raw$EVID == 0 & raw$MDV == 1)
n_sub_raw <- length(unique(raw$ID[raw$EVID == 0 & raw$MDV == 0]))
chk("n_obs matches an independent count of EVID==0 & MDV==0",
    gv("n_obs") == n_fit_raw, sprintf("%g vs %d", gv("n_obs"), n_fit_raw))
chk("n_subjects matches an independent count",
    gv("n_subjects") == n_sub_raw, sprintf("%g vs %d", gv("n_subjects"), n_sub_raw))
chk("n_blq_excluded matches an independent count (M1)",
    gv("n_blq_excluded") == n_blq_raw, sprintf("%g vs %d", gv("n_blq_excluded"), n_blq_raw))
chk("n_obs == 1103 (value the 1-cpt fit recorded in progress.md)",
    gv("n_obs") == 1103)
chk("n_subjects == 88 (value the 1-cpt fit recorded in progress.md)",
    gv("n_subjects") == 88)
chk("rds records the hours->days conversion",
    grepl("hours", rds$time_units) && grepl("days", rds$time_units),
    rds$time_units)
chk("rds records the same data file the 1-cpt fit used",
    normalizePath(rds$data_file, "/") == normalizePath(DATAF, "/"))
chk("rds records M1 BLQ handling", grepl("^M1", rds$blq_method))
chk("CL_per_hr == CL/24 (unit cross-check)", near(gv("CL_per_hr"), gv("CL") / 24))
chk("Q_per_hr  == Q/24",  near(gv("Q_per_hr"),  gv("Q")  / 24))
chk("KA_per_hr == KA/24", near(gv("KA_per_hr"), gv("KA") / 24))

cat("\n=== F. Task rules ===\n")
chk("mrgsolve used as the simulator", identical(rds$simulator, "mrgsolve"))
chk("nls.lm (Levenberg-Marquardt) used as the estimator",
    grepl("nls\\.lm", rds$estimator))
chk("model has a DEPOT with first-order absorption (KA * DEPOT)",
    grepl("dxdt_DEPOT\\s*=\\s*-KA \\* DEPOT", rds$model_code))
chk("model is 2-compartment (central + peripheral)",
    grepl("PERIPH", rds$model_code) && grepl("dxdt_PERIPH", rds$model_code))
chk("F applied to the depot only => F=1 for IV by construction",
    grepl("F_DEPOT\\s*=\\s*FSC", rds$model_code) && !grepl("F_CENT", rds$model_code))
chk("IV doses enter the central compartment directly (bolus, CMT==2)",
    all(raw$CMT[raw$EVID == 1 & raw$PLANNED_ROUTE == "IV"] == 2))
chk("SC doses enter the depot (CMT==1)",
    all(raw$CMT[raw$EVID == 1 & raw$PLANNED_ROUTE == "SC"] == 1))
chk("IV data actually present, so estimating F_SC is warranted",
    sum(raw$EVID == 1 & raw$PLANNED_ROUTE == "IV") > 0,
    sprintf("%d IV dose records, %d IV subjects",
            sum(raw$EVID == 1 & raw$PLANNED_ROUTE == "IV"),
            length(unique(raw$ID[raw$PLANNED_ROUTE == "IV"]))))
grid_df <- read.csv(file.path(OUTDIR, "structural_2cpt_grid_search.csv"))
span <- sapply(c("start_CL", "start_V1", "start_Q", "start_V2", "start_KA"),
               function(cc) max(grid_df[[cc]]) / min(grid_df[[cc]]))
chk("grid spans 3 orders of magnitude (100x) for every structural parameter",
    all(abs(span - 100) < 1e-9), paste(sprintf("%s:%gx", names(span), span), collapse = " "))
chk("grid has 3^5 x 2 = 486 starts", nrow(grid_df) == 486)
chk("AIC, BIC and OFV are all reported in the results file",
    all(c("AIC", "BIC", "OFV") %in% res$parameter))

cat("\n=== G. Predictions and diagnostics ===\n")
pr <- read.csv(file.path(OUTDIR, "structural_2cpt_predictions.csv"))
chk("prediction rows == n_obs", nrow(pr) == gv("n_obs"))
chk("all IPRED finite and strictly positive",
    all(is.finite(pr$IPRED)) && all(pr$IPRED > 0))
chk("all DV strictly positive (no BLQ leaked in)", all(pr$DV > 0))
chk("SSR reproduced from the predictions file",
    near(sum((log(pr$DV) - log(pr$IPRED))^2), ssr, 1e-6),
    sprintf("%.6f vs %.6f", sum((log(pr$DV) - log(pr$IPRED))^2), ssr))
chk("LOGRES column consistent with log(DV)-log(IPRED)",
    max(abs(pr$LOGRES - (log(pr$DV) - log(pr$IPRED)))) < 1e-9)
chk("WRES == LOGRES / sigma", max(abs(pr$WRES - pr$LOGRES / sig)) < 1e-8)
chk("TIME_HR == 24 * TIME_DAY", max(abs(pr$TIME_HR - 24 * pr$TIME_DAY)) < 1e-9)
chk("predictions cover both studies",
    length(unique(pr$STUDYID)) == 2, paste(unique(pr$STUDYID), collapse = ", "))
chk("predictions cover both routes",
    length(unique(pr$PLANNED_ROUTE)) == 2, paste(unique(pr$PLANNED_ROUTE), collapse = ", "))
bias <- read.csv(file.path(OUTDIR, "structural_2cpt_residual_bias.csv"))
chk("residual-bias table non-empty and sums to n_obs",
    nrow(bias) > 0 && sum(bias$n) == gv("n_obs"))

cat("\n=== H. Identifiability diagnostics ===\n")
cormat <- as.matrix(read.csv(file.path(OUTDIR, "structural_2cpt_correlation.csv"),
                             row.names = 1, check.names = FALSE))
chk("correlation matrix is 6x6", all(dim(cormat) == c(6, 6)))
chk("correlation matrix symmetric", max(abs(cormat - t(cormat))) < 1e-9)
chk("unit diagonal", max(abs(diag(cormat) - 1)) < 1e-9)
chk("all |correlations| <= 1", max(abs(cormat)) <= 1 + 1e-12)
ev <- eigen(cormat, symmetric = TRUE, only.values = TRUE)$values
chk("condition number re-derived from the correlation matrix on disk",
    near(gv("condition_number"), max(ev) / min(ev), 1e-6),
    sprintf("reported %.4f vs derived %.4f", gv("condition_number"), max(ev) / min(ev)))
chk("condition number below the conventional 1000 ill-conditioning flag",
    gv("condition_number") < 1000, sprintf("%.1f", gv("condition_number")))
chk("max |off-diagonal correlation| re-derived",
    near(gv("max_abs_param_correlation"),
         max(abs(cormat[upper.tri(cormat)])), 1e-6))
chk("all RSEs finite for the 6 structural parameters",
    all(is.finite(res$rse_pct[match(c("CL","V1","Q","V2","KA","F_SC"), res$parameter)])))

cat("\n=== I. Grid search / multi-start integrity ===\n")
chk("best SSR in results equals the grid minimum",
    near(ssr, min(grid_df$SSR[grid_df$converged == "TRUE" | grid_df$converged == TRUE],
                  na.rm = TRUE), 1e-8))
chk("n_starts_at_global_optimum re-derived at the stated tolerance",
    gv("n_starts_at_global_optimum") ==
      sum(grid_df$SSR <= min(grid_df$SSR, na.rm = TRUE) * (1 + gv("basin_rel_tolerance")),
          na.rm = TRUE))
bs <- read.csv(file.path(OUTDIR, "structural_2cpt_basins.csv"))
chk("basin table start counts sum to the number of converged starts",
    sum(bs$n_starts) == sum(grid_df$converged == TRUE | grid_df$converged == "TRUE"))
chk("n_distinct_basins matches the basin table", gv("n_distinct_basins") == nrow(bs))
chk("basins are ordered by SSR and non-overlapping at the tolerance",
    all(diff(bs$SSR_min) > 0))
chk("largest basin is the global one",
    which.max(bs$n_starts) == which.min(bs$SSR_min))
chk("Vss > 10 L local optima counted and all worse than the global SSR",
    gv("n_starts_Vss_gt_10L") > 0 &&
      min(grid_df$SSR[grid_df$est_V1 + grid_df$est_V2 > 10], na.rm = TRUE) > ssr,
    sprintf("%g starts, best implausible SSR %.3f vs global %.3f",
            gv("n_starts_Vss_gt_10L"),
            min(grid_df$SSR[grid_df$est_V1 + grid_df$est_V2 > 10], na.rm = TRUE), ssr))

cat("\n=== J. Physiological plausibility (study_context.md ranges) ===\n")
chk("V1 in 3-4 L (typical mAb central volume)",
    gv("V1") >= 3 && gv("V1") <= 4, sprintf("%.3f L", gv("V1")))
chk("V2 in 2-5 L (typical mAb peripheral volume)",
    gv("V2") >= 2 && gv("V2") <= 5, sprintf("%.3f L", gv("V2")))
chk("Vss in 5-8 L (typical mAb Vss)",
    gv("Vss") >= 5 && gv("Vss") <= 8, sprintf("%.3f L", gv("Vss")))
chk("Vss NOT above the 10 L review-flag threshold",
    gv("Vss") <= 10, sprintf("%.3f L", gv("Vss")))
chk("Vss == V1 + V2", near(gv("Vss"), gv("V1") + gv("V2")))
cat(sprintf("[NOTE] F_SC = %.4f is BELOW the typical mAb range (~0.5-0.8) -- flagged for review, not a check.\n",
            gv("F_SC")))

cat("\n=== K. rds <-> csv cross-check ===\n")
for (p in c("CL", "V1", "Q", "V2", "KA")) {
  chk(sprintf("rds theta %-3s == results csv", p), near(rds$theta[[p]], gv(p), 1e-9))
}
chk("rds theta FSC == results csv F_SC", near(rds$theta[["FSC"]], gv("F_SC"), 1e-9))
chk("rds metrics OFV == results csv", near(rds$metrics$OFV, gv("OFV"), 1e-9))
chk("rds metrics AIC == results csv", near(rds$metrics$AIC, gv("AIC"), 1e-9))
chk("rds metrics BIC == results csv", near(rds$metrics$BIC, gv("BIC"), 1e-9))
chk("rds condition_number == results csv",
    near(rds$condition_number, gv("condition_number"), 1e-9))
chk("rds stores the grid summary with 486 rows", nrow(rds$grid_summary) == 486)
chk("rds stores sessionInfo for provenance", !is.null(rds$session))

cat("\n=== L. Comparison vs the 1-compartment fit ===\n")
cat("    (1-cpt values taken from its entry in workspace/progress.md;\n")
cat("     its output files are NOT in this task's depends_on and were not read)\n")
OFV1 <- 2383.549; AIC1 <- 2393.549; BIC1 <- 2418.578; NPAR1 <- 5
dOFV <- gv("OFV") - OFV1; ddf <- npar - NPAR1
chk("2-cpt OFV lower than 1-cpt", gv("OFV") < OFV1, sprintf("dOFV = %.3f", dOFV))
chk("2-cpt AIC lower than 1-cpt", gv("AIC") < AIC1, sprintf("dAIC = %.3f", gv("AIC") - AIC1))
chk("2-cpt BIC lower than 1-cpt", gv("BIC") < BIC1, sprintf("dBIC = %.3f", gv("BIC") - BIC1))
chk("LRT significant at alpha=0.05 with df=2",
    pchisq(-dOFV, df = ddf, lower.tail = FALSE) < 0.05,
    sprintf("chi2 = %.2f, df = %d, p = %.3g", -dOFV, ddf,
            pchisq(-dOFV, df = ddf, lower.tail = FALSE)))
chk("df difference == 2 (Q and V2 added)", ddf == 2)

cat(sprintf("\n================ %d PASS, %d FAIL ================\n", pass, fail))
if (fail > 0) quit(status = 1)
