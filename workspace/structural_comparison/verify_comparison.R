# =====================================================================
# structural_comparison -- SELF-ASSESSMENT against the task's `verify`
# criteria and `rules`.
#
#   verify: "AIC, BIC, OFV tabulated for each candidate; GoF diagnostics
#            compiled"
#   rules : "Tabulate AIC, BIC, OFV, and parameter estimates side-by-side"
#           "Generate obs vs pred and residual plots for each candidate"
#
# Runs as a SEPARATE PROCESS and reads ONLY files on disk -- never an
# in-memory object from build_comparison.R. Where a value can be
# re-derived from a more primitive file, it is re-derived rather than
# compared against itself.
#
# Exit code 0 = all checks pass, 1 = at least one failure.
# =====================================================================

suppressPackageStartupMessages(library(dplyr))
options(stringsAsFactors = FALSE)

ws     <- "C:/Projects/PMX agent project/workspace"
outdir <- file.path(ws, "structural_comparison")
dir1   <- file.path(ws, "structural_1cpt_fit")
dir2   <- file.path(ws, "structural_2cpt_fit")

npass <- 0; nfail <- 0
ok <- function(label, cond, detail = "") {
  cond <- isTRUE(cond)
  if (cond) npass <<- npass + 1 else nfail <<- nfail + 1
  cat(sprintf("[%s] %-72s %s\n", if (cond) "PASS" else "FAIL", label, detail))
}
near <- function(a, b, tol = 1e-8) {
  if (length(a) != 1 || length(b) != 1 || is.na(a) || is.na(b)) return(FALSE)
  abs(a - b) <= tol * max(1, abs(b))
}

cat("=====================================================================\n")
cat("A. FILES DECLARED IN `produces` EXIST AND ARE NON-TRIVIAL\n")
cat("=====================================================================\n")
f_sum <- file.path(outdir, "structural_comparison_summary.csv")
f_pdf <- file.path(outdir, "structural_comparison_diagnostics.pdf")
f_bia <- file.path(outdir, "structural_comparison_residual_bias.csv")
f_prv <- file.path(outdir, "structural_comparison_provenance.txt")
for (p in c(f_sum, f_pdf, f_bia, f_prv)) {
  ok(paste("exists:", basename(p)), file.exists(p),
     if (file.exists(p)) sprintf("%d bytes", file.info(p)$size) else "MISSING")
}
ok("summary CSV is non-trivial (> 4 KB)", file.info(f_sum)$size > 4000)
ok("diagnostics PDF is non-trivial (> 100 KB)", file.info(f_pdf)$size > 1e5)

cat("\n=====================================================================\n")
cat("B. SUMMARY TABLE SCHEMA\n")
cat("=====================================================================\n")
s <- read.csv(f_sum)
expect_cols <- c("section", "metric", "units", "est_1cpt", "se_1cpt",
                 "rse_pct_1cpt", "est_2cpt", "se_2cpt", "rse_pct_2cpt",
                 "delta_2cpt_minus_1cpt", "favors", "note")
ok("summary has the expected 12 columns", identical(names(s), expect_cols),
   paste(setdiff(names(s), expect_cols), collapse = ","))
ok("summary has a separate column per candidate (side-by-side, not stacked)",
   all(c("est_1cpt", "est_2cpt") %in% names(s)))
ok("summary has >= 40 metric rows", nrow(s) >= 40, sprintf("%d rows", nrow(s)))
for (sec in c("Fit statistic", "Model selection", "Structural parameter",
              "Derived parameter", "Identifiability",
              "Estimation / convergence", "Residual bias",
              "Physiological plausibility")) {
  ok(paste("section present:", sec), any(s$section == sec),
     sprintf("%d rows", sum(s$section == sec)))
}

g <- function(metric, col) {
  i <- which(s$metric == metric)
  if (length(i) != 1) return(NA_real_)
  as.numeric(s[[col]][i])
}

cat("\n=====================================================================\n")
cat("C. CORE VERIFY CRITERION -- AIC, BIC, OFV TABULATED FOR *EACH* CANDIDATE\n")
cat("=====================================================================\n")
for (m in c("OFV (-2 log-likelihood)", "AIC", "BIC")) {
  ok(paste0("row present: ", m), sum(s$metric == m) == 1)
  ok(paste0(m, " has a 1-compartment value"), !is.na(g(m, "est_1cpt")),
     format(g(m, "est_1cpt")))
  ok(paste0(m, " has a 2-compartment value"), !is.na(g(m, "est_2cpt")),
     format(g(m, "est_2cpt")))
}

cat("\n=====================================================================\n")
cat("D. TABULATED VALUES MATCH THE UPSTREAM FIT RESULTS (independent read)\n")
cat("=====================================================================\n")
r1 <- read.csv(file.path(dir1, "structural_1cpt_fit_results.csv"))
r2 <- read.csv(file.path(dir2, "structural_2cpt_fit_results.csv"))
u <- function(r, k, col = "estimate") {
  i <- which(r$parameter == k); if (length(i) != 1) NA_real_ else as.numeric(r[[col]][i])
}
map <- list(c("OFV (-2 log-likelihood)", "OFV"), c("AIC", "AIC"), c("BIC", "BIC"),
            c("SSR (sum of squared log residuals)", "SSR"),
            c("sigma_log (residual SD, log scale)", "sigma_log"),
            c("OFV (NONMEM convention, constants dropped)", "OFV_NONMEM"))
for (m in map) {
  ok(sprintf("1-cpt %s matches upstream", m[1]), near(g(m[1], "est_1cpt"), u(r1, m[2])),
     sprintf("%.6f vs %.6f", g(m[1], "est_1cpt"), u(r1, m[2])))
  ok(sprintf("2-cpt %s matches upstream", m[1]), near(g(m[1], "est_2cpt"), u(r2, m[2])),
     sprintf("%.6f vs %.6f", g(m[1], "est_2cpt"), u(r2, m[2])))
}

cat("\n=====================================================================\n")
cat("E. FIT STATISTICS RE-DERIVED FROM THE PREDICTION FILES (not trusted)\n")
cat("=====================================================================\n")
p1 <- read.csv(file.path(dir1, "structural_1cpt_predictions.csv"))
p2 <- read.csv(file.path(dir2, "structural_2cpt_predictions.csv"))
der <- function(pred, npar) {
  n <- nrow(pred); ssr <- sum(log(pred$DV / pred$IPRED)^2)
  ofv <- n * (log(2 * pi) + log(ssr / n) + 1)
  list(n = n, ssr = ssr, sigma = sqrt(ssr / n), ofv = ofv,
       aic = ofv + 2 * npar, bic = ofv + log(n) * npar)
}
D1 <- der(p1, u(r1, "n_parameters")); D2 <- der(p2, u(r2, "n_parameters"))
ok("1-cpt SSR re-derived from log(DV/IPRED)", near(g("SSR (sum of squared log residuals)", "est_1cpt"), D1$ssr))
ok("2-cpt SSR re-derived from log(DV/IPRED)", near(g("SSR (sum of squared log residuals)", "est_2cpt"), D2$ssr))
ok("1-cpt OFV = n*(log(2pi)+log(SSR/n)+1)", near(g("OFV (-2 log-likelihood)", "est_1cpt"), D1$ofv))
ok("2-cpt OFV = n*(log(2pi)+log(SSR/n)+1)", near(g("OFV (-2 log-likelihood)", "est_2cpt"), D2$ofv))
ok("1-cpt AIC = OFV + 2p", near(g("AIC", "est_1cpt"), D1$aic))
ok("2-cpt AIC = OFV + 2p", near(g("AIC", "est_2cpt"), D2$aic))
ok("1-cpt BIC = OFV + log(n)p", near(g("BIC", "est_1cpt"), D1$bic))
ok("2-cpt BIC = OFV + log(n)p", near(g("BIC", "est_2cpt"), D2$bic))
ok("1-cpt sigma_log = sqrt(SSR/n)", near(g("sigma_log (residual SD, log scale)", "est_1cpt"), D1$sigma))
ok("2-cpt sigma_log = sqrt(SSR/n)", near(g("sigma_log (residual SD, log scale)", "est_2cpt"), D2$sigma))
ok("tabulated n_obs matches the prediction files", g("Observations fitted", "est_1cpt") == nrow(p1) &&
     g("Observations fitted", "est_2cpt") == nrow(p2), sprintf("%d / %d", nrow(p1), nrow(p2)))
ok("tabulated n_subjects matches the prediction files",
   g("Subjects", "est_1cpt") == length(unique(p1$ID)), sprintf("%d", length(unique(p1$ID))))

cat("\n=====================================================================\n")
cat("F. PARAMETER ESTIMATES TABULATED SIDE-BY-SIDE (task rule 1)\n")
cat("=====================================================================\n")
pmap <- list(list("CL (clearance)", "CL", "CL"),
             list("V1 (central volume)", "V", "V1"),
             list("Q (intercompartmental clearance)", NA, "Q"),
             list("V2 (peripheral volume)", NA, "V2"),
             list("KA (absorption rate constant)", "KA", "KA"),
             list("F_SC (SC bioavailability)", "F_SC", "F_SC"))
for (pm in pmap) {
  m <- pm[[1]]; k1 <- pm[[2]]; k2 <- pm[[3]]
  ok(paste("parameter row present:", m), sum(s$metric == m) == 1)
  if (!is.na(k1)) {
    ok(paste("1-cpt estimate matches upstream:", m), near(g(m, "est_1cpt"), u(r1, k1)),
       sprintf("%.6f", u(r1, k1)))
    ok(paste("1-cpt SE matches upstream:", m), near(g(m, "se_1cpt"), u(r1, k1, "se")))
    ok(paste("1-cpt RSE%% matches upstream:", m), near(g(m, "rse_pct_1cpt"), u(r1, k1, "rse_pct")))
  } else {
    ok(paste("1-cpt cell correctly blank (parameter does not exist):", m),
       is.na(g(m, "est_1cpt")))
  }
  ok(paste("2-cpt estimate matches upstream:", m), near(g(m, "est_2cpt"), u(r2, k2)),
     sprintf("%.6f", u(r2, k2)))
  ok(paste("2-cpt SE matches upstream:", m), near(g(m, "se_2cpt"), u(r2, k2, "se")))
  ok(paste("2-cpt RSE%% matches upstream:", m), near(g(m, "rse_pct_2cpt"), u(r2, k2, "rse_pct")))
}
# derived parameters
ok("Vss row: 1-cpt Vss equals the 1-cpt V", near(g("Vss (steady-state volume)", "est_1cpt"), u(r1, "V")))
ok("Vss row: 2-cpt Vss matches upstream", near(g("Vss (steady-state volume)", "est_2cpt"), u(r2, "Vss")))
ok("2-cpt Vss equals V1 + V2 (internal consistency of the upstream fit)",
   near(u(r2, "Vss"), u(r2, "V1") + u(r2, "V2")))
ok("terminal half-life row uses 1-cpt t_half vs 2-cpt t_half_beta",
   near(g("Terminal half-life", "est_1cpt"), u(r1, "t_half")) &&
     near(g("Terminal half-life", "est_2cpt"), u(r2, "t_half_beta")))

cat("\n=====================================================================\n")
cat("G. DELTA COLUMN AND MODEL-SELECTION ARITHMETIC\n")
cat("=====================================================================\n")
both <- !is.na(s$est_1cpt) & !is.na(s$est_2cpt)
ok("delta = est_2cpt - est_1cpt wherever both are present",
   all(abs(s$delta_2cpt_minus_1cpt[both] - (s$est_2cpt[both] - s$est_1cpt[both])) < 1e-9),
   sprintf("%d rows checked", sum(both)))
dOFV <- g("dOFV (2cpt - 1cpt)", "delta_2cpt_minus_1cpt")
dAIC <- g("dAIC (2cpt - 1cpt)", "delta_2cpt_minus_1cpt")
dBIC <- g("dBIC (2cpt - 1cpt)", "delta_2cpt_minus_1cpt")
dfL  <- g("LRT degrees of freedom", "delta_2cpt_minus_1cpt")
pL   <- g("LRT chi-square p-value", "delta_2cpt_minus_1cpt")
ok("dOFV equals the tabulated OFV difference",
   near(dOFV, g("OFV (-2 log-likelihood)", "est_2cpt") - g("OFV (-2 log-likelihood)", "est_1cpt")),
   sprintf("%+.4f", dOFV))
ok("dAIC equals the tabulated AIC difference",
   near(dAIC, g("AIC", "est_2cpt") - g("AIC", "est_1cpt")), sprintf("%+.4f", dAIC))
ok("dBIC equals the tabulated BIC difference",
   near(dBIC, g("BIC", "est_2cpt") - g("BIC", "est_1cpt")), sprintf("%+.4f", dBIC))
ok("LRT df equals the parameter-count difference",
   dfL == u(r2, "n_parameters") - u(r1, "n_parameters"), sprintf("df = %g", dfL))
ok("LRT p-value = pchisq(-dOFV, df, lower=FALSE)",
   near(pL, pchisq(-dOFV, df = dfL, lower.tail = FALSE), 1e-6), sprintf("p = %.3g", pL))
wa <- c(g("Akaike weight", "est_1cpt"), g("Akaike weight", "est_2cpt"))
ok("Akaike weights sum to 1", near(sum(wa), 1), sprintf("%.3g + %.6f", wa[1], wa[2]))
ok("AIC evidence ratio = exp(|dAIC|/2)",
   near(g("AIC evidence ratio (favoured / other)", "delta_2cpt_minus_1cpt"), exp(0.5 * abs(dAIC)), 1e-6))
ok("dAIC = dOFV + 2*(dp)", near(dAIC, dOFV + 2 * dfL))
ok("dBIC = dOFV + log(n)*(dp)", near(dBIC, dOFV + log(nrow(p1)) * dfL))
ok("all three criteria point the same way (a genuine, not manufactured, agreement)",
   dOFV < 0 && dAIC < 0 && dBIC < 0)

cat("\n=====================================================================\n")
cat("H. IDENTIFIABILITY VALUES RE-DERIVED FROM THE CORRELATION MATRICES\n")
cat("=====================================================================\n")
cmread <- function(p) { d <- read.csv(p, check.names = FALSE)
                        m <- as.matrix(d[, -1, drop = FALSE]); rownames(m) <- d[[1]]; m }
cm1 <- cmread(file.path(dir1, "structural_1cpt_correlation.csv"))
cm2 <- cmread(file.path(dir2, "structural_2cpt_correlation.csv"))
cnd <- function(m) { e <- eigen(m, symmetric = TRUE)$values; max(e) / min(e) }
mx  <- function(m) { mm <- m; diag(mm) <- 0; max(abs(mm)) }
ok("1-cpt condition number = eigenvalue ratio of the correlation matrix on disk",
   near(g("Condition number (correlation-matrix eigenvalue ratio)", "est_1cpt"), cnd(cm1), 1e-6),
   sprintf("%.4f", cnd(cm1)))
ok("2-cpt condition number = eigenvalue ratio of the correlation matrix on disk",
   near(g("Condition number (correlation-matrix eigenvalue ratio)", "est_2cpt"), cnd(cm2), 1e-6),
   sprintf("%.4f", cnd(cm2)))
ok("1-cpt max |off-diagonal correlation| re-derived",
   near(g("Max |off-diagonal parameter correlation|", "est_1cpt"), mx(cm1), 1e-6), sprintf("%.4f", mx(cm1)))
ok("2-cpt max |off-diagonal correlation| re-derived",
   near(g("Max |off-diagonal parameter correlation|", "est_2cpt"), mx(cm2), 1e-6), sprintf("%.4f", mx(cm2)))
ok("both correlation matrices are symmetric with unit diagonal",
   max(abs(cm1 - t(cm1))) < 1e-9 && max(abs(cm2 - t(cm2))) < 1e-9 &&
     all(abs(diag(cm1) - 1) < 1e-12) && all(abs(diag(cm2) - 1) < 1e-12))
ok("worst structural RSE re-derived from the upstream results files",
   near(g("Worst RSE across structural parameters", "est_1cpt"),
        max(r1$rse_pct[r1$parameter %in% c("CL", "V", "KA", "F_SC")], na.rm = TRUE)) &&
     near(g("Worst RSE across structural parameters", "est_2cpt"),
          max(r2$rse_pct[r2$parameter %in% c("CL", "V1", "Q", "V2", "KA", "F_SC")], na.rm = TRUE)))

cat("\n=====================================================================\n")
cat("I. RESIDUAL-BIAS TABLE RECOMPUTED FROM THE PREDICTION FILES\n")
cat("=====================================================================\n")
bw <- read.csv(f_bia, check.names = FALSE)
ok("residual-bias file has one row per route x time bin", nrow(bw) == 15,
   sprintf("%d rows", nrow(bw)))
ok("residual-bias file carries both candidates plus a comparison column",
   all(c("mean_log_resid_1cpt", "mean_log_resid_2cpt", "abs_bias_reduction") %in% names(bw)))
tb <- c(0, 0.25, 1, 3, 7, 14, 28, 56, Inf)
recomp <- function(p) p %>% mutate(TBIN = cut(TIME_DAY, tb)) %>%
  group_by(PLANNED_ROUTE, TBIN) %>% summarise(m = mean(log(DV / IPRED)), n = n(), .groups = "drop")
R1 <- recomp(p1); R2 <- recomp(p2)
j <- bw %>% left_join(R1, by = c("PLANNED_ROUTE", "TBIN")) %>%
  left_join(R2, by = c("PLANNED_ROUTE", "TBIN"), suffix = c("_1", "_2"))
ok("every 1-cpt bias bin reproduces from the prediction file",
   max(abs(j$mean_log_resid_1cpt - j$m_1)) < 1e-10,
   sprintf("max diff %.2e", max(abs(j$mean_log_resid_1cpt - j$m_1))))
ok("every 2-cpt bias bin reproduces from the prediction file",
   max(abs(j$mean_log_resid_2cpt - j$m_2)) < 1e-10,
   sprintf("max diff %.2e", max(abs(j$mean_log_resid_2cpt - j$m_2))))
ok("bin counts reproduce", all(bw$n == j$n_1) && all(bw$n == j$n_2))
ok("bin counts sum to the fitted observation count", sum(bw$n) == nrow(p1),
   sprintf("%d", sum(bw$n)))
ok("abs_bias_reduction = |1cpt| - |2cpt|",
   max(abs(bw$abs_bias_reduction - (abs(bw$mean_log_resid_1cpt) - abs(bw$mean_log_resid_2cpt)))) < 1e-12)
ok("summary's 'observations better predicted' counts reproduce",
   g("Observations better predicted by this model", "est_1cpt") ==
     sum(abs(log(p1$DV / p1$IPRED)) < abs(log(p2$DV / p2$IPRED))) &&
     g("Observations better predicted by this model", "est_2cpt") ==
     sum(abs(log(p2$DV / p2$IPRED)) < abs(log(p1$DV / p1$IPRED))),
   sprintf("%g vs %g of %d",
           g("Observations better predicted by this model", "est_1cpt"),
           g("Observations better predicted by this model", "est_2cpt"), nrow(p1)))

cat("\n=====================================================================\n")
cat("J. GoF DIAGNOSTICS COMPILED (verify criterion 2, task rule 2)\n")
cat("=====================================================================\n")
# The PDF has FlateDecode streams and embedded nul bytes, so it is scanned
# as raw bytes -- rawToChar() on the whole file would error.
raw <- readBin(f_pdf, "raw", file.info(f_pdf)$size)
hdr <- rawToChar(raw[1:8])
ok("PDF has a valid header", grepl("^%PDF-", hdr), hdr)
ok("PDF is terminated (%%EOF present)",
   grepl("%%EOF", rawToChar(tail(raw, 64)), fixed = TRUE))
# "/Type /Page /Parent" matches page objects only, not the /Pages catalog
npage <- length(grepRaw("/Type /Page /Parent", raw, all = TRUE, fixed = TRUE))
ok("PDF contains 15 pages", npage == 15, sprintf("%d pages", npage))

pngdir <- file.path(outdir, "pages_png")
want <- c("01_headline", "02_parameter_table", "02b_identifiability_table",
          "03_obs_vs_pred_linear", "04_obs_vs_pred_loglog",
          "05_obs_vs_pred_by_dose", "06_wres_vs_pred", "07_wres_vs_time",
          "08_qq_and_histogram", "09_abs_wres", "10_bias_by_timebin",
          "11_paired_improvement", "12_conc_time", "13_identifiability",
          "14_comparability_provenance")
ok("page count matches the number of rendered page images",
   npage == length(want), sprintf("%d vs %d", npage, length(want)))
for (w in want) {
  fp <- file.path(pngdir, paste0(w, ".png"))
  good <- file.exists(fp) && file.info(fp)$size > 10000
  dims <- ""
  if (file.exists(fp)) {
    h <- readBin(fp, "raw", 24)
    sig <- identical(as.integer(h[1:4]), c(137L, 80L, 78L, 71L))
    wpx <- sum(as.integer(h[17:20]) * 256^(3:0))
    hpx <- sum(as.integer(h[21:24]) * 256^(3:0))
    good <- good && sig && wpx == 1650 && hpx == 1275
    dims <- sprintf("%dx%d, %.0f KB", wpx, hpx, file.info(fp)$size / 1024)
  }
  ok(paste("page image rendered:", w), good, dims)
}
# The two rules name specific plot types; confirm the underlying data for
# each is present and finite FOR EACH CANDIDATE.
for (nm in c("1-compartment", "2-compartment")) {
  pp <- if (nm == "1-compartment") p1 else p2
  ok(paste0("obs-vs-pred data complete for ", nm),
     all(is.finite(pp$DV)) && all(is.finite(pp$IPRED)) && all(pp$IPRED > 0) &&
       nrow(pp) == 1103, sprintf("%d obs/pred pairs", nrow(pp)))
  ok(paste0("residual data complete for ", nm),
     all(is.finite(pp$LOGRES)) && all(is.finite(pp$WRES)) && nrow(pp) == 1103,
     sprintf("WRES range %.2f to %.2f", min(pp$WRES), max(pp$WRES)))
  ok(paste0("WRES is LOGRES scaled by that model's own sigma_log for ", nm),
     max(abs(pp$WRES - pp$LOGRES / (if (nm == "1-compartment") u(r1, "sigma_log") else u(r2, "sigma_log")))) < 1e-10)
}

cat("\n=====================================================================\n")
cat("K. COMPARABILITY -- AIC/BIC/OFV MUST NOT BE COMPARED ACROSS DIFFERENT DATA\n")
cat("=====================================================================\n")
o1 <- readRDS(file.path(dir1, "structural_1cpt_fit.rds"))
o2 <- readRDS(file.path(dir2, "structural_2cpt_fit.rds"))
ok("both fits used the same source dataset", identical(o1$data_file, o2$data_file))
ok("both fits used the same objective / error model", identical(o1$error_model, o2$error_model))
ok("both fits used the same BLQ rule", identical(o1$blq_method, o2$blq_method))
ok("both fits used the same time units", identical(o1$time_units, o2$time_units))
ok("prediction files are row-aligned and share an identical DV vector",
   identical(p1$ID, p2$ID) && identical(p1$TIME_HR, p2$TIME_HR) && max(abs(p1$DV - p2$DV)) == 0)
ok("n_obs identical across candidates", nrow(p1) == nrow(p2))
ok("provenance file records the comparability checks and shows no FAIL",
   file.exists(f_prv) && !any(grepl("\\[FAIL\\]", readLines(f_prv, warn = FALSE))))

cat("\n=====================================================================\n")
cat("L. THIS TASK DID NOT MODIFY ITS UPSTREAM INPUTS\n")
cat("=====================================================================\n")
own <- list.files(outdir, recursive = TRUE)
ok("no structural_comparison output was written into an upstream task folder",
   length(list.files(dir1, pattern = "structural_comparison")) == 0 &&
     length(list.files(dir2, pattern = "structural_comparison")) == 0)
ok("all outputs live under workspace/structural_comparison/", length(own) >= 5,
   sprintf("%d files", length(own)))

cat("\n=====================================================================\n")
cat(sprintf("RESULT: %d PASS, %d FAIL\n", npass, nfail))
cat("=====================================================================\n")
quit(status = if (nfail == 0) 0 else 1)
