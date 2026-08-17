## =====================================================================
## structural_model_review -- SELF-ASSESSMENT
##
## Run as a SEPARATE PROCESS. Reads only files that exist ON DISK; it
## does not import any object from build_review.R. Every number quoted in
## the review deliverables is re-checked against the upstream CSVs, and
## every derivation performed by this task is recomputed independently.
##
## Verify criteria (from tasks.json):
##   "AIC/BIC/OFV comparison and GoF diagnostics presented; reviewer
##    decision and rationale recorded"
## Rules:
##   1. Present AIC, BIC, OFV, parameter estimates and GoF plots
##   2. Summarise RSE and condition number for each model
##   3. Reviewer selects model; decision + rationale in signoff file
##   4. ESCALATE.txt written to workspace/ (not the task subfolder)
## =====================================================================

ROOT <- "C:/Projects/PMX agent project"
CMP  <- file.path(ROOT, "workspace", "structural_comparison")
OUT  <- file.path(ROOT, "workspace", "structural_model_review")
WS   <- file.path(ROOT, "workspace")

np <- 0L; nf <- 0L
chk <- function(ok, what, detail = "") {
  ok <- isTRUE(ok)
  if (ok) np <<- np + 1L else nf <<- nf + 1L
  cat(sprintf("  [%s] %-64s %s\n", if (ok) "PASS" else "FAIL", what, detail))
}

cat("=== structural_model_review :: SELF-ASSESSMENT ===\n")
cat(R.version.string, "\n\n")

## ---------------------------------------------------------------------
cat("--- 1. Required outputs exist and are non-trivial ---\n")
f_pdf  <- file.path(OUT, "structural_model_review_report.pdf")
f_sign <- file.path(OUT, "structural_model_review_signoff.md")
f_esc  <- file.path(WS,  "ESCALATE.txt")
f_prov <- file.path(OUT, "structural_model_review_provenance.txt")

chk(file.exists(f_pdf),  "produces: structural_model_review_report.pdf",
    if (file.exists(f_pdf)) sprintf("%d bytes", file.info(f_pdf)$size) else "MISSING")
chk(file.exists(f_sign), "produces: structural_model_review_signoff.md",
    if (file.exists(f_sign)) sprintf("%d bytes", file.info(f_sign)$size) else "MISSING")
chk(file.exists(f_prov), "provenance file written", "")
chk(file.exists(f_pdf) && file.info(f_pdf)$size > 5e5, "PDF is substantial (> 500 kB)", "")

## ---------------------------------------------------------------------
cat("\n--- 2. Rule 4: ESCALATE.txt in workspace/, NOT the task subfolder ---\n")
chk(file.exists(f_esc), "workspace/ESCALATE.txt exists", f_esc)
chk(!file.exists(file.path(OUT, "ESCALATE.txt")),
    "ESCALATE.txt NOT written into the task subfolder", "rule 4 is explicit about location")
esc <- if (file.exists(f_esc)) readLines(f_esc, warn = FALSE) else character(0)
esct <- paste(esc, collapse = "\n")
chk(grepl("DECISION NEEDED", esct, fixed = TRUE), "ESCALATE states the decision needed", "")
chk(grepl("FACTORS THAT MATTER", esct, fixed = TRUE), "ESCALATE states the factors that matter", "")
chk(grepl("CONSIDERED", esct, fixed = TRUE), "ESCALATE states what was considered", "")
chk(grepl("FAVOURING THE 1-COMPARTMENT", esct, fixed = TRUE) &&
    grepl("FAVOURING THE 2-COMPARTMENT", esct, fixed = TRUE),
    "ESCALATE presents BOTH sides, not just the conclusion", "protocol: full decision landscape")
chk(grepl("OVERRIDE", esct, fixed = TRUE), "ESCALATE offers an override path", "")

## ---------------------------------------------------------------------
cat("\n--- 3. Task NOT marked passed; ANALYSIS_COMPLETE not written ---\n")
tj <- paste(readLines(file.path(ROOT, "task_library", "tasks.json"), warn = FALSE), collapse = "\n")
blk <- regmatches(tj, regexpr('"task_id":\\s*"structural_model_review".*?\\}', tj))
chk(length(blk) == 1 && grepl('"passes":\\s*false', blk),
    "structural_model_review still passes: false", "outer loop must halt for human")
chk(!file.exists(file.path(WS, "ANALYSIS_COMPLETE.txt")),
    "ANALYSIS_COMPLETE.txt NOT written", "not all tasks are complete")

## ---------------------------------------------------------------------
cat("\n--- 4. Upstream values: every number quoted must match the source CSV ---\n")
S <- read.csv(file.path(CMP, "structural_comparison_summary.csv"),
              stringsAsFactors = FALSE, check.names = FALSE)
B <- read.csv(file.path(CMP, "structural_comparison_residual_bias.csv"),
              stringsAsFactors = FALSE, check.names = FALSE)
gv <- function(sec, met, col, units = NULL) {
  r <- S[S$section == sec & S$metric == met, , drop = FALSE]
  if (!is.null(units)) r <- r[r$units == units, , drop = FALSE]
  if (nrow(r) != 1L) stop("ambiguous: ", sec, " / ", met)
  r[[col]]
}
FS <- "Fit statistic"; MS <- "Model selection"; SP <- "Structural parameter"
DP <- "Derived parameter"; ID <- "Identifiability"; EC <- "Estimation / convergence"
DS <- "Dataset (identical for both)"; RB <- "Residual bias"

sgn <- paste(readLines(f_sign, warn = FALSE), collapse = "\n")
has <- function(s) grepl(s, sgn, fixed = TRUE)

## fit statistics (rule 1)
chk(has("2383.549") && has("2345.743"), "signoff quotes both OFV values", "2383.549 / 2345.743")
chk(has("2393.549") && has("2359.743"), "signoff quotes both AIC values", "2393.549 / 2359.743")
chk(has("2418.578") && has("2394.784"), "signoff quotes both BIC values", "2418.578 / 2394.784")
chk(has("-37.806") || has("−37.806"), "signoff quotes dOFV", "")
chk(has("-33.806") || has("−33.806"), "signoff quotes dAIC", "")
chk(has("-23.794") || has("−23.794"), "signoff quotes dBIC", "")

fmt3 <- function(x) formatC(x, format = "f", digits = 3)
chk(fmt3(gv(FS,"OFV (-2 log-likelihood)","est_1cpt")) == "2383.549", "OFV 1-cpt matches source CSV", "")
chk(fmt3(gv(FS,"OFV (-2 log-likelihood)","est_2cpt")) == "2345.743", "OFV 2-cpt matches source CSV", "")
chk(fmt3(gv(FS,"AIC","est_1cpt")) == "2393.549" && fmt3(gv(FS,"AIC","est_2cpt")) == "2359.743",
    "AIC values match source CSV", "")
chk(fmt3(gv(FS,"BIC","est_1cpt")) == "2418.578" && fmt3(gv(FS,"BIC","est_2cpt")) == "2394.784",
    "BIC values match source CSV", "")

## parameter estimates (rule 1)
pars <- c("CL (clearance)","V1 (central volume)","Q (intercompartmental clearance)",
          "V2 (peripheral volume)","KA (absorption rate constant)","F_SC (SC bioavailability)")
ok <- TRUE
for (p in pars) {
  e2 <- gv(SP, p, "est_2cpt")
  if (!is.na(e2) && !has(formatC(e2, format = "f", digits = 4))) ok <- FALSE
}
chk(ok, "signoff quotes every 2-cpt parameter estimate to 4 dp", "CL,V1,Q,V2,KA,F_SC")

## identifiability (rule 2)
chk(has("59.87") && has("48.10"), "signoff reports condition number for EACH model", "rule 2")
chk(has("0.952") && has("0.916"), "signoff reports max |correlation| for each model", "")
chk(has("28.8%") && has("20.2%"), "signoff reports RSE for the peripheral parameters", "rule 2")
chk(has("7.8%") && has("4.7%"), "signoff reports RSE for CL in both models", "")
chk(fmt3(gv(ID,"Condition number (correlation-matrix eigenvalue ratio)","est_1cpt")) == "59.873" &&
    fmt3(gv(ID,"Condition number (correlation-matrix eigenvalue ratio)","est_2cpt")) == "48.103",
    "condition numbers match source CSV", "")

## ---------------------------------------------------------------------
cat("\n--- 5. Derivations performed in THIS task, recomputed independently ---\n")
dOFV <- gv(MS,"dOFV (2cpt - 1cpt)","delta_2cpt_minus_1cpt")
nobs <- gv(DS,"Observations fitted","est_1cpt")
nsub <- gv(DS,"Subjects","est_1cpt")
dp   <- gv(EC,"Number of parameters estimated (incl. sigma)","est_2cpt") -
        gv(EC,"Number of parameters estimated (incl. sigma)","est_1cpt")

dbic_obs <- dOFV + log(nobs) * dp
dbic_sub <- dOFV + log(nsub) * dp
chk(abs(dbic_obs - gv(MS,"dBIC (2cpt - 1cpt)","delta_2cpt_minus_1cpt")) < 1e-9,
    "dBIC at n = 1103 obs reproduces the upstream dBIC", sprintf("%.4f", dbic_obs))
chk(abs(dbic_sub - (-28.851)) < 5e-3, "dBIC at n = 88 subjects = -28.851 as claimed",
    sprintf("recomputed %.4f", dbic_sub))
chk(dbic_sub < 0, "the BIC conclusion is robust to the effective-sample-size choice", "still favours 2-cpt")
chk(has("-28.851") || has("−28.851"), "signoff records the BIC sensitivity result", "")

## route attribution
iv <- B[B$PLANNED_ROUTE == "IV", ]; sc <- B[B$PLANNED_ROUTE == "SC", ]
chk(sum(iv$n) == 88,   "IV observation count = 88",   sprintf("%d", sum(iv$n)))
chk(sum(sc$n) == 1015, "SC observation count = 1015", sprintf("%d", sum(sc$n)))
chk(sum(iv$n) + sum(sc$n) == nobs, "IV + SC = total observations fitted", sprintf("%d", nobs))
chk(sum(iv$favors == "2-cpt") == 5 && sum(iv$favors == "1-cpt") == 2,
    "IV bins: 5 favour 2-cpt, 2 favour 1-cpt", "as stated in the review")
chk(sum(sc$favors == "2-cpt") == 3 && sum(sc$favors == "1-cpt") == 5,
    "SC bins: 3 favour 2-cpt, 5 favour 1-cpt", "the key caveat -- must be stated honestly")
chk(has("3 of 8 SC bins favour the 2-cpt model, 5 favour the 1-cpt"),
    "signoff states the SC mixed result explicitly", "not buried")
chk(abs(100*sum(iv$n)/nobs - 8.0) < 0.1, "IV is 8.0% of the data as claimed", "")

## the SC bins where 2-cpt is WORSE must be correctly identified
worse <- sc$TBIN[sc$favors == "1-cpt" & abs(sc$mean_log_resid_2cpt) > abs(sc$mean_log_resid_1cpt)]
chk(all(c("(7,14]","(14,28]") %in% worse),
    "(7,14] and (14,28] SC bins are genuinely worse under 2-cpt", paste(worse, collapse = " "))

## paired per-observation counts
chk(gv(RB,"Observations better predicted by this model","est_2cpt") == 578 &&
    gv(RB,"Observations better predicted by this model","est_1cpt") == 525,
    "paired per-observation split is 578 / 525", "")
chk(has("578") && has("525"), "signoff records the paired per-observation split", "")

## Q Wald robustness
rse_Q <- gv(SP,"Q (intercompartmental clearance)","rse_pct_2cpt")
zq    <- 100 / rse_Q
chk(abs(zq - 3.476) < 5e-3, "Wald z for Q = 3.48", sprintf("recomputed %.4f", zq))
chk(abs(zq/qnorm(0.975) - 1.773) < 5e-3, "SE inflation tolerance = x1.77",
    sprintf("recomputed %.4f", zq/qnorm(0.975)))
chk(has("1.77"), "signoff records the SE-inflation bound", "")

## half-life ratio
t1 <- gv(DP,"Terminal half-life","est_1cpt"); t2 <- gv(DP,"Terminal half-life","est_2cpt")
chk(abs(t2/t1 - 1.5837) < 1e-3, "terminal half-life ratio = 1.58", sprintf("%.4f", t2/t1))
chk(has("1.58"), "signoff records the half-life factor", "")

## Vss comparison
chk(abs(1 - gv(DP,"Vss (steady-state volume)","est_1cpt")/gv(DP,"Vss (steady-state volume)","est_2cpt") - 0.2954) < 1e-3,
    "1-cpt finds 30% less distribution volume", "")

## ---------------------------------------------------------------------
cat("\n--- 6. Rule 3: reviewer decision and rationale recorded ---\n")
chk(has("RECOMMENDED DECISION") || has("Decision"), "signoff has a decision section", "")
chk(has("2-COMPARTMENT"), "signoff names the selected model", "")
chk(has("Rationale") || has("rationale") || has("## 5. Rationale for the recommendation"),
    "signoff has a rationale section", "")
chk(has("AWAITING HUMAN SIGN-OFF"), "signoff marks the decision as NOT yet in force", "")
chk(has("Signature"), "signoff has a signature block for the human reviewer", "")
chk(has("OVERRIDE"), "signoff offers the reviewer an override option", "rule 3: REVIEWER selects")
chk(has("C1") && has("C2") && has("C3") && has("C4"), "signoff records the attached conditions", "")
chk(has("Explicitly NOT settled") || has("NOT settled by this sign-off"),
    "signoff bounds what the decision does not cover", "")
chk(has("28.8%") && has("8 subjects"), "signoff states the cost of the recommendation", "not one-sided")

## ---------------------------------------------------------------------
cat("\n--- 7. PDF structure ---\n")
raw <- readBin(f_pdf, "raw", file.info(f_pdf)$size)
hdr <- rawToChar(raw[1:8])
chk(grepl("^%PDF-", hdr), "PDF header present", hdr)
tl <- rawToChar(raw[(length(raw) - 40):length(raw)])
chk(grepl("%%EOF", tl, fixed = TRUE), "PDF trailer %%EOF present", "")
## Count page objects on the RAW bytes: a PDF contains compressed streams with
## embedded nuls, so rawToChar() on the whole file is not safe. "/Type /Page
## /Parent" matches page objects only, not the "/Type /Pages" page-tree node.
npage <- length(grepRaw("/Type /Page /Parent", raw, all = TRUE, fixed = TRUE))
chk(npage == 26, "PDF contains 26 page objects", sprintf("counted %d", npage))

pd <- file.path(OUT, "pages_png")
pngs <- sort(list.files(pd, pattern = "\\.png$", full.names = TRUE))
chk(length(pngs) == 26, "26 page PNGs rendered for visual inspection", sprintf("%d files", length(pngs)))
sig_ok <- TRUE; dim_ok <- TRUE
for (f in pngs) {
  r <- readBin(f, "raw", 33)
  if (!identical(as.integer(r[1:8]), c(137L,80L,78L,71L,13L,10L,26L,10L))) sig_ok <- FALSE
  w <- sum(as.integer(r[17:20]) * 256^(3:0)); h <- sum(as.integer(r[21:24]) * 256^(3:0))
  if (w != 1650 || h != 1275) dim_ok <- FALSE
}
chk(sig_ok, "every page PNG has a valid PNG signature", "")
chk(dim_ok, "every page PNG is 1650 x 1275", "")

## rule 1: GoF plots must actually be present, one per upstream diagnostic page
up <- sort(sub("\\.png$", "", list.files(file.path(CMP, "pages_png"), pattern = "\\.png$")))
carried <- sort(sub("\\.png$", "", sub("^\\d+_gof_", "", grep("_gof_", basename(pngs), value = TRUE))))
chk(length(up) == 15, "upstream compiled 15 diagnostic pages", sprintf("%d", length(up)))
chk(identical(carried, up),
    "ALL 15 upstream GoF pages are carried into the review report", "rule 1")
chk(length(setdiff(up, carried)) == 0, "no upstream diagnostic page was dropped",
    if (length(setdiff(up, carried))) paste(setdiff(up, carried), collapse = " ") else "none missing")

## review-authored pages
rev_pages <- grep("_gof_", basename(pngs), value = TRUE, invert = TRUE)
chk(length(rev_pages) == 11, "11 review-authored pages precede the GoF pages", sprintf("%d", length(rev_pages)))

## ---------------------------------------------------------------------
cat("\n--- 8. Context discipline ---\n")
bs <- paste(readLines(file.path(OUT, "build_review.R"), warn = FALSE), collapse = "\n")
chk(!grepl("_leaked", bs, fixed = TRUE), "build script reads NO *_leaked artifacts", "")
chk(!grepl("structural_1cpt_fit/", bs, fixed = TRUE) &&
    !grepl("structural_2cpt_fit/", bs, fixed = TRUE),
    "build script reads only structural_comparison (its declared depends_on)", "")

## The authoritative record of what was actually opened is the provenance
## INPUT FILES block, not a string-scan of the source (the scripts legitimately
## mention "_leaked" and "nls.lm" as prose).
pv <- readLines(f_prov, warn = FALSE)
inp <- pv[seq(grep("=== INPUT FILES", pv)[1] + 1,
              grep("=== REVIEW DERIVATION 1", pv)[1] - 1)]
inp <- trimws(inp)
inp <- inp[grepl("bytes\\)$", inp)]        # file entries only, not the row-count summary line
chk(!any(grepl("_leaked", inp)), "no *_leaked artifact appears in the input inventory",
    sprintf("%d inputs logged", length(inp)))
chk(all(grepl("^structural_comparison", inp)),
    "every logged input comes from structural_comparison", paste(sub(" .*", "", inp), collapse = " "))

## "no re-fitting" = the estimation machinery is never loaded or invoked.
chk(!grepl("library\\(\\s*(mrgsolve|minpack\\.lm)", bs) && !grepl("nls\\.lm\\s*\\(", bs),
    "no re-fitting in this task", "review task compiles, does not estimate")

## ---------------------------------------------------------------------
cat(sprintf("\n=== RESULT: %d PASS, %d FAIL (of %d checks) ===\n", np, nf, np + nf))
if (nf > 0) quit(status = 1) else quit(status = 0)
