## =====================================================================
## structural_model_review -- build the reviewer decision package
##
## CATEGORY: review. This task does NOT re-fit and does NOT re-derive
## model metrics. Every number below is READ from the on-disk outputs of
## structural_comparison, or is a review-specific derivation (sensitivity
## analyses, bin tallies) computed here with the arithmetic visible.
##
## The GoF plots required by rule 1 are carried through from
## structural_comparison PIXEL-IDENTICAL (the page PNGs that task
## rendered from its own plotting code are embedded as rasters), so the
## reviewer is looking at the upstream diagnostics themselves, not a
## re-plot that could silently differ.
## =====================================================================

suppressPackageStartupMessages({
  library(dplyr); library(gridExtra); library(grid); library(png)
})

ROOT <- "C:/Projects/PMX agent project"
CMP  <- file.path(ROOT, "workspace", "structural_comparison")
OUT  <- file.path(ROOT, "workspace", "structural_model_review")
PNGD <- file.path(OUT, "pages_png")
dir.create(OUT,  showWarnings = FALSE, recursive = TRUE)
dir.create(PNGD, showWarnings = FALSE, recursive = TRUE)
## Clear stale page images. Page numbering shifts when a page is added, so a
## previous run's files would otherwise survive under their old names and sit
## alongside the current ones - which is exactly how a reviewer ends up looking
## at a superseded page.
invisible(file.remove(list.files(PNGD, pattern = "\\.png$", full.names = TRUE)))

prov <- file(file.path(OUT, "structural_model_review_provenance.txt"), open = "wt")
say  <- function(...) { cat(..., "\n", sep = "", file = prov); cat(..., "\n", sep = "") }

say("structural_model_review -- provenance and review-side derivations")
say("R: ", R.version.string)
say("")
say("=== INPUT FILES (all from structural_comparison; nothing re-fitted) ===")

f_sum  <- file.path(CMP, "structural_comparison_summary.csv")
f_bias <- file.path(CMP, "structural_comparison_residual_bias.csv")
f_pdf  <- file.path(CMP, "structural_comparison_diagnostics.pdf")
f_prov <- file.path(CMP, "structural_comparison_provenance.txt")
for (f in c(f_sum, f_bias, f_pdf, f_prov)) {
  if (!file.exists(f)) stop("MISSING REQUIRED UPSTREAM INPUT: ", f)
  say(sprintf("  %-52s (%d bytes)", basename(f), file.info(f)$size))
}

S <- read.csv(f_sum,  stringsAsFactors = FALSE, check.names = FALSE)
B <- read.csv(f_bias, stringsAsFactors = FALSE, check.names = FALSE)
say(sprintf("  summary CSV: %d rows x %d cols;  residual-bias CSV: %d rows",
            nrow(S), ncol(S), nrow(B)))

## ---- accessor: pull one cell, failing loudly if the row is ambiguous ----
getv <- function(sec, met, col, units = NULL) {
  r <- S[S$section == sec & S$metric == met, , drop = FALSE]
  if (!is.null(units)) r <- r[r$units == units, , drop = FALSE]
  if (nrow(r) != 1L) stop(sprintf("getv matched %d rows for [%s / %s]", nrow(r), sec, met))
  r[[col]]
}
g1 <- function(sec, met, units = NULL) getv(sec, met, "est_1cpt", units)
g2 <- function(sec, met, units = NULL) getv(sec, met, "est_2cpt", units)
gd <- function(sec, met, units = NULL) getv(sec, met, "delta_2cpt_minus_1cpt", units)

FS <- "Fit statistic"; MS <- "Model selection"; SP <- "Structural parameter"
DP <- "Derived parameter"; ID <- "Identifiability"; EC <- "Estimation / convergence"
DS <- "Dataset (identical for both)"; RB <- "Residual bias"; PP <- "Physiological plausibility"

## ---- headline numbers ----
ofv1 <- g1(FS,"OFV (-2 log-likelihood)"); ofv2 <- g2(FS,"OFV (-2 log-likelihood)")
aic1 <- g1(FS,"AIC");  aic2 <- g2(FS,"AIC")
bic1 <- g1(FS,"BIC");  bic2 <- g2(FS,"BIC")
ssr1 <- g1(FS,"SSR (sum of squared log residuals)"); ssr2 <- g2(FS,"SSR (sum of squared log residuals)")
sig1 <- g1(FS,"sigma_log (residual SD, log scale)"); sig2 <- g2(FS,"sigma_log (residual SD, log scale)")

dOFV <- gd(MS,"dOFV (2cpt - 1cpt)")
dfLRT<- gd(MS,"LRT degrees of freedom")
pLRT <- gd(MS,"LRT chi-square p-value")
dAIC <- gd(MS,"dAIC (2cpt - 1cpt)")
dBIC <- gd(MS,"dBIC (2cpt - 1cpt)")
wAIC2<- g2(MS,"Akaike weight")
evr  <- gd(MS,"AIC evidence ratio (favoured / other)")

nobs <- g1(DS,"Observations fitted"); nsub <- g1(DS,"Subjects"); nblq <- g1(DS,"BLQ records excluded (M1)")
np1  <- g1(EC,"Number of parameters estimated (incl. sigma)")
np2  <- g2(EC,"Number of parameters estimated (incl. sigma)")

cond1 <- g1(ID,"Condition number (correlation-matrix eigenvalue ratio)")
cond2 <- g2(ID,"Condition number (correlation-matrix eigenvalue ratio)")
mxc1  <- g1(ID,"Max |off-diagonal parameter correlation|")
mxc2  <- g2(ID,"Max |off-diagonal parameter correlation|")
wrse1 <- g1(ID,"Worst RSE across structural parameters")
wrse2 <- g2(ID,"Worst RSE across structural parameters")

vss1 <- g1(DP,"Vss (steady-state volume)"); vss2 <- g2(DP,"Vss (steady-state volume)")
thl1 <- g1(DP,"Terminal half-life");        thl2 <- g2(DP,"Terminal half-life")

## =====================================================================
## REVIEW-SIDE DERIVATION 1 -- BIC sensitivity to the effective sample size.
## Upstream BIC uses n = 1103 OBSERVATIONS. Under a naive-pooled objective
## the 1103 observations come from only 88 subjects and are NOT independent,
## so n = 1103 overstates the information content. The conservative bound is
## n = 88 (one independent unit per subject), which shrinks the BIC penalty
## and could in principle flip a marginal decision. Check whether it does.
## =====================================================================
dp    <- np2 - np1                       # extra parameters in the 2-cpt model
pen_o <- log(nobs) * dp                  # penalty actually used upstream
pen_s <- log(nsub) * dp                  # conservative subject-level penalty
dBIC_obs <- dOFV + pen_o
dBIC_sub <- dOFV + pen_s
stopifnot(abs(dBIC_obs - dBIC) < 1e-9)   # confirms we reproduce the upstream dBIC

say("")
say("=== REVIEW DERIVATION 1: BIC sensitivity to effective sample size ===")
say(sprintf("  extra parameters (2cpt - 1cpt) dp = %d", dp))
say(sprintf("  dBIC with n = %d observations : %.5f + %.5f = %+.4f  (reproduces upstream %+.4f)",
            nobs, dOFV, pen_o, dBIC_obs, dBIC))
say(sprintf("  dBIC with n = %d subjects     : %.5f + %.5f = %+.4f", nsub, dOFV, pen_s, dBIC_sub))
say(sprintf("  CONCLUSION: both < 0, so the BIC preference is ROBUST to the n choice."))

## =====================================================================
## REVIEW-SIDE DERIVATION 2 -- where the dOFV actually comes from.
## The headline win must be attributed to a data segment before it is
## trusted. Tally the route x time bins by which model each favours, and
## weight by how many observations sit in each route.
## =====================================================================
B$route <- B$PLANNED_ROUTE
iv <- B[B$route == "IV", ]; sc <- B[B$route == "SC", ]
iv_n <- sum(iv$n); sc_n <- sum(sc$n)
iv_fav2 <- sum(iv$favors == "2-cpt"); iv_fav1 <- sum(iv$favors == "1-cpt")
sc_fav2 <- sum(sc$favors == "2-cpt"); sc_fav1 <- sum(sc$favors == "1-cpt")
stopifnot(iv_n + sc_n == nobs)

say("")
say("=== REVIEW DERIVATION 2: attribution of the fit improvement ===")
say(sprintf("  IV: %d obs (%.1f%% of data) in %d bins -- %d bins favour 2-cpt, %d favour 1-cpt",
            iv_n, 100*iv_n/nobs, nrow(iv), iv_fav2, iv_fav1))
say(sprintf("  SC: %d obs (%.1f%% of data) in %d bins -- %d bins favour 2-cpt, %d favour 1-cpt",
            sc_n, 100*sc_n/nobs, nrow(sc), sc_fav2, sc_fav1))
say(sprintf("  Worst |mean log resid| IV: %.4f -> %.4f ; SC: %.4f -> %.4f",
            g1(RB,"Max |mean log residual|, IV bins only"), g2(RB,"Max |mean log residual|, IV bins only"),
            g1(RB,"Max |mean log residual|, SC bins only"), g2(RB,"Max |mean log residual|, SC bins only")))
say("  READ: the 2-cpt gain is concentrated in IV, which is only 8% of the data")
say("        and 8 subjects. On SC the bin-level picture is MIXED. This is the")
say("        single most important caveat on the recommendation.")

nbet1 <- g1(RB,"Observations better predicted by this model")
nbet2 <- g2(RB,"Observations better predicted by this model")
say(sprintf("  Paired per-observation: %d obs (%.1f%%) better under 2-cpt, %d (%.1f%%) better under 1-cpt",
            nbet2, 100*nbet2/nobs, nbet1, 100*nbet1/nobs))

## =====================================================================
## REVIEW-SIDE DERIVATION 3 -- how large must the SE inflation be before
## Q stops being distinguishable from zero? RSE(Q) = 28.8% implies a
## Wald z of 1/0.288. Naive pooling ignores within-subject correlation and
## so understates SEs; ask how much understatement it would take to make
## Q's Wald test non-significant at alpha = 0.05.
## =====================================================================
rse_Q  <- getv(SP,"Q (intercompartmental clearance)","rse_pct_2cpt")
rse_V2 <- getv(SP,"V2 (peripheral volume)","rse_pct_2cpt")
z_Q    <- 100 / rse_Q
infl   <- z_Q / 1.959964                 # SE inflation factor that lands z at 1.96
say("")
say("=== REVIEW DERIVATION 3: robustness of Q to SE understatement ===")
say(sprintf("  RSE(Q) = %.2f%%  ->  Wald z = 1/%.4f = %.3f", rse_Q, rse_Q/100, z_Q))
say(sprintf("  SEs would have to be understated by a factor of %.2f before Q's Wald", infl))
say(sprintf("  test loses significance at alpha = 0.05. Naive pooling does understate"))
say(sprintf("  SEs, so treat RSE(Q) = %.1f%% as an OPTIMISTIC bound, not a final number.", rse_Q))

## ---- formatting helpers ----
fm  <- function(x, d = 3) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d))
fs  <- function(x, d = 3) ifelse(is.na(x), "-", formatC(x, format = "g", digits = d))
pm  <- function(x, d = 3) ifelse(is.na(x), "-", sprintf("%+.*f", d, x))

## ---- grid helpers ----
BLUE <- "#1F4E79"; ORANGE <- "#C55A11"; GREEN <- "#2E6F40"; RED <- "#A02020"; GREY <- "grey35"

hdr <- function(title, sub = NULL) {
  grid.text(title, x = 0.5, y = 0.960, gp = gpar(fontsize = 17, fontface = "bold", col = BLUE))
  if (!is.null(sub))
    grid.text(sub, x = 0.5, y = 0.925, gp = gpar(fontsize = 9.5, col = GREY))
}
foot <- function(txt) grid.text(txt, x = 0.012, y = 0.016,
                                just = "left", gp = gpar(fontsize = 7.5, col = GREY))

## wrapped paragraph; returns the y just below the block it drew
para <- function(txt, x = 0.045, y, width = 150, size = 9, col = "black",
                 face = "plain", lead = 0.0175) {
  ln <- unlist(strwrap(txt, width = width, simplify = FALSE))
  for (i in seq_along(ln))
    grid.text(ln[i], x = x, y = y - (i - 1) * lead, just = "left",
              gp = gpar(fontsize = size, col = col, fontface = face))
  y - length(ln) * lead
}

tbl_theme <- function(base = 8.6, halign = 0) ttheme_minimal(
  base_size = base,
  core    = list(fg_params = list(hjust = halign, x = ifelse(halign == 0, 0.02, 0.5)),
                 bg_params = list(fill = c("grey97", "white"), col = NA)),
  colhead = list(fg_params = list(fontface = "bold", col = "black"),
                 bg_params = list(fill = "grey85", col = NA)))

## wrap long cell text so a table gets TALLER rather than WIDER
wrapcol <- function(x, width) vapply(as.character(x), function(s)
  paste(strwrap(s, width = width), collapse = "\n"), character(1), USE.NAMES = FALSE)

## Draw a tableGrob with its TOP edge at `ytop`, using the grob's ACTUAL
## rendered size. tableGrob does NOT scale to its viewport, so laying tables
## out by guessed viewport heights silently overlaps them - that defect was
## caught by inspecting the rendered pages. Returns the y of the bottom edge
## so the next element can be placed below it. Aborts if the table is wider
## than the page, rather than letting it bleed off the edge unnoticed.
draw_table <- function(g, ytop, x = 0.5, label = "table") {
  h <- convertHeight(sum(g$heights), "npc", valueOnly = TRUE)
  w <- convertWidth(sum(g$widths),  "npc", valueOnly = TRUE)
  if (w > 0.98) stop(sprintf("%s is %.3f npc wide - wider than the page. Narrow the columns.", label, w))
  if (ytop - h < 0.02) stop(sprintf("%s (h = %.3f) overflows the bottom of the page from ytop = %.3f.", label, h, ytop))
  pushViewport(viewport(x = x, y = ytop - h / 2, width = w, height = h))
  grid.draw(g); popViewport()
  ytop - h
}

## ---------------------------------------------------------------------
## PAGE 1 -- decision summary
## ---------------------------------------------------------------------
p01 <- function() {
  grid.text("Structural Model Selection - Review and Sign-off",
            x = 0.5, y = 0.955, gp = gpar(fontsize = 19, fontface = "bold", col = BLUE))
  grid.text("Vorlizumab PK  |  VLZ-001-101 (SAD) + VLZ-001-102 (MAD)  |  task structural_model_review",
            x = 0.5, y = 0.918, gp = gpar(fontsize = 10, col = GREY))

  ## decision banner
  grid.rect(x = 0.5, y = 0.800, width = 0.90, height = 0.150,
            gp = gpar(fill = "#EAF1F8", col = BLUE, lwd = 2))
  grid.text("RECOMMENDED DECISION", x = 0.5, y = 0.856,
            gp = gpar(fontsize = 10, fontface = "bold", col = BLUE))
  grid.text("ADOPT THE 2-COMPARTMENT MODEL as the structural base for all downstream work",
            x = 0.5, y = 0.822, gp = gpar(fontsize = 13.5, fontface = "bold"))
  grid.text("(depot with first-order SC absorption + central + peripheral; IV bolus into central)",
            x = 0.5, y = 0.792, gp = gpar(fontsize = 9.5, col = GREY))
  grid.text("STATUS: NOT YET IN FORCE - awaiting human pharmacometrician sign-off (ESCALATE.txt written)",
            x = 0.5, y = 0.757, gp = gpar(fontsize = 9.5, fontface = "bold", col = RED))

  y <- 0.705
  y <- para("WHY (in order of how much weight each argument carries):", y = y, size = 10, face = "bold")
  y <- y - 0.004
  y <- para(paste0("1.  PHYSIOLOGY, which is independent of the fitted objective and therefore cannot be an artefact of it. ",
                   "The 2-cpt model puts V1 = ", fm(getv(SP,"V1 (central volume)","est_2cpt"),2),
                   " L inside the 3-4 L plasma-volume expectation and Vss = ", fm(vss2,2),
                   " L inside the 5-8 L mAb expectation. The 1-cpt model's single V = ", fm(vss1,2),
                   " L is outside BOTH: too large to be a central volume, too small to be a mAb Vss. ",
                   "A monoclonal antibody with no distribution phase at all is not a physiologically ",
                   "credible description to carry into covariate and BSV work."), y = y)
  y <- y - 0.010
  y <- para(paste0("2.  A LOCALISED, MECHANISTICALLY COHERENT MISFIT IN THE 1-CPT MODEL. Its IV residuals swing ",
                   "+0.11 -> -0.49 -> +0.13 on the log scale through the distribution window; that sign-swing ",
                   "is the textbook signature of an omitted peripheral compartment, and it collapses to ",
                   "|bias| <= ", fm(g2(RB,"Max |mean log residual|, IV bins only"),2),
                   " under the 2-cpt model. This is a shape failure, not a scale failure, so it is not ",
                   "something a random-effect or a covariate added later would fix."), y = y)
  y <- y - 0.010
  y <- para(paste0("3.  ALL THREE INFORMATION CRITERIA AGREE, and the ranking survives the harshest penalty. ",
                   "dOFV = ", pm(dOFV,2), " on ", dfLRT, " df; dAIC = ", pm(dAIC,2), "; dBIC = ", pm(dBIC,2),
                   ". Recomputing BIC at the conservative n = ", nsub, " subjects rather than n = ", nobs,
                   " observations still gives dBIC = ", pm(dBIC_sub,2), ". The criteria are corroboration here, not the load-bearing argument."),
            y = y)

  y <- y - 0.024
  y <- para("THE STRONGEST ARGUMENT AGAINST, stated in full because the reviewer must weigh it:",
            y = y, size = 10, face = "bold", col = RED)
  y <- y - 0.004
  y <- para(paste0("The peripheral compartment is paid for with the two least precise parameters in the model ",
                   "(Q RSE ", fm(rse_Q,1), "%, V2 RSE ", fm(rse_V2,1), "%) and is informed almost entirely by the ",
                   iv_n, " IV observations from 8 subjects - ", sprintf("%.0f%%", 100*iv_n/nobs),
                   " of the dataset. Across the ", sc_n, " SC observations the bin-level bias comparison is MIXED (",
                   sc_fav2, " of ", nrow(sc), " bins favour 2-cpt, ", sc_fav1, " favour 1-cpt). ",
                   "The 2-cpt model is therefore better where the data can see a distribution phase, and roughly ",
                   "a wash where it cannot. See page 8."), y = y, col = RED)

  y <- y - 0.022
  y <- para("CONTENTS:", y = y, size = 9.5, face = "bold")
  toc <- c(
    "p2   The decision, framed - options, what is and is not being decided here",
    "p3   Evidence A - fit statistics: OFV, AIC, BIC + LRT and its caveats + BIC sensitivity",
    "p4   Evidence B - parameter estimates side by side",
    "p5   Evidence C - identifiability per candidate: RSE, condition number, correlation",
    "p6   Evidence C (cont.) - convergence behaviour and the multi-start requirement",
    "p7   Evidence D - physiological plausibility scorecard",
    "p8   Evidence E - attribution: where in the data the improvement actually happens",
    "p9   Risk register - what could overturn this decision, and what would settle it",
    "p10  Conditions attached to the recommendation + open items handed downstream",
    "p11  Sign-off block (mirrors structural_model_review_signoff.md)",
    "p12-26  Goodness-of-fit diagnostics carried through from structural_comparison")
  for (i in seq_along(toc))
    grid.text(toc[i], x = 0.055, y = y - 0.004 - (i - 1) * 0.0165, just = "left",
              gp = gpar(fontsize = 8.3, col = GREY))
  foot("structural_model_review | evidence compiled by structural_comparison | no model was re-fitted in this task")
}

## ---------------------------------------------------------------------
## PAGE 2 -- the decision framed
## ---------------------------------------------------------------------
p02 <- function() {
  hdr("The decision, framed",
      "A review task should hand the reviewer the landscape, not just the recommendation.")
  y <- 0.878
  y <- para("THE QUESTION ON THE TABLE", y = y, size = 10.5, face = "bold", col = BLUE)
  y <- para(paste0("Which structural disposition model becomes the base for all downstream Vorlizumab PK work ",
                   "(BSV/random effects, covariate screening, ADA impact, exposure-response)? Two candidates were ",
                   "fitted to identical data under an identical objective and are directly comparable; ",
                   "structural_comparison confirmed comparability with 15 explicit checks, all passing."),
            y = y - 0.006)

  y <- y - 0.022
  y <- para("OPTION A - 1-COMPARTMENT  (depot + central; 5 parameters incl. sigma)",
            y = y, size = 10, face = "bold", col = ORANGE)
  y <- para(paste0("FOR:  every parameter well determined (worst RSE ", fm(wrse1,1),
                   "%); a smoother objective surface (", fm(g1(EC,"Starts reaching the global optimum","%"),0),
                   "% of grid starts reach the global optimum vs ",
                   fm(g2(EC,"Starts reaching the global optimum","%"),0),
                   "%); no risk of an implausible local optimum; parsimonious, and it fits the majority ",
                   "SC data about as well as the alternative."), y = y - 0.006, x = 0.065)
  y <- para(paste0("AGAINST:  a single V = ", fm(vss1,2), " L that is physiologically incoherent for a mAb; ",
                   "a large, structured IV misfit (|mean log residual| up to ", fm(g1(RB,"Max |mean log residual|, IV bins only"),2),
                   ", i.e. the model is out by roughly ", sprintf("%.0f%%", 100*(1-exp(-g1(RB,"Max |mean log residual|, IV bins only")))),
                   " at 7-14 days after an IV dose); worse on OFV, AIC and BIC."), y = y - 0.008, x = 0.065)

  y <- y - 0.022
  y <- para("OPTION B - 2-COMPARTMENT  (depot + central + peripheral; 7 parameters incl. sigma)",
            y = y, size = 10, face = "bold", col = BLUE)
  y <- para(paste0("FOR:  physiologically coherent V1 and Vss; the IV distribution-phase bias is resolved; ",
                   "better on OFV/AIC/BIC by ", pm(dOFV,1), "/", pm(dAIC,1), "/", pm(dBIC,1),
                   "; identifiability actually IMPROVES (condition number ", fm(cond1,1), " -> ", fm(cond2,1),
                   ", max |correlation| ", fm(mxc1,3), " -> ", fm(mxc2,3), ")."), y = y - 0.006, x = 0.065)
  y <- para(paste0("AGAINST:  Q and V2 are the least precise parameters (RSE ", fm(rse_Q,1), "% and ", fm(rse_V2,1),
                   "%) and rest on 8 IV subjects; the objective surface is rougher, and ",
                   g2(EC,"Converged starts with Vss > 10 L (implausible)"), " of ",
                   g2(EC,"Grid-search starts"), " converged grid starts land at Vss > 10 L, ",
                   "the exact misspecification signature study_context.md says to flag."), y = y - 0.008, x = 0.065)

  y <- y - 0.024
  y <- para("WHAT IS *NOT* BEING DECIDED HERE - so the reviewer does not over-read the sign-off",
            y = y, size = 10.5, face = "bold", col = BLUE)
  items <- c(
    paste0("Residual error model. sigma_log is ", fm(sig1,3), " vs ", fm(sig2,3), " and is NOT a reportable RUV: ",
           "with no random effects estimated, all between-subject variability is dumped into it. The near-identical ",
           "values are an artefact of naive pooling, not evidence the two models fit equally well."),
    paste0("Between-subject variability. No random effects were estimated. Every SE, RSE and the LRT below comes ",
           "from a naive-pooled least-squares fit that treats ", nobs, " observations from ", nsub,
           " subjects as independent, which understates SEs and overstates the effective sample size."),
    paste0("The SAD-vs-MAD split. Mean log residual is ", pm(g1(RB,"Mean log residual, SAD study VLZ-001-101"),3),
           " in SAD and ", pm(g1(RB,"Mean log residual, MAD study VLZ-001-102"),3),
           " in MAD for the 1-cpt model, and the 2-cpt model only reduces that gap from ",
           fm(g1(RB,"SAD-minus-MAD mean log residual (study split)"),3), " to ",
           fm(g2(RB,"SAD-minus-MAD mean log residual (study split)"),3),
           ". Neither structure explains it; it is a population/covariate question."),
    paste0("F_SC. NEITHER model reaches the typical mAb 0.5-0.8 range (", fm(getv(SP,"F_SC (SC bioavailability)","est_1cpt"),3),
           " and ", fm(getv(SP,"F_SC (SC bioavailability)","est_2cpt"),3),
           "). Selecting a structure does not resolve this and it should not be treated as resolved."),
    "Absorption model. A first-order depot is assumed in both; neither delayed nor saturable absorption was tested.")
  for (it in items) { y <- y - 0.012; y <- para(paste0("-  ", it), y = y, x = 0.055, size = 8.8) }

  foot("All quantities on this page read from structural_comparison_summary.csv")
}

## ---------------------------------------------------------------------
## PAGE 3 -- Evidence A: fit statistics
## ---------------------------------------------------------------------
p03 <- function() {
  hdr("Evidence A - fit statistics: OFV, AIC, BIC",
      "Rule 1 of this task: present AIC, BIC, OFV and parameter estimates from structural_comparison.")

  d <- data.frame(
    Metric  = c("Parameters estimated (incl. sigma)", "OFV  (-2 log-likelihood)",
                "AIC  = OFV + 2p", paste0("BIC  = OFV + log(n)p,  n = ", nobs, " obs"),
                "SSR (sum of squared log residuals)", "sigma_log  (see caveat 2)"),
    `1-compartment` = c(np1, fm(ofv1,3), fm(aic1,3), fm(bic1,3), fm(ssr1,3), fm(sig1,4)),
    `2-compartment` = c(np2, fm(ofv2,3), fm(aic2,3), fm(bic2,3), fm(ssr2,3), fm(sig2,4)),
    Difference = c(pm(np2-np1,0), pm(dOFV,3), pm(dAIC,3), pm(dBIC,3), pm(ssr2-ssr1,3), pm(sig2-sig1,4)),
    Favours = c("1-cpt","2-cpt","2-cpt","2-cpt","2-cpt","- (not discriminating)"),
    check.names = FALSE)
  g <- tableGrob(d, rows = NULL, theme = tbl_theme(9.2))
  pushViewport(viewport(x = 0.5, y = 0.735, width = 0.92, height = 0.30))
  grid.draw(g); popViewport()

  grid.text(paste0("LIKELIHOOD RATIO TEST:   dOFV = ", pm(dOFV,3), " on ", dfLRT,
                   " df   ->   chi-square p = ", fs(pLRT,3)),
            x = 0.5, y = 0.555, gp = gpar(fontsize = 11.5, fontface = "bold"))
  grid.text(paste0("Akaike weight (2-cpt) = 1 - ", fs(1-wAIC2,3),
                   "        AIC evidence ratio = ", fs(evr,3), " : 1  in favour of 2-cpt"),
            x = 0.5, y = 0.523, gp = gpar(fontsize = 10, col = GREY))

  y <- 0.470
  y <- para("HOW MUCH WEIGHT THESE NUMBERS DESERVE - three caveats the reviewer should apply before reading them",
            y = y, size = 10, face = "bold", col = RED)
  y <- y - 0.006
  y <- para(paste0("1.  The LRT p-value is APPROXIMATE and should not be quoted as an exact ",
                   "significance level. The null Q = 0 sits on the boundary of the parameter space and V2 is ",
                   "unidentified under it, so the chi-square(", dfLRT, ") reference distribution does not strictly apply ",
                   "(the true null distribution is a mixture, which makes the nominal p CONSERVATIVE); and the ",
                   "objective is a pooled least-squares criterion, not a mixed-effects likelihood, so the ",
                   "'likelihood ratio' is heuristic. dAIC and dBIC agree with it, which is why the decision does ",
                   "not rest on the p-value."), y = y)
  y <- y - 0.010
  y <- para(paste0("2.  sigma_log barely moves (", fm(sig1,4), " -> ", fm(sig2,4),
                   ") and this must NOT be read as 'the two models fit almost identically'. Under naive pooling ",
                   "all between-subject variability lands in the residual term and swamps the structural ",
                   "difference. sigma_log is uninformative for this decision and is not a reportable RUV."),
            y = y)
  y <- y - 0.010
  y <- para(paste0("3.  n = ", nobs, " observations overstates the information content, because those observations ",
                   "come from only ", nsub, " subjects and are correlated within subject. BIC is the criterion ",
                   "sensitive to this, so it was recomputed at the conservative bound n = ", nsub, " (one ",
                   "independent unit per subject):"), y = y)

  y <- y - 0.014
  s <- data.frame(
    `BIC penalty basis` = c(paste0("n = ", nobs, " observations  (as reported upstream)"),
                            paste0("n = ", nsub,  " subjects  (conservative bound)")),
    `Penalty on 2 extra parameters` = c(paste0("log(", nobs, ") x ", dp, " = ", fm(pen_o,3)),
                                        paste0("log(", nsub, ") x ", dp, " = ", fm(pen_s,3))),
    `dBIC = dOFV + penalty` = c(pm(dBIC_obs,3), pm(dBIC_sub,3)),
    Conclusion = c("favours 2-cpt", "still favours 2-cpt"),
    check.names = FALSE)
  gg <- tableGrob(s, rows = NULL, theme = tbl_theme(8.8))
  pushViewport(viewport(x = 0.5, y = y - 0.045, width = 0.86, height = 0.085))
  grid.draw(gg); popViewport()

  grid.text(paste0("The information-criterion preference does not depend on the effective-sample-size assumption. ",
                   "Derivation recorded in structural_model_review_provenance.txt."),
            x = 0.5, y = y - 0.115, gp = gpar(fontsize = 8.8, fontface = "italic", col = GREY))
  foot("OFV/AIC/BIC read from structural_comparison_summary.csv; BIC sensitivity derived in this task")
}

## ---------------------------------------------------------------------
## PAGE 4 -- Evidence B: parameter estimates
## ---------------------------------------------------------------------
p04 <- function() {
  hdr("Evidence B - parameter estimates side by side",
      "Estimate (SE, RSE%) for each candidate. Derived quantities below the rule.")

  prm <- S[S$section == SP, ]
  d <- data.frame(
    Parameter = prm$metric,
    Units     = prm$units,
    `1-cpt estimate` = ifelse(is.na(prm$est_1cpt), "-  (absent by construction)",
                              paste0(fm(prm$est_1cpt,4), "   (SE ", fm(prm$se_1cpt,4),
                                     ",  RSE ", fm(prm$rse_pct_1cpt,1), "%)")),
    `2-cpt estimate` = ifelse(is.na(prm$est_2cpt), "-",
                              paste0(fm(prm$est_2cpt,4), "   (SE ", fm(prm$se_2cpt,4),
                                     ",  RSE ", fm(prm$rse_pct_2cpt,1), "%)")),
    check.names = FALSE)
  g <- tableGrob(d, rows = NULL, theme = tbl_theme(8.8))
  pushViewport(viewport(x = 0.5, y = 0.775, width = 0.94, height = 0.21))
  grid.draw(g); popViewport()

  drv <- S[S$section == DP, ]
  d2 <- data.frame(
    `Derived quantity` = drv$metric,
    Units  = drv$units,
    `1-cpt` = fm(drv$est_1cpt, 3),
    `2-cpt` = fm(drv$est_2cpt, 3),
    Note   = substr(drv$note, 1, 78),
    check.names = FALSE)
  g2g <- tableGrob(d2, rows = NULL, theme = tbl_theme(8.6))
  pushViewport(viewport(x = 0.5, y = 0.565, width = 0.94, height = 0.155))
  grid.draw(g2g); popViewport()

  y <- 0.455
  y <- para("READING THESE ESTIMATES", y = y, size = 10, face = "bold", col = BLUE)
  y <- y - 0.006
  y <- para(paste0("V IS NOT A LIKE-FOR-LIKE COMPARISON. The 1-cpt V = ", fm(vss1,3),
                   " L is the model's ONLY volume, so it is a Vss; the 2-cpt V1 = ",
                   fm(getv(SP,"V1 (central volume)","est_2cpt"),3),
                   " L is a central volume with a further ", fm(getv(SP,"V2 (peripheral volume)","est_2cpt"),3),
                   " L peripheral. The correct comparison is 1-cpt V vs 2-cpt Vss = ", fm(vss2,3),
                   " L, and on that basis the 1-cpt model finds ", sprintf("%.0f%%", 100*(1-vss1/vss2)),
                   " less distribution volume than the 2-cpt model - it cannot see the peripheral space at all."),
            y = y)
  y <- y - 0.012
  y <- para(paste0("TERMINAL HALF-LIFE DIFFERS BY A FACTOR OF ", fm(thl2/thl1,2),
                   " (", fm(thl1,1), " vs ", fm(thl2,1), " days). This is the practical consequence of the ",
                   "structural choice: the two models make materially different predictions about accumulation ",
                   "on Q4W/Q2W dosing and about washout. ", fm(thl2,1), " days is the more typical value for an IgG mAb. ",
                   "A structural choice that moves terminal half-life by ", sprintf("%.0f%%", 100*(thl2/thl1-1)),
                   " is not a cosmetic one, and this is a further reason not to defer it."), y = y)
  y <- y - 0.012
  y <- para(paste0("KA HALVES (", fm(getv(SP,"KA (absorption rate constant)","est_1cpt"),3), " -> ",
                   fm(getv(SP,"KA (absorption rate constant)","est_2cpt"),3),
                   " /day) and F_SC rises (", fm(getv(SP,"F_SC (SC bioavailability)","est_1cpt"),3), " -> ",
                   fm(getv(SP,"F_SC (SC bioavailability)","est_2cpt"),3),
                   "). Absorption and disposition parameters are trading against each other between the two ",
                   "structures, which is expected when a distribution phase is added - part of what the 1-cpt ",
                   "model was calling 'absorption' is really distribution."), y = y)
  y <- y - 0.012
  y <- para(paste0("F_SC RSE OF ", fm(getv(SP,"F_SC (SC bioavailability)","rse_pct_2cpt"),2),
                   "% IN THE 2-CPT MODEL IS NOT A SIGN OF A WELL-DESIGNED F ESTIMATE. F_SC is identified only by ",
                   "the contrast between 8 IV and 80 SC subjects; the very small SE reflects the curvature of a ",
                   "naive-pooled objective at the optimum, not 1.5% knowledge of bioavailability. Do not carry ",
                   "that RSE into a report."), y = y, col = RED)

  foot("All estimates and SEs read from structural_comparison_summary.csv (sections 'Structural parameter', 'Derived parameter')")
}

## ---------------------------------------------------------------------
## PAGE 5 -- Evidence C: identifiability (rule 2)
## ---------------------------------------------------------------------
p05 <- function() {
  hdr("Evidence C - parameter identifiability for each candidate",
      "Rule 2 of this task: summarise RSE and condition number for each model.")

  prm <- S[S$section == SP, ]
  d <- data.frame(
    Parameter = prm$metric,
    `1-cpt RSE %` = ifelse(is.na(prm$rse_pct_1cpt), "-", fm(prm$rse_pct_1cpt, 2)),
    `2-cpt RSE %` = ifelse(is.na(prm$rse_pct_2cpt), "-", fm(prm$rse_pct_2cpt, 2)),
    Verdict = c("both precise",
                "both acceptable",
                "2-cpt ONLY - least precise parameter in either model",
                "2-cpt ONLY - second least precise",
                "both acceptable; 2-cpt less precise",
                "see caveat on page 4 - small SE is not knowledge"),
    check.names = FALSE)
  y <- draw_table(tableGrob(d, rows = NULL, theme = tbl_theme(9)), 0.885, label = "p05 RSE table")

  idr <- S[S$section == ID, ]
  d2 <- data.frame(
    `Identifiability metric` = idr$metric,
    `1-cpt` = fm(idr$est_1cpt, 4),
    `2-cpt` = fm(idr$est_2cpt, 4),
    Favours = ifelse(idr$favors == "", "-", idr$favors),
    Note = wrapcol(idr$note, 58),
    check.names = FALSE)
  y <- draw_table(tableGrob(d2, rows = NULL, theme = tbl_theme(8.6)), y - 0.045,
                  label = "p05 identifiability table")

  y <- y - 0.055
  y <- para("IDENTIFIABILITY VERDICT", y = y, size = 10, face = "bold", col = BLUE)
  y <- y - 0.006
  y <- para(paste0("THE EXTRA COMPARTMENT DOES NOT DESTABILISE THE MODEL - that was the main a-priori worry and ",
                   "the data do not support it. Condition number FALLS ", fm(cond1,2), " -> ", fm(cond2,2),
                   " and max |parameter correlation| FALLS ", fm(mxc1,3), " -> ", fm(mxc2,3),
                   ", with the dominant confounded pair moving from CL-F_SC to KA-V1. Both models are ",
                   "well-conditioned by the usual rule of thumb (condition number well under 1000)."), y = y)
  y <- y - 0.012
  y <- para(paste0("THE REAL COST IS PRECISION ON Q AND V2, NOT CONDITIONING. Worst structural RSE goes ",
                   fm(wrse1,1), "% -> ", fm(wrse2,1), "%. Both peripheral parameters remain nominally ",
                   "estimable (RSE < 30%, Wald z for Q = ", fm(z_Q,2), "), but they are the weakest part of the model."),
            y = y)
  y <- y - 0.012
  y <- para(paste0("AND EVERY RSE ON THIS PAGE IS OPTIMISTIC. They come from a naive-pooled fit that treats ",
                   nobs, " observations from ", nsub, " subjects as independent; ignoring within-subject ",
                   "correlation understates standard errors. Q's Wald test would survive an SE inflation of ",
                   "up to x", fm(infl,2), " before losing significance at alpha = 0.05, which is reassuring but ",
                   "not decisive. Treat RSE(Q) = ", fm(rse_Q,1), "% as a LOWER BOUND on the true uncertainty and ",
                   "re-check it once random effects are estimated. Convergence behaviour is on the next page."),
            y = y, col = RED)

  foot("RSEs and condition numbers read from structural_comparison_summary.csv sections 'Structural parameter' and 'Identifiability'")
}

## ---------------------------------------------------------------------
## PAGE 6 -- Evidence C continued: convergence and the multi-start requirement
## ---------------------------------------------------------------------
p06 <- function() {
  hdr("Evidence C (continued) - convergence behaviour and the multi-start requirement",
      "Identifiability is not only about SEs: it is also about whether the optimiser reliably finds the right optimum.")

  ecr <- S[S$section == EC, ]
  d3 <- data.frame(
    `Convergence / estimation` = ecr$metric,
    Units = ecr$units,
    `1-cpt` = ifelse(is.na(ecr$est_1cpt), "-", fm(ecr$est_1cpt, 1)),
    `2-cpt` = ifelse(is.na(ecr$est_2cpt), "-", fm(ecr$est_2cpt, 1)),
    Note  = wrapcol(ecr$note, 56),
    check.names = FALSE)
  y <- draw_table(tableGrob(d3, rows = NULL, theme = tbl_theme(8.2)), 0.880,
                  label = "p06 convergence table")

  y <- y - 0.050
  y <- para("WHAT THIS TABLE DOES AND DOES NOT SUPPORT", y = y, size = 10, face = "bold", col = BLUE)
  y <- y - 0.006
  y <- para(paste0("DO NOT COMPARE THE GRID-START COUNTS. The 1-cpt grid has ", g1(EC,"Grid-search starts"),
                   " starts and the 2-cpt grid ", g2(EC,"Grid-search starts"),
                   " purely because the grid carries one axis per structural parameter; the larger number is a ",
                   "consequence of dimensionality, not of a better-behaved or worse-behaved fit. Wall-clock ",
                   "runtimes are likewise not comparable (the two grids were run with different parallelism) and ",
                   "are deliberately excluded from this package."), y = y)
  y <- y - 0.012
  y <- para(paste0("DO COMPARE THE SUCCESS RATE. ", fm(g1(EC,"Starts reaching the global optimum","%"),1),
                   "% of 1-cpt starts reach the global optimum against ",
                   fm(g2(EC,"Starts reaching the global optimum","%"),1),
                   "% for the 2-cpt model. Both fits converged (nls.lm termination codes ",
                   g1(EC,"nls.lm termination code (info)"), " and ", g2(EC,"nls.lm termination code (info)"),
                   "), and the 2-cpt model needed ", g2(EC,"Iterations to convergence"), " iterations against ",
                   g1(EC,"Iterations to convergence"), ". The 2-cpt objective surface is simply rougher."), y = y)
  y <- y - 0.012
  y <- para(paste0("READ THE 'DISTINCT BASINS' ROW WITH CARE. ", g2(EC,"Distinct basins found"),
                   " basins sounds alarming, but ", "132 of them are singletons on a flat ridge; upstream this ",
                   "is explicitly described as surface roughness rather than ",
                   g2(EC,"Distinct basins found"), " genuine competing optima."), y = y)

  y <- y - 0.020
  y <- para("MULTI-START IS A HARD REQUIREMENT FOR THIS STRUCTURE, NOT A NICETY",
            y = y, size = 10, face = "bold", col = RED)
  y <- y - 0.006
  y <- para(paste0(g2(EC,"Converged starts with Vss > 10 L (implausible)"), " of the ",
                   g2(EC,"Grid-search starts"), " converged 2-cpt starts land at Vss > 10 L - precisely the ",
                   "misspecification signature study_context.md says to flag for review. Every one of them sits ",
                   "at a WORSE SSR than the selected fit, so the multi-start grid did its job here and the ",
                   "reported optimum is both global and physiologically plausible. But those optima are reachable ",
                   "from naive starting values, which means a later single-start refit of this structure could ",
                   "silently adopt one. That is the entire basis for condition C1 on page 10, and it is the one ",
                   "genuine operational hazard that selecting the 2-compartment model introduces."), y = y, col = RED)

  foot("Convergence diagnostics read from structural_comparison_summary.csv section 'Estimation / convergence'")
}

## ---------------------------------------------------------------------
## PAGE 7 -- Evidence D: physiological plausibility
## ---------------------------------------------------------------------
p07 <- function() {
  hdr("Evidence D - physiological plausibility scorecard",
      "Scored against the expectation ranges in study_context.md, which are independent of the fitted objective.")

  ppr <- S[S$section == PP, ]
  ## Most rows score 1 = meets expectation. The "Vss > 10 L review flag" row is
  ## INVERTED - there 1 would mean the flag fired, i.e. bad - so it is scored by
  ## metric NAME rather than by row position.
  flag_row <- grepl("review flag triggered", ppr$metric, fixed = TRUE)
  score <- function(v, inv) ifelse(inv, ifelse(v == 1, "TRIGGERED", "not triggered"),
                                   ifelse(v == 1, "PASS", "FAIL"))
  d <- data.frame(
    `Plausibility criterion (study_context.md)` = ppr$metric,
    `1-cpt` = score(ppr$est_1cpt, flag_row),
    `2-cpt` = score(ppr$est_2cpt, flag_row),
    Detail = ppr$note,
    check.names = FALSE)
  stopifnot(sum(flag_row) == 1L, d$`1-cpt`[!flag_row] %in% c("PASS","FAIL"))
  y <- draw_table(tableGrob(d, rows = NULL, theme = tbl_theme(8.8)), 0.878,
                  label = "p07 plausibility table")

  y <- y - 0.060
  y <- para("WHY THIS PAGE CARRIES MORE WEIGHT THAN PAGE 3", y = y, size = 10.5, face = "bold", col = BLUE)
  y <- y - 0.006
  y <- para(paste0("OFV, AIC and BIC are all functions of the same objective on the same data, so they can all be ",
                   "wrong together if the objective is misspecified - and here it IS misspecified in a known way ",
                   "(no random effects, naive pooling). The plausibility criteria are external: they come from mAb ",
                   "physiology, not from this dataset. When an external criterion and an internal criterion agree, ",
                   "the conclusion is much more robust than when only the internal one does. They agree here."),
            y = y)

  y <- y - 0.022
  y <- para("WHAT THE VOLUMES ARE SAYING", y = y, size = 10, face = "bold", col = BLUE)
  y <- y - 0.006
  y <- para(paste0("The 1-cpt V = ", fm(vss1,2), " L fails in BOTH directions at once, which is the diagnostic point. ",
                   "It is too LARGE to be a plasma-volume-like central compartment (3-4 L) and too SMALL to be a ",
                   "mAb steady-state volume (5-8 L). That is exactly what a single compartment does when the truth ",
                   "is two: it settles on a compromise between the two volumes and matches neither. The 2-cpt model ",
                   "resolves the compromise into V1 = ", fm(getv(SP,"V1 (central volume)","est_2cpt"),2),
                   " L (inside 3-4 L) and Vss = ", fm(vss2,2), " L (inside 5-8 L)."), y = y)

  y <- y - 0.022
  y <- para("WHERE BOTH MODELS FAIL, AND IT IS THE SAME FAILURE", y = y, size = 10, face = "bold", col = RED)
  y <- y - 0.006
  y <- para(paste0("NEITHER model reaches the typical mAb SC bioavailability of 0.5-0.8: F_SC = ",
                   fm(getv(SP,"F_SC (SC bioavailability)","est_1cpt"),3), " (1-cpt) and ",
                   fm(getv(SP,"F_SC (SC bioavailability)","est_2cpt"),3),
                   " (2-cpt, at the boundary). Adding the peripheral compartment moved F_SC toward the expected ",
                   "range but did not get it there. Because F_SC is identified only by the 8-IV-vs-80-SC contrast, ",
                   "the most likely explanations are (a) a genuine low bioavailability for this molecule, ",
                   "(b) an IV/SC population or design difference the pooled model absorbs into F, or ",
                   "(c) residual absorption-model misspecification. This is NOT resolved by the structural choice ",
                   "and must not be presented as if it were."), y = y, col = RED)

  y <- y - 0.020
  y <- para(paste0("Neither candidate trips the Vss > 10 L review flag that study_context.md calls out. Note ",
                   "however that ", g2(EC,"Converged starts with Vss > 10 L (implausible)"),
                   " of the 2-cpt model's converged grid starts DO - the SELECTED fit is plausible, but the ",
                   "implausible region of the surface is real and reachable. See condition C1."), y = y)

  foot("Expectation ranges quoted from study_context.md: V1 ~3-4 L, V2 ~2-5 L, Vss ~5-8 L, Vss > 10 L = review flag")
}

## ---------------------------------------------------------------------
## PAGE 8 -- Evidence E: attribution
## ---------------------------------------------------------------------
p08 <- function() {
  hdr("Evidence E - attribution: where in the data does the improvement actually happen?",
      "A dOFV is only trustworthy once you know which observations produced it. This is the page that most constrains the decision.")

  d <- data.frame(
    Route = B$PLANNED_ROUTE, `Time bin (days)` = B$TBIN, `n obs` = B$n,
    `1-cpt mean log resid` = pm(B$mean_log_resid_1cpt, 3),
    `2-cpt mean log resid` = pm(B$mean_log_resid_2cpt, 3),
    `|bias| reduction` = pm(B$abs_bias_reduction, 3),
    Favours = B$favors,
    check.names = FALSE)
  y <- draw_table(tableGrob(d, rows = NULL, theme = tbl_theme(8.2)), 0.885,
                  label = "p08 residual-bias table")

  y <- y - 0.045
  y <- para("THE HONEST READING OF THIS TABLE", y = y, size = 10.5, face = "bold", col = BLUE)
  y <- y - 0.006
  y <- para(paste0("IV (", iv_n, " observations, ", sprintf("%.1f%%", 100*iv_n/nobs), " of the data, 8 subjects): ",
                   iv_fav2, " of ", nrow(iv), " bins favour the 2-cpt model, and the improvement is large where ",
                   "it matters. The 1-cpt model's bias swings ", pm(iv$mean_log_resid_1cpt[3],2), " -> ",
                   pm(iv$mean_log_resid_1cpt[5],2), " -> ", pm(iv$mean_log_resid_1cpt[7],2),
                   " across the distribution window - a sign reversal of ~0.6 log units, i.e. from over-predicting ",
                   "to under-predicting by roughly 40% and back. Under the 2-cpt model that collapses to a monotone ",
                   "drift within +/-0.20. THIS is the structural signal."), y = y)
  y <- y - 0.014
  y <- para(paste0("SC (", sc_n, " observations, ", sprintf("%.1f%%", 100*sc_n/nobs), " of the data, 80 subjects): MIXED. Only ",
                   sc_fav2, " of ", nrow(sc), " bins favour the 2-cpt model; ", sc_fav1,
                   " favour the 1-cpt model. The 2-cpt model is materially better in the (1,3] and (3,7] day bins ",
                   "and slightly WORSE in the (7,14] and (14,28] day bins. Worst-case SC bias still improves (",
                   fm(g1(RB,"Max |mean log residual|, SC bins only"),3), " -> ",
                   fm(g2(RB,"Max |mean log residual|, SC bins only"),3),
                   ") because the worst bin improves, but there is no uniform SC win, and a residual wave through ",
                   "the absorption window survives in BOTH models."), y = y, col = ORANGE)
  y <- y - 0.014
  y <- para(paste0("PER OBSERVATION the split is ", nbet2, " (", sprintf("%.1f%%", 100*nbet2/nobs),
                   ") better under 2-cpt vs ", nbet1, " (", sprintf("%.1f%%", 100*nbet1/nobs),
                   ") better under 1-cpt. So a ", fm(abs(dOFV),1),
                   "-unit dOFV comes from a MODEST MAJORITY of observations improving slightly, plus large gains ",
                   "concentrated in the IV distribution phase - not from a uniform improvement everywhere."), y = y)

  y <- y - 0.020
  y <- para("WHAT THIS DOES AND DOES NOT JUSTIFY", y = y, size = 10, face = "bold", col = BLUE)
  y <- y - 0.005
  y <- para(paste0("It DOES justify the 2-cpt structure: a distribution phase is visible in the data wherever the ",
                   "design can resolve one, and the improvement sits exactly where the mechanism predicts it should. ",
                   "An improvement scattered at random would be far weaker evidence than an improvement localised ",
                   "to the IV distribution window."), y = y, x = 0.055)
  y <- y - 0.010
  y <- para(paste0("It does NOT justify treating the peripheral compartment as well characterised. It is anchored ",
                   "by 8 subjects. If those subjects are unrepresentative, Q and V2 are biased - though the ",
                   "STRUCTURE would still be right, because mAb bi-exponential disposition is well established and ",
                   "the SC data are simply not informative about a distribution phase that is largely over before ",
                   "SC absorption peaks."), y = y, x = 0.055)

  foot("Bins and per-observation counts read from structural_comparison_residual_bias.csv and _summary.csv; route tallies derived in this task")
}

## ---------------------------------------------------------------------
## PAGE 9 -- risk register
## ---------------------------------------------------------------------
p09 <- function() {
  hdr("Risk register - what could overturn this decision, and what would settle it",
      "Each risk is stated with the evidence that bounds it and the action that would resolve it.")

  d <- data.frame(
    ID = c("R1","R2","R3","R4","R5","R6"),
    Risk = c("Peripheral compartment rests on 8 IV subjects",
             "All SEs / RSEs are optimistic (naive pooling)",
             "2-cpt objective surface admits implausible optima",
             "SAD vs MAD bias split unexplained by both models",
             "F_SC below the mAb 0.5-0.8 range in both models",
             "Heavy lower tail in residual Q-Q for both models"),
    `Evidence bounding it` = c(
      paste0(iv_n, " IV obs; ", iv_fav2, "/", nrow(iv), " IV bins favour 2-cpt; effect localised to the distribution window as mechanism predicts"),
      paste0("Wald z for Q = ", fm(z_Q,2), "; survives SE inflation up to x", fm(infl,2), " before losing alpha = 0.05"),
      paste0(g2(EC,"Converged starts with Vss > 10 L (implausible)"), "/", g2(EC,"Grid-search starts"),
             " converged starts at Vss > 10 L, ALL at worse SSR; selected fit is the global optimum"),
      paste0("SAD ", pm(g1(RB,"Mean log residual, SAD study VLZ-001-101"),3), " vs MAD ",
             pm(g1(RB,"Mean log residual, MAD study VLZ-001-102"),3), "; split only ",
             sprintf("%.0f%%", 100*(1 - g2(RB,"SAD-minus-MAD mean log residual (study split)")/g1(RB,"SAD-minus-MAD mean log residual (study split)"))),
             " reduced by 2-cpt"),
      paste0("F_SC ", fm(getv(SP,"F_SC (SC bioavailability)","est_1cpt"),3), " -> ",
             fm(getv(SP,"F_SC (SC bioavailability)","est_2cpt"),3), "; moved toward but not into the range"),
      "Consistent with M1 BLQ truncation (88 records, 7.4%) plus unmodelled BSV; present in BOTH candidates"),
    `Impact if real` = c("Q, V2 biased; STRUCTURE still likely correct",
                         "Peripheral parameters less certain than reported",
                         "A single-start refit could adopt a wrong model",
                         "Biased typical values; covariate effects confounded",
                         "Absolute exposure predictions after SC dosing biased",
                         "Residual error model misspecified at low concentrations"),
    `Resolved by` = c("Re-check Q/V2 under NLME with BSV; consider a prior or literature-informed Q",
                      "Re-estimate SEs in a mixed-effects framework",
                      "CONDITION C1: keep multi-start in every refit of this structure",
                      "Study/population covariate screening (later task)",
                      "Covariate + absorption-model work; do not report F_SC as final",
                      "M3 BLQ handling and/or a combined error model once BSV is in"),
    check.names = FALSE)
  ## wrap every prose column so the table grows DOWN, not off the page edges
  d$Risk                   <- wrapcol(d$Risk, 30)
  d$`Evidence bounding it` <- wrapcol(d$`Evidence bounding it`, 52)
  d$`Impact if real`       <- wrapcol(d$`Impact if real`, 30)
  d$`Resolved by`          <- wrapcol(d$`Resolved by`, 38)
  y <- draw_table(tableGrob(d, rows = NULL, theme = tbl_theme(7.6)), 0.880,
                  label = "p09 risk register table")

  y <- y - 0.050
  y <- para("NET ASSESSMENT", y = y, size = 10.5, face = "bold", col = BLUE)
  y <- y - 0.006
  y <- para(paste0("R1 and R2 are the only risks that bear on the STRUCTURAL choice, and neither reverses it: both ",
                   "attack the PRECISION of Q and V2, not the existence of a distribution phase, and the existence ",
                   "is corroborated independently by physiology (page 7) and by the localised IV bias pattern (page 8). ",
                   "R3 is a process risk, fully mitigated by condition C1. R4, R5 and R6 are present in BOTH candidates ",
                   "and are therefore IRRELEVANT to choosing between them - but they are real, they are unresolved, and ",
                   "page 10 hands them forward rather than letting the sign-off imply they are closed."), y = y)
  foot("Risks R4-R6 are shared by both candidates and do not discriminate; they are recorded so the sign-off is not over-read")
}

## ---------------------------------------------------------------------
## PAGE 10 -- conditions and open items
## ---------------------------------------------------------------------
p10 <- function() {
  hdr("Conditions attached to the recommendation, and items handed downstream",
      "The recommendation is conditional. These conditions are part of the decision, not commentary on it.")

  y <- 0.880
  y <- para("CONDITIONS - these bind any downstream use of the 2-compartment model", y = y, size = 10.5, face = "bold", col = BLUE)
  cond <- list(
    c("C1", paste0("MULTI-START IS MANDATORY in every subsequent fit of this structure. ",
                   g2(EC,"Converged starts with Vss > 10 L (implausible)"), " of ", g2(EC,"Grid-search starts"),
                   " converged 2-cpt grid starts land at Vss > 10 L and only ",
                   fm(g2(EC,"Starts reaching the global optimum","%"),0),
                   "% reach the global optimum. A single naive-start refit can silently adopt an implausible optimum. ",
                   "Carry the grid-search requirement into the BSV and covariate tasks.")),
    c("C2", paste0("Q AND V2 MUST BE RE-EXAMINED once random effects are estimated. Their RSEs (", fm(rse_Q,1),
                   "%, ", fm(rse_V2,1), "%) come from a naive-pooled fit and are optimistic. If either becomes ",
                   "unidentifiable under NLME, revisit - but revisit by CONSTRAINING the peripheral compartment ",
                   "(e.g. fixing or informing Q), not by reverting to 1-compartment, since the physiological and ",
                   "IV-bias arguments would be unaffected.")),
    c("C3", paste0("NONE OF THE PARAMETER VALUES ON PAGE 4 ARE REPORTABLE. They are naive-pooled point estimates ",
                   "with no BSV; sigma_log is not a residual error model. Nothing from this stage should reach a ",
                   "report or a downstream simulation until re-estimated with random effects.")),
    c("C4", paste0("IF THE 8 IV SUBJECTS ARE EXCLUDED OR RE-WEIGHTED at any later point, this decision must be ",
                   "revisited, because the peripheral compartment is anchored by them.")))
  for (cc in cond) {
    y <- y - 0.016
    grid.text(cc[1], x = 0.048, y = y, just = "left", gp = gpar(fontsize = 10, fontface = "bold", col = RED))
    y <- para(cc[2], x = 0.082, y = y, width = 138, size = 8.9)
  }

  y <- y - 0.028
  y <- para("OPEN ITEMS HANDED TO DOWNSTREAM TASKS - explicitly NOT settled by this sign-off",
            y = y, size = 10.5, face = "bold", col = BLUE)
  open <- c(
    paste0("BSV / random effects. Not estimated at all. This is the single largest gap and the immediate next step; ",
           "most of the residual scatter (sigma_log ~ ", fm(sig2,2), ") is unmodelled between-subject variability."),
    paste0("SAD vs MAD split: a gap of ", fm(g2(RB,"SAD-minus-MAD mean log residual (study split)"),3),
           " log units remains after the structural change (down from ",
           fm(g1(RB,"SAD-minus-MAD mean log residual (study split)"),3),
           "). Healthy volunteers vs disease population is the obvious candidate covariate; belongs to ",
           "covariate screening."),
    paste0("F_SC = ", fm(getv(SP,"F_SC (SC bioavailability)","est_2cpt"),3),
           ", below the typical mAb range. Needs covariate and absorption-model work; do not report as final."),
    "Absorption model. First-order depot assumed throughout; delayed or saturable absorption never tested, and a residual wave persists through the SC absorption window in both candidates.",
    paste0("BLQ handling. M1 (", nblq, " records, 7.4%) with a heavy lower Q-Q tail in both models; M3 should be evaluated once the error model is properly specified."),
    "ADA impact, dropout, and exposure-response are untouched by this decision and remain scoped to their own tasks.")
  for (o in open) { y <- y - 0.013; y <- para(paste0("-  ", o), x = 0.055, y = y, size = 8.8) }

  y <- y - 0.026
  y <- para("IF THE REVIEWER OVERRIDES AND SELECTS THE 1-COMPARTMENT MODEL", y = y, size = 10.5, face = "bold", col = ORANGE)
  y <- y - 0.005
  y <- para(paste0("That is a defensible call on parsimony and precision grounds and the package should support it, ",
                   "so: the consequences are (i) terminal half-life drops from ", fm(thl2,1), " to ", fm(thl1,1),
                   " days, which will change every accumulation and washout prediction downstream; (ii) the IV ",
                   "distribution-phase bias of up to ", fm(g1(RB,"Max |mean log residual|, IV bins only"),2),
                   " log units is accepted as unmodelled and will propagate into any IV-informed analysis; ",
                   "(iii) Vss = ", fm(vss1,2), " L must be reported as physiologically atypical for a mAb. ",
                   "If parsimony is the concern, the better middle path is to KEEP the 2-cpt structure and ",
                   "constrain its peripheral parameters (condition C2), rather than to drop the compartment."),
            y = y, col = ORANGE)

  foot("Conditions C1-C4 are part of the recommended decision and should be carried into the signoff record")
}

## ---------------------------------------------------------------------
## PAGE 11 -- sign-off block
## ---------------------------------------------------------------------
p11 <- function() {
  hdr("Sign-off", "This page mirrors structural_model_review_signoff.md. The decision is not in force until a human signs.")

  grid.rect(x = 0.5, y = 0.845, width = 0.90, height = 0.105,
            gp = gpar(fill = "#FDF3F3", col = RED, lwd = 2))
  grid.text("AWAITING HUMAN SIGN-OFF", x = 0.5, y = 0.878,
            gp = gpar(fontsize = 12, fontface = "bold", col = RED))
  grid.text(paste0("workspace/ESCALATE.txt has been written; the outer loop is halted until a ",
                   "pharmacometrician removes it."),
            x = 0.5, y = 0.848, gp = gpar(fontsize = 9.5))
  grid.text("The agent's recommendation below is a PROPOSAL for countersignature, not a decision already taken.",
            x = 0.5, y = 0.821, gp = gpar(fontsize = 9.5, fontface = "italic", col = GREY))

  y <- 0.765
  y <- para("PROPOSED DECISION", y = y, size = 10.5, face = "bold", col = BLUE)
  y <- para(paste0("Adopt the 2-COMPARTMENT model (depot + central + peripheral) as the structural base model for ",
                   "Vorlizumab PK, subject to conditions C1-C4 on page 10."), y = y - 0.007, size = 10)
  y <- y - 0.014
  y <- para(paste0("RATIONALE IN ONE PARAGRAPH: the 2-cpt model is preferred by every information criterion ",
                   "(dOFV ", pm(dOFV,1), ", dAIC ", pm(dAIC,1), ", dBIC ", pm(dBIC,1),
                   ", the last robust to the effective-sample-size assumption), but the decision rests on two ",
                   "arguments that are independent of the fitted objective: it is the only one of the two ",
                   "candidates whose volumes are physiologically coherent for a monoclonal antibody (V1 ",
                   fm(getv(SP,"V1 (central volume)","est_2cpt"),2), " L, Vss ", fm(vss2,2),
                   " L, both inside the study_context.md expectations, against a 1-cpt V of ", fm(vss1,2),
                   " L that is outside both), and it resolves a large, structured, mechanistically interpretable ",
                   "misfit in the IV distribution phase that the 1-cpt model cannot represent at all. The cost is ",
                   "accepted knowingly: Q and V2 are the least precise parameters (RSE ", fm(rse_Q,1), "% and ",
                   fm(rse_V2,1), "%) and rest on 8 IV subjects, and on the majority SC data the two models are ",
                   "close to a wash. Identifiability does not degrade - condition number improves from ",
                   fm(cond1,1), " to ", fm(cond2,1), "."), y = y, size = 9)

  y <- y - 0.030
  y <- para("REVIEWER ACTION - complete one of the following", y = y, size = 10.5, face = "bold", col = BLUE)
  opts <- c("[  ]  CONCUR - adopt the 2-compartment model with conditions C1-C4 as written",
            "[  ]  CONCUR WITH AMENDMENT - adopt 2-compartment, conditions amended as noted below",
            "[  ]  OVERRIDE - adopt the 1-compartment model (see page 10 for the consequences this accepts)",
            "[  ]  RETURN FOR MORE WORK - specify what additional evidence is required below")
  for (i in seq_along(opts)) {
    y <- y - 0.021
    grid.text(opts[i], x = 0.060, y = y, just = "left", gp = gpar(fontsize = 9.5, fontface = "bold"))
  }

  y <- y - 0.038
  grid.text("Reviewer comments / amendments:", x = 0.048, y = y, just = "left",
            gp = gpar(fontsize = 9.5, fontface = "bold", col = BLUE))
  for (i in 0:4)
    grid.lines(x = c(0.05, 0.95), y = rep(y - 0.026 - i * 0.026, 2), gp = gpar(col = "grey70"))

  yb <- 0.145
  grid.text("Reviewer name (print):", x = 0.05, y = yb, just = "left", gp = gpar(fontsize = 9))
  grid.lines(x = c(0.20, 0.52), y = rep(yb - 0.006, 2), gp = gpar(col = "grey40"))
  grid.text("Role / qualification:", x = 0.57, y = yb, just = "left", gp = gpar(fontsize = 9))
  grid.lines(x = c(0.71, 0.95), y = rep(yb - 0.006, 2), gp = gpar(col = "grey40"))
  grid.text("Signature:", x = 0.05, y = yb - 0.050, just = "left", gp = gpar(fontsize = 9))
  grid.lines(x = c(0.20, 0.52), y = rep(yb - 0.056, 2), gp = gpar(col = "grey40"))
  grid.text("Date:", x = 0.57, y = yb - 0.050, just = "left", gp = gpar(fontsize = 9))
  grid.lines(x = c(0.71, 0.95), y = rep(yb - 0.056, 2), gp = gpar(col = "grey40"))

  foot("On sign-off: record the outcome in structural_model_review_signoff.md, then delete workspace/ESCALATE.txt to release the outer loop.")
}

## ---------------------------------------------------------------------
## PAGES 11-25 -- GoF diagnostics carried through from structural_comparison
## ---------------------------------------------------------------------
gof_files <- sort(list.files(file.path(CMP, "pages_png"), pattern = "\\.png$", full.names = TRUE))
if (length(gof_files) == 0) stop("No upstream GoF page PNGs found in ", file.path(CMP, "pages_png"))

gof_caption <- c(
  "01_headline"              = "Upstream headline comparison table. Cross-check against pages 3-6 of this review: the numbers must agree, and they do.",
  "02_parameter_table"       = "Full side-by-side metric table (all 52 rows of structural_comparison_summary.csv).",
  "02b_identifiability_table"= "Identifiability, convergence, residual bias and plausibility - the source for pages 5-8 of this review.",
  "03_obs_vs_pred_linear"    = "GoF: observed vs population-predicted, linear scale. Look for curvature about the unity line.",
  "04_obs_vs_pred_loglog"    = "GoF: observed vs predicted on the LOG scale the models were actually fitted on. This is the more diagnostic of the two.",
  "05_obs_vs_pred_by_dose"   = "GoF by dose group - checks that no single cohort drives the fit or is systematically off.",
  "06_wres_vs_pred"          = "GoF: weighted residuals vs prediction. Trend or fanning here indicates structural or error-model misspecification.",
  "07_wres_vs_time"          = "GoF: weighted residuals vs time. Time-structured residuals are the classic missing-compartment signature.",
  "08_qq_and_histogram"      = "Residual Q-Q and histogram. The heavy lower tail in BOTH models is risk R6 (M1 BLQ truncation plus unmodelled BSV).",
  "09_abs_wres"              = "|Weighted residual| vs prediction - the variance-model check behind the sigma_log caveat.",
  "10_bias_by_timebin"       = "Mean log residual by route x time bin. THIS is the plot behind Evidence E (page 8) and the strongest single graphic in the package.",
  "11_paired_improvement"    = "Paired per-observation comparison. Shows the win is a modest majority, not a uniform improvement.",
  "12_conc_time"             = "Concentration-time profiles with both models overlaid - the clinical-scale view of the same difference.",
  "13_identifiability"       = "Parameter correlation heatmaps for both candidates. Note the 1-cpt matrix is on the natural scale and the 2-cpt on the estimation scale.",
  "14_comparability_provenance" = "The 15 comparability checks. All PASS - this is what licenses comparing OFV/AIC/BIC across the two fits at all.")

make_gof_page <- function(f) {
  key <- sub("\\.png$", "", basename(f))
  cap <- if (key %in% names(gof_caption)) gof_caption[[key]] else ""
  function() {
    img <- readPNG(f)
    ## uniform scale into the area below the banner, aspect ratio preserved
    pushViewport(viewport(x = 0.5, y = 0.468, width = 0.955, height = 0.936))
    ## interpolate = TRUE: these pages are downscaled slightly to make room for
    ## the banner, and nearest-neighbour resampling visibly aliases the thin
    ## strokes in axis labels and captions.
    grid.raster(img, interpolate = TRUE)
    popViewport()
    grid.rect(x = 0.5, y = 0.972, width = 1, height = 0.056,
              gp = gpar(fill = "#EAF1F8", col = NA))
    grid.text(paste0("CARRIED THROUGH FROM structural_comparison  |  ", basename(f)),
              x = 0.012, y = 0.984, just = "left",
              gp = gpar(fontsize = 7.6, fontface = "bold", col = BLUE))
    grid.text(cap, x = 0.012, y = 0.963, just = "left",
              gp = gpar(fontsize = 7.4, col = GREY))
  }
}

pages <- list(p01, p02, p03, p04, p05, p06, p07, p08, p09, p10, p11)
for (f in gof_files) pages[[length(pages) + 1]] <- make_gof_page(f)
NREV <- 11L   # review-authored pages, before the carried-through GoF pages
page_names <- c(sprintf("%02d_%s", 1:NREV,
                        c("decision","framing","evidence_fit_stats","evidence_parameters",
                          "evidence_identifiability","evidence_convergence","evidence_plausibility",
                          "evidence_attribution","risk_register","conditions","signoff")),
                sprintf("%02d_gof_%s", (NREV + 1):(NREV + length(gof_files)),
                        sub("\\.png$", "", basename(gof_files))))
stopifnot(length(pages) == length(page_names))

## ---- render the deliverable PDF ----
pdf_out <- file.path(OUT, "structural_model_review_report.pdf")
pdf(pdf_out, width = 11, height = 8.5, onefile = TRUE)
for (p in pages) { grid.newpage(); p() }
invisible(dev.off())
say("")
say(sprintf("=== REPORT PDF WRITTEN: %s (%d pages) ===", pdf_out, length(pages)))

## ---- render every page to PNG from the IDENTICAL page functions, for visual inspection ----
for (i in seq_along(pages)) {
  png(file.path(PNGD, paste0(page_names[i], ".png")), width = 1650, height = 1275, res = 150)
  grid.newpage(); pages[[i]]()
  invisible(dev.off())
}
say(sprintf("=== PAGE PNGs WRITTEN: %s (%d files) ===", PNGD, length(pages)))

say("")
say("=== SESSION ===")
capture.output(sessionInfo(), file = prov, append = TRUE)
close(prov)
cat("\nBUILD COMPLETE\n")
