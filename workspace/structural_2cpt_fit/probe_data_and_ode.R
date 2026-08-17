# =====================================================================
# Pre-flight probe for structural_2cpt_fit
#   (a) characterise the analysis dataset (records, BLQ, subjects, units)
#   (b) confirm the $ODE 2-cpt implementation agrees with the equivalent
#       $PKMODEL analytic solution at the same parameters, so the
#       objective function is not solver-limited
#   (c) time a single nls.lm fit to size the grid search
# =====================================================================

suppressMessages({
  library(mrgsolve)
  library(minpack.lm)
  library(dplyr)
})

ROOT   <- "C:/Projects/PMX agent project"
OUTDIR <- file.path(ROOT, "workspace", "structural_2cpt_fit")
DATAF  <- file.path(ROOT, "workspace", "integration", "integration_dataset.csv")

raw <- read.csv(DATAF, stringsAsFactors = FALSE)

cat("=== (a) DATASET ===\n")
cat(sprintf("total records            : %d\n", nrow(raw)))
cat(sprintf("dose records (EVID==1)   : %d\n", sum(raw$EVID == 1)))
cat(sprintf("obs records (EVID==0)    : %d\n", sum(raw$EVID == 0)))
cat(sprintf("  fitted (MDV==0)        : %d\n", sum(raw$EVID == 0 & raw$MDV == 0)))
cat(sprintf("  BLQ/excluded (MDV==1)  : %d (%.1f%% of obs)\n",
            sum(raw$EVID == 0 & raw$MDV == 1),
            100 * sum(raw$EVID == 0 & raw$MDV == 1) / sum(raw$EVID == 0)))
cat(sprintf("subjects with fitted obs : %d\n",
            length(unique(raw$ID[raw$EVID == 0 & raw$MDV == 0]))))
cat(sprintf("subjects total           : %d\n", length(unique(raw$ID))))
cat(sprintf("TIME range (source units): %.1f - %.1f\n",
            min(raw$TIME), max(raw$TIME)))
cat("TIME max by study (source units):\n")
print(tapply(raw$TIME, raw$STUDYID, max))
cat("dose times, MAD Q4W example (source units):\n")
print(head(sort(unique(raw$TIME[raw$EVID == 1 & raw$STUDYID == "VLZ-001-102"])), 6))
cat("CMT x EVID:\n"); print(table(CMT = raw$CMT, EVID = raw$EVID))
cat("records by planned route:\n"); print(table(raw$PLANNED_ROUTE))
cat("subjects by planned route:\n")
print(tapply(raw$ID, raw$PLANNED_ROUTE, function(x) length(unique(x))))
cat(sprintf("all fitted DV strictly positive: %s\n",
            all(raw$DV[raw$EVID == 0 & raw$MDV == 0] > 0)))
cat(sprintf("any NA in EVID/MDV/CMT/TIME  : %s\n",
            any(is.na(raw$EVID), is.na(raw$MDV), is.na(raw$CMT), is.na(raw$TIME))))

# ---------------------------------------------------------------------
dat <- raw %>%
  mutate(TIME = TIME / 24,
         AMT  = ifelse(is.na(AMT), 0, AMT),
         DV   = suppressWarnings(as.numeric(DV))) %>%
  arrange(ID, TIME, -EVID)
dat$OBSID <- seq_len(nrow(dat))
sim_data <- dat %>% select(ID, TIME, AMT, CMT, EVID, OBSID)
obs      <- dat %>% filter(EVID == 0, MDV == 0)

# ---------------------------------------------------------------------
cat("\n=== (b) $ODE vs $PKMODEL analytic equivalence ===\n")

code_ode <- '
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

code_ana <- '
$PARAM CL = 0.25, V1 = 3.5, Q = 0.4, V2 = 2.8, KA = 0.3, FSC = 0.7
$CMT DEPOT CENT PERIPH
$PKMODEL ncmt = 2, depot = TRUE
$MAIN
F_DEPOT = FSC;
double V2i = V1;
double V3i = V2;
$TABLE
capture IPRED = CENT / V1;
'

mod_ode <- mcode_cache("pk2cpt_probe_ode", code_ode,
                       soloc = file.path(OUTDIR, "mrgsolve_build"))

# $PKMODEL expects V2/V3 naming for a 2-cpt depot model; build a variant
# whose parameter names match the analytic solver's expectations.
code_ana2 <- '
$PARAM CL = 0.25, V2 = 3.5, Q = 0.4, V3 = 2.8, KA = 0.3, FSC = 0.7
$CMT DEPOT CENT PERIPH
$PKMODEL ncmt = 2, depot = TRUE
$MAIN
F_DEPOT = FSC;
$TABLE
capture IPRED = CENT / V2;
'
mod_ana <- mcode_cache("pk2cpt_probe_ana", code_ana2,
                       soloc = file.path(OUTDIR, "mrgsolve_build"))

th <- c(CL = 0.24, V1 = 3.5, Q = 0.25, V2 = 3.1, KA = 0.44, FSC = 0.49)

o1 <- mod_ode %>%
  param(CL = th[["CL"]], V1 = th[["V1"]], Q = th[["Q"]],
        V2 = th[["V2"]], KA = th[["KA"]], FSC = th[["FSC"]]) %>%
  mrgsim_d(data = sim_data, obsonly = TRUE, carry_out = "OBSID",
           atol = 1e-8, rtol = 1e-8) %>% as.data.frame()

o2 <- mod_ana %>%
  param(CL = th[["CL"]], V2 = th[["V1"]], Q = th[["Q"]],
        V3 = th[["V2"]], KA = th[["KA"]], FSC = th[["FSC"]]) %>%
  mrgsim_d(data = sim_data, obsonly = TRUE, carry_out = "OBSID") %>%
  as.data.frame()

a <- o1$IPRED[match(obs$OBSID, o1$OBSID)]
b <- o2$IPRED[match(obs$OBSID, o2$OBSID)]
maxrel <- max(abs(a - b) / pmax(abs(b), 1e-30))
cat(sprintf("n compared: %d | max relative difference: %.3g\n", length(a), maxrel))
cat(sprintf("ODE vs analytic agreement acceptable (<1e-5): %s\n", maxrel < 1e-5))

# ---------------------------------------------------------------------
cat("\n=== (c) single-fit timing ===\n")
logDV <- log(obs$DV); n_obs <- nrow(obs)
untransform <- function(p) c(CL = exp(p[["lCL"]]), V1 = exp(p[["lV1"]]),
                             Q = exp(p[["lQ"]]), V2 = exp(p[["lV2"]]),
                             KA = exp(p[["lKA"]]), FSC = plogis(p[["tFSC"]]))
predict_conc <- function(p) {
  t2 <- untransform(p)
  out <- mod_ode %>%
    param(CL = t2[["CL"]], V1 = t2[["V1"]], Q = t2[["Q"]], V2 = t2[["V2"]],
          KA = t2[["KA"]], FSC = t2[["FSC"]]) %>%
    mrgsim_d(data = sim_data, obsonly = TRUE, carry_out = "OBSID",
             atol = 1e-8, rtol = 1e-8) %>% as.data.frame()
  out$IPRED[match(obs$OBSID, out$OBSID)]
}
resid_fun <- function(p) {
  ip <- try(predict_conc(p), silent = TRUE)
  if (inherits(ip, "try-error")) return(rep(1e6, n_obs))
  ip[!is.finite(ip) | ip <= 0] <- 1e-12
  r <- logDV - log(ip); r[!is.finite(r)] <- 1e6; r
}
st <- c(lCL = log(1), lV1 = log(5), lQ = log(1), lV2 = log(5),
        lKA = log(0.5), tFSC = qlogis(0.7))
tt <- system.time(f <- nls.lm(par = st, fn = resid_fun,
                              control = nls.lm.control(maxiter = 200, maxfev = 5000,
                                                       ftol = 1e-10, ptol = 1e-10)))
cat(sprintf("one fit: %.2f s, %d iterations, SSR=%.4f, info=%d\n",
            tt[["elapsed"]], f$niter, f$deviance, f$info))
cat(sprintf("=> 486 serial starts would take roughly %.0f s (%.1f min)\n",
            486 * tt[["elapsed"]], 486 * tt[["elapsed"]] / 60))
cat("\nProbe complete.\n")
