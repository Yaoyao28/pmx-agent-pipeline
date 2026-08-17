# =====================================================================
# Task: structural_1cpt_fit -- identifiability addendum
#
# Adds parameter correlation matrix + condition number to the 1-cpt fit
# outputs. structural_model_review requires "RSE, condition number" for
# each candidate model, so these are produced here at fit time rather
# than being back-derived downstream.
#
# Conventions (must match structural_2cpt_fit for the comparison to be
# meaningful):
#   - covariance on the ESTIMATION (transformed) scale:
#         cov = sigma2_hat * solve(J'J),  sigma2_hat = SSR / n  (profiled ML)
#     This is the same sigma2 used for the reported OFV/SEs, not the
#     SSR/(n-p) that summary.nls.lm defaults to.
#   - condition number = max(eigen) / min(eigen) of the CORRELATION
#     matrix of the estimates (NONMEM-style). >1000 conventionally
#     flags ill-conditioning.
# =====================================================================

suppressMessages(library(dplyr))

ROOT   <- "C:/Projects/PMX agent project"
OUTDIR <- file.path(ROOT, "workspace", "structural_1cpt_fit")

obj <- readRDS(file.path(OUTDIR, "structural_1cpt_fit.rds"))
fit <- obj$fit
n   <- obj$n_obs
p   <- length(fit$par)

sigma2 <- obj$metrics$SSR / n            # profiled ML variance
H      <- fit$hessian                    # Levenberg-Marquardt J'J
cov_t  <- sigma2 * solve(H)
dimnames(cov_t) <- list(names(fit$par), names(fit$par))

cor_t  <- cov2cor(cov_t)
ev     <- eigen(cor_t, symmetric = TRUE)$values
cond   <- max(ev) / min(ev)

# Same quantity on the natural scale, via the delta method, so a reader
# can see whether the conditioning is an artefact of the log/logit
# transforms. J_nat = diag(d natural / d transformed).
theta  <- obj$theta
jac    <- diag(c(theta[["CL"]],          # d exp(lCL)/d lCL
                 theta[["V"]],
                 theta[["KA"]],
                 theta[["FSC"]] * (1 - theta[["FSC"]])))   # d plogis/d tFSC
cov_n  <- jac %*% cov_t %*% t(jac)
dimnames(cov_n) <- list(c("CL", "V", "KA", "F_SC"), c("CL", "V", "KA", "F_SC"))
cor_n  <- cov2cor(cov_n)
ev_n   <- eigen(cor_n, symmetric = TRUE)$values
cond_n <- max(ev_n) / min(ev_n)

cat("--- Parameter correlation matrix (natural scale) ---\n")
print(round(cor_n, 4))
cat(sprintf("\nEigenvalues (natural-scale correlation): %s\n",
            paste(sprintf("%.4f", ev_n), collapse = ", ")))
cat(sprintf("Condition number (natural scale)    : %.2f\n", cond_n))
cat(sprintf("Condition number (estimation scale) : %.2f\n", cond))

# Largest off-diagonal correlation -- the practical identifiability flag.
od <- cor_n
diag(od) <- NA
imax <- which(abs(od) == max(abs(od), na.rm = TRUE), arr.ind = TRUE)[1, ]
max_pair <- paste(rownames(cor_n)[imax[["row"]]],
                  colnames(cor_n)[imax[["col"]]], sep = "-")
max_cor  <- od[imax[["row"]], imax[["col"]]]
cat(sprintf("Largest |correlation|: %s = %.4f\n", max_pair, max_cor))

cor_out <- as.data.frame(cor_n)
cor_out <- cbind(parameter = rownames(cor_n), cor_out)
write.csv(cor_out, file.path(OUTDIR, "structural_1cpt_correlation.csv"),
          row.names = FALSE)

# Append the scalar diagnostics to the main results table.
res <- read.csv(file.path(OUTDIR, "structural_1cpt_fit_results.csv"),
                stringsAsFactors = FALSE)
res <- res[!res$parameter %in% c("condition_number",
                                 "condition_number_est_scale",
                                 "max_abs_param_correlation"), ]
add <- data.frame(
  model     = res$model[1],
  parameter = c("condition_number", "condition_number_est_scale",
                "max_abs_param_correlation"),
  estimate  = c(cond_n, cond, max_cor),
  se        = NA_real_, rse_pct = NA_real_,
  ci_lower  = NA_real_, ci_upper = NA_real_,
  units     = c("eigenvalue ratio, natural-scale corr matrix",
                "eigenvalue ratio, log/logit-scale corr matrix",
                paste0("pair: ", max_pair)),
  stringsAsFactors = FALSE
)
res <- rbind(res, add)
write.csv(res, file.path(OUTDIR, "structural_1cpt_fit_results.csv"),
          row.names = FALSE)

obj$correlation_natural   <- cor_n
obj$correlation_estimation<- cor_t
obj$covariance_natural    <- cov_n
obj$eigenvalues_natural   <- ev_n
obj$condition_number      <- cond_n
obj$condition_number_est_scale <- cond
obj$max_abs_param_correlation  <- c(pair = max_pair, value = max_cor)
saveRDS(obj, file.path(OUTDIR, "structural_1cpt_fit.rds"))

cat("\nWrote structural_1cpt_correlation.csv and updated results CSV + RDS.\n")
