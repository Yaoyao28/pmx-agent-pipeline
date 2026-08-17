# Pre-flight probe of the two upstream fit outputs.
# Purpose: characterise what is ACTUALLY on disk before building the
# comparison, rather than trusting the progress log's narrative.
suppressPackageStartupMessages(library(dplyr))

ws <- "C:/Projects/PMX agent project/workspace"
d1 <- file.path(ws, "structural_1cpt_fit")
d2 <- file.path(ws, "structural_2cpt_fit")

cat("=============== RDS STRUCTURE ===============\n")
for (f in c(file.path(d1, "structural_1cpt_fit.rds"),
            file.path(d2, "structural_2cpt_fit.rds"))) {
  cat("\n---", basename(f), "---\n")
  obj <- readRDS(f)
  cat("class:", class(obj), "\n")
  cat("names:", paste(names(obj), collapse = ", "), "\n")
  str(obj, max.level = 2, list.len = 40)
}

cat("\n=============== PREDICTION FILES ===============\n")
p1 <- read.csv(file.path(d1, "structural_1cpt_predictions.csv"), stringsAsFactors = FALSE)
p2 <- read.csv(file.path(d2, "structural_2cpt_predictions.csv"), stringsAsFactors = FALSE)
cat("1cpt: nrow =", nrow(p1), " cols:", paste(names(p1), collapse = ","), "\n")
cat("2cpt: nrow =", nrow(p2), " cols:", paste(names(p2), collapse = ","), "\n")

cat("\n-- row-for-row alignment (comparability of the fitted data subset) --\n")
cat("same nrow:            ", nrow(p1) == nrow(p2), "\n")
cat("identical ID vector:  ", identical(p1$ID, p2$ID), "\n")
cat("identical TIME_HR:    ", identical(p1$TIME_HR, p2$TIME_HR), "\n")
cat("identical USUBJID:    ", identical(p1$USUBJID, p2$USUBJID), "\n")
cat("max |DV diff|:        ", max(abs(p1$DV - p2$DV)), "\n")
cat("n subjects 1cpt/2cpt: ", length(unique(p1$ID)), length(unique(p2$ID)), "\n")

cat("\n-- WRES definition check (is WRES = LOGRES / sigma_log?) --\n")
r1 <- read.csv(file.path(d1, "structural_1cpt_fit_results.csv"), stringsAsFactors = FALSE)
r2 <- read.csv(file.path(d2, "structural_2cpt_fit_results.csv"), stringsAsFactors = FALSE)
s1 <- r1$estimate[r1$parameter == "sigma_log"]
s2 <- r2$estimate[r2$parameter == "sigma_log"]
cat("max |WRES - LOGRES/sigma| 1cpt:", max(abs(p1$WRES - p1$LOGRES / s1)), "\n")
cat("max |WRES - LOGRES/sigma| 2cpt:", max(abs(p2$WRES - p2$LOGRES / s2)), "\n")
cat("max |LOGRES - log(DV/IPRED)| 1cpt:", max(abs(p1$LOGRES - log(p1$DV / p1$IPRED))), "\n")
cat("max |LOGRES - log(DV/IPRED)| 2cpt:", max(abs(p2$LOGRES - log(p2$DV / p2$IPRED))), "\n")
cat("max |RES - (DV-IPRED)| 1cpt:", max(abs(p1$RES - (p1$DV - p1$IPRED))), "\n")

cat("\n-- SSR recomputation from predictions on disk --\n")
cat("1cpt SSR reported:", r1$estimate[r1$parameter == "SSR"],
    " recomputed:", sum(p1$LOGRES^2), "\n")
cat("2cpt SSR reported:", r2$estimate[r2$parameter == "SSR"],
    " recomputed:", sum(p2$LOGRES^2), "\n")

cat("\n=============== STRATIFICATION LEVELS ===============\n")
print(table(p1$STUDYID, p1$PLANNED_ROUTE))
print(table(p1$PLANNED_ROUTE, p1$DOSE_MG))
print(table(p1$REGIMEN))
cat("TIME_DAY range:", range(p1$TIME_DAY), "\n")
cat("DV range:", range(p1$DV), "\n")

cat("\n=============== RESULTS-FILE PARAMETER KEYS ===============\n")
cat("1cpt:", paste(r1$parameter, collapse = ", "), "\n\n")
cat("2cpt:", paste(r2$parameter, collapse = ", "), "\n")
