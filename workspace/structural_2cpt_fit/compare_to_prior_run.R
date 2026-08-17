# Reproducibility check: this re-execution vs the artifacts left in
# workspace/structural_2cpt_fit by the previous run of the same task
# (moved to prior_run/ before this run so verification could not pass on
# stale files). Numeric columns are compared on the shared parameter set.
OUTDIR <- "C:/Projects/PMX agent project/workspace/structural_2cpt_fit"
new <- read.csv(file.path(OUTDIR, "structural_2cpt_fit_results.csv"), stringsAsFactors = FALSE)
old <- read.csv(file.path(OUTDIR, "prior_run", "structural_2cpt_fit_results.csv"), stringsAsFactors = FALSE)

shared <- intersect(new$parameter, old$parameter)
cat(sprintf("parameters in new: %d | in prior: %d | shared: %d\n",
            nrow(new), nrow(old), length(shared)))
cat("rows only in new  :", paste(setdiff(new$parameter, old$parameter), collapse = ", "), "\n")
cat("rows only in prior:", paste(setdiff(old$parameter, new$parameter), collapse = ", "), "\n\n")

cmp <- data.frame(
  parameter = shared,
  new = new$estimate[match(shared, new$parameter)],
  old = old$estimate[match(shared, old$parameter)]
)
cmp$abs_diff <- abs(cmp$new - cmp$old)
cmp$rel_diff <- cmp$abs_diff / pmax(abs(cmp$old), 1e-12)

# grid_search_seconds is wall clock, not a model metric -- excluded.
cmp_m <- cmp[cmp$parameter != "grid_search_seconds", ]
cat("Largest relative differences (model metrics only):\n")
print(head(cmp_m[order(-cmp_m$rel_diff), ], 8), row.names = FALSE)
cat(sprintf("\nMax relative difference across %d model metrics: %.3g\n",
            nrow(cmp_m), max(cmp_m$rel_diff)))
cat(sprintf("Exactly reproduced (rel diff < 1e-9): %d / %d\n",
            sum(cmp_m$rel_diff < 1e-9), nrow(cmp_m)))
cat(sprintf("\nWall clock -- prior run: %.1f s | this run: %.1f s (run log, not a metric)\n",
            old$estimate[match("grid_search_seconds", old$parameter)],
            new$estimate[match("grid_search_seconds", new$parameter)]))

# predictions cross-check
pn <- read.csv(file.path(OUTDIR, "structural_2cpt_predictions.csv"))
po <- read.csv(file.path(OUTDIR, "prior_run", "structural_2cpt_predictions.csv"))
cat(sprintf("\nPredictions: %d vs %d rows | max |IPRED diff| = %.3g\n",
            nrow(pn), nrow(po), max(abs(pn$IPRED - po$IPRED))))
