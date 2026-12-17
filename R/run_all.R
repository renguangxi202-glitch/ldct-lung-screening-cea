# =============================================================================
# run_all.R - reproduce every number and figure in this repository
# Usage (from the repository root):
#   Rscript R/run_all.R
# Requires: R >= 4.1, ggplot2, dplyr, tidyr, patchwork, scales, mgcv
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root: Rscript R/run_all.R")
}

t0 <- Sys.time()
steps <- c("R/03_deterministic.R", "R/04_psa.R", "R/05_voi.R",
           "R/06_two_way.R", "R/07_budget_impact.R", "R/08_figures.R")

for (s in steps) {
  cat("\n============================================================\n")
  cat("Running:", s, "\n")
  cat("============================================================\n")
  source(s, echo = FALSE)
}

cat("\nAll done in", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "seconds.\n")
cat("Outputs: outputs/tables/*.csv and outputs/figures/*.png\n")
cat("Extended modules: VOI (EVPI/EVPPI), two-way sensitivity, break-even pricing, scenario and budget-impact analysis.\n")