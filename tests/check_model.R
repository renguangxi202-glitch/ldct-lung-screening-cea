# =============================================================================
# check_model.R - lightweight sanity checks for the Markov model
# Usage (from the repository root):  Rscript tests/check_model.R
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root: Rscript tests/check_model.R")
}

source("R/01_parameters.R")
source("R/02_markov_model.R")

passed <- 0L
failed <- 0L

check <- function(desc, ok) {
  if (isTRUE(ok)) {
    passed <<- passed + 1L
    cat("PASS -", desc, "\n")
  } else {
    failed <<- failed + 1L
    cat("FAIL -", desc, "\n")
  }
}

for (strategy in c("usual_care", "ldct_screening")) {
  P <- transition_matrix(base_params, strategy)
  check(paste0("[", strategy, "] transition matrix rows sum to 1"),
        all(abs(rowSums(P) - 1) < 1e-12))
  check(paste0("[", strategy, "] transition probabilities are in [0, 1]"),
        all(P >= 0 & P <= 1))

  res <- run_markov(base_params, strategy)
  check(paste0("[", strategy, "] cohort occupancy sums to 1 in every cycle"),
        all(abs(rowSums(res$trace) - 1) < 1e-10))
  check(paste0("[", strategy, "] QALYs are positive and below the horizon length"),
        res$total_qaly > 0 && res$total_qaly < base_params$n_cycles)
  check(paste0("[", strategy, "] costs are positive"),
        res$total_cost > 0)
}

summ <- cea_summary(base_params)
check("ICER equals incremental cost / incremental QALY",
      abs(summ$icer[2] - summ$inc_cost[2] / summ$inc_qaly[2]) < 1e-8)
check("Incremental NMB equals WTP * dQALY - dCost",
      abs(summ$inc_nmb[2] - (base_params$wtp * summ$inc_qaly[2] - summ$inc_cost[2])) < 1e-6)

if (file.exists("outputs/tables/psa_summary.csv")) {
  ps <- read.csv("outputs/tables/psa_summary.csv")
  pce <- ps$value[ps$metric %in% c("prob_cost_effective_50000",
                                    "prob_cost_effective_100000",
                                    "prob_cost_effective_150000")]
  check("PSA probabilities are in [0, 1]", all(pce >= 0 & pce <= 1))
}

cat(sprintf("\n%d passed, %d failed\n", passed, failed))
if (failed > 0) quit(status = 1)