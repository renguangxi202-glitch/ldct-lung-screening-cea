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

# ---- Extended v2 modules: VOI, two-way / threshold / scenario, BIA ----------
if (file.exists("outputs/tables/psa_draws.csv") && file.exists("outputs/tables/evppi_single.csv")) {
  draws <- read.csv("outputs/tables/psa_draws.csv", check.names = FALSE)
  check("psa_draws has 2,000 rows and all 17 PSA parameters",
        nrow(draws) == 2000 && all(psa_spec$parameter %in% names(draws)))

  es <- read.csv("outputs/tables/evppi_single.csv")
  eg <- read.csv("outputs/tables/evppi_groups.csv")
  evs <- read.csv("outputs/tables/evpi_summary.csv")
  evpi_person <- evs$value[evs$metric == "evpi_per_person"]
  check("single-parameter EVPPI is non-negative and <= total EVPI",
        nrow(es) == nrow(psa_spec) &&
          all(es$evppi_per_person >= -1e-8) &&
          all(es$evppi_per_person <= evpi_person + 1e-6))
  check("group EVPPI is non-negative and <= total EVPI",
        nrow(eg) == 4 &&
          all(eg$evppi_per_person >= -1e-8) &&
          all(eg$evppi_per_person <= evpi_person + 1e-6))
  check("population EVPI equals per-person EVPI x population multiplier",
        abs(evs$value[evs$metric == "evpi_population"] -
              evpi_person * evs$value[evs$metric == "value_multiplier"]) < 1e-6)
}

if (file.exists("outputs/tables/threshold_analysis.csv") &&
    file.exists("outputs/tables/two_way_sensitivity.csv") &&
    file.exists("outputs/tables/scenario_analysis.csv")) {
  th <- read.csv("outputs/tables/threshold_analysis.csv")
  tw <- read.csv("outputs/tables/two_way_sensitivity.csv")
  sc <- read.csv("outputs/tables/scenario_analysis.csv")

  be <- th$breakeven_c_ldct[th$wtp == base_params$wtp]
  p_be <- base_params
  p_be$c_ldct <- be
  check("break-even LDCT price yields incremental NMB = 0 at base WTP",
        length(be) == 1 && is.finite(be) && abs(cea_summary(p_be)$inc_nmb[2]) < 1e-2)

  check("two-way grid contains the base-case point with finite NMB",
        any(abs(tw$p_inc_total - base_params$p_inc_total) < 1e-9 &
              abs(tw$c_ldct - base_params$c_ldct) < 1e-9) &&
          all(is.finite(tw$inc_nmb)))

  base_row <- sc[sc$scenario == "Base case", ]
  check("base-case scenario reproduces deterministic base-case ICER",
        nrow(base_row) == 1 && abs(base_row$icer - summ$icer[2]) < 1e-6)
}

if (file.exists("outputs/tables/bia_base_case.csv") &&
    file.exists("outputs/tables/bia_psa_summary.csv") &&
    file.exists("outputs/tables/bia_summary.csv")) {
  bb <- read.csv("outputs/tables/bia_base_case.csv")
  bp <- read.csv("outputs/tables/bia_psa_summary.csv")
  bs <- read.csv("outputs/tables/bia_summary.csv")

  check("budget-impact components add up to net budget impact",
        nrow(bb) == bia_settings$years &&
          all(abs(bb$total_screening + bb$total_cancer_delta - bb$net_budget_impact) < 1e-5))
  check("cumulative net budget impact equals cumulative sum of annual net impacts",
        max(abs(bb$cumulative_net_budget_impact - cumsum(bb$net_budget_impact))) < 1e-5)
  check("PSA budget-impact interval is ordered",
        all(bp$lower_95_cumulative <= bp$upper_95_cumulative) &&
          all(bp$lower_95_annual <= bp$upper_95_annual))
  check("PSA 5-year mean matches last-year cumulative mean",
        abs(bs$value[bs$metric == "psa_mean_5y_net"] -
              bp$mean_cumulative[bp$year == bia_settings$years]) < 1e-6)
}

cat(sprintf("\n%d passed, %d failed\n", passed, failed))
if (failed > 0) quit(status = 1)