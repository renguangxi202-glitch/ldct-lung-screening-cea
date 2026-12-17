# =============================================================================
# 07_budget_impact.R
# Budget impact analysis (BIA) for rolling out annual LDCT screening to an
# eligible population over 5 years, using an annual uptake ramp. Includes
# decomposition into screening/work-up costs vs. cancer-care offsets and a
# probabilistic budget-impact interval from the PSA parameter draws.
# Run from the repository root:  Rscript R/07_budget_impact.R
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root (e.g. Rscript R/07_budget_impact.R)")
}
source("R/01_parameters.R")
source("R/02_markov_model.R")

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

if (!file.exists("outputs/tables/psa_draws.csv")) {
  stop("Run R/04_psa.R first: outputs/tables/psa_draws.csv is missing.")
}

psa_draws <- read.csv("outputs/tables/psa_draws.csv", check.names = FALSE)

years <- bia_settings$years
pop   <- bia_settings$eligible_population
uptake <- bia_settings$uptake
if (length(uptake) != years) stop("bia_settings$uptake must have length bia_settings$years.")

# Undiscounted per-cycle cost components for the first `years` cycles.
cycle_components <- function(params, strategy, years) {
  res <- run_markov(params, strategy)
  n <- as.integer(params$n_cycles)
  avg_occ <- (res$trace[1:n, , drop = FALSE] + res$trace[2:(n + 1), , drop = FALSE]) / 2
  rew <- res$rewards
  screening <- as.numeric(avg_occ[, "Well"] * rew$screen_cost)
  cancer <- as.numeric(avg_occ[, "Localized"] * params$c_local +
                      avg_occ[, "Advanced"] * params$c_adv)
  data.frame(cycle = seq_len(n), screening = screening, cancer = cancer,
             total = screening + cancer)
}

# ---- 1. Deterministic base-case BIA ------------------------------------------
uc_comp <- cycle_components(base_params, "usual_care", years)
sc_comp <- cycle_components(base_params, "ldct_screening", years)
idx <- seq_len(years)

# Internal consistency: components should sum to the model's cycle cost
chk_uc <- run_markov(base_params, "usual_care")$cycle_cost[idx]
chk_sc <- run_markov(base_params, "ldct_screening")$cycle_cost[idx]
stopifnot(max(abs(uc_comp$total[idx] - chk_uc)) < 1e-6,
          max(abs(sc_comp$total[idx] - chk_sc)) < 1e-6)

bia_base <- data.frame(
  year = idx,
  uptake = uptake,
  per_person_screening = sc_comp$screening[idx],
  per_person_cancer_delta = sc_comp$cancer[idx] - uc_comp$cancer[idx],
  per_person_net = sc_comp$total[idx] - uc_comp$total[idx]
)
bia_base$total_screening <- pop * uptake * bia_base$per_person_screening
bia_base$total_cancer_delta <- pop * uptake * bia_base$per_person_cancer_delta
bia_base$net_budget_impact <- pop * uptake * bia_base$per_person_net
bia_base$cumulative_net_budget_impact <- cumsum(bia_base$net_budget_impact)

stopifnot(all(abs(bia_base$total_screening + bia_base$total_cancer_delta -
                    bia_base$net_budget_impact) < 1e-6))

write.csv(bia_base, "outputs/tables/bia_base_case.csv", row.names = FALSE)

# ---- 2. Probabilistic BIA using PSA parameter draws --------------------------
n_sim <- nrow(psa_draws)
net_mat <- matrix(NA_real_, nrow = n_sim, ncol = years)
cum_mat <- matrix(NA_real_, nrow = n_sim, ncol = years)

for (i in seq_len(n_sim)) {
  p <- base_params
  for (nm in psa_spec$parameter) p[[nm]] <- psa_draws[[nm]][i]
  uc_i <- cycle_components(p, "usual_care", years)
  sc_i <- cycle_components(p, "ldct_screening", years)
  net_i <- pop * uptake * (sc_i$total[idx] - uc_i$total[idx])
  net_mat[i, ] <- net_i
  cum_mat[i, ] <- cumsum(net_i)
}

qfun <- function(x, prob) unname(quantile(x, prob, na.rm = TRUE))

bia_psa <- data.frame(
  year = idx,
  uptake = uptake,
  mean_annual = colMeans(net_mat),
  median_annual = apply(net_mat, 2, median),
  lower_95_annual = apply(net_mat, 2, qfun, prob = 0.025),
  upper_95_annual = apply(net_mat, 2, qfun, prob = 0.975),
  mean_cumulative = colMeans(cum_mat),
  median_cumulative = apply(cum_mat, 2, median),
  lower_95_cumulative = apply(cum_mat, 2, qfun, prob = 0.025),
  upper_95_cumulative = apply(cum_mat, 2, qfun, prob = 0.975)
)
write.csv(bia_psa, "outputs/tables/bia_psa_summary.csv", row.names = FALSE)

# ---- 3. Headline totals -------------------------------------------------------
peak_year <- which.max(bia_base$net_budget_impact)
bia_summary <- data.frame(
  metric = c("eligible_population", "horizon_years", "total_net_budget_impact",
             "total_screening_and_workup", "total_cancer_care_offset",
             "peak_annual_net_budget_impact", "peak_year",
             "psa_mean_5y_net", "psa_median_5y_net",
             "psa_95_lower_5y_net", "psa_95_upper_5y_net",
             "psa_prob_net_positive_5y"),
  value = c(pop, years,
            sum(bia_base$net_budget_impact),
            sum(bia_base$total_screening),
            sum(bia_base$total_cancer_delta),
            bia_base$net_budget_impact[peak_year], peak_year,
            mean(cum_mat[, years]), median(cum_mat[, years]),
            qfun(cum_mat[, years], 0.025), qfun(cum_mat[, years], 0.975),
            mean(cum_mat[, years] > 0))
)
write.csv(bia_summary, "outputs/tables/bia_summary.csv", row.names = FALSE)

cat("=== Budget impact analysis ===\n")
cat(sprintf("Eligible population: %s; horizon: %d years; uptake ramp: %s\n",
            format(pop, big.mark = ",", scientific = FALSE), years,
            paste(sprintf("%.0f%%", uptake * 100), collapse = " -> ")))
print(bia_base[, c("year", "uptake", "total_screening", "total_cancer_delta",
                   "net_budget_impact", "cumulative_net_budget_impact")], row.names = FALSE)
cat(sprintf("\n5-year net budget impact: $%.1fM (screening/work-up $%.1fM; cancer-care offset $%.1fM)\n",
            sum(bia_base$net_budget_impact) / 1e6,
            sum(bia_base$total_screening) / 1e6,
            sum(bia_base$total_cancer_delta) / 1e6))
cat(sprintf("PSA 5-year net: mean $%.1fM; 95%% interval $%.1fM to $%.1fM; P(net > 0) = %.1f%%\n",
            mean(cum_mat[, years]) / 1e6,
            qfun(cum_mat[, years], 0.025) / 1e6,
            qfun(cum_mat[, years], 0.975) / 1e6,
            100 * mean(cum_mat[, years] > 0)))

cat("\nBudget-impact tables written to outputs/tables/\n")