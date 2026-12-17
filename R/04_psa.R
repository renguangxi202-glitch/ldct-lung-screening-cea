# =============================================================================
# 04_psa.R
# Probabilistic sensitivity analysis (PSA), cost-effectiveness acceptability
# curves (CEAC) and expected value of perfect information (EVPI).
# Run from the repository root:  Rscript R/04_psa.R
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root (e.g. Rscript R/04_psa.R)")
}

source("R/01_parameters.R")
source("R/02_markov_model.R")

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

set.seed(20261218)   # reproducibility
n_sim <- 2000
wtp_grid <- seq(0, 200000, by = 2500)

# ---- 1. Draw parameters and run the model ------------------------------------
draws <- draw_psa_sample(psa_spec, n_sim)

# Store the parameter draws (used by the VOI and budget-impact modules)
draws_df <- data.frame(sim = seq_len(n_sim), as.data.frame(draws), check.names = FALSE)
write.csv(draws_df, "outputs/tables/psa_draws.csv", row.names = FALSE)

psa_mat <- matrix(NA_real_, nrow = n_sim, ncol = 7,
                  dimnames = list(NULL, c("cost_uc", "qaly_uc", "cost_sc", "qaly_sc",
                                          "inc_cost", "inc_qaly", "icer")))
for (i in seq_len(n_sim)) {
  p <- base_params
  for (nm in names(draws)) p[[nm]] <- draws[[nm]][i]

  uc <- run_markov(p, "usual_care")
  sc <- run_markov(p, "ldct_screening")

  d_cost <- sc$total_cost - uc$total_cost
  d_qaly <- sc$total_qaly - uc$total_qaly

  psa_mat[i, ] <- c(uc$total_cost, uc$total_qaly, sc$total_cost, sc$total_qaly,
                    d_cost, d_qaly, if (d_qaly != 0) d_cost / d_qaly else NA_real_)
}

psa_df <- as.data.frame(psa_mat)
psa_df$sim <- seq_len(n_sim)
psa_df$inc_nmb_100k <- base_params$wtp * psa_df$inc_qaly - psa_df$inc_cost
psa_df <- psa_df[, c("sim", "cost_uc", "qaly_uc", "cost_sc", "qaly_sc",
                     "inc_cost", "inc_qaly", "icer", "inc_nmb_100k")]

psa_out <- psa_df
num_cols <- setdiff(names(psa_out), "sim")
psa_out[num_cols] <- lapply(psa_out[num_cols], round, 6)
write.csv(psa_out, "outputs/tables/psa_results.csv", row.names = FALSE)

# ---- 2. PSA summary ----------------------------------------------------------
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))

prob_ce <- function(wtp) mean(wtp * psa_df$inc_qaly - psa_df$inc_cost > 0)

evpi_at <- function(wtp) {
  nmb_uc <- wtp * psa_df$qaly_uc - psa_df$cost_uc
  nmb_sc <- wtp * psa_df$qaly_sc - psa_df$cost_sc
  mean(pmax(nmb_uc, nmb_sc)) - max(mean(nmb_uc), mean(nmb_sc))
}

icer_pos <- psa_df$icer[is.finite(psa_df$icer) & psa_df$inc_qaly > 0]

summary_tbl <- data.frame(
  metric = c(
    "simulations",
    "mean_inc_cost", "median_inc_cost", "ci2.5_inc_cost", "ci97.5_inc_cost",
    "mean_inc_qaly", "median_inc_qaly", "ci2.5_inc_qaly", "ci97.5_inc_qaly",
    "mean_inc_nmb_100k", "median_icer_qaly_positive",
    "prob_cost_effective_50000", "prob_cost_effective_100000", "prob_cost_effective_150000",
    "prob_screening_dominates", "prob_usual_care_dominates",
    "evpi_100000"
  ),
  value = c(
    n_sim,
    mean(psa_df$inc_cost), median(psa_df$inc_cost), q(psa_df$inc_cost, 0.025), q(psa_df$inc_cost, 0.975),
    mean(psa_df$inc_qaly), median(psa_df$inc_qaly), q(psa_df$inc_qaly, 0.025), q(psa_df$inc_qaly, 0.975),
    mean(psa_df$inc_nmb_100k), median(icer_pos),
    prob_ce(50000), prob_ce(100000), prob_ce(150000),
    mean(psa_df$inc_cost < 0 & psa_df$inc_qaly > 0),
    mean(psa_df$inc_cost > 0 & psa_df$inc_qaly < 0),
    evpi_at(100000)
  )
)
summary_tbl$value <- round(summary_tbl$value, 4)
write.csv(summary_tbl, "outputs/tables/psa_summary.csv", row.names = FALSE)

cat("=== PSA summary ===\n")
print(summary_tbl, row.names = FALSE)

# ---- 3. CEAC and EVPI curve --------------------------------------------------
ceac <- do.call(rbind, lapply(wtp_grid, function(w) {
  p_sc <- prob_ce(w)
  nmb_uc <- w * psa_df$qaly_uc - psa_df$cost_uc
  nmb_sc <- w * psa_df$qaly_sc - psa_df$cost_sc
  evpi <- mean(pmax(nmb_uc, nmb_sc)) - max(mean(nmb_uc), mean(nmb_sc))
  data.frame(wtp = w, prob_ldct_cost_effective = p_sc,
             prob_usual_care_cost_effective = 1 - p_sc, evpi = evpi)
}))
write.csv(ceac, "outputs/tables/ceac_evpi.csv", row.names = FALSE)

cat("\nPSA, CEAC and EVPI written to outputs/tables/\n")