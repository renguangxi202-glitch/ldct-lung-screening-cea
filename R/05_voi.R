# =============================================================================
# 05_voi.R
# Value of information (VOI): per-person EVPI, population EVPI, and
# expected value of partial perfect information (EVPPI) for individual
# parameters and parameter groups.
#
# EVPPI is estimated with a regression metamodel (Strong et al., 2014,
# Med Decis Making): for each parameter, incremental NMB is regressed on a
# penalized spline of that parameter (mgcv::gam, REML); group EVPPI uses an
# additive GAM over the parameters in each group. The conditional mean INB is
# then plugged into the EVPPI formula. A bin-mean estimate is reported as a
# non-parametric cross-check.
# Run from the repository root after 04_psa.R:  Rscript R/05_voi.R
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root (e.g. Rscript R/05_voi.R)")
}
source("R/01_parameters.R")
suppressPackageStartupMessages(library(mgcv))

if (!file.exists("outputs/tables/psa_results.csv") || !file.exists("outputs/tables/psa_draws.csv")) {
  stop("Run R/04_psa.R first: outputs/tables/psa_results.csv or psa_draws.csv is missing.")
}

psa   <- read.csv("outputs/tables/psa_results.csv", check.names = FALSE)
draws <- read.csv("outputs/tables/psa_draws.csv", check.names = FALSE)
stopifnot(nrow(psa) == nrow(draws), all(psa$sim == draws$sim))

inb <- psa$inc_nmb_100k
wtp <- base_params$wtp

# ---- 1. EVPI and population EVPI --------------------------------------------
evpi_person <- mean(pmax(inb, 0)) - max(mean(inb), 0)

# Population multiplier: annual eligible population x discounted annuity factor
annuity_factor <- sum(1 / (1 + voi_settings$discount_rate)^(0:(voi_settings$horizon_years - 1)))
value_multiplier <- voi_settings$eligible_per_year * annuity_factor
evpi_population <- evpi_person * value_multiplier

evpi_summary <- data.frame(
  metric = c("wtp", "evpi_per_person", "eligible_per_year", "horizon_years",
             "discount_rate", "annuity_factor", "value_multiplier",
             "evpi_population"),
  value = c(wtp, evpi_person, voi_settings$eligible_per_year,
            voi_settings$horizon_years, voi_settings$discount_rate,
            annuity_factor, value_multiplier, evpi_population)
)
write.csv(evpi_summary, "outputs/tables/evpi_summary.csv", row.names = FALSE)

# EVPI / population EVPI across a small WTP grid (for reporting)
wtp_show <- c(50000, 75000, 100000, 125000, 150000, 200000)
evpi_by_wtp <- do.call(rbind, lapply(wtp_show, function(w) {
  nmb_uc <- w * psa$qaly_uc - psa$cost_uc
  nmb_sc <- w * psa$qaly_sc - psa$cost_sc
  ev <- mean(pmax(nmb_uc, nmb_sc)) - max(mean(nmb_uc), mean(nmb_sc))
  data.frame(
    wtp = w,
    prob_ldct_cost_effective = mean(w * psa$inc_qaly - psa$inc_cost > 0),
    evpi_per_person = ev,
    evpi_population = ev * value_multiplier
  )
}))
write.csv(evpi_by_wtp, "outputs/tables/evpi_by_wtp.csv", row.names = FALSE)

# Full CEAC/EVPI grid from 04_psa.R, rescaled to population EVPI
if (file.exists("outputs/tables/ceac_evpi.csv")) {
  ceac <- read.csv("outputs/tables/ceac_evpi.csv")
  evpi_curve <- data.frame(
    wtp = ceac$wtp,
    evpi_per_person = ceac$evpi,
    evpi_population = ceac$evpi * value_multiplier
  )
  write.csv(evpi_curve, "outputs/tables/evpi_population_curve.csv", row.names = FALSE)
}

# ---- 2. EVPPI helpers --------------------------------------------------------
evppi_from_condmean <- function(cond_mean, y) {
  max(mean(pmax(cond_mean, 0)) - max(mean(y), 0), 0)
}

# Penalized-spline GAM metamodel for a single parameter
evppi_gam <- function(x, y) {
  dd <- data.frame(x = x, y = y)
  fit <- mgcv::gam(y ~ s(x), data = dd, method = "REML")
  evppi_from_condmean(as.numeric(stats::predict(fit)), y)
}

# Non-parametric "bin-mean" estimate (Strong et al. 2014) used as a cross-check
evppi_bin <- function(x, y, bins = 20L) {
  br <- unique(quantile(x, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE))
  g  <- cut(x, breaks = br, include.lowest = TRUE)
  w  <- tapply(y, g, length)
  w  <- w[!is.na(w)]
  m  <- tapply(y, g, mean)
  m  <- m[names(w)]
  evppi_from_condmean(rep(as.numeric(m), times = as.integer(w)), y)
}

# ---- 3. Single-parameter EVPPI ----------------------------------------------
label_map <- setNames(ow_spec$label, ow_spec$parameter)

groups <- list(
  `Natural history`       = c("p_inc_total", "stage_local_usual", "stage_local_screen",
                              "p_prog", "p_die_local", "p_die_adv", "p_other_death"),
  `Screening performance` = c("adherence", "fp_rate"),
  `Costs`                 = c("c_ldct", "c_fp_workup", "c_local", "c_adv"),
  `Utilities`             = c("u_well", "u_local", "u_adv", "u_fp_disutil")
)
param_group <- unlist(lapply(names(groups), function(g) setNames(rep(g, length(groups[[g]])), groups[[g]])))
param_names <- psa_spec$parameter

if (!all(param_names %in% names(draws))) stop("psa_draws.csv is missing some PSA parameters.")
if (!all(param_names %in% names(param_group))) stop("Parameter group mapping is incomplete.")

single <- do.call(rbind, lapply(param_names, function(p) {
  x <- draws[[p]]
  data.frame(
    parameter = p,
    label = unname(label_map[p]),
    group = unname(param_group[p]),
    evppi_per_person = evppi_gam(x, inb),
    evppi_per_person_bins = evppi_bin(x, inb, bins = 20L),
    stringsAsFactors = FALSE
  )
}))
single$evppi_population <- single$evppi_per_person * value_multiplier
single$share_of_evpi <- single$evppi_per_person / evpi_person
single <- single[order(-single$evppi_per_person, single$parameter), ]
write.csv(single, "outputs/tables/evppi_single.csv", row.names = FALSE)

# ---- 4. Group EVPPI (additive GAM metamodel) ---------------------------------
evppi_groups <- do.call(rbind, lapply(names(groups), function(g) {
  vars <- groups[[g]]
  df <- data.frame(inb = inb, draws[, vars, drop = FALSE], check.names = FALSE)
  fml <- as.formula(paste("inb ~", paste(sprintf("s(%s)", vars), collapse = " + ")))
  fit <- mgcv::gam(fml, data = df, method = "REML")
  ev <- evppi_from_condmean(as.numeric(stats::predict(fit)), inb)
  data.frame(
    group = g,
    n_parameters = length(vars),
    evppi_per_person = ev,
    evppi_population = ev * value_multiplier,
    share_of_evpi = ev / evpi_person,
    stringsAsFactors = FALSE
  )
}))
evppi_groups <- evppi_groups[order(-evppi_groups$evppi_per_person), ]
write.csv(evppi_groups, "outputs/tables/evppi_groups.csv", row.names = FALSE)

# ---- 5. Console summary ------------------------------------------------------
cat("=== Value of information ===\n")
cat(sprintf("WTP = $%s/QALY\n", format(wtp, big.mark = ",", scientific = FALSE)))
cat(sprintf("EVPI per person = $%.2f\n", evpi_person))
cat(sprintf("Population EVPI = $%.1fM  (N = %s eligible/yr; %d years; %.0f%% discount; multiplier = %.0f)\n",
            evpi_population / 1e6,
            format(voi_settings$eligible_per_year, big.mark = ",", scientific = FALSE),
            voi_settings$horizon_years, voi_settings$discount_rate * 100,
            value_multiplier))

cat("\nTop 8 parameters by single-parameter EVPPI (per person, USD):\n")
print(single[1:8, c("label", "group", "evppi_per_person", "evppi_per_person_bins", "evppi_population")],
      row.names = FALSE)

cat("\nGroup EVPPI (per person, USD):\n")
print(evppi_groups[, c("group", "n_parameters", "evppi_per_person", "evppi_population", "share_of_evpi")],
      row.names = FALSE)

cat("\nVOI tables written to outputs/tables/\n")