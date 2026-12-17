# =============================================================================
# 01_parameters.R
# Base-case parameters, uncertainty distributions and plotting helpers
# for the LDCT lung-cancer screening cost-effectiveness model.
#
# All parameters are ILLUSTRATIVE values chosen from published ranges to
# demonstrate the modelling workflow. They are NOT calibrated to any specific
# health system and must not be used for real clinical or policy decisions.
# =============================================================================

# ---- Base-case parameters (USD, annual cycle) -------------------------------
base_params <- list(
  # Natural history (annual probabilities)
  p_inc_total        = 0.006,   # annual lung-cancer incidence, high-risk adults
  stage_local_usual  = 0.22,    # share localised (stage I-II) at clinical diagnosis
  stage_local_screen = 0.62,    # share localised among screen-detected cases
  p_prog             = 0.15,    # localised -> advanced (annual probability)
  p_die_local        = 0.07,    # localised -> lung-cancer death (annual)
  p_die_adv          = 0.35,    # advanced -> lung-cancer death (annual)
  p_other_death      = 0.015,   # other-cause mortality (annual)

  # Screening
  adherence          = 0.90,    # share of eligible people screened each year
  fp_rate            = 0.10,    # false-positive rate per screening round

  # Costs (USD per person-year unless stated)
  c_ldct             = 200,     # one low-dose CT screen
  c_fp_workup        = 500,     # diagnostic work-up after a false positive
  c_local            = 25000,   # annual cost, localised lung cancer
  c_adv              = 45000,   # annual cost, advanced lung cancer

  # Utilities (EQ-5D-style, 0 = dead, 1 = perfect health)
  u_well             = 0.86,
  u_local            = 0.70,
  u_adv              = 0.50,
  u_fp_disutil       = 0.005,    # one-cycle disutility of a false-positive work-up

  # Model settings
  n_cycles           = 25,      # 25 annual cycles (approx. lifetime horizon)
  discount_rate      = 0.03,    # 3% per year for costs and QALYs
  wtp                = 100000   # willingness-to-pay threshold, USD/QALY
)

# ---- Probabilistic sensitivity analysis (PSA) distributions -----------------
# dist = "beta":   mean + sd on the probability/utility scale (method of moments)
# dist = "gamma":  mean + sd on the cost scale
psa_spec <- data.frame(
  parameter = c(
    "p_inc_total", "stage_local_usual", "stage_local_screen",
    "p_prog", "p_die_local", "p_die_adv", "p_other_death",
    "adherence", "fp_rate",
    "c_ldct", "c_fp_workup", "c_local", "c_adv",
    "u_well", "u_local", "u_adv", "u_fp_disutil"
  ),
  dist = c(
    "beta", "beta", "beta", "beta", "beta", "beta", "beta",
    "beta", "beta",
    "gamma", "gamma", "gamma", "gamma",
    "beta", "beta", "beta", "beta"
  ),
  mean = c(
    0.006, 0.22, 0.62, 0.15, 0.07, 0.35, 0.015,
    0.90, 0.10,
    200, 500, 25000, 45000,
    0.86, 0.70, 0.50, 0.005
  ),
  sd = c(
    0.0010, 0.05, 0.06, 0.03, 0.02, 0.05, 0.004,
    0.03, 0.025,
    40, 150, 5000, 9000,
    0.03, 0.05, 0.08, 0.0015
  ),
  stringsAsFactors = FALSE
)

# ---- One-way sensitivity analysis ranges ------------------------------------
ow_spec <- data.frame(
  parameter = c(
    "p_inc_total", "stage_local_usual", "stage_local_screen",
    "p_prog", "p_die_local", "p_die_adv", "p_other_death",
    "adherence", "fp_rate",
    "c_ldct", "c_fp_workup", "c_local", "c_adv",
    "u_well", "u_local", "u_adv", "u_fp_disutil", "discount_rate"
  ),
  label = c(
    "Lung-cancer incidence", "Localised share, usual care", "Localised share, screening",
    "Progression, localised -> advanced", "Case fatality, localised", "Case fatality, advanced",
    "Other-cause mortality", "Screening adherence", "False-positive rate",
    "Cost: LDCT screen", "Cost: false-positive work-up", "Cost: localised (annual)",
    "Cost: advanced (annual)", "Utility: well", "Utility: localised", "Utility: advanced",
    "Disutility: false positive", "Discount rate"
  ),
  low = c(
    0.003, 0.15, 0.52,
    0.08, 0.04, 0.25, 0.008,
    0.70, 0.05,
    100, 250, 15000, 30000,
    0.80, 0.60, 0.40, 0.002, 0.00
  ),
  high = c(
    0.009, 0.30, 0.72,
    0.22, 0.10, 0.45, 0.022,
    1.00, 0.15,
    350, 800, 35000, 60000,
    0.90, 0.80, 0.60, 0.010, 0.05
  ),
  stringsAsFactors = FALSE
)

# ---- Extended decision-analysis settings (v2) -------------------------------
# Illustrative decision context used by the value-of-information (VOI) and
# budget-impact (BIA) modules. Change these to match a real programme.
voi_settings <- list(
  eligible_per_year = 100000,   # eligible adults entering the decision each year
  horizon_years     = 5,        # years over which the decision has value
  discount_rate     = 0.03      # annual discount rate for population EVPI
)

bia_settings <- list(
  eligible_population = 100000, # size of the eligible population
  years               = 5,      # budget-impact horizon (years)
  uptake              = c(0.10, 0.25, 0.40, 0.50, 0.50)  # annual uptake ramp
)

# ---- Helpers: draw parameters from distributions -----------------------------
beta_moments <- function(mean, sd) {
  if (any(sd <= 0) || any(mean <= 0) || any(mean >= 1)) stop("Beta moments need 0 < mean < 1 and sd > 0")
  v <- sd^2
  if (any(v >= mean * (1 - mean))) stop("Beta sd too large for the given mean")
  shape1 <- mean * (mean * (1 - mean) / v - 1)
  shape2 <- (1 - mean) * (mean * (1 - mean) / v - 1)
  list(shape1 = shape1, shape2 = shape2)
}

draw_psa_sample <- function(spec, n) {
  out <- vector("list", nrow(spec))
  names(out) <- spec$parameter
  for (i in seq_len(nrow(spec))) {
    if (spec$dist[i] == "beta") {
      m <- beta_moments(spec$mean[i], spec$sd[i])
      out[[i]] <- rbeta(n, shape1 = m$shape1, shape2 = m$shape2)
    } else if (spec$dist[i] == "gamma") {
      shape <- spec$mean[i]^2 / spec$sd[i]^2
      rate  <- spec$mean[i] / spec$sd[i]^2
      out[[i]] <- rgamma(n, shape = shape, rate = rate)
    } else {
      stop("Unknown distribution: ", spec$dist[i])
    }
  }
  out
}

# ---- Plotting helpers --------------------------------------------------------
portfolio_palette <- c(
  navy  = "#1b3a5c",
  teal  = "#2a9d8f",
  gold  = "#e9c46a",
  coral = "#e76f51",
  slate = "#6c7a89"
)

theme_portfolio <- function(base_size = 13) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(face = "bold", size = base_size + 2),
      plot.subtitle    = ggplot2::element_text(colour = "grey30"),
      plot.caption     = ggplot2::element_text(colour = "grey45", size = base_size - 3),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.4),
      legend.position  = "bottom",
      strip.text       = ggplot2::element_text(face = "bold")
    )
}