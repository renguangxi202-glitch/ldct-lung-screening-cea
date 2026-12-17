# =============================================================================
# 02_markov_model.R
# Markov cohort model with 4 health states: Well, Localized, Advanced, Dead.
# Two strategies: usual care vs. annual LDCT screening.
# =============================================================================

STATE_NAMES <- c("Well", "Localized", "Advanced", "Dead")

# ---- Transition matrix -------------------------------------------------------
# Rows = from state, columns = to state. Annual cycle.
transition_matrix <- function(params, strategy = c("usual_care", "ldct_screening")) {
  strategy <- match.arg(strategy)

  if (strategy == "usual_care") {
    local_share <- params$stage_local_usual
  } else {
    # Adherent people get the stage shift; non-adherent people behave like usual care
    local_share <- params$adherence * params$stage_local_screen +
      (1 - params$adherence) * params$stage_local_usual
  }

  p_local <- params$p_inc_total * local_share
  p_adv   <- params$p_inc_total * (1 - local_share)

  # Well -> ...
  p_die_w   <- params$p_other_death
  p_stay_w  <- 1 - p_local - p_adv - p_die_w

  # Localized -> ... (competing risks: progression and death)
  p_die_l  <- 1 - (1 - params$p_die_local) * (1 - params$p_other_death)
  p_stay_l <- 1 - params$p_prog - p_die_l

  # Advanced -> ...
  p_die_a  <- 1 - (1 - params$p_die_adv) * (1 - params$p_other_death)
  p_stay_a <- 1 - p_die_a

  P <- matrix(0, nrow = 4, ncol = 4, dimnames = list(STATE_NAMES, STATE_NAMES))
  P["Well", ]      <- c(p_stay_w, p_local, p_adv, p_die_w)
  P["Localized", ] <- c(0, p_stay_l, params$p_prog, p_die_l)
  P["Advanced", ]  <- c(0, 0, p_stay_a, p_die_a)
  P["Dead", "Dead"] <- 1

  P
}

# ---- State rewards (costs and QALYs per cycle) -----------------------------
state_rewards <- function(params, strategy = c("usual_care", "ldct_screening")) {
  strategy <- match.arg(strategy)

  if (strategy == "usual_care") {
    screen_cost <- 0
    fp_prob     <- 0
  } else {
    fp_prob     <- params$adherence * params$fp_rate
    screen_cost <- params$adherence * params$c_ldct + fp_prob * params$c_fp_workup
  }

  cost <- c(
    Well      = screen_cost,
    Localized = params$c_local,
    Advanced  = params$c_adv,
    Dead      = 0
  )
  qaly <- c(
    Well      = params$u_well - fp_prob * params$u_fp_disutil,
    Localized = params$u_local,
    Advanced  = params$u_adv,
    Dead      = 0
  )
  list(cost = cost, qaly = qaly, fp_prob = fp_prob, screen_cost = screen_cost)
}

# ---- Run the cohort model ----------------------------------------------------
# Returns discounted totals, the Markov trace and per-cycle rewards.
# Half-cycle correction: each cycle's reward is accrued on the average of the
# start- and end-of-cycle state occupancy (trapezoidal rule).
run_markov <- function(params, strategy = c("usual_care", "ldct_screening")) {
  strategy <- match.arg(strategy)
  P   <- transition_matrix(params, strategy)
  rew <- state_rewards(params, strategy)

  n <- as.integer(params$n_cycles)
  occ <- matrix(0, nrow = n + 1, ncol = 4L,
                dimnames = list(0:n, STATE_NAMES))
  occ[1, "Well"] <- 1

  for (t in seq_len(n)) {
    occ[t + 1, ] <- as.vector(occ[t, ] %*% P)
  }

  disc <- 1 / (1 + params$discount_rate)^(0:(n - 1))
  avg_occ <- (occ[1:n, , drop = FALSE] + occ[2:(n + 1), , drop = FALSE]) / 2

  cycle_cost <- as.vector(avg_occ %*% rew$cost)
  cycle_qaly <- as.vector(avg_occ %*% rew$qaly)

  list(
    strategy            = strategy,
    total_cost          = sum(cycle_cost * disc),
    total_qaly          = sum(cycle_qaly * disc),
    undiscounted_cost   = sum(cycle_cost),
    undiscounted_qaly   = sum(cycle_qaly),
    cycle_cost          = cycle_cost,
    cycle_qaly          = cycle_qaly,
    trace               = occ,
    transition_matrix   = P,
    rewards             = rew
  )
}

# ---- Base-case cost-effectiveness summary -----------------------------------
cea_summary <- function(params, wtp = params$wtp) {
  uc <- run_markov(params, "usual_care")
  sc <- run_markov(params, "ldct_screening")

  d_cost <- sc$total_cost - uc$total_cost
  d_qaly <- sc$total_qaly - uc$total_qaly
  inc_nmb <- wtp * d_qaly - d_cost

  icer <- if (d_qaly != 0) d_cost / d_qaly else NA_real_

  data.frame(
    strategy  = c("Usual care", "LDCT screening"),
    cost      = c(uc$total_cost, sc$total_cost),
    qaly      = c(uc$total_qaly, sc$total_qaly),
    inc_cost  = c(NA_real_, d_cost),
    inc_qaly  = c(NA_real_, d_qaly),
    icer      = c(NA_real_, icer),
    inc_nmb   = c(NA_real_, inc_nmb),
    stringsAsFactors = FALSE
  )
}