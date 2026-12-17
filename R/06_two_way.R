# =============================================================================
# 06_two_way.R
# Two-way sensitivity analysis (annual incidence x LDCT cost), threshold
# (break-even) analysis for the screen price, and joint scenario analysis.
# Run from the repository root:  Rscript R/06_two_way.R
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root (e.g. Rscript R/06_two_way.R)")
}
source("R/01_parameters.R")
source("R/02_markov_model.R")

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

base_case <- cea_summary(base_params)
base_nmb <- base_case$inc_nmb[2]

# ---- 1. Break-even LDCT price at a given WTP --------------------------------
break_even_c_ldct <- function(params, wtp_val, upper = 5000) {
  f <- function(cost) {
    p <- params
    p$c_ldct <- cost
    cea_summary(p, wtp = wtp_val)$inc_nmb[2]
  }
  if (f(0) <= 0) return(NA_real_)       # not cost-effective even if screening is free
  if (f(upper) >= 0) return(Inf)
  uniroot(f, c(0, upper), tol = 1e-8)$root
}

wtp_set <- c(50000, 100000, 150000)
thresholds <- do.call(rbind, lapply(wtp_set, function(w) {
  be <- break_even_c_ldct(base_params, w)
  data.frame(
    wtp = w,
    base_c_ldct = base_params$c_ldct,
    breakeven_c_ldct = be,
    headroom_usd = be - base_params$c_ldct,
    headroom_pct = 100 * (be / base_params$c_ldct - 1),
    note = if (is.na(be)) {
      "Not cost-effective at this WTP even with zero screening cost"
    } else if (is.infinite(be)) {
      "Cost-effective across the tested price range (up to $5,000)"
    } else {
      "LDCT cost at which incremental NMB = 0"
    },
    stringsAsFactors = FALSE
  )
}))
write.csv(thresholds, "outputs/tables/threshold_analysis.csv", row.names = FALSE)

# ---- 2. Two-way sensitivity grid: annual incidence x LDCT cost --------------
inc_vals  <- seq(0.003, 0.009, length.out = 31)   # annual incidence: 0.3% to 0.9%
cost_vals <- seq(100, 350, by = 10)               # LDCT price: $100 to $350

grid <- expand.grid(p_inc_total = inc_vals, c_ldct = cost_vals)
grid_res <- t(vapply(seq_len(nrow(grid)), function(i) {
  p <- base_params
  p$p_inc_total <- grid$p_inc_total[i]
  p$c_ldct      <- grid$c_ldct[i]
  s <- cea_summary(p)
  c(inc_cost = s$inc_cost[2], inc_qaly = s$inc_qaly[2],
    inc_nmb = s$inc_nmb[2], icer = s$icer[2])
}, numeric(4)))

two_way <- cbind(grid, as.data.frame(grid_res))
two_way$incidence_percent <- two_way$p_inc_total * 100
write.csv(two_way, "outputs/tables/two_way_sensitivity.csv", row.names = FALSE)

# Confirm that the base-case point on the grid matches the base-case NMB
nearest <- two_way[which.min(abs(two_way$p_inc_total - base_params$p_inc_total) +
                             abs(two_way$c_ldct - base_params$c_ldct)), ]
stopifnot(abs(nearest$inc_nmb - base_nmb) < 1)

# ---- 3. Joint scenario analysis ----------------------------------------------
scenarios <- list(
  `Base case` = list(),
  `Low adherence (70%)` = list(adherence = 0.70),
  `High LDCT cost ($350)` = list(c_ldct = 350),
  `Lower stage shift (52%)` = list(stage_local_screen = 0.52),
  `Conservative bundle` = list(adherence = 0.70, c_ldct = 350,
                               stage_local_screen = 0.52, p_inc_total = 0.003),
  `Optimistic bundle` = list(adherence = 1.00, c_ldct = 100,
                             stage_local_screen = 0.72, p_inc_total = 0.009)
)

scen_rows <- do.call(rbind, lapply(names(scenarios), function(nm) {
  p <- base_params
  mods <- scenarios[[nm]]
  for (k in names(mods)) p[[k]] <- mods[[k]]
  s <- cea_summary(p)
  data.frame(
    scenario = nm,
    cost_usual = s$cost[1], qaly_usual = s$qaly[1],
    cost_ldct = s$cost[2], qaly_ldct = s$qaly[2],
    inc_cost = s$inc_cost[2], inc_qaly = s$inc_qaly[2],
    icer = s$icer[2], inc_nmb = s$inc_nmb[2],
    stringsAsFactors = FALSE
  )
}))
write.csv(scen_rows, "outputs/tables/scenario_analysis.csv", row.names = FALSE)

# ---- 4. Console summary -------------------------------------------------------
cat("=== Break-even LDCT price ===\n")
print(thresholds[, c("wtp", "base_c_ldct", "breakeven_c_ldct", "headroom_usd", "headroom_pct", "note")],
      row.names = FALSE)

cat("\n=== Two-way sensitivity grid ===\n")
cat(sprintf("%d combinations of annual incidence (%.1f%%-%.1f%%) and LDCT cost ($%d-$%d)\n",
            nrow(two_way), min(inc_vals) * 100, max(inc_vals) * 100,
            min(cost_vals), max(cost_vals)))
cat(sprintf("Share of grid where LDCT has positive incremental NMB at $%s/QALY: %.1f%%\n",
            format(base_params$wtp, big.mark = ","), 100 * mean(two_way$inc_nmb > 0)))

cat("\n=== Scenario analysis ===\n")
print(scen_rows[, c("scenario", "inc_cost", "inc_qaly", "icer", "inc_nmb")], row.names = FALSE)

cat("\nTwo-way, threshold and scenario tables written to outputs/tables/\n")