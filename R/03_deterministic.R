# =============================================================================
# 03_deterministic.R
# Base-case results, Markov traces and deterministic one-way sensitivity analysis
# Run from the repository root:  Rscript R/03_deterministic.R
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root (e.g. Rscript R/03_deterministic.R)")
}

source("R/01_parameters.R")
source("R/02_markov_model.R")

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

# ---- 1. Base case ------------------------------------------------------------
base_case <- cea_summary(base_params)
write.csv(base_case, "outputs/tables/base_case_results.csv", row.names = FALSE)

# Markov trace (both strategies) for documentation and plotting
trace_uc <- run_markov(base_params, "usual_care")$trace
trace_sc <- run_markov(base_params, "ldct_screening")$trace
trace_df <- data.frame(
  cycle = 0:base_params$n_cycles,
  usual_Well = trace_uc[, "Well"], usual_Localized = trace_uc[, "Localized"],
  usual_Advanced = trace_uc[, "Advanced"], usual_Dead = trace_uc[, "Dead"],
  screen_Well = trace_sc[, "Well"], screen_Localized = trace_sc[, "Localized"],
  screen_Advanced = trace_sc[, "Advanced"], screen_Dead = trace_sc[, "Dead"]
)
write.csv(trace_df, "outputs/tables/markov_trace.csv", row.names = FALSE)

cat("=== Base case ===\n")
print(base_case, row.names = FALSE)
cat(sprintf("\nICER = $%s per QALY gained; incremental NMB at $%s/QALY = $%s\n",
            format(round(base_case$icer[2]), big.mark = ","),
            format(base_params$wtp, big.mark = ","),
            format(round(base_case$inc_nmb[2]), big.mark = ",")))

# ---- 2. One-way sensitivity analysis ----------------------------------------
ow_calc <- function(par, value) {
  p <- base_params
  p[[par]] <- value
  s <- cea_summary(p)
  c(nmb = s$inc_nmb[2], icer = s$icer[2], inc_cost = s$inc_cost[2], inc_qaly = s$inc_qaly[2])
}

ow_rows <- lapply(seq_len(nrow(ow_spec)), function(i) {
  par <- ow_spec$parameter[i]
  lo <- ow_calc(par, ow_spec$low[i])
  hi <- ow_calc(par, ow_spec$high[i])
  data.frame(
    parameter  = par,
    label      = ow_spec$label[i],
    low_value  = ow_spec$low[i],
    high_value = ow_spec$high[i],
    nmb_low    = unname(lo["nmb"]),
    nmb_high   = unname(hi["nmb"]),
    icer_low   = unname(lo["icer"]),
    icer_high  = unname(hi["icer"]),
    nmb_range  = abs(unname(hi["nmb"]) - unname(lo["nmb"])),
    stringsAsFactors = FALSE
  )
})

ow_table <- do.call(rbind, ow_rows)
ow_table <- ow_table[order(-ow_table$nmb_range), ]
write.csv(ow_table, "outputs/tables/one_way_sensitivity.csv", row.names = FALSE)

cat("\n=== One-way sensitivity: top 8 drivers (by incremental NMB range) ===\n")
print(ow_table[1:8, c("label", "low_value", "high_value", "nmb_low", "nmb_high", "nmb_range")],
      row.names = FALSE)

cat("\nDeterministic analyses written to outputs/tables/\n")