# =============================================================================
# 08_figures.R
# Figures for the README: Markov trace, CE plane, CEAC + EVPI, tornado diagram,
# EVPPI, two-way sensitivity, budget impact and scenario analysis.
# Run after 03-07, from the repository root:
#   Rscript R/08_figures.R
# =============================================================================

if (!file.exists("R/01_parameters.R")) {
  stop("Please run this script from the repository root (e.g. Rscript R/08_figures.R)")
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
})

source("R/01_parameters.R")

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

base_case <- read.csv("outputs/tables/base_case_results.csv")
trace_df  <- read.csv("outputs/tables/markov_trace.csv")
psa_df    <- read.csv("outputs/tables/psa_results.csv")
ceac_df   <- read.csv("outputs/tables/ceac_evpi.csv")
ow_table  <- read.csv("outputs/tables/one_way_sensitivity.csv")

# Tables added by the v2 decision-analysis modules
need_tables <- c("evppi_single.csv", "evppi_groups.csv", "evpi_summary.csv",
                 "two_way_sensitivity.csv", "bia_base_case.csv",
                 "bia_psa_summary.csv", "scenario_analysis.csv")
missing_tables <- need_tables[!file.exists(file.path("outputs/tables", need_tables))]
if (length(missing_tables) > 0) {
  stop("Run R/run_all.R first; missing outputs: ", paste(missing_tables, collapse = ", "))
}
evppi_single <- read.csv("outputs/tables/evppi_single.csv")
evppi_groups <- read.csv("outputs/tables/evppi_groups.csv")
evpi_summary <- read.csv("outputs/tables/evpi_summary.csv")
two_way      <- read.csv("outputs/tables/two_way_sensitivity.csv")
bia_base     <- read.csv("outputs/tables/bia_base_case.csv")
bia_psa      <- read.csv("outputs/tables/bia_psa_summary.csv")
scenarios    <- read.csv("outputs/tables/scenario_analysis.csv")

pal <- portfolio_palette

# ---- Figure 1: Markov trace (both strategies) -------------------------------
trace_long <- trace_df %>%
  pivot_longer(-cycle, names_to = c("strategy", "state"), names_sep = "_") %>%
  mutate(
    strategy = recode(strategy, usual = "Usual care", screen = "LDCT screening"),
    strategy = factor(strategy, levels = c("Usual care", "LDCT screening")),
    state    = factor(state, levels = c("Well", "Localized", "Advanced", "Dead"))
  )

p1 <- ggplot(trace_long, aes(x = cycle, y = value, fill = state)) +
  geom_area(position = "stack", colour = "white", linewidth = 0.15) +
  facet_wrap(~ strategy, ncol = 2) +
  scale_fill_manual(values = c(Well = "#a8dadc", Localized = pal[["gold"]],
                               Advanced = pal[["coral"]], Dead = pal[["slate"]]),
                    name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(0, 25, 5)) +
  labs(title = "Markov trace: distribution of the cohort over time",
       subtitle = "25 annual cycles, half-cycle correction, cohort starts in the Well state",
       x = "Cycle (year)", y = "Proportion of cohort",
       caption = "Illustrative model - not calibrated to a specific setting") +
  theme_portfolio() +
  theme(legend.position = "bottom")

ggsave("outputs/figures/fig1_markov_trace.png", p1, width = 9, height = 4.6, dpi = 220, bg = "white")

# Zoom panel: cancer states only, both strategies on the same scale
p1_zoom <- trace_long %>%
  filter(state %in% c("Localized", "Advanced")) %>%
  ggplot(aes(x = cycle, y = value, colour = strategy)) +
  geom_line(linewidth = 0.95) +
  facet_wrap(~ state, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c("Usual care" = pal[["slate"]], "LDCT screening" = pal[["teal"]]), name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 0.1)) +
  scale_x_continuous(breaks = seq(0, 25, 5)) +
  labs(title = "Zoom on cancer states (note the free y-axis)",
       x = "Cycle (year)", y = "Proportion of cohort") +
  theme_portfolio()

p1_all <- p1 / p1_zoom + plot_layout(heights = c(2.3, 1.25))
ggsave("outputs/figures/fig1_markov_trace.png", p1_all, width = 9, height = 7.6, dpi = 220, bg = "white")

# ---- Figure 2: Cost-effectiveness plane --------------------------------------
base_pt <- base_case[2, ]
xr <- range(psa_df$inc_qaly)
yr <- range(psa_df$inc_cost)

psa_df <- psa_df %>%
  mutate(ce = ifelse(inc_nmb_100k > 0,
                     "Cost-effective at $100,000/QALY", "Not cost-effective at $100,000/QALY"))

p2 <- ggplot(psa_df, aes(x = inc_qaly, y = inc_cost)) +
  geom_hline(yintercept = 0, colour = "grey40", linetype = "dashed") +
  geom_vline(xintercept = 0, colour = "grey40", linetype = "dashed") +
  geom_abline(intercept = 0, slope = base_params$wtp, colour = "grey25", linetype = "dotdash") +
  geom_point(aes(colour = ce), size = 1.1, alpha = 0.45) +
  geom_point(data = base_pt, aes(x = inc_qaly, y = inc_cost),
             shape = 18, size = 5, colour = "#c1121f", inherit.aes = FALSE) +
  annotate("text", x = base_pt$inc_qaly, y = base_pt$inc_cost,
           label = sprintf("Base case: ICER = $%s/QALY", format(round(base_pt$icer), big.mark = ",")),
           vjust = -1.4, hjust = -0.05, size = 3.4, fontface = "bold", colour = "#c1121f") +
  scale_colour_manual(values = c("Cost-effective at $100,000/QALY" = pal[["teal"]],
                                 "Not cost-effective at $100,000/QALY" = pal[["slate"]]),
                      name = NULL) +
  scale_x_continuous(labels = dollar_format(accuracy = 0.001)) +
  scale_y_continuous(labels = dollar_format(big.mark = ",")) +
  labs(title = "Cost-effectiveness plane: 2,000 probabilistic simulations",
       subtitle = "Incremental cost vs. incremental QALYs of annual LDCT screening vs. usual care",
       x = "Incremental QALYs",
       y = "Incremental cost (USD)",
       caption = "Dash-dot line: willingness-to-pay threshold ($100,000/QALY). Dashed lines: zero incremental cost / effect.") +
  theme_portfolio()

ggsave("outputs/figures/fig2_ce_plane.png", p2, width = 7.6, height = 5.4, dpi = 220, bg = "white")

# ---- Figure 3: CEAC + EVPI ---------------------------------------------------
ceac_long <- ceac_df %>%
  select(wtp, prob_ldct_cost_effective, prob_usual_care_cost_effective) %>%
  pivot_longer(-wtp, names_to = "strategy", values_to = "prob") %>%
  mutate(strategy = recode(strategy,
                           prob_ldct_cost_effective = "LDCT screening",
                           prob_usual_care_cost_effective = "Usual care"))

p3a <- ggplot(ceac_long, aes(x = wtp, y = prob, colour = strategy)) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = 0.5, colour = "grey70", linetype = "dotted") +
  geom_vline(xintercept = 100000, colour = "grey40", linetype = "dashed") +
  scale_colour_manual(values = c("LDCT screening" = pal[["teal"]], "Usual care" = pal[["slate"]]),
                      name = NULL) +
  scale_x_continuous(labels = dollar_format(big.mark = ",")) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.02)) +
  labs(title = "Cost-effectiveness acceptability curves",
       subtitle = "Probability that each strategy is cost-effective across WTP values",
       x = "Willingness-to-pay threshold (USD/QALY)", y = "Probability cost-effective") +
  theme_portfolio()

p3b <- ggplot(ceac_df, aes(x = wtp, y = evpi)) +
  geom_area(fill = pal[["gold"]], alpha = 0.55, colour = pal[["navy"]], linewidth = 0.7) +
  geom_vline(xintercept = 100000, colour = "grey40", linetype = "dashed") +
  scale_x_continuous(labels = dollar_format(big.mark = ",")) +
  scale_y_continuous(labels = dollar_format(big.mark = ",")) +
  labs(title = "Expected value of perfect information (EVPI)",
       subtitle = "Expected value of eliminating all uncertainty (USD)",
       x = "Willingness-to-pay threshold (USD/QALY)", y = "EVPI (USD)") +
  theme_portfolio()

p3 <- p3a | p3b
ggsave("outputs/figures/fig3_ceac_evpi.png", p3, width = 11, height = 4.8, dpi = 220, bg = "white")

# ---- Figure 4: Tornado diagram (one-way sensitivity of incremental NMB) -----
base_nmb <- base_case$inc_nmb[2]
top <- ow_table %>%
  arrange(desc(nmb_range)) %>%
  slice_head(n = 12) %>%
  mutate(label = factor(label, levels = rev(label)))

tor <- top %>%
  transmute(label,
            `Low value`  = nmb_low  - base_nmb,
            `High value` = nmb_high - base_nmb) %>%
  pivot_longer(-label, names_to = "bound", values_to = "delta")

p4 <- ggplot(tor, aes(x = delta, y = label, fill = bound)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  geom_vline(xintercept = 0, colour = "grey20", linewidth = 0.5) +
  scale_fill_manual(values = c("Low value" = pal[["teal"]], "High value" = pal[["coral"]]), name = NULL) +
  scale_x_continuous(labels = dollar_format(big.mark = ",")) +
  labs(title = "One-way sensitivity analysis (tornado diagram)",
       subtitle = sprintf("Change in incremental NMB at $%s/QALY vs. base case ($%s per person)",
                          format(base_params$wtp, big.mark = ",", scientific = FALSE, trim = TRUE),
                          format(round(base_nmb), big.mark = ",", scientific = FALSE, trim = TRUE)),
       x = "Change in incremental net monetary benefit vs. base case (USD)",
       y = NULL,
       caption = "Top 12 parameters by range. Each bar: parameter set to its lower or upper value, everything else at base case.") +
  theme_portfolio() +
  theme(legend.position = "bottom")

ggsave("outputs/figures/fig4_tornado.png", p4, width = 9, height = 5.6, dpi = 220, bg = "white")

# ---- Figure 5: Expected value of partial perfect information (EVPPI) --------
group_levels <- c("Natural history", "Costs", "Utilities", "Screening performance")
group_cols <- c("Natural history" = pal[["navy"]], "Costs" = pal[["gold"]],
                "Utilities" = pal[["coral"]], "Screening performance" = pal[["teal"]])

evpi_val <- setNames(evpi_summary$value, evpi_summary$metric)
top_evppi <- evppi_single %>%
  slice_head(n = 10) %>%
  mutate(label = factor(label, levels = rev(label)))

p5a <- ggplot(top_evppi, aes(x = evppi_per_person, y = label, fill = group)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = sprintf("$%.0f", evppi_per_person)), hjust = -0.15, size = 3.1) +
  scale_fill_manual(values = group_cols, breaks = group_levels, name = NULL, drop = FALSE) +
  scale_x_continuous(labels = dollar_format(), expand = expansion(mult = c(0, 0.18))) +
  labs(title = "EVPPI by parameter",
       subtitle = "Expected value of resolving uncertainty in one parameter",
       x = "EVPPI (USD per eligible person)", y = NULL) +
  theme_portfolio() +
  theme(legend.position = "bottom")

grp_plot <- evppi_groups %>%
  mutate(group = factor(group, levels = rev(group_levels)))

p5b <- ggplot(grp_plot, aes(x = evppi_per_person, y = group, fill = group)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("$%.0f", evppi_per_person)), hjust = -0.15, size = 3.1) +
  scale_fill_manual(values = group_cols, guide = "none") +
  scale_x_continuous(labels = dollar_format(), expand = expansion(mult = c(0, 0.18))) +
  labs(title = "EVPPI by parameter group",
       subtitle = "Additive GAM by group",
       x = "EVPPI (USD per eligible person)", y = NULL) +
  theme_portfolio()

p5 <- (p5a | p5b) + plot_layout(widths = c(1.25, 1)) +
  plot_annotation(caption = sprintf(
    "WTP = $%s/QALY. EVPI per person = $%.0f; population EVPI = $%.1fM (%s eligible/yr, %d years, %.0f%% discount). Individual EVPPIs are not additive. Illustrative model.",
    format(base_params$wtp, big.mark = ",", scientific = FALSE, trim = TRUE),
    evpi_val[["evpi_per_person"]],
    evpi_val[["evpi_population"]] / 1e6,
    format(as.numeric(evpi_val[["eligible_per_year"]]), big.mark = ",", scientific = FALSE, trim = TRUE),
    as.integer(evpi_val[["horizon_years"]]),
    as.numeric(evpi_val[["discount_rate"]]) * 100),
    theme = theme(plot.caption = element_text(colour = "grey45", hjust = 0, size = 9)))

ggsave("outputs/figures/fig5_evppi.png", p5, width = 12.8, height = 5.4, dpi = 220, bg = "white")

# ---- Figure 6: Two-way sensitivity analysis ---------------------------------
lim_abs <- max(abs(two_way$inc_nmb), na.rm = TRUE)
base_pt <- data.frame(incidence_percent = base_params$p_inc_total * 100,
                      c_ldct = base_params$c_ldct,
                      inc_nmb = base_nmb)

p6 <- ggplot(two_way, aes(x = incidence_percent, y = c_ldct)) +
  geom_tile(aes(fill = inc_nmb)) +
  geom_contour(aes(z = inc_nmb), breaks = 0, colour = "grey15", linewidth = 0.7, linetype = "dashed") +
  geom_point(data = base_pt, aes(x = incidence_percent, y = c_ldct),
             inherit.aes = FALSE, shape = 21, size = 4.2, fill = pal[["navy"]],
             colour = "white", stroke = 1) +
  geom_label(data = base_pt, aes(x = incidence_percent + 0.07, y = c_ldct - 25,
                                 label = sprintf("Base case: +$%s NMB",
                                                 format(round(inc_nmb), big.mark = ",", trim = TRUE, scientific = FALSE))),
             inherit.aes = FALSE, hjust = 0, vjust = 0.5, size = 3.1, fill = "white",
             linewidth = 0.15, colour = "grey15") +
  scale_fill_gradient2(low = pal[["coral"]], mid = "#f7f4ee", high = pal[["teal"]],
                       midpoint = 0, limits = c(-lim_abs, lim_abs),
                       labels = dollar_format(big.mark = ","), name = "Incremental NMB") +
  scale_x_continuous(breaks = seq(0.3, 0.9, by = 0.1), labels = function(x) sprintf("%.1f%%", x)) +
  scale_y_continuous(breaks = seq(100, 350, by = 50), labels = dollar_format(big.mark = ",")) +
  labs(title = "Two-way sensitivity analysis: incidence x LDCT price",
       subtitle = sprintf("Incremental NMB at $%s/QALY: annual incidence x LDCT cost",
                          format(base_params$wtp, big.mark = ",", scientific = FALSE, trim = TRUE)),
       x = "Annual lung-cancer incidence", y = "Cost per LDCT screen (USD)",
       caption = "Dashed contour: incremental NMB = 0. All other parameters at base case. Illustrative model.") +
  theme_portfolio() +
  theme(legend.position = "right")

ggsave("outputs/figures/fig6_two_way.png", p6, width = 8.6, height = 6.0, dpi = 220, bg = "white")

# ---- Figure 7: Budget impact analysis ---------------------------------------
bia_long <- bia_base %>%
  select(year,
         `Screening & work-up` = total_screening,
         `Cancer-care offset` = total_cancer_delta) %>%
  pivot_longer(-year, names_to = "component", values_to = "value") %>%
  mutate(component = factor(component, levels = c("Screening & work-up", "Cancer-care offset")))

p7a <- ggplot(bia_long, aes(x = factor(year), y = value / 1e6, fill = component)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_col(position = position_dodge(width = 0.78), width = 0.68) +
  geom_line(data = bia_base, aes(x = factor(year), y = net_budget_impact / 1e6, group = 1),
            inherit.aes = FALSE, colour = pal[["navy"]], linewidth = 0.9) +
  geom_point(data = bia_base, aes(x = factor(year), y = net_budget_impact / 1e6),
             inherit.aes = FALSE, colour = pal[["navy"]], size = 2.2) +
  geom_text(data = bia_base, aes(x = factor(year), y = net_budget_impact / 1e6,
                                 label = sprintf("$%.1fM", net_budget_impact / 1e6)),
            inherit.aes = FALSE, vjust = -1.1, size = 2.9,
            colour = pal[["navy"]], fontface = "bold") +
  scale_fill_manual(values = c("Screening & work-up" = pal[["teal"]],
                               "Cancer-care offset" = pal[["gold"]]), name = NULL) +
  scale_y_continuous(breaks = seq(-2, 12, by = 2),
                     labels = dollar_format(suffix = "M", accuracy = 1)) +
  labs(title = "Annual net budget impact and its components",
       subtitle = "100,000 eligible adults; uptake ramp 10% -> 25% -> 40% -> 50% -> 50%",
       x = "Year", y = "USD million",
       caption = "Line: net budget impact = screening & work-up + cancer-care offset. Undiscounted; illustrative.") +
  theme_portfolio()

p7b <- ggplot(bia_psa, aes(x = year)) +
  geom_ribbon(aes(ymin = lower_95_cumulative / 1e6, ymax = upper_95_cumulative / 1e6),
              fill = pal[["teal"]], alpha = 0.22) +
  geom_line(aes(y = mean_cumulative / 1e6), colour = pal[["navy"]], linewidth = 1.05) +
  geom_point(aes(y = mean_cumulative / 1e6), colour = pal[["navy"]], size = 2.1) +
  geom_text(data = tail(bia_psa, 1),
            aes(x = year, y = mean_cumulative / 1e6, label = sprintf("$%.1fM", mean_cumulative / 1e6)),
            inherit.aes = FALSE, vjust = -1.0, hjust = 1.0, size = 3.1,
            fontface = "bold", colour = pal[["navy"]]) +
  scale_x_continuous(breaks = 1:5, expand = expansion(mult = c(0.05, 0.08))) +
  scale_y_continuous(labels = dollar_format(suffix = "M", accuracy = 1)) +
  labs(title = "Cumulative 5-year net budget impact",
       subtitle = "Mean and 95% interval across 2,000 PSA parameter draws",
       x = "Year", y = "Cumulative USD",
       caption = "Probabilistic budget impact applies the same uptake ramp to each PSA draw.") +
  theme_portfolio()

p7 <- p7a | p7b
ggsave("outputs/figures/fig7_budget_impact.png", p7, width = 12.5, height = 5.4, dpi = 220, bg = "white")

# ---- Figure 8: Joint scenario analysis --------------------------------------
scen_plot <- scenarios %>%
  mutate(scenario = factor(scenario, levels = rev(scenario)),
         direction = ifelse(inc_nmb >= 0, "Positive", "Negative"))

p8 <- ggplot(scen_plot, aes(x = inc_nmb, y = scenario, fill = direction)) +
  geom_vline(xintercept = 0, colour = "grey25", linewidth = 0.55) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("$%s", format(round(inc_nmb), big.mark = ",", trim = TRUE, scientific = FALSE)),
                hjust = ifelse(inc_nmb >= 0, -0.12, 1.12)), size = 3.05) +
  scale_fill_manual(values = c(Positive = pal[["teal"]], Negative = pal[["coral"]]), guide = "none") +
  scale_x_continuous(labels = dollar_format(big.mark = ","), expand = expansion(mult = c(0.16, 0.16))) +
  labs(title = "Scenario analysis: incremental NMB at $100,000/QALY",
       subtitle = "Joint parameter scenarios (USD per eligible person)",
       x = "Incremental net monetary benefit (USD per person)", y = NULL,
       caption = "Conservative bundle: low adherence, high LDCT cost, lower stage shift, lower incidence. Optimistic bundle: opposite extremes. Illustrative.") +
  theme_portfolio()

ggsave("outputs/figures/fig8_scenarios.png", p8, width = 9.4, height = 5.2, dpi = 220, bg = "white")

cat("Figures written to outputs/figures/\n")
cat("  fig1_markov_trace.png\n  fig2_ce_plane.png\n  fig3_ceac_evpi.png\n  fig4_tornado.png\n")
cat("  fig5_evppi.png\n  fig6_two_way.png\n  fig7_budget_impact.png\n  fig8_scenarios.png\n")