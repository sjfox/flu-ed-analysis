# Data revision analysis for the FluSight ED-visit target (2025-26 season),
# adapted from the Paraguay SARI backfill analysis (backfill-analysis.R).
#
# Produces figures in figs/ and a list of results in data/results.rds that the
# report (report.Rmd) reads.

suppressPackageStartupMessages({
    library(tidyverse)
    library(cowplot)
})
source("R/helpers.R")

theme_set(
    theme_half_open(font_size = 11) +
        background_grid(major = "xy") +
        theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
)

res <- list()
fill_lo <- "#7570b3"; fill_hi <- "#ff7f23"

# --------------------------------------------------------------------------
# Data
# --------------------------------------------------------------------------
rev_all <- read_csv("data/ed_revisions.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    mutate(
        diff_pp = 100 * diff,
        abbreviation = if_else(location == "US", "US", abbreviation),
        update_type = case_when(
            final_value == 0 & reported_value == 0 ~ "none or minor",
            abs(diff) / final_value < 0.05 ~ "none or minor",
            diff > 0 ~ "backfill",
            diff < 0 ~ "backdrain"
        ),
        update_type = factor(update_type, c("backfill", "none or minor", "backdrain"))
    )

# first report = the value available when forecasts for the next round were made
# (data through Saturday t, released Wednesday t+4, forecasts due that Wednesday
# for reference date t+7, so this week is horizon -1 of that round)
rev1 <- rev_all |> filter(report_week == 1)
rev1_states <- rev1 |> filter(location != "US")

res$n_states <- n_distinct(rev1_states$location)
res$n_weeks <- n_distinct(rev1$target_end_date)
res$weeks_range <- range(rev1$target_end_date)

# --------------------------------------------------------------------------
# 1. How large/frequent are revisions?
# --------------------------------------------------------------------------
res$update_type_share <- rev1_states |> count(update_type) |> mutate(pct = 100 * n / sum(n))
res$update_type_us <- rev1 |> filter(location == "US") |> count(update_type) |> mutate(pct = 100 * n / sum(n))
res$any_change_pct <- 100 * mean(rev1_states$diff != 0)

res$abs_diff_summary <- rev1_states |>
    summarize(
        median_pp = median(abs(diff_pp)), lo_pp = quantile(abs(diff_pp), 0.025),
        hi_pp = quantile(abs(diff_pp), 0.975),
        median_rel = 100 * median(abs(rel_diff), na.rm = TRUE),
        q75_rel = 100 * quantile(abs(rel_diff), 0.75, na.rm = TRUE),
        q90_rel = 100 * quantile(abs(rel_diff), 0.9, na.rm = TRUE),
        median_signed_rel = 100 * median(rel_diff, na.rm = TRUE)
    )
res$abs_diff_us <- rev1 |> filter(location == "US") |>
    summarize(median_pp = median(abs(diff_pp)), max_pp = max(abs(diff_pp)),
              median_rel = 100 * median(abs(rel_diff)), max_rel = 100 * max(abs(rel_diff)))

state_summ <- rev1_states |>
    group_by(location, abbreviation, location_name, population) |>
    summarize(
        median_rel = 100 * median(rel_diff, na.rm = TRUE),
        median_abs_rel = 100 * median(abs(rel_diff), na.rm = TRUE),
        median_abs_pp = median(abs(diff_pp)),
        max_abs_pp = max(abs(diff_pp)),
        pct_backfill = 100 * mean(update_type == "backfill"),
        pct_backdrain = 100 * mean(update_type == "backdrain"),
        pct_minor = 100 * mean(update_type == "none or minor"),
        .groups = "drop"
    ) |>
    arrange(desc(median_abs_rel))
res$state_summ <- state_summ

# chi-square: do states differ in their mix of update types?
tab <- table(rev1_states$abbreviation, droplevels(rev1_states$update_type))
set.seed(1)
res$chisq <- chisq.test(tab, simulate.p.value = TRUE, B = 1e4)

# relationship between state size and revision magnitude
res$cor_pop <- cor.test(log(state_summ$population), state_summ$median_abs_rel, method = "spearman")

# Is revision proportional to level? (relative revision vs log final value)
res$cor_level <- cor.test(log(rev1_states$final_value + 1e-4), abs(rev1_states$diff), method = "spearman")

# --------------------------------------------------------------------------
# 2. How long until reported values stabilize? (within 5% of final, and stays)
# --------------------------------------------------------------------------
stab <- rev_all |>
    filter(location != "US") |>
    mutate(within = abs(diff) <= 0.05 * final_value | (final_value == 0 & reported_value == 0)) |>
    arrange(location, target_end_date, report_week) |>
    group_by(location, abbreviation, target_end_date) |>
    filter(min(report_week) == 1) |>   # need the first report
    summarize(
        # first report week after which all subsequent reports are within 5%
        weeks_to_stable = {
            bad <- report_week[!within]
            if (length(bad) == 0) 1L else as.integer(max(bad) + 1)
        },
        .groups = "drop"
    ) |>
    mutate(stable_cat = case_when(
        weeks_to_stable == 1 ~ "1 week",
        weeks_to_stable == 2 ~ "2 weeks",
        weeks_to_stable == 3 ~ "3 weeks",
        weeks_to_stable <= 5 ~ "4-5 weeks",
        TRUE ~ "6+ weeks"
    ) |> factor(c("1 week", "2 weeks", "3 weeks", "4-5 weeks", "6+ weeks")))
res$stab_share <- stab |> count(stable_cat) |> mutate(pct = 100 * n / sum(n))
res$stab_2wk_pct <- 100 * mean(stab$weeks_to_stable <= 2)
res$stab_3wk_pct <- 100 * mean(stab$weeks_to_stable <= 3)

# median relative revision remaining by report week (convergence curve)
conv <- rev_all |>
    filter(location != "US", report_week <= 10) |>
    group_by(report_week) |>
    summarize(
        med = 100 * median(rel_diff, na.rm = TRUE),
        q25 = 100 * quantile(rel_diff, 0.25, na.rm = TRUE),
        q75 = 100 * quantile(rel_diff, 0.75, na.rm = TRUE),
        q05 = 100 * quantile(rel_diff, 0.05, na.rm = TRUE),
        q95 = 100 * quantile(rel_diff, 0.95, na.rm = TRUE),
        pct_within5 = 100 * mean(abs(diff) <= 0.05 * final_value, na.rm = TRUE),
        .groups = "drop"
    )
res$conv <- conv

# ---- Figure 1: weeks until stable (supplementary analogue) ----
p_stab <- ggplot(stab, aes(stable_cat)) +
    geom_bar(aes(y = after_stat(prop), group = 1), fill = "#097aa2") +
    scale_y_continuous(labels = scales::label_percent()) +
    labs(x = "Weeks until stable (within 5% of final)", y = "Share of state-weeks")

p_conv <- ggplot(conv, aes(report_week)) +
    geom_hline(yintercept = 0, col = "gray40") +
    geom_ribbon(aes(ymin = q05, ymax = q95), fill = fill_hi, alpha = 0.2) +
    geom_ribbon(aes(ymin = q25, ymax = q75), fill = fill_hi, alpha = 0.4) +
    geom_line(aes(y = med), col = fill_hi, linewidth = 1) +
    geom_point(aes(y = med), col = fill_hi, size = 1.8) +
    scale_x_continuous(breaks = 1:10) +
    labs(x = "Report week (1 = first published value)",
         y = "Revision still to come\n(% of final value)")
plot_grid(p_conv, p_stab, nrow = 1, labels = c("A", "B"), rel_widths = c(1, 1))
ggsave("figs/fig-stabilization.png", width = 9, height = 3.6, bg = "white", dpi = 200)

# ---- Figure 2: state x week heatmap of first-report revision (relative) ----
state_order <- state_summ |> arrange(median_rel) |> pull(abbreviation)
# stepped scale so 10% and 50% revisions are clearly different colors
heat_cols <- c("Reported as 0,\nlater filled in" = "#252525",
               "Up 35% or more" = "#7f2704", "Up 20 to 35%" = "#d94801",
               "Up 10 to 20%" = "#fd8d3c", "Up 5 to 10%" = "#fdd0a2",
               "Within 5%" = "#f2f2f2",
               "Down 5 to 15%" = "#bcbddc", "Down 15% or more" = "#6a51a3")
p_heat <- rev1 |>
    mutate(
        abbreviation = factor(abbreviation, c(state_order, "US")),
        rel_pct = 100 * coalesce(rel_diff, 0),
        rev_bin = case_when(
            reported_value == 0 & final_value > 0 ~ "Reported as 0,\nlater filled in",
            rel_pct >= 35  ~ "Up 35% or more",
            rel_pct >= 20  ~ "Up 20 to 35%",
            rel_pct >= 10  ~ "Up 10 to 20%",
            rel_pct >= 5   ~ "Up 5 to 10%",
            rel_pct > -5   ~ "Within 5%",
            rel_pct > -15  ~ "Down 5 to 15%",
            TRUE           ~ "Down 15% or more"
        ),
        rev_bin = factor(rev_bin, names(heat_cols))
    ) |>
    ggplot(aes(target_end_date, abbreviation, fill = rev_bin)) +
    geom_tile(col = "white", linewidth = 0.2) +
    scale_fill_manual(values = heat_cols, drop = FALSE) +
    scale_x_date(expand = expansion(), date_breaks = "1 month", date_labels = "%b") +
    labs(x = NULL, y = NULL, fill = "First report\ncompared with final") +
    background_grid(major = "none") +
    theme(axis.text.y = element_text(size = 7), axis.line = element_blank())
ggsave("figs/fig-heatmap.png", p_heat, width = 7.5, height = 8.5, bg = "white", dpi = 200)

# ---- Figure 3: Paraguay Fig 3A/B analogue for the US + geofacet of states ----
scale_log_diff <- function(x) ifelse(x > 0, log(100 * x, 1.1) , x)   # not used
make_ab <- function(d, title) {
    d <- d |> filter(report_week <= 3)
    pa <- d |>
        mutate(diff_scaled = pmax(pmin(rel_diff, 0.3), -0.3)) |>
        ggplot(aes(target_end_date, as.character(report_week), fill = 100 * diff_scaled)) +
        geom_tile(col = "gray70", alpha = 0.9) +
        scale_fill_gradient2(low = fill_lo, mid = "white", high = fill_hi, limits = c(-30, 30),
                             labels = \(x) paste0(x, "%")) +
        scale_x_date(expand = expansion(add = 3)) +
        scale_y_discrete(expand = expansion()) +
        labs(y = "Report week", fill = "Revision\n(% of final)", title = title) +
        background_grid(major = "none") +
        theme(axis.line.x = element_blank(), axis.text.x = element_blank(),
              axis.title.x = element_blank(), axis.ticks.x = element_blank(),
              plot.title = element_text(size = 11, hjust = 0.5))
    pb <- d |>
        filter(report_week == 1) |>
        mutate(diff_scaled = pmax(pmin(rel_diff, 0.3), -0.3)) |>
        ggplot(aes(target_end_date)) +
        geom_linerange(aes(ymin = 100 * pmin(reported_value, final_value),
                           ymax = 100 * pmax(reported_value, final_value),
                           col = 100 * diff_scaled), linewidth = 2, alpha = 0.9, lineend = "round") +
        geom_point(aes(y = 100 * reported_value, col = 100 * diff_scaled), shape = 21, size = 1.3, fill = "white") +
        geom_point(aes(y = 100 * final_value), col = "black", size = 1.1) +
        scale_color_gradient2(low = fill_lo, mid = "gray80", high = fill_hi, limits = c(-30, 30)) +
        scale_x_date(expand = expansion(add = 3), date_breaks = "1 month", date_labels = "%b") +
        labs(x = NULL, y = "% of ED visits (flu)") +
        theme(legend.position = "none")
    list(a = pa, b = pb)
}
ex_states <- c("US", "VT", "AL")   # national plus two illustrative states
ab <- map(ex_states, \(s) make_ab(filter(rev_all, abbreviation == s),
                                  c(US = "United States", VT = "Vermont", AL = "Alabama")[s]))
leg <- get_legend(ab[[1]]$a)
rows <- plot_grid(
    plotlist = c(map(ab, \(x) x$a + theme(legend.position = "none")), map(ab, \(x) x$b)),
    nrow = 2, align = "v", axis = "lr", rel_heights = c(0.45, 1), labels = c("A", "", "", "B", "", "")
)
plot_grid(rows, leg, nrow = 1, rel_widths = c(1, 0.1))
ggsave("figs/fig-ab-examples.png", width = 11, height = 4.6, bg = "white", dpi = 200)

# geofacet of first-report vs final for all states
p_geo <- rev1_states |>
    mutate(abbreviation = factor(abbreviation, rev(state_order))) |>
    mutate(diff_scaled = pmax(pmin(rel_diff, 0.3), -0.3)) |>
    ggplot(aes(target_end_date)) +
    geom_linerange(aes(ymin = 100 * pmin(reported_value, final_value),
                       ymax = 100 * pmax(reported_value, final_value),
                       col = 100 * diff_scaled), linewidth = 0.9) +
    geom_line(aes(y = 100 * final_value), col = "black", linewidth = 0.3) +
    geom_point(aes(y = 100 * reported_value, col = 100 * diff_scaled), size = 0.5) +
    facet_wrap(~abbreviation, ncol = 10, scales = "free_y") +
    scale_color_gradient2(low = fill_lo, mid = "gray75", high = fill_hi, limits = c(-30, 30),
                          labels = \(x) paste0(x, "%")) +
    scale_x_date(date_breaks = "2 months", date_labels = "%b") +
    labs(x = NULL, y = "% of ED visits for influenza", col = "Revision\n(% of final)") +
    theme_minimal_grid(font_size = 8) +
    theme(strip.text = element_text(face = "bold"), panel.spacing = unit(0.15, "lines"),
          axis.text = element_text(size = 5.5))
ggsave("figs/fig-states.png", p_geo, width = 11, height = 7.5, bg = "white", dpi = 200)

# state-level summary: direction and magnitude
p_state <- state_summ |>
    mutate(abbreviation = fct_reorder(abbreviation, median_rel)) |>
    select(abbreviation, pct_backfill, pct_minor, pct_backdrain) |>
    pivot_longer(-abbreviation) |>
    mutate(name = factor(name, c("pct_backdrain", "pct_minor", "pct_backfill"),
                         c("Backdrain (≥5% down)", "None or minor (<5%)", "Backfill (≥5% up)"))) |>
    ggplot(aes(value, abbreviation, fill = name)) +
    geom_col(width = 0.85) +
    scale_fill_manual(values = c(fill_lo, "gray85", fill_hi)) +
    scale_x_continuous(expand = expansion(), labels = \(x) paste0(x, "%")) +
    labs(x = "Share of first reports", y = NULL, fill = NULL) +
    theme(legend.position = "top", axis.text.y = element_text(size = 7))
p_state_mag <- state_summ |>
    mutate(abbreviation = factor(abbreviation, levels(fct_reorder(state_summ$abbreviation, state_summ$median_rel)))) |>
    ggplot(aes(median_rel, abbreviation)) +
    geom_vline(xintercept = 0, col = "gray40") +
    geom_segment(aes(x = 0, xend = median_rel), col = fill_hi) +
    geom_point(col = fill_hi, size = 1.8) +
    labs(x = "Median revision\n(% of final value)", y = NULL) +
    theme(axis.text.y = element_text(size = 7))
plot_grid(p_state, p_state_mag, nrow = 1, align = "h", axis = "tb", rel_widths = c(1.4, 1), labels = c("A", "B"))
ggsave("figs/fig-state-direction.png", width = 8, height = 8.5, bg = "white", dpi = 200)

# Wyoming outage: weeks with zero first reports
res$wy <- rev1 |> filter(abbreviation == "WY", reported_value == 0) |>
    select(target_end_date, reported_value, final_value)
res$zero_first_reports <- rev1_states |> filter(reported_value == 0, final_value > 0) |>
    count(abbreviation)

# --------------------------------------------------------------------------
# 3. Revisions and forecast performance (Paraguay regression)
# --------------------------------------------------------------------------
model_labels <- c(
    "FluSight-baseline" = "Baseline", "FluSight-ensemble" = "Ensemble",
    "CMU-TimeSeries" = "CMU-TimeSeries", "CU-ensemble" = "CU-ensemble",
    "LosAlamos-DoSiDo" = "LANL-DoSiDo", "LosAlamos-ThinMint" = "LANL-ThinMint",
    "MOBS-EpyStrain_Flu" = "MOBS-EpyStrain", "NAU-vulPES" = "NAU-vulPES",
    "NEU_ISI-FluBcast" = "NEU-FluBcast", "UGA_flucast-Copycat" = "UGA-Copycat",
    "UGA_flucast-INFLAenza" = "UGA-INFLAenza",
    "CFA_Pyrenew-Pyrenew_E_Flu" = "CFA-Pyrenew_E", "CFA_Pyrenew-Pyrenew_HE_Flu" = "CFA-Pyrenew_HE",
    "MetroCast-ensemble" = "MetroCast", "DMAPRIME-HYB" = "DMAPRIME-HYB",
    "UGuelph-CompositeCurve" = "UGuelph-CC"
)
main_models <- names(model_labels)[1:11]

wis_all <- read_csv("data/ed_wis.csv", show_col_types = FALSE, col_types = cols(location = "c"))
res$coverage <- wis_all |>
    filter(horizon >= 0) |>
    group_by(model) |>
    summarize(rounds = n_distinct(reference_date), locations = n_distinct(location),
              horizons = paste(sort(unique(horizon)), collapse = ","),
              pct_round_loc = 100 * n_distinct(paste(reference_date, location)) / (28 * 51),
              .groups = "drop") |>
    mutate(label = model_labels[model], in_main = model %in% main_models) |>
    arrange(desc(in_main), desc(pct_round_loc))

# average over horizons 0-3, matched to the first-report revision of the most
# recent observed week at forecast time (reference_date - 7 days)
wis_avg <- wis_all |>
    filter(model %in% main_models, horizon %in% 0:3) |>
    group_by(model, reference_date, location) |>
    filter(n() == 4) |>
    summarize(wis = mean(wis), .groups = "drop")

bf_res <- wis_avg |>
    mutate(target_end_date = reference_date - 7) |>
    inner_join(rev1 |> select(target_end_date, location, abbreviation, diff, rel_diff,
                              reported_value, final_value, update_type),
               by = c("target_end_date", "location")) |>
    mutate(
        mod_name = factor(model_labels[model], model_labels[main_models]),
        abs_diff = abs(diff),
        abs_diff_u = abs_diff * 1e4,             # units of 0.01 percentage points (reporting resolution)
        lwis = log(wis * 100),                    # WIS in percentage points
        ldiff = log1p(abs_diff_u),
        location = factor(location),
        cluster = paste(location, reference_date)
    )
res$n_obs_main <- nrow(bf_res)
res$n_rounds_main <- n_distinct(bf_res$reference_date)

# 3a. backfill vs backdrain WIS (Paraguay test 3) - on rows with >=5% updates
res$ttest <- t.test(bf_res$lwis[bf_res$update_type == "backdrain"],
                    bf_res$lwis[bf_res$update_type == "backfill"], var.equal = FALSE)
res$ttest_raw <- t.test(bf_res$wis[bf_res$diff < 0], bf_res$wis[bf_res$diff > 0], var.equal = FALSE)

write_csv(bf_res, "data/analysis_wis_revision.csv")

# 3b. main model (Paraguay specification): separate intercepts and slopes for
#     every model x location cell
lm_fit <- lm(lwis ~ mod_name:location + ldiff:mod_name:location - 1, data = bf_res)
res$lm_r2 <- summary(lm_fit)$r.squared
res$lm_nparam <- sum(!is.na(coef(lm_fit)))

# marginal (pooled over locations) slopes = "degradation rates", with
# (i) classical OLS SEs as in the Paraguay analysis and (ii) SEs clustered on
# location x forecast date, since all models share the same revision each week
cl <- bf_res$cluster
res$slopes_overall    <- lc_slopes(lm_fit, bf_res, "ldiff")
res$slopes_overall_cl <- lc_slopes(lm_fit, bf_res, "ldiff", cluster = cl)
res$slopes_by_model    <- lc_slopes(lm_fit, bf_res, "ldiff", by = "mod_name")
res$slopes_by_model_cl <- lc_slopes(lm_fit, bf_res, "ldiff", by = "mod_name", cluster = cl)
res$slopes_vs_base    <- lc_slopes(lm_fit, bf_res, "ldiff", by = "mod_name", reference = "Baseline")
res$slopes_vs_base_cl <- lc_slopes(lm_fit, bf_res, "ldiff", by = "mod_name", reference = "Baseline", cluster = cl)
res$slopes_by_loc <- lc_slopes(lm_fit, bf_res, "ldiff", by = "location", cluster = cl) |>
    left_join(distinct(rev1, location, abbreviation), by = "location")

# ---- Figure: Paraguay Fig 3C analogue ----
model_colors <- setNames(
    c("#e6ab01", "#66c2a5", "#8da0cb", "#a6d854", "#e78ac3", "#b3b3b3", "#fc8d62",
      "#1f78b4", "#6a3d9a", "#fb9a99", "#33a02c"),
    model_labels[main_models]
)
grid_ldiff <- seq(0, quantile(bf_res$ldiff, 0.99), length.out = 30)
pgrid <- expand_grid(ldiff = grid_ldiff, mod_name = factor(levels(bf_res$mod_name), levels(bf_res$mod_name)),
                     location = factor(levels(bf_res$location), levels(bf_res$location))) |>
    semi_join(distinct(bf_res, mod_name, location), by = c("mod_name", "location"))
preds <- lc_avg_predictions(lm_fit, pgrid, by = c("ldiff", "mod_name"))
res$preds <- preds
fig_c <- preds |>
    ggplot(aes(expm1(ldiff) / 100, col = mod_name)) +
    geom_point(aes(abs_diff_u / 100, wis * 100), bf_res, alpha = 0.06, size = 0.6) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = mod_name), alpha = 0.4, col = NA) +
    geom_line(aes(y = estimate), linewidth = 1.1) +
    facet_wrap(~mod_name, nrow = 2) +
    scale_x_continuous(transform = scales::transform_pseudo_log(sigma = 0.01, base = 10),
                       breaks = c(0, 0.1, 1), labels = c("0", "0.1", "1")) +
    scale_y_continuous(transform = "log10", breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3),
                       labels = c("0.01", "0.03", "0.1", "0.3", "1", "3")) +
    coord_cartesian(ylim = c(0.008, 4)) +
    scale_color_manual(values = model_colors) +
    scale_fill_manual(values = model_colors) +
    labs(x = "Absolute revision of most recent week (percentage points)",
         y = "WIS (percentage points)") +
    theme(legend.position = "none")
ggsave("figs/fig-wis-vs-revision.png", fig_c, width = 11, height = 5.2, bg = "white", dpi = 200)

# ---- degradation rates forest plot, model-based vs clustered SEs ----
slope_df <- bind_rows(
    res$slopes_by_model |> mutate(se_type = "Model-based SE (as in Paraguay)"),
    res$slopes_by_model_cl |> mutate(se_type = "Clustered SE (state × date)")
) |> mutate(mod_name = fct_rev(factor(mod_name, model_labels[main_models])))
p_forest <- ggplot(slope_df, aes(estimate, mod_name, col = se_type)) +
    geom_vline(xintercept = 0, col = "gray40") +
    geom_vline(xintercept = res$slopes_overall$estimate, lty = 2, col = "gray50") +
    geom_pointrange(aes(xmin = conf.low, xmax = conf.high), position = position_dodge(width = 0.5), size = 0.3) +
    scale_color_manual(values = c("#e7298a", "black")) +
    labs(x = "Degradation rate (pooled slope of log WIS on log revision)", y = NULL, col = NULL) +
    theme(legend.position = "top")
ggsave("figs/fig-degradation-rates.png", p_forest, width = 7, height = 4.8, bg = "white", dpi = 200)

p_loc <- res$slopes_by_loc |>
    mutate(abbreviation = fct_reorder(abbreviation, estimate)) |>
    ggplot(aes(estimate, abbreviation)) +
    geom_vline(xintercept = 0, col = "gray40") +
    geom_vline(xintercept = res$slopes_overall$estimate, lty = 2, col = "gray50") +
    geom_pointrange(aes(xmin = conf.low, xmax = conf.high), size = 0.2) +
    labs(x = "Location-specific slope (averaged over models)", y = NULL) +
    theme(axis.text.y = element_text(size = 7))
ggsave("figs/fig-state-slopes.png", p_loc, width = 5, height = 8, bg = "white", dpi = 200)

# --------------------------------------------------------------------------
# 4. Extensions
# --------------------------------------------------------------------------

# 4a. Confounding by epidemic level: big revisions happen when activity is high,
#     and WIS scales with activity. Adjust for the log final level of the week.
bf_res <- bf_res |> mutate(llevel = log(final_value * 100 + 0.01))
lm_level <- lm(lwis ~ mod_name:location + ldiff:mod_name:location + llevel:mod_name:location - 1,
               data = bf_res)
res$slopes_level_overall <- lc_slopes(lm_level, bf_res, "ldiff", cluster = cl)
res$slopes_level <- lc_slopes(lm_level, bf_res, "ldiff", by = "mod_name", cluster = cl)
res$slopes_level_vs_base <- lc_slopes(lm_level, bf_res, "ldiff", by = "mod_name", reference = "Baseline", cluster = cl)
res$level_coef <- lc_slopes(lm_level, bf_res, "llevel", cluster = cl)
# correlation between revision size and level within states
res$cor_within <- bf_res |> distinct(location, reference_date, ldiff, llevel) |>
    group_by(location) |> mutate(across(c(ldiff, llevel), \(x) x - mean(x))) |> ungroup() |>
    summarize(r = cor(ldiff, llevel)) |> pull(r)

# 4b. WIS relative to the baseline on the same state-week: does a model's
#     advantage over the baseline change when revisions are large?
rel_df <- bf_res |>
    group_by(reference_date, location) |>
    mutate(base_wis = wis[mod_name == "Baseline"][1]) |>
    ungroup() |>
    filter(mod_name != "Baseline", !is.na(base_wis)) |>
    mutate(lrel = log(wis / base_wis), mod_name = droplevels(mod_name))
lm_rel <- lm(lrel ~ mod_name:location + ldiff:mod_name - 1, data = rel_df)
res$rel_slopes <- lc_slopes(lm_rel, rel_df, "ldiff", by = "mod_name", cluster = rel_df$cluster)
res$rel_slope_overall <- lc_slopes(lm_rel, rel_df, "ldiff", cluster = rel_df$cluster)
res$rel_by_bin <- rel_df |>
    mutate(rev_bin = cut(100 * abs(rel_diff), c(-Inf, 5, 15, Inf), c("<5%", "5-15%", ">15%"))) |>
    group_by(rev_bin) |>
    summarize(n = n(), rel_wis = exp(mean(lrel)), .groups = "drop")

# 4c. Horizon-specific degradation, including the CFA models (horizons -1 to 1)
hz_models <- c(main_models, "CFA_Pyrenew-Pyrenew_E_Flu", "CFA_Pyrenew-Pyrenew_HE_Flu")
hz_df <- wis_all |>
    filter(model %in% hz_models, horizon %in% -1:3, wis > 0) |>
    mutate(target_end_date_rev = reference_date - 7) |>
    inner_join(rev1 |> select(target_end_date_rev = target_end_date, location, diff, final_value),
               by = c("target_end_date_rev", "location")) |>
    mutate(mod_name = factor(model_labels[model], model_labels[hz_models]),
           ldiff = log1p(abs(diff) * 1e4), lwis = log(wis * 100),
           location = factor(location), cluster = paste(location, reference_date))
res$hz_slopes <- map_dfr(-1:3, \(h) {
    d <- hz_df |> filter(horizon == h) |> droplevels()
    f <- lm(lwis ~ mod_name:location + ldiff:mod_name - 1, data = d)
    bind_rows(
        lc_slopes(f, d, "ldiff", by = "mod_name", cluster = d$cluster),
        lc_slopes(f, d, "ldiff", cluster = d$cluster) |> mutate(mod_name = "All models")
    ) |> mutate(horizon = h)
})
p_hz <- res$hz_slopes |>
    filter(mod_name != "All models") |>
    mutate(mod_name = factor(mod_name, model_labels[hz_models])) |>
    ggplot(aes(horizon, estimate, col = mod_name)) +
    geom_hline(yintercept = 0, col = "gray40") +
    geom_line(alpha = 0.7) +
    geom_point() +
    geom_line(data = filter(res$hz_slopes, mod_name == "All models"), col = "black", linewidth = 1.2) +
    geom_pointrange(aes(ymin = conf.low, ymax = conf.high),
                    data = filter(res$hz_slopes, mod_name == "All models"), col = "black") +
    scale_color_manual(values = c(model_colors, "CFA-Pyrenew_E" = "#8c510a", "CFA-Pyrenew_HE" = "#01665e")) +
    labs(x = "Forecast horizon (weeks; -1 = nowcast of the revised week)",
         y = "Degradation rate", col = NULL)
ggsave("figs/fig-horizon-slopes.png", p_hz, width = 7.5, height = 4.2, bg = "white", dpi = 200)

# 4d. Mechanism: does under-reporting translate into under-prediction?
qs <- read_csv("data/ed_forecasts_quantiles.csv", show_col_types = FALSE, col_types = cols(location = "c"))
bias_df <- qs |>
    filter(model %in% hz_models, horizon %in% -1:3, location != "US") |>
    mutate(target_end_date_rev = reference_date - 7) |>
    inner_join(rev1 |> select(target_end_date_rev = target_end_date, location, rel_diff_rev = rel_diff,
                              reported_rev = reported_value, final_rev = final_value),
               by = c("target_end_date_rev", "location")) |>
    filter(observed > 0, final_rev > 0, reported_rev > 0, q0.5 > 0) |>
    mutate(
        mod_name = factor(model_labels[model], model_labels[hz_models]),
        log_err = log(q0.5 / observed),                  # >0 over-prediction
        log_rev = log(final_rev / reported_rev),         # >0 backfill (first report too low)
        rev_bin = cut(100 * rel_diff_rev, c(-Inf, -5, 5, 15, 30, Inf),
                      c("Backdrain\n(< -5%)", "Minor\n(-5 to 5%)", "Backfill\n5-15%", "Backfill\n15-30%", "Backfill\n>30%"))
    )
res$bias_by_bin <- bias_df |>
    filter(horizon %in% 0:1) |>
    group_by(rev_bin) |>
    summarize(n = n(), med_err = 100 * (exp(median(log_err)) - 1),
              pct_below = 100 * mean(q0.5 < observed), .groups = "drop")
res$bias_slopes <- map_dfr(-1:3, \(h) {
    d <- bias_df |> filter(horizon == h, abs(log_rev) < 2) |> droplevels() |>
        mutate(cluster = paste(location, reference_date))
    f <- lm(log_err ~ mod_name + log_rev, data = d)
    lc_slopes(f, d, "log_rev", cluster = d$cluster) |> mutate(horizon = h)
})
p_bias <- bias_df |>
    filter(horizon %in% 0:1, mod_name %in% c("Baseline", "Ensemble")) |>
    group_by(mod_name, rev_bin) |>
    summarize(med = 100 * (exp(median(log_err)) - 1),
              lo = 100 * (exp(quantile(log_err, 0.25)) - 1),
              hi = 100 * (exp(quantile(log_err, 0.75)) - 1), .groups = "drop") |>
    ggplot(aes(rev_bin, med, col = mod_name)) +
    geom_hline(yintercept = 0, col = "gray40") +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.4)) +
    scale_color_manual(values = model_colors) +
    labs(x = "Eventual revision of the latest week at forecast time",
         y = "Error of forecast median (%)\nhorizons 0-1", col = NULL) +
    theme(legend.position = "top")

# 4e. Did models anticipate backfill? Median for the revised week (horizon -1)
#     vs the first report, both scored against the final value.
nowcast <- qs |>
    filter(horizon == -1, model %in% hz_models, location != "US") |>
    inner_join(rev1 |> select(target_end_date, location, reported_value, final_value, rel_diff),
               by = c("target_end_date", "location")) |>
    mutate(mod_name = model_labels[model],
           err_model = abs(q0.5 - final_value), err_report = abs(reported_value - final_value))
res$nowcast <- nowcast |>
    group_by(mod_name) |>
    summarize(n = n(),
              mae_model_pp = 100 * mean(err_model), mae_report_pp = 100 * mean(err_report),
              pct_closer = 100 * mean(err_model < err_report),
              corrected_share = 100 * median(((q0.5 - reported_value) / (final_value - reported_value))[abs(final_value - reported_value) > 2e-4]),
              .groups = "drop") |>
    arrange(mae_model_pp)

# 4f. Is backfill predictable in real time? Per-state multiplicative correction
#     learned only from data available at forecast time: for data-through week T,
#     factor = median, over target weeks 5-12 weeks before T, of
#     (value in vintage T) / (first report).
vint <- read_csv("data/ed_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c"))
firsts <- rev1 |> select(location, target_end_date, first = reported_value)
corr <- map_dfr(sort(unique(rev1$target_end_date)), \(T) {
    v <- vint |> filter(data_through == T)
    if (nrow(v) == 0) return(NULL)
    v |>
        filter(target_end_date <= T - 28, target_end_date > T - 28 - 56) |>
        inner_join(firsts, by = c("location", "target_end_date")) |>
        filter(first > 0) |>
        group_by(location) |>
        summarize(factor = median(value / first), n_hist = n(), .groups = "drop") |>
        mutate(target_end_date = T)
})
corr_eval <- rev1_states |>
    inner_join(corr, by = c("location", "target_end_date")) |>
    filter(n_hist >= 3) |>
    mutate(corrected = reported_value * factor,
           err_raw = abs(reported_value - final_value), err_corr = abs(corrected - final_value))
res$corr_eval <- corr_eval |>
    summarize(n = n(), weeks = n_distinct(target_end_date), first_week = min(target_end_date),
              mae_raw_pp = 100 * mean(err_raw), mae_corr_pp = 100 * mean(err_corr),
              pct_improved = 100 * mean(err_corr < err_raw),
              pct_worse = 100 * mean(err_corr > err_raw),
              mae_reduction = 100 * (1 - mean(err_corr) / mean(err_raw)),
              median_rel_raw = 100 * median(abs(reported_value - final_value) / final_value),
              median_rel_corr = 100 * median(abs(corrected - final_value) / final_value))
res$corr_eval_nowy <- corr_eval |> filter(abbreviation != "WY") |>
    summarize(mae_raw_pp = 100 * mean(err_raw), mae_corr_pp = 100 * mean(err_corr),
              mae_reduction = 100 * (1 - mean(err_corr) / mean(err_raw)))
res$corr_factor_summ <- corr |>
    summarize(median = median(factor), q10 = quantile(factor, 0.1), q90 = quantile(factor, 0.9))
# compare with ensemble horizon -1 median on the same state-weeks
res$corr_vs_ens <- corr_eval |>
    inner_join(nowcast |> filter(mod_name == "Ensemble") |> select(location, target_end_date, ens = q0.5),
               by = c("location", "target_end_date")) |>
    summarize(n = n(), mae_raw_pp = 100 * mean(err_raw), mae_corr_pp = 100 * mean(err_corr),
              mae_ens_pp = 100 * mean(abs(ens - final_value)))

p_corr <- corr_eval |>
    group_by(target_end_date) |>
    summarize(`First report` = 100 * mean(err_raw), `Corrected first report` = 100 * mean(err_corr)) |>
    pivot_longer(-target_end_date) |>
    ggplot(aes(target_end_date, value, col = name)) +
    geom_line(linewidth = 0.9) + geom_point(size = 1.2) +
    scale_color_manual(values = c("#1b9e77", "gray40")) +
    labs(x = NULL, y = "Mean absolute error vs final\n(percentage points)", col = NULL) +
    theme(legend.position = "top")
plot_grid(p_bias, p_corr, nrow = 1, labels = c("A", "B"), rel_widths = c(1.2, 1))
ggsave("figs/fig-mechanism.png", width = 11, height = 4.2, bg = "white", dpi = 200)

# 4g. Sensitivity: drop Wyoming (reporting outage) and the US aggregate
bf_sens <- bf_res |> filter(!abbreviation %in% c("WY", "US")) |> droplevels()
lm_sens <- lm(lwis ~ mod_name:location + ldiff:mod_name:location - 1, data = bf_sens)
res$slopes_sens <- lc_slopes(lm_sens, bf_sens, "ldiff", by = "mod_name", cluster = bf_sens$cluster)
res$slopes_sens_overall <- lc_slopes(lm_sens, bf_sens, "ldiff", cluster = bf_sens$cluster)

# 4h. Relative revision as the predictor instead of absolute revision
bf_res <- bf_res |> mutate(lrel_rev = log1p(100 * abs(rel_diff)))
lm_relrev <- lm(lwis ~ mod_name:location + lrel_rev:mod_name:location - 1, data = bf_res)
res$slopes_relrev_overall <- lc_slopes(lm_relrev, bf_res, "lrel_rev", cluster = cl)
res$slopes_relrev <- lc_slopes(lm_relrev, bf_res, "lrel_rev", by = "mod_name", cluster = cl)

# summary table of slope variants by model
res$slope_table <- res$slopes_by_model |>
    select(mod_name, naive = estimate, naive_lo = conf.low, naive_hi = conf.high, naive_p = p.value) |>
    left_join(res$slopes_by_model_cl |> select(mod_name, cl_lo = conf.low, cl_hi = conf.high, cl_p = p.value), by = "mod_name") |>
    left_join(res$slopes_level |> select(mod_name, level_adj = estimate, level_lo = conf.low, level_hi = conf.high), by = "mod_name") |>
    left_join(res$slopes_sens |> select(mod_name, no_wy = estimate), by = "mod_name") |>
    left_join(res$slopes_relrev |> select(mod_name, relrev = estimate), by = "mod_name")

res$season_wis <- bf_res |>
    group_by(mod_name) |>
    summarize(mean_wis_pp = mean(wis * 100), n = n(), .groups = "drop")


# 4i. Further specifications to separate revision size from epidemic intensity
bf_res <- bf_res |> mutate(fdate = factor(reference_date))
# (i) forecast-date fixed effects (absorb national epidemic phase) + level
lm_datefe <- lm(lwis ~ mod_name:location + fdate + llevel:mod_name + ldiff:mod_name - 1, data = bf_res)
res$slopes_datefe_overall <- lc_slopes(lm_datefe, bf_res, "ldiff", cluster = cl)
# (ii) relative revision + level adjustment
lm_relrev_level <- lm(lwis ~ mod_name:location + lrel_rev:mod_name:location + llevel:mod_name:location - 1, data = bf_res)
res$slopes_relrev_level_overall <- lc_slopes(lm_relrev_level, bf_res, "lrel_rev", cluster = cl)
# (iii) WIS relative to baseline, adjusted for level
rel_df <- rel_df |> mutate(llevel = log(100 * final_value + 0.01)) |>
    left_join(select(bf_res, mod_name, reference_date, location, lrel_rev), by = c("mod_name", "reference_date", "location"))
lm_rel_level <- lm(lrel ~ mod_name:location + ldiff:mod_name + llevel:mod_name - 1, data = rel_df)
res$rel_level_overall <- lc_slopes(lm_rel_level, rel_df, "ldiff", cluster = rel_df$cluster)
res$rel_level_by_model <- lc_slopes(lm_rel_level, rel_df, "ldiff", by = "mod_name", cluster = rel_df$cluster)
lm_rel_relrev <- lm(lrel ~ mod_name:location + lrel_rev:mod_name + llevel:mod_name - 1, data = rel_df)
res$rel_relrev_overall <- lc_slopes(lm_rel_relrev, rel_df, "lrel_rev", cluster = rel_df$cluster)
# (iv) horizon-0 WIS vs signed relative revision (backfill should matter, backdrain is rare)
h0 <- hz_df |> filter(horizon == 0, mod_name %in% model_labels[main_models]) |>
    left_join(select(rev1, target_end_date_rev = target_end_date, location, rel_diff) |>
                  mutate(location = factor(location, levels(hz_df$location))),
              by = c("target_end_date_rev", "location")) |>
    mutate(llevel = log(100 * final_value + 0.01), lrel_rev = log1p(100 * pmax(rel_diff, 0)))
lm_h0 <- lm(lwis ~ mod_name:location + llevel:mod_name + lrel_rev:mod_name - 1, data = h0)
res$h0_relrev_level <- lc_slopes(lm_h0, h0, "lrel_rev", cluster = h0$cluster)

spec_df <- bind_rows(
    res$slopes_overall_cl |> mutate(spec = "Paraguay specification\n(absolute revision)"),
    res$slopes_level_overall |> mutate(spec = "+ adjust for activity level"),
    res$slopes_datefe_overall |> mutate(spec = "+ level + forecast-date effects"),
    res$slopes_relrev_overall |> mutate(spec = "Relative revision\n(% of final)"),
    res$slopes_relrev_level_overall |> mutate(spec = "Relative revision\n+ level"),
    res$rel_slope_overall |> mutate(spec = "WIS relative to baseline\n(absolute revision)"),
    res$rel_level_overall |> mutate(spec = "WIS relative to baseline\n+ level"),
    res$rel_relrev_overall |> mutate(spec = "WIS relative to baseline\nrelative revision + level")
) |> mutate(spec = fct_rev(fct_inorder(spec)))
res$spec_df <- spec_df
p_spec <- ggplot(spec_df, aes(estimate, spec)) +
    geom_vline(xintercept = 0, col = "gray40") +
    geom_pointrange(aes(xmin = conf.low, xmax = conf.high), col = "#e7298a") +
    labs(x = "Pooled slope on log revision (95% CI, clustered)", y = NULL) +
    theme(axis.text.y = element_text(size = 9))
p_conf <- bf_res |>
    distinct(location, reference_date, abs_diff, final_value) |>
    filter(location != "US") |>
    ggplot(aes(100 * final_value, 100 * abs_diff)) +
    geom_point(alpha = 0.25, size = 0.9, col = "#097aa2") +
    scale_x_continuous(transform = "log10") +
    scale_y_continuous(transform = scales::transform_pseudo_log(sigma = 0.01, base = 10),
                       breaks = c(0, 0.01, 0.1, 1, 5)) +
    labs(x = "Final value of revised week (% of ED visits, log)", y = "Absolute revision (pp)")
plot_grid(p_conf, p_spec, nrow = 1, labels = c("A", "B"), rel_widths = c(0.8, 1))
ggsave("figs/fig-confounding.png", width = 11, height = 4.6, bg = "white", dpi = 200)

saveRDS(res, "data/results.rds")
message("done")
