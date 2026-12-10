# Component 1: data revisions (backfill) for both FluSight targets, 2025-26 season.
#
#   ED visits (NSSP)            "wk inc flu prop ed visits"  (shown as % of ED visits)
#   Hospital admissions (NHSN)  "wk inc flu hosp"            (weekly admissions)
#
# The same analysis runs on each target:
#   1. How much first reports change (overall and by state), and three example locations
#   2. How long until a value settles (within 5% of final, or the floor, and stays there)
#   3. Forecast error by size of the latest week's eventual revision
#   4. Each model's sensitivity to revisions vs the FluSight baseline: raw and adjusted
#      for flu activity, with SEs clustered by location x forecast date
#
# Requires R/00-data.R. Outputs: data/revisions_results.rds (list with $ed and $hosp),
#                                archive/figs/rev-*.png

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
    library(cowplot)
})

season_start <- as.Date("2025-11-15")   # horizon -1 week of the first 2025-26 round
season_end   <- as.Date("2026-05-30")   # last target week scored in-season

theme_set(
    theme_half_open(font_size = 11) +
        background_grid(major = "xy") +
        theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
)
fill_lo <- "#7570b3"; fill_hi <- "#ff7f23"
tgt_col <- c(ed = "#2a78d6", hosp = "#eb6834")
dir.create("archive/figs", showWarnings = FALSE)

model_labels <- c(
    "FluSight-baseline" = "Baseline", "FluSight-ensemble" = "Ensemble",
    "CMU-TimeSeries" = "CMU-TimeSeries", "CU-ensemble" = "CU-ensemble",
    "LosAlamos-DoSiDo" = "LANL-DoSiDo", "LosAlamos-ThinMint" = "LANL-ThinMint",
    "MOBS-EpyStrain_Flu" = "MOBS-EpyStrain", "NAU-vulPES" = "NAU-vulPES",
    "NEU_ISI-FluBcast" = "NEU-FluBcast", "UGA_flucast-Copycat" = "UGA-Copycat",
    "UGA_flucast-INFLAenza" = "UGA-INFLAenza",
    "CFA_Pyrenew-Pyrenew_E_Flu" = "CFA-Pyrenew_E", "CFA_Pyrenew-Pyrenew_HE_Flu" = "CFA-Pyrenew_HE"
)
# the 11 models in the hub's season ED evaluation with near-complete horizons 0-3
main_models <- names(model_labels)[1:11]
bias_models <- names(model_labels)          # + CFA models (horizons -1 to 1 only)

loc_info <- read_csv("data/locations.csv", show_col_types = FALSE,
                     col_types = cols(location = "c")) |>
    select(location, abbreviation, location_name, population) |>
    mutate(abbreviation = if_else(location == "US", "US", abbreviation))
# Missouri and Wyoming are excluded from the evaluation (as in Parts 2 and 3). The national
# series (US) is kept; it still includes both states.
excluded_locs <- c("29", "56")

# =====================================================================================
# Inputs, in the units shown in the report (ED: % of visits; NHSN: admissions)
# =====================================================================================
# A change counts as "none or minor" if it is within 5% of the final value or no larger
# than an absolute floor (ED 0.01 pp, NHSN 5 admissions), so that small values are not
# called revised for a change of one reporting step. The 1e-9 absorbs floating-point
# error in ED values (proportions x 100).
min_change <- c(ed = 0.01, hosp = 5)
add_revision_cols <- function(d, floor) {
    d |> mutate(
        diff = final_value - reported_value,             # > 0: revised up (backfill)
        rel_diff = diff / final_value,
        minor = abs(diff) <= pmax(0.05 * final_value, floor) + 1e-9,
        update_type = case_when(
            minor ~ "none or minor",
            diff > 0 ~ "backfill",
            diff < 0 ~ "backdrain"
        ) |> factor(c("backfill", "none or minor", "backdrain"))
    )
}

# ---- ED: vintages and first reports built in R/00-data.R ----
ed_rev <- read_csv("data/ed_revisions.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% excluded_locs) |>
    transmute(location, target_end_date, as_of, report_week,
              reported_value = 100 * reported_value, final_value = 100 * final_value) |>
    left_join(loc_info, by = "location") |>
    add_revision_cols(floor = min_change[["ed"]])

ed_wis <- read_csv("data/ed_wis.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% excluded_locs) |>
    transmute(model, reference_date, location, horizon, wis = 100 * wis)
ed_q <- read_csv("data/ed_forecasts_quantiles.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% excluded_locs) |>
    transmute(model, reference_date, target_end_date, location, horizon,
              q0.5 = 100 * q0.5, observed = 100 * observed)

# ---- NHSN: vintages released each Wednesday (data through the previous Saturday) ----
h_vint <- read_csv("data/hosp_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% excluded_locs)
h_final <- h_vint |> filter(as_of == max(as_of)) |> select(location, target_end_date, final_value = value)
hosp_rev <- h_vint |>
    filter(between(target_end_date, season_start, season_end)) |>
    mutate(report_week = as.integer((data_through - target_end_date) / 7) + 1) |>
    filter(report_week >= 1) |>
    select(location, target_end_date, as_of, report_week, reported_value = value) |>
    inner_join(h_final, by = c("location", "target_end_date")) |>
    left_join(loc_info, by = "location") |>
    add_revision_cols(floor = min_change[["hosp"]])

# NHSN forecasts of the same models, scored against the same final data
h_fc <- read_parquet("data/fc_both.parquet") |>
    filter(target == "hosp", model %in% bias_models) |>
    select(-target) |>
    inner_join(h_final |> rename(observed = final_value), by = c("location", "target_end_date"))
hosp_wis <- h_fc |>
    as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date", "location", "horizon")) |>
    score(metrics = list(wis = wis)) |>
    as_tibble() |>
    select(model, reference_date, location, horizon, wis)
hosp_q <- h_fc |> filter(quantile_level == 0.5) |>
    transmute(model, reference_date, target_end_date, location, horizon, q0.5 = predicted, observed)
rm(h_fc)

targets <- list(
    ed = list(key = "ed", name = "ED visits (NSSP)", rev = ed_rev, wis = ed_wis, q = ed_q,
              unit = "% of ED visits", res = 0.01, res_lab = "0.01 percentage points",
              n_locs = n_distinct(ed_rev$location[ed_rev$location != "US"]), examples = c(US = "United States", VT = "Vermont", AL = "Alabama")),
    hosp = list(key = "hosp", name = "Hospital admissions (NHSN)", rev = hosp_rev, wis = hosp_wis, q = hosp_q,
                unit = "admissions", res = 1, res_lab = "1 admission",
                n_locs = n_distinct(hosp_rev$location[hosp_rev$location != "US"]), examples = c(US = "United States", XX = "", YY = ""))
)

# Average slope of `var` for each model minus the baseline's, from a linear model with a
# separate slope per model x location: w'b with clustered (HC1) variance w'Vw. Exact for
# models linear in `var`, and much faster than marginaleffects::avg_slopes() with ~1000
# coefficients (it was checked against avg_slopes() when written).
slopes_vs_baseline <- function(fit, data, var, cluster, ref = "Baseline") {
    keep <- !is.na(coef(fit))
    design <- \(nd) { tt <- delete.response(terms(fit))
        model.matrix(tt, model.frame(tt, nd, xlev = fit$xlevels), contrasts.arg = fit$contrasts)[, keep, drop = FALSE] }
    d1 <- data; d1[[var]] <- d1[[var]] + 1
    D <- design(d1) - design(data)
    lev <- levels(droplevels(data$mod_name))
    W <- sapply(lev, \(l) colMeans(D[data$mod_name == l, , drop = FALSE]))
    W <- W[, setdiff(lev, ref), drop = FALSE] - W[, ref]
    X <- model.matrix(fit)[, keep, drop = FALSE]
    U <- rowsum(X * residuals(fit), cluster)                          # cluster scores
    XtXi <- vcov(fit, complete = FALSE) / sigma(fit)^2
    adj <- nrow(U) / (nrow(U) - 1) * (nrow(X) - 1) / (nrow(X) - ncol(X))
    se <- sqrt(diag(adj * crossprod(U %*% (XtXi %*% W))))
    est <- drop(crossprod(W, coef(fit)[keep]))
    tibble(term = paste(colnames(W), "-", ref), estimate = est,
           conf.low = est - 1.96 * se, conf.high = est + 1.96 * se)
}

# =====================================================================================
# Analysis for one target
# =====================================================================================
analyze_target <- function(tg) {
    res <- list(name = tg$name, unit = tg$unit, min_change = min_change[[tg$key]])
    rev_all <- tg$rev
    rev1 <- rev_all |> filter(report_week == 1)       # first report: what forecasters saw
    rev1_states <- rev1 |> filter(location != "US")

    # ---- 1. size and direction of revisions --------------------------------------------
    res$update_type_share <- rev1_states |> count(update_type) |> mutate(pct = 100 * n / sum(n))
    res$any_change_pct <- 100 * mean(rev1_states$diff != 0)
    res$abs_diff_summary <- rev1_states |>
        summarize(median_rel = 100 * median(abs(rel_diff), na.rm = TRUE),
                  q90_rel = 100 * quantile(abs(rel_diff), 0.9, na.rm = TRUE),
                  median_signed_rel = 100 * median(rel_diff, na.rm = TRUE))
    res$abs_diff_us <- rev1 |> filter(location == "US") |>
        summarize(median_rel = 100 * median(abs(rel_diff)), max_rel = 100 * max(abs(rel_diff)))
    state_summ <- rev1_states |>
        group_by(location, abbreviation, location_name, population) |>
        summarize(median_rel = 100 * median(rel_diff, na.rm = TRUE),
                  median_abs_rel = 100 * median(abs(rel_diff), na.rm = TRUE),
                  pct_backfill = 100 * mean(update_type == "backfill"),
                  pct_backdrain = 100 * mean(update_type == "backdrain"),
                  pct_minor = 100 * mean(update_type == "none or minor"),
                  .groups = "drop") |>
        arrange(desc(median_abs_rel))
    res$state_summ <- state_summ
    res$cor_pop <- cor.test(log(state_summ$population), state_summ$median_abs_rel,
                            method = "spearman", exact = FALSE)

    # ---- 2. weeks until stable (within 5% of final or the floor, and stays there) -------
    # browser()
    stab <- rev_all |>
        filter(location != "US") |>
        mutate(within = minor) |>   # within 5% of final, or within the floor
        group_by(location, target_end_date) |>
        filter(min(report_week) == 1) |>
        summarize(weeks_to_stable = { bad <- report_week[!within]
                                      if (length(bad) == 0) 1L else as.integer(max(bad) + 1) },
                  .groups = "drop") |>
        mutate(stable_cat = case_when(weeks_to_stable == 1 ~ "1 week", weeks_to_stable == 2 ~ "2 weeks",
                                      weeks_to_stable == 3 ~ "3 weeks", weeks_to_stable <= 5 ~ "4-5 weeks",
                                      TRUE ~ "6+ weeks") |>
                   factor(c("1 week", "2 weeks", "3 weeks", "4-5 weeks", "6+ weeks")))
    res$stab_share <- stab |> count(stable_cat, .drop = FALSE) |> mutate(pct = 100 * n / sum(n))
    res$stab_2wk_pct <- 100 * mean(stab$weeks_to_stable <= 2)
    res$stab <- stab |> select(location, target_end_date, weeks_to_stable)   # for the manuscript figures

    # ---- 3. forecast error by eventual revision of the latest week -----------------------
    # data through Saturday t are released Wednesday t + 4, when forecasts for reference
    # date t + 7 are due, so the latest week a forecaster saw is reference_date - 7
    bias_df <- tg$q |>
        filter(model %in% bias_models, horizon %in% 0:1, location != "US") |>
        mutate(target_end_date_rev = reference_date - 7) |>
        inner_join(rev1 |> select(target_end_date_rev = target_end_date, location, rel_diff_rev = rel_diff,
                                  reported_rev = reported_value, final_rev = final_value),
                   by = c("target_end_date_rev", "location")) |>
        filter(observed > 0, final_rev > 0, reported_rev > 0, q0.5 > 0) |>
        mutate(log_err = log(q0.5 / observed),
               rev_bin = cut(100 * rel_diff_rev, c(-Inf, -5, 5, 15, 30, Inf),
                             c("Revised down more than 5%", "Changed less than 5%", "Revised up 5-15%",
                               "Revised up 15-30%", "Revised up more than 30%")))
    res$bias_by_bin <- bias_df |>
        group_by(rev_bin) |>
        summarize(n = n(), med_err = 100 * (exp(median(log_err)) - 1),
                  pct_below = 100 * mean(q0.5 < observed), .groups = "drop")

    # ---- 4. model sensitivity to revisions --------------------------------------------
    # WIS averaged over horizons 0-3 for each model x location x forecast date, matched to
    # the first-report revision of the latest week. Revision in units of the reporting
    # resolution (ED 0.01 pp, NHSN 1 admission).
    wis_avg <- tg$wis |>
        filter(model %in% main_models, horizon %in% 0:3) |>
        group_by(model, reference_date, location) |>
        filter(n() == 4) |>
        summarize(wis = mean(wis), .groups = "drop")
    n_rounds <- n_distinct(wis_avg$reference_date)
    keep <- wis_avg |> count(model) |> filter(n >= 0.5 * n_rounds * tg$n_locs) |> pull(model)   # >= 50% of round x locations
    keep <- main_models[main_models %in% keep]
    bf_res <- wis_avg |>
        filter(model %in% keep, wis > 0) |>
        mutate(target_end_date = reference_date - 7) |>
        inner_join(rev1 |> select(target_end_date, location, abbreviation, diff, rel_diff, final_value),
                   by = c("target_end_date", "location")) |>
        mutate(mod_name = factor(model_labels[model], model_labels[keep]),
               lwis = log(wis),
               ldiff = log1p(abs(diff) / tg$res),
               llevel = log(final_value + tg$res),
               location = factor(location),
               cluster = paste(location, reference_date))
    stopifnot(all(is.finite(c(bf_res$lwis, bf_res$ldiff, bf_res$llevel))))

    # raw: own intercept and slope for every model x location
    lm_raw <- lm(lwis ~ mod_name:location + ldiff:mod_name:location - 1, data = bf_res)
    res$slopes_raw_vs_base <- slopes_vs_baseline(lm_raw, bf_res, "ldiff", bf_res$cluster)
    # adjusted for flu activity (final level of the revised week)
    lm_level <- lm(lwis ~ mod_name:location + ldiff:mod_name:location + llevel:mod_name:location - 1, data = bf_res)
    res$slopes_level_vs_base <- slopes_vs_baseline(lm_level, bf_res, "ldiff", bf_res$cluster)
    res$cor_within <- bf_res |> distinct(location, reference_date, ldiff, llevel) |>
        group_by(location) |> mutate(across(c(ldiff, llevel), \(x) x - mean(x))) |> ungroup() |>
        summarize(r = cor(ldiff, llevel)) |> pull(r)
    res$rev1 <- rev1
    res$rev_all <- rev_all
    res
}

R <- map(targets, analyze_target)

# NHSN example locations: the national series plus the most-revised large state and a
# typical state
hs <- R$hosp$state_summ
big <- hs |> filter(population >= 5e6) |> slice_max(median_rel, n = 1)
typ <- hs |> filter(population >= 5e6, !location %in% big$location) |>
    slice_min(abs(median_rel - median(hs$median_rel)), n = 1, with_ties = FALSE)
targets$hosp$examples <- c(US = "United States", setNames(big$location_name, big$abbreviation),
                           setNames(typ$location_name, typ$abbreviation))

# =====================================================================================
# Figures
# =====================================================================================
# ---- Example locations: revision at each publication and first report vs final ----
make_ab <- function(d, title, ylab) {
    d <- d |> filter(report_week <= 3) |> mutate(diff_scaled = 100 * pmax(pmin(coalesce(rel_diff, 0), 0.3), -0.3))
    pa <- ggplot(d, aes(target_end_date, as.character(report_week), fill = diff_scaled)) +
        geom_tile(col = "gray70", alpha = 0.9) +
        scale_fill_gradient2(low = fill_lo, mid = "white", high = fill_hi, limits = c(-30, 30),
                             labels = \(x) paste0(x, "%")) +
        scale_x_date(expand = expansion(add = 3)) +
        scale_y_discrete(expand = expansion()) +
        labs(y = "Publication", fill = "Still to be\nrevised\n(% of final)", title = title) +
        background_grid(major = "none") +
        theme(axis.line.x = element_blank(), axis.text.x = element_blank(),
              axis.title.x = element_blank(), axis.ticks.x = element_blank(),
              plot.title = element_text(size = 11, hjust = 0.5))
    pb <- d |> filter(report_week == 1) |>
        ggplot(aes(target_end_date)) +
        geom_linerange(aes(ymin = pmin(reported_value, final_value), ymax = pmax(reported_value, final_value),
                           col = diff_scaled), linewidth = 2, alpha = 0.9, lineend = "round") +
        geom_point(aes(y = reported_value, col = diff_scaled), shape = 21, size = 1.3, fill = "white") +
        geom_point(aes(y = final_value), col = "black", size = 1.1) +
        scale_color_gradient2(low = fill_lo, mid = "gray80", high = fill_hi, limits = c(-30, 30)) +
        scale_x_date(expand = expansion(add = 3), date_breaks = "1 month", date_labels = "%b") +
        labs(x = NULL, y = ylab) +
        theme(legend.position = "none")
    list(a = pa, b = pb)
}
fig_examples <- function(tg, r, file) {
    ylab <- if (tg$key == "ed") "Flu, % of ED visits" else "Flu admissions per week"
    ab <- imap(tg$examples, \(nm, ab) make_ab(filter(r$rev_all, abbreviation == ab), nm, ylab))
    leg <- get_legend(ab[[1]]$a)
    rows <- plot_grid(plotlist = c(map(ab, \(x) x$a + theme(legend.position = "none")), map(ab, \(x) x$b)),
                      nrow = 2, align = "v", axis = "lr", rel_heights = c(0.45, 1),
                      labels = c("A", "", "", "B", "", ""))
    ggsave(file, plot_grid(rows, leg, nrow = 1, rel_widths = c(1, 0.1)),
           width = 11, height = 4.6, bg = "white", dpi = 200)
}

# ---- State x week heatmap of the first-report revision ----
heat_cols <- c("Reported as 0,\nlater filled in" = "#252525",
               "Up 35% or more" = "#7f2704", "Up 20 to 35%" = "#d94801",
               "Up 10 to 20%" = "#fd8d3c", "Up 5 to 10%" = "#fdd0a2",
               "Within 5%" = "#f2f2f2",
               "Down 5 to 15%" = "#bcbddc", "Down 15% or more" = "#6a51a3")
fig_heatmap <- function(r, file) {
    state_order <- r$state_summ |> arrange(median_rel) |> pull(abbreviation)
    p <- r$rev1 |>
        filter(abbreviation %in% c(state_order, "US")) |>
        mutate(abbreviation = factor(abbreviation, c(state_order, "US")),
               rel_pct = 100 * coalesce(rel_diff, 0),
               rev_bin = case_when(minor ~ "Within 5%",
                                   reported_value == 0 & final_value > 0 ~ "Reported as 0,\nlater filled in",
                                   rel_pct >= 35 ~ "Up 35% or more", rel_pct >= 20 ~ "Up 20 to 35%",
                                   rel_pct >= 10 ~ "Up 10 to 20%", rel_pct >= 5 ~ "Up 5 to 10%",
                                   rel_pct > -5 ~ "Within 5%", rel_pct > -15 ~ "Down 5 to 15%",
                                   TRUE ~ "Down 15% or more") |> factor(names(heat_cols))) |>
        ggplot(aes(target_end_date, abbreviation, fill = rev_bin)) +
        geom_tile(col = "white", linewidth = 0.2) +
        scale_fill_manual(values = heat_cols, drop = FALSE) +
        scale_x_date(expand = expansion(), date_breaks = "1 month", date_labels = "%b") +
        labs(x = "Week", y = NULL, fill = "First report\ncompared with final") +
        background_grid(major = "none") +
        theme(axis.text.y = element_text(size = 7), axis.line = element_blank())
    ggsave(file, p, width = 7.5, height = 8.5, bg = "white", dpi = 200)
}

for (k in names(targets)) {
    fig_examples(targets[[k]], R[[k]], sprintf("archive/figs/rev-%s-examples.png", k))
    fig_heatmap(R[[k]], sprintf("archive/figs/rev-%s-heatmap.png", k))
}

# ---- Weeks until stable, both targets ----
stab_d <- imap_dfr(R, \(r, k) r$stab_share |> mutate(target = k))
p_stab <- ggplot(stab_d, aes(stable_cat, pct / 100, fill = target)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = paste0(round(pct), "%")), position = position_dodge(width = 0.8),
              vjust = -0.4, size = 3.2) +
    scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, 0.08))) +
    scale_fill_manual(values = tgt_col, labels = c(ed = "ED visits (NSSP)", hosp = "Hospital admissions (NHSN)"),
                      name = NULL) +
    labs(x = "Weeks after first publication until the value is within 5% of final or the floor (and stays there)",
         y = "Share of state-weeks") +
    theme(legend.position = "top")
ggsave("archive/figs/rev-stabilization.png", p_stab, width = 8, height = 4, bg = "white", dpi = 200)

# ---- Each model's revision sensitivity vs the baseline, both targets ----
cmp <- imap_dfr(R, \(r, k) bind_rows(
    r$slopes_raw_vs_base |> mutate(type = "Raw comparison"),
    r$slopes_level_vs_base |> mutate(type = "Fair comparison (same flu activity)")
) |> mutate(target = k)) |>
    mutate(mod_name = str_remove(term, " - Baseline"),
           type = factor(type, c("Raw comparison", "Fair comparison (same flu activity)")),
           target = factor(c(ed = "ED visits (NSSP)", hosp = "Hospital admissions (NHSN)")[target],
                           c("ED visits (NSSP)", "Hospital admissions (NHSN)")))
mod_ord <- R$ed$slopes_level_vs_base |> mutate(mod_name = str_remove(term, " - Baseline")) |>
    arrange(estimate) |> pull(mod_name)
mod_ord <- c(mod_ord, setdiff(unique(cmp$mod_name), mod_ord))
p_cmp <- cmp |>
    mutate(mod_name = factor(mod_name, mod_ord)) |>
    ggplot(aes(estimate, mod_name, color = type)) +
    geom_vline(xintercept = 0, color = "grey30") +
    geom_pointrange(aes(xmin = conf.low, xmax = conf.high), position = position_dodge(width = 0.55), size = 0.3) +
    facet_wrap(~target, nrow = 1) +
    scale_color_manual(values = c("grey65", "#097aa2")) +
    labs(x = "Difference in slope from the FluSight baseline\n(< 0: hurt less by revisions; > 0: hurt more)",
         y = NULL, color = NULL) +
    theme(legend.position = "top")
ggsave("archive/figs/rev-model-sensitivity.png", p_cmp, width = 10, height = 4.8, bg = "white", dpi = 200)

# drop the large per-row tables before saving
# keep the national series and the first reports (small) for the manuscript figures
R <- map(R, \(r) {
    r$rev_us <- r$rev_all |> filter(location == "US") |>
        select(target_end_date, report_week, reported_value, final_value, rel_diff, minor)
    r$rev1_slim <- r$rev1 |> select(location, target_end_date, reported_value, final_value, rel_diff, minor)
    r$rev_all <- NULL; r$rev1 <- NULL; r })
R$examples <- map(targets, "examples")

# ---- NHSN: are large revisions an off-season, small-count effect? (whole years, Jul-Jun) ----
h_first <- h_vint |> filter(location != "US", target_end_date == data_through) |>
    group_by(location, target_end_date) |> slice_min(as_of, n = 1, with_ties = FALSE) |> ungroup() |>
    select(location, target_end_date, first = value) |>
    inner_join(h_final, by = c("location", "target_end_date")) |>
    filter(between(target_end_date, as.Date("2024-07-01"), as.Date("2026-06-30")), final_value > 0) |>
    mutate(season = if_else(target_end_date < as.Date("2025-07-01"), "2024-25", "2025-26"),
           period = case_when(month(target_end_date) %in% c(11:12, 1:3) ~ "in season",
                              month(target_end_date) %in% 6:9 ~ "off season", TRUE ~ "shoulder"),
           added = final_value - first, up30 = added / final_value > 0.30)
R$hosp_period <- h_first |> group_by(season, period) |>
    summarize(n = n(), pct_up30 = 100 * mean(up30), added_up30 = median(added[up30]),
              final_up30 = median(final_value[up30]), .groups = "drop")
R$hosp_up30_states <- h_first |> filter(season == "2025-26", period == "in season", final_value >= 50) |>
    left_join(loc_info |> select(location, location_name), by = "location") |>
    group_by(location_name) |> summarize(n = n(), pct_up30 = 100 * mean(up30), .groups = "drop") |>
    arrange(-pct_up30)
saveRDS(R, "data/revisions_results.rds")

for (k in c("ed", "hosp")) {
    message("\n== ", R[[k]]$name)
    print(R[[k]]$update_type_share); print(R[[k]]$abs_diff_summary); print(R[[k]]$stab_share)
    print(head(R[[k]]$state_summ, 8)); print(R[[k]]$bias_by_bin)
    print(R[[k]]$slopes_level_vs_base)
}
message("Revisions component done")
