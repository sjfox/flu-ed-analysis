# Part 2: ED visits (NSSP) vs hospital admissions (NHSN).
#
#   1. Lead-lag and peak timing of the two observed series, by jurisdiction
#   2. Skill on each target for the 8 models in the FluSight ED evaluation's Table 1 that
#      also forecast admissions, scored on the units (forecast date x location x horizon)
#      where all 8 forecast both targets. Relative WIS = model's mean WIS / baseline's.
#      Log scale (primary): log(ED proportion + c) and log(admissions per 100k + c), with
#      c = 5th percentile of the target's in-season values. Natural scale: FluSight convention.
#      95% CIs: moving-block bootstrap over forecast dates (4-week blocks); used in the
#      report text, not shown in the figure.
#
# Requires R/00-data.R. Outputs: data/cross_target_results.rds, archive/figs/xt-*.png

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
    library(cowplot)
})
dir.create("archive/figs", showWarnings = FALSE)
set.seed(20261116)

baseline <- "FluSight-baseline"
primary <- c("UGA_flucast-INFLAenza", "FluSight-ensemble", "NAU-vulPES", "CMU-TimeSeries",
             "LosAlamos-ThinMint", "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
unit_keys <- c("reference_date", "location", "horizon")
tgt_lab <- c(ed = "ED visits (NSSP)", hosp = "Hospital admissions (NHSN)")
tgt_col <- c(ed = "#2a78d6", hosp = "#eb6834")
res <- list()

theme_set(theme_half_open(font_size = 11) + background_grid(major = "xy") +
              theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                    legend.position = "top"))

# ---- data ------------------------------------------------------------------------------
locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c"))
fc <- read_parquet("data/fc_both.parquet") |>
    filter(model %in% primary) |>
    inner_join(truth, by = c("target", "target_end_date", "location")) |>
    left_join(locs |> select(location, population), by = "location")
rounds <- sort(unique(fc$reference_date)); n_d <- length(rounds)

# units where all 8 models forecast both targets
complete_units <- fc |> distinct(model, target, across(all_of(unit_keys))) |>
    count(across(all_of(unit_keys))) |> filter(n == 2 * length(primary)) |> select(-n)
fc <- fc |> semi_join(complete_units, by = unit_keys)
res$n_complete_units <- nrow(complete_units)

# log-scale offsets, and the in-season observed series on the log scale
in_season <- truth |>
    filter(between(target_end_date, as.Date("2025-10-04"), as.Date("2026-06-13")), location %in% locs$location) |>
    left_join(locs |> select(location, population), by = "location") |>
    mutate(val = if_else(target == "hosp", observed * 1e5 / population, observed))
offsets <- in_season |> group_by(target) |> summarize(c = quantile(val, 0.05)) |> deframe()
res$log_offsets <- offsets   # reused by Part 3 for the log-scale leaderboard
to_log <- \(x, target, pop) if_else(target == "hosp", log(x * 1e5 / pop + offsets[["hosp"]]), log(x + offsets[["ed"]]))
in_season <- in_season |> mutate(lv = if_else(target == "hosp", log(val + offsets[["hosp"]]), log(val + offsets[["ed"]])))

# =====================================================================================
# 1. Lead-lag and peak timing
# =====================================================================================
# correlation of log ED in week t with log admissions in week t + k, per jurisdiction;
# k > 0: ED moves first. Also on week-to-week changes, which removes the shared seasonal shape.
lags <- -4:4
lead_lag <- \(col) in_season |>
    select(target, location, target_end_date, lv = all_of(col)) |>
    pivot_wider(names_from = target, values_from = lv) |>
    arrange(location, target_end_date) |>
    group_by(location) |>
    mutate(d_ed = ed - lag(ed), d_hosp = hosp - lag(hosp)) |>
    reframe(map_dfr(lags, \(k) {
        sh <- \(x) if (k >= 0) lead(x, k) else lag(x, -k)   # admissions k weeks later
        tibble(lag = k, level = cor(ed, sh(hosp), use = "complete.obs"),
               change = cor(d_ed, sh(d_hosp), use = "complete.obs"))
    })) |>
    pivot_longer(c(level, change), names_to = "series", values_to = "r")
res$lead_lag <- lead_lag("lv")        # log scale (main analysis)
res$lead_lag_raw <- lead_lag("val")   # raw scale (sensitivity: weights the peak weeks)
res$lead_lag_best <- res$lead_lag |> group_by(series, location) |>
    slice_max(r, n = 1, with_ties = FALSE) |> ungroup() |> select(series, location, best_lag = lag)
res$lead_lag_median <- res$lead_lag |> group_by(series, lag) |> summarize(median_r = median(r), .groups = "drop")

# peak week of each series: the week with the highest raw value
res$peak_timing <- in_season |>
    arrange(target, location, target_end_date) |>
    group_by(target, location) |>
    slice_max(val, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(target, location, peak_week = target_end_date) |>
    pivot_wider(names_from = target, values_from = peak_week, names_prefix = "peak_") |>
    mutate(peak_diff = as.integer(peak_hosp - peak_ed) / 7)

# =====================================================================================
# 2. Skill on each target
# =====================================================================================
fu <- c("model", "target", "target_end_date", unit_keys)
scores <- map_dfr(c("log", "natural"), \(sc) {
    f <- if (sc == "log") fc |> mutate(predicted = to_log(predicted, target, population),
                                       observed = to_log(observed, target, population)) else fc
    f |> select(all_of(fu), quantile_level, predicted, observed) |>
        as_forecast_quantile(forecast_unit = fu) |>
        score(metrics = list(wis = wis)) |>
        as_tibble() |> mutate(scale = sc)
})
paired <- scores |> inner_join(scores |> filter(model == baseline) |> select(target, scale, all_of(unit_keys), wis_base = wis),
                               by = c("target", "scale", unit_keys))

# relative WIS by model x target x scale, and ED / admissions ratio, with bootstrap CIs
boot_w <- t(replicate(2000, {
    starts <- sample.int(n_d - 3, ceiling(n_d / 4), replace = TRUE)
    tabulate(head(as.vector(outer(0:3, starts, `+`)), n_d), n_d)
}))
ci <- \(x, p) quantile(x, p, na.rm = TRUE)
res$rel_primary <- paired |>
    mutate(di = match(reference_date, rounds)) |>
    group_by(model, target, scale, di) |>
    summarize(num = sum(wis), den = sum(wis_base), .groups = "drop") |>
    group_by(model, target, scale) |>
    summarize(est = sum(num) / sum(den),
              draws = list({ N <- D <- numeric(n_d); N[di] <- num; D[di] <- den
              as.vector(boot_w %*% N) / as.vector(boot_w %*% D) }), .groups = "drop") |>
    pivot_wider(names_from = target, values_from = c(est, draws)) |>
    mutate(ratio_draws = map2(draws_ed, draws_hosp, `/`),
           ed_lo = map_dbl(draws_ed, ci, 0.025), ed_hi = map_dbl(draws_ed, ci, 0.975),
           hosp_lo = map_dbl(draws_hosp, ci, 0.025), hosp_hi = map_dbl(draws_hosp, ci, 0.975),
           ratio = est_ed / est_hosp,
           ratio_lo = map_dbl(ratio_draws, ci, 0.025), ratio_hi = map_dbl(ratio_draws, ci, 0.975)) |>
    select(model, scale, rwis_ed = est_ed, rwis_hosp = est_hosp, ed_lo, ed_hi, hosp_lo, hosp_hi,
           ratio, ratio_lo, ratio_hi)

# rank agreement across the 7 non-baseline models (log scale)
rk <- res$rel_primary |> filter(scale == "log", model != baseline)
res$tau <- cor(rk$rwis_ed, rk$rwis_hosp, method = "kendall")

# interval coverage
ivals <- tibble(range = c(10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 98)) |>
    mutate(lo = round((1 - range / 100) / 2, 4), hi = round(1 - (1 - range / 100) / 2, 4))
res$coverage <- ivals |>
    inner_join(fc |> select(model, target, all_of(unit_keys), quantile_level, lower = predicted, observed),
               by = c(lo = "quantile_level")) |>
    inner_join(fc |> select(model, target, all_of(unit_keys), quantile_level, upper = predicted),
               by = c("model", "target", unit_keys, hi = "quantile_level")) |>
    group_by(model, target, range) |>
    summarize(coverage = 100 * mean(observed >= lower & observed <= upper), .groups = "drop")

# per-jurisdiction relative WIS, both scales; loc_rel (log scale) is used in the report text
res$loc_rel_all <- paired |>
    filter(model != baseline) |>
    group_by(model, scale, target, location) |>
    summarize(rwis = mean(wis) / mean(wis_base), .groups = "drop") |>
    pivot_wider(names_from = target, values_from = rwis)
res$loc_rel <- res$loc_rel_all |> filter(scale == "log") |> select(-scale)

saveRDS(res, "data/cross_target_results.rds")
print(res$rel_primary |> filter(scale == "log"), width = Inf)

# =====================================================================================
# Figures
# =====================================================================================
short <- \(m) m |> str_replace("UGA_flucast-", "UGA-") |> str_replace("LosAlamos-", "LANL-") |>
    str_replace("FluSight-", "FS-")

# ---- Lead-lag and peak timing ----
med <- res$lead_lag_median |> filter(series == "level")
gl_a <- res$lead_lag |> filter(series == "level") |>
    ggplot(aes(lag, r)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_line(aes(group = location), colour = "grey75", linewidth = 0.3) +
    geom_line(data = med, aes(y = median_r), colour = "#0b0b0b", linewidth = 1.1) +
    geom_point(data = med, aes(y = median_r), size = 2) +
    scale_x_continuous(breaks = lags) +
    labs(x = "Weeks by which ED leads admissions", y = "Correlation (ED vs admissions)")
gl_b <- bind_rows(
    res$lead_lag_best |> filter(series == "level") |> transmute(weeks = best_lag, measure = "Best-correlated lag"),
    res$peak_timing |> transmute(weeks = peak_diff, measure = "Peak timing (admissions peak - ED peak)")
) |>
    count(measure, weeks) |>
    ggplot(aes(factor(weeks), n, fill = measure)) +
    geom_col(position = position_dodge(preserve = "single"), width = 0.75) +
    scale_fill_manual(values = c("#52514e", "#2a78d6"), name = NULL) +
    guides(fill = guide_legend(ncol = 1)) +
    labs(x = "Weeks by which ED leads admissions", y = "Jurisdictions")
gl_c <- res$peak_timing |> count(peak_ed, peak_hosp) |>
    ggplot(aes(peak_ed, peak_hosp)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_point(aes(size = n), colour = "#2a78d6", alpha = 0.8) +
    scale_size_area(max_size = 7, name = "Jurisdictions", breaks = c(1, 3, 6)) +
    scale_x_date(date_labels = "%b %d") + scale_y_date(date_labels = "%b %d") +
    labs(x = "ED peak week", y = "Admissions peak week")
ggsave("archive/figs/xt-leadlag.png", plot_grid(gl_a, gl_b, gl_c, nrow = 1, labels = c("A", "B", "C"),
                                        rel_widths = c(1, 1.05, 1)),
       width = 13, height = 4.6, dpi = 200, bg = "white")

# ---- Relative WIS, ED vs admissions (log and natural scale) ----
# Small points: each model in each jurisdiction. Large points: the model's overall relative
# WIS (summed over all jurisdictions, as in rel_primary). The baseline is 1 by definition,
# so it appears only as the overall reference point (gray).
scale_lab <- c(log = "Log scale (primary)", natural = "Natural scale (FluSight convention)")
mod_order <- c(setdiff(primary, baseline), baseline)
mod_col <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "grey60"),
                    short(mod_order))
f2d <- res$rel_primary |> mutate(scale = factor(scale_lab[scale], scale_lab),
                                 lab = factor(short(model), short(mod_order)))
f2j <- res$loc_rel_all |> mutate(scale = factor(scale_lab[scale], scale_lab),
                                 lab = factor(short(model), short(mod_order)))
lims <- range(c(f2j$ed, f2j$hosp, f2d$rwis_ed, f2d$rwis_hosp))
g <- ggplot(mapping = aes(rwis_hosp, rwis_ed)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_hline(yintercept = 1, colour = "grey75") + geom_vline(xintercept = 1, colour = "grey75") +
    geom_point(data = f2j, aes(hosp, ed, colour = lab), size = 2.1, alpha = 0.6, stroke = 0) +
    geom_point(data = f2d, aes(fill = lab), shape = 21, size = 4.2, colour = "#0b0b0b", stroke = 0.7) +
    facet_wrap(~scale) +
    scale_colour_manual(values = mod_col, aesthetics = c("colour", "fill"), name = NULL, drop = FALSE) +
    guides(colour = "none", fill = guide_legend(nrow = 1, override.aes = list(size = 3.5))) +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(x = "Relative WIS, hospital admissions", y = "Relative WIS, ED visits") +
    theme(legend.position = "bottom")
ggsave("archive/figs/xt-rwis-scatter.png", g, width = 11, height = 6.2, dpi = 200, bg = "white")

# ---- Calibration curves ----
g <- ggplot(res$coverage |> mutate(lab = short(model)), aes(range, coverage, colour = target)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.4) +
    facet_wrap(~lab, nrow = 2) +
    scale_colour_manual(values = tgt_col, labels = tgt_lab, name = NULL) +
    labs(x = "Nominal interval coverage (%)", y = "Empirical coverage (%)")
ggsave("archive/figs/xt-calibration.png", g, width = 10, height = 5.5, dpi = 200, bg = "white")

# ---- Per-jurisdiction relative WIS, one panel per model ----
lj <- res$loc_rel |> mutate(lab = short(model))
lj_cor <- lj |> group_by(lab) |>
    summarize(txt = sprintf("rho = %.2f", cor(ed, hosp, method = "spearman")), .groups = "drop")
lim_j <- range(c(lj$ed, lj$hosp))
g <- ggplot(lj, aes(hosp, ed)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_hline(yintercept = 1, colour = "grey75") + geom_vline(xintercept = 1, colour = "grey75") +
    geom_point(size = 1.4, alpha = 0.75, colour = "#0b0b0b") +
    geom_text(data = lj_cor, aes(x = lim_j[1], y = lim_j[2], label = txt), hjust = 0, vjust = 1,
              size = 3, colour = "grey30") +
    facet_wrap(~lab, nrow = 2) +
    scale_x_log10(limits = lim_j) + scale_y_log10(limits = lim_j) + coord_equal() +
    labs(x = "Relative WIS, hospital admissions", y = "Relative WIS, ED visits")
ggsave("archive/figs/xt-rwis-jurisdictions.png", g, width = 11, height = 6.2, dpi = 200, bg = "white")
message("Cross-target done")
