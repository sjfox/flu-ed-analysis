# Part 1: Is a model's forecast skill consistent across the ED-visit (NSSP) and
# hospital-admission (NHSN) targets?
#
# Design
#   * Models that forecast both targets. Primary set = the 8 Table 1 models,
#     scored on the units (reference date x location x horizon) where all 8
#     forecast both targets ("complete case"). Secondary set adds four models
#     with partial ED coverage, each scored on its own dual-target units.
#   * Skill = mean WIS of the model / mean WIS of FluSight-baseline on exactly the
#     same units and target. On a complete-case set this equals the pairwise
#     relative WIS used in Table 1.
#   * Scales: log (primary: log of ED proportion and of admissions per 100k, each
#     with an offset equal to the 5th percentile of that target's in-season values),
#     natural (FluSight convention: proportion and counts), rate (admissions per 100k),
#     log_std (log(count + 1) and log(prop + 0.0001)).
#   * Uncertainty: moving-block bootstrap over reference dates (block = 4 weeks).
#
# Outputs: data/part1_results.rds, figs/p1-*.png

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
    library(cowplot)
})
set.seed(20261116)

B <- 2000
block_len <- 4
baseline <- "FluSight-baseline"
primary <- c("UGA_flucast-INFLAenza", "FluSight-ensemble", "NAU-vulPES", "CMU-TimeSeries",
             "LosAlamos-ThinMint", "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
secondary_extra <- c("CU-ensemble", "MOBS-EpyStrain_Flu", "NEU_ISI-FluBcast",
                     "CFA_Pyrenew-Pyrenew_HE_Flu")
scales <- c("log", "natural", "rate", "log_std")
scale_lab <- c(log = "Log scale (primary)", natural = "Natural scale (FluSight convention)",
               rate = "Natural scale, admissions per 100k", log_std = "Log scale, standard offsets")
tgt_lab <- c(ed = "ED visits (NSSP)", hosp = "Hospital admissions (NHSN)")
tgt_col <- c(ed = "#2a78d6", hosp = "#eb6834")
season <- c(as.Date("2025-10-04"), as.Date("2026-06-13"))

theme_set(theme_half_open(font_size = 11) + background_grid(major = "xy") +
              theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                    legend.position = "top"))
res <- list(B = B, block_len = block_len, primary = primary, secondary_extra = secondary_extra)

# ---- data --------------------------------------------------------------------------
locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c"))
meta <- read_csv("data/model_meta.csv", show_col_types = FALSE)
fc_all <- read_parquet("data/fc_both.parquet")
rounds <- sort(unique(fc_all$reference_date))

# context: how many models (and ensemble-eligible models) forecast each target per round
res$participation <- fc_all |>
    distinct(model, target, reference_date) |>
    left_join(meta |> select(model, designated_model), by = "model") |>
    filter(!str_detect(model, "^FluSight-")) |>
    group_by(target, reference_date) |>
    summarize(n_models = n(), n_designated = sum(designated_model, na.rm = TRUE), .groups = "drop") |>
    group_by(target) |>
    summarize(across(c(n_models, n_designated), list(median = median, min = min, max = max)))

fc <- fc_all |>
    filter(model %in% c(primary, secondary_extra)) |>
    inner_join(truth, by = c("target", "target_end_date", "location"))
rm(fc_all); gc(verbose = FALSE)

# units where each model forecast BOTH targets (and the baseline did too)
unit_keys <- c("reference_date", "location", "horizon")
units <- fc |> distinct(model, target, across(all_of(unit_keys)))
dual <- units |> count(model, across(all_of(unit_keys))) |> filter(n == 2) |> select(-n)
dual <- dual |> semi_join(dual |> filter(model == baseline) |> select(-model), by = unit_keys)
complete_units <- dual |> filter(model %in% primary) |> count(across(all_of(unit_keys))) |>
    filter(n == length(primary)) |> select(-n)
res$n_complete_units <- nrow(complete_units)
res$n_possible_units <- length(rounds) * 49 * 4
res$dual_units <- dual |> count(model, name = "n_dual_units") |>
    mutate(pct_of_possible = 100 * n_dual_units / res$n_possible_units)

fc <- fc |> semi_join(dual, by = c("model", unit_keys))

# ---- transforms ----------------------------------------------------------------------
in_season <- truth |> filter(between(target_end_date, season[1], season[2]), location %in% locs$location) |>
    left_join(locs |> select(location, population), by = "location") |>
    mutate(val = if_else(target == "hosp", observed * 1e5 / population, observed))
offsets <- in_season |> group_by(target) |> summarize(c = quantile(val, 0.05))
res$offsets <- offsets
c_ed <- offsets$c[offsets$target == "ed"]; c_h <- offsets$c[offsets$target == "hosp"]

transform_scale <- function(x, target, pop, scale) {
    rate <- if_else(target == "hosp", x * 1e5 / pop, x)
    switch(scale,
           natural = x,
           rate = rate,
           log = if_else(target == "hosp", log(rate + c_h), log(x + c_ed)),
           log_std = if_else(target == "hosp", log(x + 1), log(x + 1e-4)))
}

fc <- fc |> left_join(locs |> select(location, population), by = "location")

score_scale <- function(sc) {
    fc |>
        mutate(predicted = transform_scale(predicted, target, population, sc),
               observed = transform_scale(observed, target, population, sc)) |>
        select(model, target, reference_date, target_end_date, location, horizon,
               quantile_level, predicted, observed) |>
        as_forecast_quantile(forecast_unit = c("model", "target", "reference_date",
                                               "target_end_date", "location", "horizon")) |>
        score(metrics = list(wis = wis, dispersion = dispersion_quantile,
                             overprediction = overprediction_quantile,
                             underprediction = underprediction_quantile,
                             bias = bias_quantile)) |>
        as_tibble() |>
        mutate(scale = sc)
}
scores <- map_dfr(scales, score_scale)

# pair each model's unit score with the baseline's score on the same unit
paired <- scores |>
    filter(model != baseline) |>
    inner_join(scores |> filter(model == baseline) |>
                   select(target, scale, all_of(unit_keys), wis_base = wis),
               by = c("target", "scale", unit_keys))
# baseline vs itself so it appears in tables with rWIS = 1
paired <- bind_rows(paired, scores |> filter(model == baseline) |> mutate(wis_base = wis))

# ---- block bootstrap machinery -----------------------------------------------------
n_d <- length(rounds)
boot_w <- t(replicate(B, {
    starts <- sample.int(n_d - block_len + 1, ceiling(n_d / block_len), replace = TRUE)
    idx <- head(as.vector(outer(0:(block_len - 1), starts, `+`)), n_d)
    tabulate(idx, n_d)
}))   # B x n_dates weights

# per-date sums -> point estimate and bootstrap draws of ratio of means
ratio_boot <- function(d, num, den, by) {
    d |>
        mutate(di = match(reference_date, rounds)) |>
        group_by(across(all_of(by)), di) |>
        summarize(num = sum({{ num }}), den = sum({{ den }}), .groups = "drop") |>
        group_by(across(all_of(by))) |>
        summarize(
            est = sum(num) / sum(den),
            draws = list({
                N <- D <- numeric(n_d); N[di] <- num; D[di] <- den
                as.vector(boot_w %*% N) / as.vector(boot_w %*% D)
            }),
            .groups = "drop")
}
ci_lo <- \(x) quantile(x, 0.025, na.rm = TRUE)
ci_hi <- \(x) quantile(x, 0.975, na.rm = TRUE)
boot_p <- \(x, null) min(1, 2 * min(mean(x <= null, na.rm = TRUE), mean(x >= null, na.rm = TRUE)))

# relative WIS by model x target x scale on a given set of paired rows, and the
# ED / hosp ratio of relative WIS with bootstrap CI
rel_table <- function(p) {
    r <- ratio_boot(p, wis, wis_base, c("model", "target", "scale"))
    wide <- r |> pivot_wider(names_from = target, values_from = c(est, draws))
    wide |>
        mutate(
            ed_lo = map_dbl(draws_ed, ci_lo), ed_hi = map_dbl(draws_ed, ci_hi),
            hosp_lo = map_dbl(draws_hosp, ci_lo), hosp_hi = map_dbl(draws_hosp, ci_hi),
            ratio = est_ed / est_hosp,
            ratio_draws = map2(draws_ed, draws_hosp, `/`),
            ratio_lo = map_dbl(ratio_draws, ci_lo), ratio_hi = map_dbl(ratio_draws, ci_hi),
            ratio_p = map_dbl(ratio_draws, boot_p, null = 1)
        ) |>
        rename(rwis_ed = est_ed, rwis_hosp = est_hosp)
}

paired_primary <- paired |> filter(model %in% primary) |> semi_join(complete_units, by = unit_keys)
rel_primary <- rel_table(paired_primary)
res$rel_primary <- rel_primary |> select(-starts_with("draws"), -ratio_draws)

paired_secondary <- paired   # each model on its own dual units
rel_secondary <- rel_table(paired_secondary)
res$rel_secondary <- rel_secondary |> select(-starts_with("draws"), -ratio_draws)

# ---- rank agreement (Kendall's tau) --------------------------------------------------
perm_all <- function(n) {   # all permutations of 1:n
    if (n == 1) return(matrix(1, 1, 1))
    p <- perm_all(n - 1)
    do.call(rbind, lapply(seq_len(n), \(i) cbind(i, p + (p >= i))))
}
kendall <- function(x, y) {   # fast tau-a for small n without ties
    i <- combn(length(x), 2)
    s <- sign(x[i[1, ]] - x[i[2, ]]) * sign(y[i[1, ]] - y[i[2, ]])
    mean(s)
}
tau_test <- function(x, y) {
    tau <- kendall(x, y)
    # exact permutation null up to 8 models, Monte Carlo (20,000 draws) beyond
    P <- if (length(x) <= 8) perm_all(length(x)) else
        t(replicate(20000, sample.int(length(x))))
    null <- apply(P, 1, \(o) kendall(x, y[o]))
    c(tau = tau, p = mean(abs(null) >= abs(tau) - 1e-12))
}
tau_rows <- function(rt, models, label) {
    map_dfr(scales, \(sc) {
        d <- rt |> filter(scale == sc, model %in% models)
        tt <- tau_test(d$rwis_ed, d$rwis_hosp)
        # bootstrap CI for tau (same block draws)
        de <- do.call(rbind, d$draws_ed); dh <- do.call(rbind, d$draws_hosp)
        tb <- map_dbl(seq_len(B), \(b) kendall(de[, b], dh[, b]))
        tibble(set = label, scale = sc, n_models = nrow(d), tau = tt[["tau"]], p_perm = tt[["p"]],
               tau_lo = ci_lo(tb), tau_hi = ci_hi(tb))
    })
}
team_primary <- setdiff(primary, c(baseline, "FluSight-ensemble"))
res$tau <- bind_rows(
    tau_rows(rel_primary, setdiff(primary, baseline), "Primary 7 (incl. ensemble)"),
    tau_rows(rel_primary, team_primary, "Primary 6 team models"),
    tau_rows(rel_secondary, setdiff(c(primary, secondary_extra), baseline), "Secondary 11 (own units)")
)

# ---- per-unit geometric-mean relative WIS (scale-free sensitivity) -----------------
eps_rel <- 1e-3
res$geo_primary <- paired_primary |>
    filter(model != baseline, scale == "natural") |>
    group_by(model, target) |>
    mutate(floor = eps_rel * mean(wis_base)) |>
    summarize(geo_rwis = exp(mean(log((wis + floor) / (wis_base + floor)))), .groups = "drop") |>
    pivot_wider(names_from = target, values_from = geo_rwis, names_prefix = "geo_") |>
    mutate(ratio = geo_ed / geo_hosp)

# ---- calibration: interval coverage --------------------------------------------------
ivals <- tibble(range = c(10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 98)) |>
    mutate(lo = round((1 - range / 100) / 2, 4), hi = round(1 - (1 - range / 100) / 2, 4))
fc_primary <- fc |> filter(model %in% primary) |> semi_join(complete_units, by = unit_keys)
cov_units <- ivals |>
    inner_join(fc_primary |> select(model, target, all_of(unit_keys), quantile_level, lower = predicted, observed),
               by = c(lo = "quantile_level")) |>
    inner_join(fc_primary |> select(model, target, all_of(unit_keys), quantile_level, upper = predicted),
               by = c("model", "target", unit_keys, hi = "quantile_level")) |>
    mutate(covered = as.numeric(observed >= lower & observed <= upper),
           below = as.numeric(observed < lower), above = as.numeric(observed > upper))
res$coverage_curve <- cov_units |> group_by(model, target, range) |>
    summarize(coverage = 100 * mean(covered), below = 100 * mean(below), above = 100 * mean(above),
              .groups = "drop")

cov_diff <- function(r) {
    d <- cov_units |> filter(range == r) |> mutate(di = match(reference_date, rounds))
    d |>
        group_by(model, target, di) |> summarize(k = sum(covered), n = n(), .groups = "drop") |>
        group_by(model, target) |>
        summarize(est = sum(k) / sum(n),
                  draws = list({ K <- N <- numeric(n_d); K[di] <- k; N[di] <- n
                  as.vector(boot_w %*% K) / as.vector(boot_w %*% N) }), .groups = "drop") |>
        pivot_wider(names_from = target, values_from = c(est, draws)) |>
        mutate(range = r, cov_ed = 100 * est_ed, cov_hosp = 100 * est_hosp,
               diff = cov_ed - cov_hosp,
               d_draws = map2(draws_ed, draws_hosp, \(a, b) 100 * (a - b)),
               diff_lo = map_dbl(d_draws, ci_lo), diff_hi = map_dbl(d_draws, ci_hi)) |>
        select(model, range, cov_ed, cov_hosp, diff, diff_lo, diff_hi)
}
res$coverage_diff <- bind_rows(cov_diff(50), cov_diff(95))

# ---- bias and WIS components (log scale) ----------------------------------------------
res$components <- scores |>
    filter(scale == "log", model %in% primary) |>
    semi_join(complete_units, by = unit_keys) |>
    group_by(model, target) |>
    summarize(wis = mean(wis), dispersion = mean(dispersion), overprediction = mean(overprediction),
              underprediction = mean(underprediction), bias = mean(bias), .groups = "drop")

# ---- by horizon and by epidemic phase -------------------------------------------------
peaks <- in_season |>
    group_by(target, location) |>
    slice_max(observed, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(target, location, peak_week = target_end_date)
res$peak_lag <- peaks |>
    pivot_wider(names_from = target, values_from = peak_week) |>
    mutate(lag_wk = as.integer(hosp - ed) / 7) |>
    count(lag_wk)

phase_of <- function(d) {
    d |> left_join(peaks, by = c("target", "location")) |>
        mutate(phase = case_when(target_end_date < peak_week - 7 ~ "Growth",
                                 target_end_date > peak_week + 7 ~ "Decline",
                                 TRUE ~ "Peak (within 1 wk)"),
               phase = factor(phase, c("Growth", "Peak (within 1 wk)", "Decline")))
}
paired_primary <- phase_of(paired_primary)

strat_table <- function(by_var) {
    ratio_boot(paired_primary |> filter(scale == "log"), wis, wis_base,
               c("model", "target", by_var)) |>
        mutate(lo = map_dbl(draws, ci_lo), hi = map_dbl(draws, ci_hi)) |>
        select(-draws)
}
res$by_horizon <- strat_table("horizon")
res$by_phase <- strat_table("phase")
res$phase_n <- paired_primary |> filter(scale == "log", model == baseline) |> count(target, phase)

# phase-standardized comparison: weight each phase equally within a target, so that
# differences in how much of the season each target spent near its peak can't drive
# the ED vs hosp difference
res$phase_std <- res$by_phase |>
    group_by(model, target) |>
    summarize(rwis_phase_std = exp(mean(log(est))), .groups = "drop") |>
    pivot_wider(names_from = target, values_from = rwis_phase_std, names_prefix = "std_") |>
    mutate(ratio = std_ed / std_hosp)

# ---- location-level agreement --------------------------------------------------------
loc_rel <- paired_primary |>
    filter(scale == "log", model %in% team_primary) |>
    group_by(model, target, location) |>
    summarize(rwis = mean(wis) / mean(wis_base), .groups = "drop") |>
    pivot_wider(names_from = target, values_from = rwis)
res$loc_cor <- loc_rel |> group_by(model) |>
    summarize(spearman = cor(log(ed), log(hosp), method = "spearman"), .groups = "drop")
res$loc_avg <- loc_rel |> group_by(location) |>
    summarize(ed = exp(mean(log(ed))), hosp = exp(mean(log(hosp))), .groups = "drop") |>
    left_join(locs |> select(location, abbreviation), by = "location")
res$loc_avg_cor <- with(res$loc_avg, cor.test(log(ed), log(hosp), method = "spearman", exact = FALSE))

# ---- how hard is each target for the baseline? ----------------------------------------
vol <- in_season |>
    arrange(target, location, target_end_date) |>
    group_by(target, location) |>
    mutate(lv = if_else(target == "hosp", log(val + c_h), log(val + c_ed)), dl = lv - lag(lv)) |>
    filter(!is.na(dl)) |>
    summarize(mean_abs_dlog = mean(abs(dl)), sd_dlog = sd(dl),
              ac1_dlog = cor(dl[-1], dl[-n()]), .groups = "drop")
res$volatility <- vol |> group_by(target) |>
    summarize(across(c(mean_abs_dlog, sd_dlog, ac1_dlog), median), .groups = "drop")
res$baseline_log_wis <- scores |> filter(scale == "log", model == baseline) |>
    semi_join(complete_units, by = unit_keys) |>
    group_by(target) |> summarize(mean_wis = mean(wis), .groups = "drop")

# ---- figures ---------------------------------------------------------------------------
short <- \(m) m |> str_replace("UGA_flucast-", "UGA-") |> str_replace("LosAlamos-", "LANL-") |>
    str_replace("FluSight-", "FS-") |> str_replace("CFA_Pyrenew-Pyrenew_HE_Flu", "CFA-Pyrenew_HE") |>
    str_replace("MOBS-EpyStrain_Flu", "MOBS-EpyStrain") |> str_replace("NEU_ISI-FluBcast", "NEU-FluBcast")

# Fig 1: context - national series indexed to peak
us <- truth |> filter(location == "US", between(target_end_date, season[1], season[2])) |>
    group_by(target) |> mutate(idx = observed / max(observed)) |> ungroup()
g1 <- ggplot(us, aes(target_end_date, idx, colour = target)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.2) +
    scale_colour_manual(values = tgt_col, labels = tgt_lab, name = NULL) +
    labs(x = NULL, y = "Value / season peak (national)")
peak_lag_plot <- res$peak_lag |>
    ggplot(aes(factor(lag_wk), n)) + geom_col(fill = "#52514e", width = 0.7) +
    labs(x = "Admissions peak minus ED peak (weeks)", y = "Jurisdictions")
ggsave("figs/p1-context.png", plot_grid(g1, peak_lag_plot, rel_widths = c(1.6, 1), labels = c("A", "B")),
       width = 10, height = 3.8, dpi = 200, bg = "white")

# Fig 2: ED vs hosp relative WIS (log and natural), primary complete-case set
f2d <- rel_primary |> filter(scale %in% c("log", "natural")) |>
    mutate(scale = factor(scale_lab[scale], scale_lab[c("log", "natural")]), lab = short(model))
lims <- range(c(f2d$ed_lo, f2d$ed_hi, f2d$hosp_lo, f2d$hosp_hi), na.rm = TRUE)
g2 <- ggplot(f2d, aes(rwis_hosp, rwis_ed)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_hline(yintercept = 1, colour = "grey75") + geom_vline(xintercept = 1, colour = "grey75") +
    geom_errorbar(aes(ymin = ed_lo, ymax = ed_hi), width = 0, colour = "grey55") +
    geom_errorbarh(aes(xmin = hosp_lo, xmax = hosp_hi), height = 0, colour = "grey55") +
    geom_point(size = 2.5, colour = "#0b0b0b") +
    ggrepel::geom_text_repel(aes(label = lab), size = 3, min.segment.length = 0, seed = 1) +
    facet_wrap(~scale) +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(x = "Relative WIS, hospital admissions", y = "Relative WIS, ED visits")
ggsave("figs/p1-rwis-scatter.png", g2, width = 10, height = 5.2, dpi = 200, bg = "white")

# Fig 3: ratio ED/hosp across scales and model sets
f3d <- bind_rows(
    rel_primary |> mutate(set = "Primary (complete case)"),
    rel_secondary |> filter(model %in% secondary_extra) |> mutate(set = "Secondary (own units)")
) |>
    filter(model != baseline, scale %in% c("log", "natural", "rate")) |>
    mutate(scale = factor(scale_lab[scale], scale_lab[c("log", "natural", "rate")]),
           lab = fct_reorder(short(model), ratio * (scale == scale_lab["log"]), .fun = max))
g3 <- ggplot(f3d, aes(ratio, lab, colour = scale)) +
    geom_vline(xintercept = 1, colour = "grey50", linetype = 2) +
    geom_pointrange(aes(xmin = ratio_lo, xmax = ratio_hi), position = position_dodge(width = 0.6),
                    size = 0.3, linewidth = 0.6) +
    scale_colour_manual(values = c("#2a78d6", "#eb6834", "#1baf7a"), name = NULL) +
    scale_x_log10() +
    facet_grid(set ~ ., scales = "free_y", space = "free_y") +
    labs(x = "Relative WIS (ED) / relative WIS (admissions); below 1 = relatively better on ED", y = NULL) +
    guides(colour = guide_legend(nrow = 1))
ggsave("figs/p1-ratio-forest.png", g3, width = 9, height = 6, dpi = 200, bg = "white")

# Fig 4: calibration curves
f4d <- res$coverage_curve |> mutate(lab = short(model))
g4 <- ggplot(f4d, aes(range, coverage, colour = target)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.4) +
    facet_wrap(~lab, nrow = 2) +
    scale_colour_manual(values = tgt_col, labels = tgt_lab, name = NULL) +
    labs(x = "Nominal interval coverage (%)", y = "Empirical coverage (%)")
ggsave("figs/p1-calibration.png", g4, width = 10, height = 5.5, dpi = 200, bg = "white")

# Fig 5: phase and horizon
f5 <- function(d, xvar, xlab) {
    d |> mutate(lab = short(model)) |> filter(model != baseline) |>
        ggplot(aes(.data[[xvar]], est, colour = target, group = target)) +
        geom_hline(yintercept = 1, colour = "grey60", linetype = 2) +
        geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.45),
                        size = 0.25, linewidth = 0.5) +
        geom_line(position = position_dodge(width = 0.45), linewidth = 0.4) +
        facet_wrap(~lab, nrow = 2) + scale_y_log10() +
        scale_colour_manual(values = tgt_col, labels = tgt_lab, name = NULL) +
        labs(x = xlab, y = "Relative WIS (log scale scoring)")
}
ggsave("figs/p1-phase.png", f5(res$by_phase, "phase", NULL) +
           theme(axis.text.x = element_text(angle = 30, hjust = 1)),
       width = 10, height = 5.5, dpi = 200, bg = "white")
ggsave("figs/p1-horizon.png", f5(res$by_horizon |> mutate(horizon = factor(horizon)), "horizon",
                                 "Horizon (weeks)"),
       width = 10, height = 5.5, dpi = 200, bg = "white")

# Fig 6: location agreement (average over 6 team models)
g6 <- ggplot(res$loc_avg, aes(hosp, ed)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_hline(yintercept = 1, colour = "grey75") + geom_vline(xintercept = 1, colour = "grey75") +
    geom_text(aes(label = abbreviation), size = 3, colour = "#0b0b0b") +
    scale_x_log10() + scale_y_log10() + coord_equal() +
    labs(x = "Relative WIS, admissions (geometric mean of 6 team models)",
         y = "Relative WIS, ED visits")
ggsave("figs/p1-locations.png", g6, width = 6, height = 6, dpi = 200, bg = "white")

saveRDS(res, "data/part1_results.rds")
message("Part 1 done")
print(res$rel_primary |> filter(scale == "log") |>
          select(model, rwis_ed, rwis_hosp, ratio, ratio_lo, ratio_hi, ratio_p), width = Inf)
print(res$tau)
