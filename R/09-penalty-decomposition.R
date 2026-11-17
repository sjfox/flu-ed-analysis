# Why are converted NHSN -> ED forecasts ~15% worse than the same models' native ED forecasts?
#
# Decomposes the Part 2 conversion penalty (8 Table 1 models, complete-case units,
# pre-specified mapping: k = 3, elastic, + mapping uncertainty) into candidate sources:
#
#   A. Point error. For each converted median,
#        e_conv = log(conv median) - log(ED obs)
#               = b * [log(H_hat + 1) - log(H_obs + 1)]      (admission forecast error, scaled)
#               + [log(conv(H_obs)) - log(ED obs)]            (mapping error: oracle residual)
#      compared with the native median error e_nat. By horizon and epidemic phase.
#   B. Location vs spread. Hybrid forecasts on the log scale:
#        converted median + native spread, and native median + converted spread.
#   C. Timing. ED leads admissions by about a week, so map ED at week T from the
#      admissions forecast for T + 1 (horizons 0-2), and the oracle equivalent.
#   D. Model-specific ED skill. Per-model penalty vs the Part 1 ED/admissions skill ratio.
#   E. WIS components (dispersion, over-, under-prediction) native vs converted, by phase.
#
# Requires data/part1_results.rds and data/part2_results.rds. Outputs data/penalty_results.rds.

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
})
set.seed(20261119)

ce <- 1e-4; ch <- 1; big_pop <- 5e6; B <- 2000; block_len <- 4
primary <- c("UGA_flucast-INFLAenza", "FluSight-ensemble", "NAU-vulPES", "CMU-TimeSeries",
             "LosAlamos-ThinMint", "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
unit_keys <- c("reference_date", "location", "horizon")

p1 <- readRDS("data/part1_results.rds")
p2 <- readRDS("data/part2_results.rds")
b_est <- p2$b_est; noise_q <- p2$noise_q
k_sel <- p2$selected$k; elastic_sel <- p2$selected$btype != "ratio (b = 1)"
c_ed_log <- p1$offsets |> filter(target == "ed") |> pull(c)

locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location)
fc <- read_parquet("data/fc_both.parquet") |> filter(model %in% primary)
rounds <- sort(unique(fc$reference_date)); n_d <- length(rounds)
ed_fc <- fc |> filter(target == "ed") |> select(-target)
hosp_fc <- fc |> filter(target == "hosp") |> select(-target)
qlev <- sort(unique(ed_fc$quantile_level))

ed_vint <- read_csv("data/ed_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location, target_end_date >= as.Date("2025-06-01")) |>
    select(as_of, target_end_date, location, value)
h_vint <- read_csv("data/hosp_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(target_end_date >= as.Date("2025-08-01")) |>
    select(as_of, target_end_date, location, value)
ed_obs <- truth |> filter(target == "ed") |> select(target_end_date, location, observed)
h_obs <- truth |> filter(target == "hosp") |> select(target_end_date, location, h_obs = observed)

peaks <- ed_obs |> filter(between(target_end_date, as.Date("2025-10-04"), as.Date("2026-06-13"))) |>
    group_by(location) |> slice_max(observed, n = 1, with_ties = FALSE) |> ungroup() |>
    select(location, peak_week = target_end_date)
add_phase <- function(d) {
    d |> left_join(peaks, by = "location") |>
        mutate(phase = case_when(target_end_date < peak_week - 7 ~ "Growth",
                                 target_end_date > peak_week + 7 ~ "Decline",
                                 TRUE ~ "Peak (within 1 wk)"),
               phase = factor(phase, c("Growth", "Peak (within 1 wk)", "Decline"))) |>
        select(-peak_week)
}

# ---- anchors and conversion (as in R/07), with an optional one-week ED lead ----------
latest_series <- function(v, due) {
    v |> filter(as_of <= due, !is.na(value)) |>
        group_by(as_of, location) |> filter(max(target_end_date) >= as_of - 14) |>
        group_by(location) |> filter(as_of == max(as_of)) |> ungroup()
}
# lead = 0: ED and admissions windows both end at a (Part 2).
# lead = 1: ED window ends at a - 1 week, admissions window at a, so the anchor pairs
#           ED at week w with admissions at week w + 1.
anchors_for <- function(t, k, lead = 0) {
    due <- t - 3
    E <- latest_series(ed_vint, due); H <- latest_series(h_vint, due)
    a <- inner_join(E |> group_by(location) |> summarize(aE = max(target_end_date)),
                    H |> group_by(location) |> summarize(aH = max(target_end_date)), by = "location") |>
        mutate(a = pmin(aE, aH))
    win <- \(S, nm, shift) a |> select(location, a) |>
        inner_join(S |> select(location, target_end_date, value), by = "location", relationship = "many-to-many") |>
        filter(target_end_date <= a - 7 * shift, target_end_date > a - 7 * (k + shift)) |>
        group_by(location, a) |> summarize(!!nm := mean(value), .groups = "drop")
    inner_join(win(E, "Ebar", lead), win(H, "Hbar", 0), by = c("location", "a")) |> mutate(reference_date = t)
}
anc0 <- map_dfr(rounds, \(t) anchors_for(t, k_sel, 0))
anc1 <- map_dfr(rounds, \(t) anchors_for(t, k_sel, 1))

# h: admissions forecasts with columns model, reference_date, target_end_date (the ED target
# week), h_week (the admissions week used), location, horizon, quantile_level, predicted
convert <- function(h, anchors, elastic, noise) {
    bb <- b_est |> filter(k == k_sel)
    out <- h |>
        inner_join(anchors, by = c("reference_date", "location")) |>
        mutate(d = as.integer(h_week - a) / 7,
               b = if (elastic) bb$b[match(pmin(d, 6), bb$d)] else 1,
               L = log(Ebar + ce) + b * (log(pmax(predicted, 0) + ch) - log(Hbar + ch)))
    if (noise) {
        out <- out |>
            left_join(locs |> select(location, population), by = "location") |>
            mutate(tier = if_else(population >= big_pop, "large", "small"), dn = pmin(d, 6)) |>
            left_join(noise_q |> select(d, tier, quantile_level, e), by = c(dn = "d", "tier", "quantile_level")) |>
            group_by(model, reference_date, location, horizon) |>
            mutate(m = L[quantile_level == 0.5], L = m + sign(quantile_level - 0.5) * sqrt((L - m)^2 + e^2)) |>
            ungroup()
    }
    out |> mutate(predicted = pmax(exp(L) - ce, 0)) |>
        select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted, b)
}
same_week <- hosp_fc |> mutate(h_week = target_end_date)
next_week <- hosp_fc |> filter(horizon >= 1) |>
    mutate(h_week = target_end_date, target_end_date = target_end_date - 7, horizon = horizon - 1L)

fu <- c("model", "reference_date", "target_end_date", "location", "horizon")
score_ed <- function(f) {
    f <- f |> select(all_of(fu), quantile_level, predicted) |> inner_join(ed_obs, by = c("target_end_date", "location"))
    nat <- f |> as_forecast_quantile(forecast_unit = fu) |>
        score(metrics = list(wis = wis, disp = dispersion_quantile, over = overprediction_quantile,
                             under = underprediction_quantile)) |> as_tibble()
    lg <- f |> mutate(predicted = log(predicted + c_ed_log), observed = log(observed + c_ed_log)) |>
        as_forecast_quantile(forecast_unit = fu) |>
        score(metrics = list(wis_log = wis, disp_log = dispersion_quantile, over_log = overprediction_quantile,
                             under_log = underprediction_quantile)) |> as_tibble()
    med <- f |> filter(quantile_level == 0.5) |>
        transmute(model, reference_date, location, horizon, med = predicted,
                  err = log(predicted + ce) - log(observed + ce))
    nat |> left_join(lg, by = fu) |> left_join(med, by = c("model", unit_keys))
}

boot_w <- t(replicate(B, {
    starts <- sample.int(n_d - block_len + 1, ceiling(n_d / block_len), replace = TRUE)
    tabulate(head(as.vector(outer(0:(block_len - 1), starts, `+`)), n_d), n_d)
}))
ratio_ci <- function(d, num, den, by = character()) {
    d |> mutate(di = match(reference_date, rounds)) |>
        group_by(across(all_of(by)), di) |>
        summarize(num = sum({{ num }}), den = sum({{ den }}), .groups = "drop") |>
        group_by(across(all_of(by))) |>
        summarize(est = sum(num) / sum(den),
                  draws = list({ N <- D <- numeric(n_d); N[di] <- num; D[di] <- den
                  as.vector(boot_w %*% N) / as.vector(boot_w %*% D) }), .groups = "drop") |>
        mutate(lo = map_dbl(draws, quantile, 0.025, na.rm = TRUE), hi = map_dbl(draws, quantile, 0.975, na.rm = TRUE)) |>
        select(-draws)
}

# ---- forecasts ---------------------------------------------------------------------------
native <- score_ed(ed_fc) |> mutate(variant = "native")
conv_fc <- convert(same_week, anc0, elastic_sel, noise = TRUE)
conv_nn_fc <- convert(same_week, anc0, elastic_sel, noise = FALSE)
conv <- score_ed(conv_fc) |> mutate(variant = "converted")
conv_nn <- score_ed(conv_nn_fc) |> mutate(variant = "converted, no mapping uncertainty")

# complete-case units: all 8 models have native and converted forecasts
units_all <- conv |> select(model, all_of(unit_keys)) |>
    inner_join(native |> select(model, all_of(unit_keys)), by = c("model", unit_keys)) |>
    count(across(all_of(unit_keys))) |> filter(n == length(primary)) |> select(-n)
keep <- \(d) d |> semi_join(units_all, by = unit_keys) |> filter(model != "FluSight-baseline")
res <- list(n_units = nrow(units_all))

# ---- B. location vs spread hybrids (log-scale shift of the quantiles) ------------------------
shift_to <- function(shape_fc, centre_fc) {
    m_shape <- shape_fc |> filter(quantile_level == 0.5) |> select(model, all_of(unit_keys), m_s = predicted)
    m_centre <- centre_fc |> filter(quantile_level == 0.5) |> select(model, all_of(unit_keys), m_c = predicted)
    shape_fc |> select(all_of(fu), quantile_level, predicted) |>
        inner_join(m_shape, by = c("model", unit_keys)) |> inner_join(m_centre, by = c("model", unit_keys)) |>
        mutate(predicted = pmax(exp(log(predicted + ce) - log(m_s + ce) + log(m_c + ce)) - ce, 0)) |>
        select(all_of(fu), quantile_level, predicted)
}
ed_fc_k <- ed_fc |> semi_join(units_all, by = unit_keys)
conv_fc_k <- conv_fc |> semi_join(units_all, by = unit_keys)
hyb_loc <- score_ed(shift_to(ed_fc_k, conv_fc_k)) |> mutate(variant = "converted median, native spread")
hyb_spr <- score_ed(shift_to(conv_fc_k, ed_fc_k)) |> mutate(variant = "native median, converted spread")

all_v <- bind_rows(native, conv, conv_nn, hyb_loc, hyb_spr) |> keep() |> add_phase()
nat_k <- all_v |> filter(variant == "native") |>
    select(model, all_of(unit_keys), wis_nat = wis, wis_log_nat = wis_log)
pen <- all_v |> filter(variant != "native") |> inner_join(nat_k, by = c("model", unit_keys))
res$hybrid <- bind_rows(
    ratio_ci(pen, wis, wis_nat, "variant") |> mutate(scale = "natural"),
    ratio_ci(pen, wis_log, wis_log_nat, "variant") |> mutate(scale = "log"))
res$hybrid_h <- ratio_ci(pen, wis, wis_nat, c("variant", "horizon"))
res$hybrid_phase <- ratio_ci(pen, wis, wis_nat, c("variant", "phase"))
res$geo_model <- pen |> group_by(variant, model) |>
    summarize(nat = sum(wis) / sum(wis_nat), log = sum(wis_log) / sum(wis_log_nat), .groups = "drop") |>
    group_by(variant) |> summarize(geo_nat = exp(mean(log(nat))), geo_log = exp(mean(log(log))))

# ---- E. WIS components -------------------------------------------------------------------
res$components <- all_v |> filter(variant %in% c("native", "converted")) |>
    group_by(variant, phase) |>
    summarize(across(c(wis, disp, over, under), mean), .groups = "drop")
res$components_all <- all_v |> filter(variant %in% c("native", "converted")) |>
    group_by(variant) |> summarize(across(c(wis, disp, over, under), mean), .groups = "drop")
res$components_h <- all_v |> filter(variant %in% c("native", "converted")) |>
    group_by(variant, horizon) |> summarize(across(c(wis, disp, over, under), mean), .groups = "drop")

# ---- A. point-error decomposition ------------------------------------------------------------
oracle_in <- units_all |> mutate(target_end_date = reference_date + 7 * horizon) |>
    inner_join(h_obs, by = c("target_end_date", "location")) |>
    transmute(model = "oracle", reference_date, target_end_date, h_week = target_end_date,
              location, horizon, quantile_level = 0.5, predicted = h_obs)
oracle_med <- convert(oracle_in, anc0, elastic_sel, noise = FALSE) |>
    inner_join(ed_obs, by = c("target_end_date", "location")) |>
    transmute(reference_date, location, horizon, e_map = log(predicted + ce) - log(observed + ce))
pt <- all_v |> filter(variant == "native") |> select(model, all_of(unit_keys), target_end_date, phase, e_nat = err) |>
    inner_join(all_v |> filter(variant == "converted") |> select(model, all_of(unit_keys), e_conv = err),
               by = c("model", unit_keys)) |>
    inner_join(oracle_med, by = unit_keys) |>
    mutate(e_adm = e_conv - e_map)        # = b * admission forecast log error (up to clipping)
# raw (unscaled) admission forecast log error, for reference
h_med <- hosp_fc |> filter(quantile_level == 0.5) |> inner_join(h_obs, by = c("target_end_date", "location")) |>
    transmute(model, reference_date, location, horizon, e_h_raw = log(predicted + ch) - log(h_obs + ch))
pt <- pt |> left_join(h_med, by = c("model", unit_keys))
summ_pt <- \(d) d |> summarize(
    n = n(),
    rmse_native = sqrt(mean(e_nat^2)), rmse_conv = sqrt(mean(e_conv^2)),
    rmse_adm = sqrt(mean(e_adm^2)), rmse_map = sqrt(mean(e_map^2)),
    rmse_h_raw = sqrt(mean(e_h_raw^2, na.rm = TRUE)),
    cor_adm_map = cor(e_adm, e_map),
    bias_native = median(e_nat), bias_conv = median(e_conv), bias_map = median(e_map),
    share_adm = var(e_adm) / var(e_conv), share_map = var(e_map) / var(e_conv),
    share_cov = 2 * cov(e_adm, e_map) / var(e_conv), .groups = "drop")
res$point <- pt |> summ_pt()
res$point_h <- pt |> group_by(horizon) |> summ_pt()
res$point_phase <- pt |> group_by(phase) |> summ_pt()

# ---- C. timing: map ED at week T from admissions at T + 1 --------------------------------------
lead_units <- units_all |> filter(horizon <= 2)
oracle_lead_in <- lead_units |> mutate(target_end_date = reference_date + 7 * horizon) |>
    mutate(h_week = target_end_date + 7) |>
    inner_join(h_obs, by = c(h_week = "target_end_date", "location")) |>
    transmute(model = "oracle", reference_date, target_end_date, h_week, location, horizon,
              quantile_level = 0.5, predicted = h_obs)
timing <- list()
for (el in c(TRUE, FALSE)) {
    lab <- if (el) "elastic" else "ratio (b = 1)"
    o0 <- convert(oracle_in |> semi_join(lead_units, by = unit_keys), anc0, el, FALSE)
    o1 <- convert(oracle_lead_in, anc1, el, FALSE)
    timing$oracle <- bind_rows(timing$oracle, bind_rows(o0 |> mutate(pairing = "same week"),
                                                        o1 |> mutate(pairing = "ED leads by 1 wk")) |>
        inner_join(ed_obs, by = c("target_end_date", "location")) |> add_phase() |>
        mutate(mapping = lab, abs_err = abs(log(predicted + ce) - log(observed + ce)),
               err = log(predicted + ce) - log(observed + ce)))
    s0 <- score_ed(convert(same_week, anc0, el, FALSE)) |> mutate(pairing = "same week")
    s1 <- score_ed(convert(next_week, anc1, el, FALSE)) |> mutate(pairing = "ED leads by 1 wk")
    timing$fc <- bind_rows(timing$fc, bind_rows(s0, s1) |> mutate(mapping = lab))
}
lead_keep <- timing$fc |> filter(pairing == "ED leads by 1 wk", mapping == "elastic") |>
    semi_join(lead_units, by = unit_keys) |>
    count(across(all_of(unit_keys))) |> filter(n == length(primary)) |> select(-n)
tim <- timing$fc |> semi_join(lead_keep, by = unit_keys) |> filter(model != "FluSight-baseline") |>
    add_phase() |> inner_join(nat_k, by = c("model", unit_keys))
res$timing_n <- nrow(lead_keep)
res$timing_pen <- ratio_ci(tim, wis, wis_nat, c("mapping", "pairing"))
res$timing_pen_h <- ratio_ci(tim, wis, wis_nat, c("mapping", "pairing", "horizon"))
res$timing_pen_phase <- ratio_ci(tim, wis, wis_nat, c("mapping", "pairing", "phase"))
res$timing_oracle <- timing$oracle |> semi_join(lead_keep, by = unit_keys) |>
    group_by(mapping, pairing) |> summarize(mean_abs_err = mean(abs_err), bias = median(err), .groups = "drop")
res$timing_oracle_phase <- timing$oracle |> semi_join(lead_keep, by = unit_keys) |>
    group_by(mapping, pairing, phase) |> summarize(mean_abs_err = mean(abs_err), bias = median(err), .groups = "drop")
res$timing_bias_phase <- tim |> group_by(mapping, pairing, phase) |>
    summarize(bias = median(err), .groups = "drop") |>
    bind_rows(all_v |> filter(variant == "native") |> semi_join(lead_keep, by = unit_keys) |>
                  group_by(phase) |> summarize(bias = median(err)) |> mutate(mapping = "-", pairing = "native"))

# ---- D. per-model penalty vs Part 1 relative ED skill ----------------------------------------
res$model_skill <- pen |> filter(variant == "converted") |> group_by(model) |>
    summarize(penalty_nat = sum(wis) / sum(wis_nat), penalty_log = sum(wis_log) / sum(wis_log_nat)) |>
    left_join(p1$rel_primary |> filter(scale == "log") |> select(model, rwis_ed, rwis_hosp, ed_vs_hosp = ratio),
              by = "model")
res$model_skill_cor <- with(res$model_skill, cor(penalty_log, ed_vs_hosp, method = "spearman"))
# the baseline's own penalty (a forecast with no epidemiological skill)
res$baseline_penalty <- bind_rows(native, conv) |> semi_join(units_all, by = unit_keys) |>
    filter(model == "FluSight-baseline") |>
    summarize(nat = sum(wis[variant == "converted"]) / sum(wis[variant == "native"]),
              log = sum(wis_log[variant == "converted"]) / sum(wis_log[variant == "native"]))

# ---- F. state size: small admission counts make the ED/admissions ratio noisy ------------------
tier_of <- locs |> transmute(location, tier = if_else(population >= big_pop, "large (>= 5M)", "small (< 5M)"))
res$tier_pen <- pen |> filter(variant == "converted") |> left_join(tier_of, by = "location") |>
    ratio_ci(wis, wis_nat, "tier")
res$tier_pen_log <- pen |> filter(variant == "converted") |> left_join(tier_of, by = "location") |>
    ratio_ci(wis_log, wis_log_nat, "tier")
res$point_tier <- pt |> left_join(tier_of, by = "location") |> group_by(tier, horizon) |> summ_pt()

# ---- figure ----------------------------------------------------------------------------------
library(cowplot)
theme_set(theme_half_open(font_size = 11) + background_grid(major = "xy") +
              theme(strip.background = element_blank(), legend.position = "top"))
col_nat <- "#2a78d6"; col_conv <- "#eb6834"; col_map <- "#6b6b6b"
dec <- res$point_h |>
    select(horizon, `Native ED forecast` = rmse_native, `Converted forecast` = rmse_conv,
           `Admission-forecast error only (b x log error)` = rmse_adm,
           `Mapping error only (oracle)` = rmse_map) |>
    pivot_longer(-horizon, names_to = "series", values_to = "rmse") |>
    mutate(series = factor(series, c("Native ED forecast", "Converted forecast",
                                     "Admission-forecast error only (b x log error)", "Mapping error only (oracle)")))
pa <- ggplot(dec, aes(horizon, rmse, colour = series, linetype = series)) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.4) +
    scale_colour_manual(values = c(col_nat, col_conv, col_conv, col_map), name = NULL) +
    scale_linetype_manual(values = c("solid", "solid", "22", "solid"), name = NULL) +
    guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
    labs(x = "Horizon (weeks)", y = "RMS log error of the median") +
    expand_limits(y = 0)
ms <- res$model_skill |>
    bind_rows(tibble(model = "FluSight-baseline", penalty_log = res$baseline_penalty$log, ed_vs_hosp = 1)) |>
    mutate(short = str_remove(model, "^(UGA_flucast|LosAlamos|FluSight|CMU|NAU)-"))
pb <- ggplot(ms, aes(ed_vs_hosp, penalty_log)) +
    geom_hline(yintercept = 1, colour = "grey40", linewidth = 0.4) +
    geom_function(fun = \(x) res$baseline_penalty$log / x, colour = col_map, linetype = "22") +
    geom_point(size = 2.8, colour = col_conv) +
    ggrepel::geom_text_repel(aes(label = short), size = 3.2, colour = "grey15", seed = 1, box.padding = 0.5, min.segment.length = 0.2) +
    scale_x_continuous(limits = c(0.77, 1.08)) +
    labs(x = "Part 1: relative WIS on ED / relative WIS on admissions (log scale)\n< 1 = relatively better at ED",
         y = "Conversion penalty (log-scale WIS)")
fig <- plot_grid(pa, pb, labels = c("A", "B"), nrow = 1, rel_widths = c(1, 1))
ggsave("figs/p2-penalty-sources.png", fig, width = 11, height = 4.8, dpi = 200, bg = "white")

# ---- G. WIS components per model (all 8 models incl. baseline), own ED vs converted -------------
comp_units <- bind_rows(native, conv) |> semi_join(units_all, by = unit_keys)
res$components_model <- comp_units |>
    group_by(model, variant) |>
    summarize(across(c(wis, disp, over, under, wis_log, disp_log, over_log, under_log), mean), .groups = "drop")
res$components_model_h <- comp_units |> add_phase() |>
    group_by(model, variant, horizon) |>
    summarize(across(c(wis, disp, over, under), mean), .groups = "drop")
res$components_pooled_h <- comp_units |> filter(model != "FluSight-baseline") |>
    group_by(variant, horizon) |>
    summarize(across(c(wis, disp, over, under, wis_log, disp_log, over_log, under_log), mean), .groups = "drop")

# ---- example data for the report: FluSight ensembles, 1 week ahead, four states ------------------
ex_q <- c(0.025, 0.5, 0.975)
res$example <- bind_rows(
    conv_fc |> mutate(series = "converted"), ed_fc |> mutate(series = "native")) |>
    filter(model == "FluSight-ensemble", horizon == 1, location %in% c("06", "48", "36", "50"),
           quantile_level %in% ex_q) |>
    select(series, target_end_date, location, quantile_level, predicted) |>
    pivot_wider(names_from = quantile_level, values_from = predicted, names_prefix = "q") |>
    left_join(locs |> select(location, location_name), by = "location")
res$example_obs <- ed_obs |> filter(location %in% c("06", "48", "36", "50"),
                                    between(target_end_date, min(rounds) + 7, max(rounds) + 7)) |>
    left_join(locs |> select(location, location_name), by = "location")

saveRDS(res, "data/penalty_results.rds")
options(width = 220, pillar.sigfig = 3)
for (nm in setdiff(names(res), c())) { cat("\n==", nm, "\n"); if (is.data.frame(res[[nm]])) print(as_tibble(res[[nm]]), n = 60, width = 220) else print(res[[nm]]) }
