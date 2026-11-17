# Part 2: Converting NHSN hospital-admission forecasts into NSSP ED-visit forecasts.
#
# Mapping (applied to each submitted quantile; monotone, so quantiles map to quantiles):
#   log(ED_hat + ce) = log(Ebar + ce) + b_d * [ log(H_hat + ch) - log(Hbar + ch) ]
#   Ebar, Hbar = mean of the last k weeks of ED / admissions as available in real time
#   (data vintage released on or before the forecast due date), anchored at the most
#   recent week a both series have; d = weeks from a to the target week.
#   b_d = 1 gives a pure ratio ("ED moves proportionally to admissions"); otherwise b_d
#   is estimated by horizon from the 2022-23 to 2024-25 seasons.
#   The candidate (k, b) is chosen on prior seasons only (out of sample for 2025-26).
#
# Mapping uncertainty: prior-season residuals of the chosen mapping (by d and state size)
# are combined with each converted forecast's spread on the log scale.
#
# Evaluation (2025-26, 49 jurisdictions, horizons 0-3, final data as_of 2026-07-08):
#   1. oracle: convert the OBSERVED admissions -> the error the conversion alone adds
#   2. validation: models that forecast both targets, converted vs their native ED forecasts
#   3. all converted admission models vs native ED models (pairwise relative WIS)
#   4. ensembles: native-only vs native + converted
#
# Outputs: data/part2_results.rds, figs/p2-*.png

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
    library(cowplot)
})
set.seed(20261117)

B <- 2000
block_len <- 4
ce <- 1e-4        # ED proportion offset (reporting resolution)
ch <- 1           # admissions count offset
big_pop <- 5e6    # state-size tier for mapping uncertainty
baseline <- "FluSight-baseline"
min_hosp_submitted <- 0.75
primary <- c("UGA_flucast-INFLAenza", "FluSight-ensemble", "NAU-vulPES", "CMU-TimeSeries",
             "LosAlamos-ThinMint", "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
partial_dual <- c("CU-ensemble", "MOBS-EpyStrain_Flu", "NEU_ISI-FluBcast")
prior_seasons <- tribble(~season, ~start, ~end,
                         "2022-23", "2022-10-01", "2023-05-31",
                         "2023-24", "2023-10-01", "2024-05-31",
                         "2024-25", "2024-10-01", "2025-05-31") |>
    mutate(across(c(start, end), as.Date))
col_nat <- "#2a78d6"; col_conv <- "#eb6834"; col_ink <- "#0b0b0b"

theme_set(theme_half_open(font_size = 11) + background_grid(major = "xy") +
              theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                    legend.position = "top"))
res <- list(B = B, block_len = block_len, ce = ce, ch = ch)

# ---- data ------------------------------------------------------------------------
locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location)
meta <- read_csv("data/model_meta.csv", show_col_types = FALSE)
fc_all <- read_parquet("data/fc_both.parquet")
rounds <- sort(unique(fc_all$reference_date))
n_d <- length(rounds)
unit_keys <- c("reference_date", "location", "horizon")
c_ed_log <- readRDS("data/part1_results.rds")$offsets |> filter(target == "ed") |> pull(c)

wide_truth <- truth |> pivot_wider(names_from = target, values_from = observed) |>
    left_join(locs |> select(location, population), by = "location") |>
    arrange(location, target_end_date)

# =====================================================================================
# 1. Choose the mapping on prior seasons
# =====================================================================================
roll_mean <- \(x, k) as.numeric(stats::filter(x, rep(1 / k, k), sides = 1))
prior <- wide_truth |>
    filter(!is.na(ed), !is.na(hosp)) |>
    cross_join(prior_seasons) |>
    filter(between(target_end_date, start, end)) |>
    select(-start, -end) |>
    group_by(location, season) |>
    arrange(target_end_date, .by_group = TRUE) |>
    mutate(hosp_sm = (lag(hosp) + hosp + lead(hosp)) / 3,
           consecutive = c(NA, diff(target_end_date)) == 7) |>
    ungroup()

cand <- expand_grid(k = 1:3, d = 1:6)
prior_pairs <- map_dfr(1:3, \(k) {
    prior |>
        group_by(location, season) |>
        mutate(Ebar = roll_mean(ed, k), Hbar = roll_mean(hosp, k)) |>
        reframe(map_dfr(1:6, \(dd) tibble(
            target_end_date = target_end_date, population = population, d = dd,
            Ebar = Ebar, Hbar = Hbar,
            E_t = lead(ed, dd), H_sm = lead(hosp_sm, dd), H_raw = lead(hosp, dd),
            gap_ok = as.integer(lead(target_end_date, dd) - target_end_date) == 7 * dd))) |>
        filter(gap_ok, !is.na(Ebar), !is.na(E_t), !is.na(H_sm)) |>
        mutate(k = k,
               y = log(E_t + ce) - log(Ebar + ce),
               x = log(H_sm + ch) - log(Hbar + ch),
               x_raw = log(H_raw + ch) - log(Hbar + ch))
})
b_est <- prior_pairs |> group_by(k, d) |>
    summarize(b = sum(x * y) / sum(x^2), r2 = 1 - sum((y - b * x)^2) / sum(y^2), n = n(),
              .groups = "drop")
prior_pairs <- prior_pairs |> left_join(b_est |> select(k, d, b), by = c("k", "d"))
cand_err <- bind_rows(
    prior_pairs |> mutate(btype = "ratio (b = 1)", err = y - x),
    prior_pairs |> mutate(btype = "elastic (b estimated)", err = y - b * x)
)
res$b_est <- b_est
res$prior_selection <- cand_err |> filter(d <= 4) |>
    group_by(k, btype) |>
    summarize(mean_abs_err = mean(abs(err)), median_err = median(err), .groups = "drop") |>
    arrange(mean_abs_err)
res$prior_by_d <- cand_err |> group_by(k, btype, d) |>
    summarize(mean_abs_err = mean(abs(err)), .groups = "drop")
sel <- res$prior_selection[1, ]
k_sel <- sel$k; elastic_sel <- sel$btype != "ratio (b = 1)"
res$selected <- sel
message("Selected mapping: k = ", k_sel, ", ", sel$btype)

# mapping-uncertainty quantiles (centered) by d and size tier, from the selected candidate
qlev <- sort(unique(fc_all$quantile_level))
noise_q <- cand_err |>
    filter(k == k_sel, btype == sel$btype) |>
    mutate(tier = if_else(population >= big_pop, "large", "small")) |>
    group_by(d, tier) |>
    reframe(quantile_level = qlev, e = quantile(err, qlev) - median(err), bias = median(err))
res$noise_q <- noise_q

# =====================================================================================
# 2. Real-time anchors for each 2025-26 round
# =====================================================================================
ed_vint <- read_csv("data/ed_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location, target_end_date >= as.Date("2025-08-01")) |>
    select(as_of, target_end_date, location, value)
h_vint <- read_csv("data/hosp_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(target_end_date >= as.Date("2025-08-01")) |>
    select(as_of, target_end_date, location, value)

latest_series <- function(v, due) {
    # skip vintages whose series for a location is stale (e.g. the 2026-03-04 NHSN file
    # ends in Sept 2025 for LA and MS); fall back to that location's previous vintage
    v |> filter(as_of <= due, !is.na(value)) |>
        group_by(as_of, location) |> filter(max(target_end_date) >= as_of - 14) |>
        group_by(location) |> filter(as_of == max(as_of)) |> ungroup() |>
        select(location, target_end_date, value, as_of)
}
anchors <- map_dfr(rounds, \(t) {
    due <- t - 3
    E <- latest_series(ed_vint, due); H <- latest_series(h_vint, due)
    a <- inner_join(E |> group_by(location) |> summarize(aE = max(target_end_date), asofE = first(as_of)),
                    H |> group_by(location) |> summarize(aH = max(target_end_date), asofH = first(as_of)),
                    by = "location") |>
        mutate(a = pmin(aE, aH))
    map_dfr(1:3, \(k) {
        a |> select(location, a) |>
            left_join(E, by = "location", relationship = "many-to-many") |>
            filter(target_end_date <= a, target_end_date > a - 7 * k) |>
            group_by(location, a) |> summarize(Ebar = mean(value), nE = n(), .groups = "drop") |>
            inner_join(
                a |> select(location, a) |>
                    left_join(H, by = "location", relationship = "many-to-many") |>
                    filter(target_end_date <= a, target_end_date > a - 7 * k) |>
                    group_by(location, a) |> summarize(Hbar = mean(value), nH = n(), .groups = "drop"),
                by = c("location", "a")) |>
            mutate(k = k)
    }) |>
        left_join(a |> select(location, asofE, asofH), by = "location") |>
        mutate(reference_date = t)
})
res$anchor_summary <- anchors |> filter(k == 1) |>
    mutate(lag_wk = as.integer(reference_date - a) / 7) |> count(lag_wk)
stopifnot(all(table(anchors$reference_date) == 3 * 49))

# =====================================================================================
# 3. Conversion function
# =====================================================================================
b_lookup <- function(k, d, elastic) {
    if (!elastic) return(rep(1, length(d)))
    bb <- b_est |> filter(k == !!k)
    bb$b[match(pmin(d, 6), bb$d)]
}
convert <- function(h, k, elastic, noise = FALSE) {
    out <- h |>
        inner_join(anchors |> filter(k == !!k) |> select(reference_date, location, a, Ebar, Hbar),
                   by = c("reference_date", "location")) |>
        mutate(d = as.integer(target_end_date - a) / 7,
               b = b_lookup(k, d, elastic),
               L = log(Ebar + ce) + b * (log(pmax(predicted, 0) + ch) - log(Hbar + ch)))
    if (noise) {
        out <- out |>
            left_join(locs |> select(location, population), by = "location") |>
            mutate(tier = if_else(population >= big_pop, "large", "small"), dn = pmin(d, 6)) |>
            left_join(noise_q |> select(d, tier, quantile_level, e),
                      by = c(dn = "d", "tier", "quantile_level")) |>
            group_by(model, reference_date, location, horizon) |>
            mutate(m = L[quantile_level == 0.5],
                   L = m + sign(quantile_level - 0.5) * sqrt((L - m)^2 + e^2)) |>
            ungroup()
    }
    out |>
        mutate(predicted = pmax(exp(L) - ce, 0)) |>
        select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted)
}

# =====================================================================================
# 4. Scoring helpers
# =====================================================================================
ed_truth <- truth |> filter(target == "ed") |> select(target_end_date, location, observed)
score_ed <- function(f) {
    f <- f |> inner_join(ed_truth, by = c("target_end_date", "location"))
    nat <- f |>
        as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date",
                                               "location", "horizon")) |>
        score(metrics = list(
            wis = wis,
            cov50 = \(...) interval_coverage(..., interval_range = 50),
            cov95 = \(...) interval_coverage(..., interval_range = 95))) |>
        as_tibble()
    lg <- f |>
        mutate(predicted = log(predicted + c_ed_log), observed = log(observed + c_ed_log)) |>
        as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date",
                                               "location", "horizon")) |>
        score(metrics = list(wis_log = wis)) |>
        as_tibble()
    nat |> left_join(lg, by = c("model", "reference_date", "target_end_date", "location", "horizon"))
}

boot_w <- t(replicate(B, {
    starts <- sample.int(n_d - block_len + 1, ceiling(n_d / block_len), replace = TRUE)
    idx <- head(as.vector(outer(0:(block_len - 1), starts, `+`)), n_d)
    tabulate(idx, n_d)
}))
ci_lo <- \(x) quantile(x, 0.025, na.rm = TRUE)
ci_hi <- \(x) quantile(x, 0.975, na.rm = TRUE)
boot_p <- \(x, null) min(1, 2 * min(mean(x <= null, na.rm = TRUE), mean(x >= null, na.rm = TRUE)))
# ratio of means num/den, by group, with block-bootstrap CI
ratio_ci <- function(d, num, den, by) {
    d |>
        mutate(di = match(reference_date, rounds)) |>
        group_by(across(all_of(by)), di) |>
        summarize(num = sum({{ num }}), den = sum({{ den }}), n = n(), .groups = "drop") |>
        group_by(across(all_of(by))) |>
        summarize(est = sum(num) / sum(den), n = sum(n),
                  draws = list({ N <- D <- numeric(n_d); N[di] <- num; D[di] <- den
                  as.vector(boot_w %*% N) / as.vector(boot_w %*% D) }), .groups = "drop") |>
        mutate(lo = map_dbl(draws, ci_lo), hi = map_dbl(draws, ci_hi),
               p = map_dbl(draws, boot_p, null = 1)) |>
        select(-draws)
}

ed_fc <- fc_all |> filter(target == "ed") |> select(-target)
hosp_fc <- fc_all |> filter(target == "hosp") |> select(-target)
rm(fc_all); gc(verbose = FALSE)

nat_scores <- score_ed(ed_fc |> filter(model %in% c(primary, partial_dual)))
base_scores <- nat_scores |> filter(model == baseline) |>
    select(all_of(unit_keys), wis_base = wis, wis_log_base = wis_log)

# ED phases (as in Part 1)
peaks <- truth |> filter(target == "ed", between(target_end_date, as.Date("2025-10-04"), as.Date("2026-06-13"))) |>
    group_by(location) |> slice_max(observed, n = 1, with_ties = FALSE) |> ungroup() |>
    select(location, peak_week = target_end_date)
add_phase <- function(d) {
    d |> left_join(peaks, by = "location") |>
        mutate(phase = case_when(target_end_date < peak_week - 7 ~ "Growth",
                                 target_end_date > peak_week + 7 ~ "Decline",
                                 TRUE ~ "Peak (within 1 wk)"),
               phase = factor(phase, c("Growth", "Peak (within 1 wk)", "Decline")))
}

# =====================================================================================
# 5. Oracle: convert the observed admissions (2025-26)
# =====================================================================================
eval_units <- expand_grid(reference_date = rounds, location = locs$location, horizon = 0:3) |>
    mutate(target_end_date = reference_date + 7 * horizon)
obs_h <- wide_truth |> group_by(location) |>
    mutate(hosp_sm = (lag(hosp) + hosp + lead(hosp)) / 3) |> ungroup() |>
    select(target_end_date, location, hosp, hosp_sm)
oracle_input <- eval_units |>
    inner_join(obs_h, by = c("target_end_date", "location")) |>
    pivot_longer(c(hosp, hosp_sm), names_to = "oracle", values_to = "predicted") |>
    mutate(model = paste0("oracle_", oracle), quantile_level = 0.5) |>
    select(-oracle)
cand_list <- expand_grid(k = 1:3, elastic = c(FALSE, TRUE))
oracle_point <- pmap_dfr(cand_list, \(k, elastic) {
    convert(oracle_input, k, elastic) |>
        inner_join(ed_truth, by = c("target_end_date", "location")) |>
        mutate(k = k, btype = if_else(elastic, "elastic (b estimated)", "ratio (b = 1)"),
               abs_log_err = abs(log(observed + ce) - log(predicted + ce)), ae = abs(observed - predicted))
})
res$oracle_point <- oracle_point |> group_by(model, k, btype) |>
    summarize(mean_abs_log_err = mean(abs_log_err), mae = mean(ae), .groups = "drop")
# probabilistic oracle: converted observation + mapping uncertainty, scored like a forecast
oracle_prob <- oracle_input |>
    select(-quantile_level) |>
    cross_join(tibble(quantile_level = qlev)) |>
    convert(k_sel, elastic_sel, noise = TRUE) |>
    score_ed()
res$oracle_rwis <- oracle_prob |> inner_join(base_scores, by = unit_keys) |>
    ratio_ci(wis, wis_base, "model")
res$oracle_rwis_h <- oracle_prob |> inner_join(base_scores, by = unit_keys) |>
    ratio_ci(wis, wis_base, c("model", "horizon"))
res$oracle_cov <- oracle_prob |> group_by(model) |>
    summarize(cov50 = 100 * mean(cov50), cov95 = 100 * mean(cov95))

# =====================================================================================
# 6. Validation on models that forecast both targets
# =====================================================================================
val_models <- c(primary, partial_dual)
val_conv <- pmap_dfr(cand_list, \(k, elastic) {
    convert(hosp_fc |> filter(model %in% val_models), k, elastic) |>
        score_ed() |>
        mutate(k = k, btype = if_else(elastic, "elastic (b estimated)", "ratio (b = 1)"), noise = FALSE)
})
val_conv <- bind_rows(
    val_conv,
    convert(hosp_fc |> filter(model %in% val_models), k_sel, elastic_sel, noise = TRUE) |>
        score_ed() |> mutate(k = k_sel, btype = sel$btype, noise = TRUE)
) |>
    mutate(variant = paste0("k=", k, ", ", btype, if_else(noise, " + mapping uncertainty", "")))
sel_variant <- paste0("k=", k_sel, ", ", sel$btype, " + mapping uncertainty")
res$sel_variant <- sel_variant

# match converted to native on the same units
val_pair <- val_conv |>
    inner_join(nat_scores |> select(model, all_of(unit_keys), wis_nat = wis, wis_log_nat = wis_log,
                                    cov50_nat = cov50, cov95_nat = cov95),
               by = c("model", unit_keys)) |>
    inner_join(base_scores, by = unit_keys)
complete_units <- val_pair |> filter(model %in% primary, variant == sel_variant) |>
    count(across(all_of(unit_keys))) |> filter(n == length(primary)) |> select(-n)
res$n_complete_units <- nrow(complete_units)

val_primary <- val_pair |> filter(model %in% primary) |> semi_join(complete_units, by = unit_keys)
res$penalty <- bind_rows(
    ratio_ci(val_primary, wis, wis_nat, c("model", "variant")) |> mutate(scale = "natural"),
    ratio_ci(val_primary, wis_log, wis_log_nat, c("model", "variant")) |> mutate(scale = "log")
)
res$penalty_partial <- bind_rows(
    ratio_ci(val_pair |> filter(model %in% partial_dual, variant == sel_variant), wis, wis_nat, "model") |>
        mutate(scale = "natural"),
    ratio_ci(val_pair |> filter(model %in% partial_dual, variant == sel_variant), wis_log, wis_log_nat, "model") |>
        mutate(scale = "log"))
res$val_rwis <- bind_rows(
    ratio_ci(val_primary, wis, wis_base, c("model", "variant")) |> mutate(kind = "converted"),
    ratio_ci(val_primary |> filter(variant == sel_variant), wis_nat, wis_base, "model") |>
        mutate(kind = "native", variant = "native")
)
res$val_cov <- val_primary |> group_by(model, variant) |>
    summarize(cov50 = 100 * mean(cov50), cov95 = 100 * mean(cov95),
              cov50_nat = 100 * mean(cov50_nat), cov95_nat = 100 * mean(cov95_nat), .groups = "drop")
# variant-level summary: median penalty over the 7 non-baseline models
res$variant_summary <- res$penalty |> filter(model != baseline) |>
    group_by(variant, scale) |>
    summarize(median_penalty = median(est), geo_mean_penalty = exp(mean(log(est))),
              min = min(est), max = max(est), .groups = "drop") |>
    left_join(res$val_cov |> filter(model != baseline) |> group_by(variant) |>
                  summarize(cov50 = mean(cov50), cov95 = mean(cov95)), by = "variant")

# does the converted ranking reproduce the native ranking?
kendall <- function(x, y) { i <- combn(length(x), 2)
    mean(sign(x[i[1, ]] - x[i[2, ]]) * sign(y[i[1, ]] - y[i[2, ]])) }
perm_all <- function(n) { if (n == 1) return(matrix(1, 1, 1)); p <- perm_all(n - 1)
    do.call(rbind, lapply(seq_len(n), \(i) cbind(i, p + (p >= i)))) }
rk <- res$val_rwis |> filter(model != baseline, variant %in% c("native", sel_variant)) |>
    select(model, kind, est) |> pivot_wider(names_from = kind, values_from = est)
tau <- kendall(rk$native, rk$converted)
null <- apply(perm_all(nrow(rk)), 1, \(o) kendall(rk$native, rk$converted[o]))
res$val_tau <- c(tau = tau, p = mean(abs(null) >= abs(tau) - 1e-12), n = nrow(rk))

# penalty by horizon and phase (selected variant)
vp_sel <- val_primary |> filter(variant == sel_variant, model != baseline) |> add_phase()
res$penalty_h <- ratio_ci(vp_sel, wis, wis_nat, c("model", "horizon"))
res$penalty_phase <- ratio_ci(vp_sel, wis, wis_nat, c("model", "phase"))
res$penalty_h_pooled <- ratio_ci(vp_sel, wis, wis_nat, "horizon")
res$penalty_phase_pooled <- ratio_ci(vp_sel, wis, wis_nat, "phase")

# =====================================================================================
# 7. All admission models, converted
# =====================================================================================
n_possible <- n_d * 4 * 49
hosp_sub <- hosp_fc |> distinct(model, reference_date, location, horizon) |>
    count(model, name = "n") |> mutate(pct = 100 * n / n_possible)
ed_models <- unique(ed_fc$model)
conv_models <- hosp_sub |>
    filter(pct >= 100 * min_hosp_submitted,
           !(str_detect(model, "^FluSight-") & !model %in% c("FluSight-ensemble", "FluSight-baseline"))) |>
    pull(model)
res$conv_models <- hosp_sub |> filter(model %in% conv_models) |>
    mutate(has_ed = model %in% ed_models, in_table1 = model %in% primary) |>
    left_join(meta |> select(model, designated_model, data_inputs), by = "model")
message("Converted admission models: ", length(conv_models))

conv_sel <- convert(hosp_fc |> filter(model %in% conv_models), k_sel, elastic_sel, noise = TRUE)
conv_raw <- convert(hosp_fc |> filter(model %in% conv_models), k_sel, elastic_sel, noise = FALSE)
conv_scores <- score_ed(conv_sel |> mutate(model = paste0(model, " [conv]")))

all_scores <- bind_rows(nat_scores |> filter(model %in% primary) |> mutate(kind = "native"),
                        conv_scores |> mutate(kind = "converted"))
pw <- get_pairwise_comparisons(
    scoringutils:::new_scores(
        data.table::as.data.table(all_scores |> select(model, reference_date, target_end_date,
                                                        location, horizon, wis)),
        metrics = "wis"),
    compare = "model", metric = "wis", baseline = baseline) |>
    as_tibble() |> distinct(model, rwis = wis_scaled_relative_skill)
res$all_rwis <- all_scores |> group_by(model, kind) |>
    summarize(cov50 = 100 * mean(cov50), cov95 = 100 * mean(cov95), n = n(), .groups = "drop") |>
    left_join(pw, by = "model") |>
    mutate(source_model = str_remove(model, " \\[conv\\]$"),
           group = case_when(kind == "native" ~ "Native ED forecast",
                             source_model %in% c(primary, partial_dual) ~ "Converted (also forecast ED)",
                             TRUE ~ "Converted (admissions only)")) |>
    arrange(rwis)

# admissions skill (on the admissions target) vs converted ED skill
hosp_truth <- truth |> filter(target == "hosp") |> select(target_end_date, location, observed)
hosp_scores <- hosp_fc |> filter(model %in% conv_models) |>
    inner_join(hosp_truth, by = c("target_end_date", "location")) |>
    as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date", "location", "horizon")) |>
    score(metrics = list(wis = wis))
res$hosp_rwis <- get_pairwise_comparisons(hosp_scores, compare = "model", metric = "wis",
                                          baseline = baseline) |>
    as_tibble() |> distinct(model, rwis_hosp = wis_scaled_relative_skill)
hv <- res$all_rwis |> filter(kind == "converted") |>
    inner_join(res$hosp_rwis, by = c(source_model = "model"))
res$hosp_vs_conv_cor <- cor.test(log(hv$rwis), log(hv$rwis_hosp), method = "spearman", exact = FALSE)

# sensitivity: the simplest mapping (1-week ratio, no added uncertainty)
conv_alt <- convert(hosp_fc |> filter(model %in% conv_models), 1, FALSE, noise = FALSE)
alt_scores <- score_ed(conv_alt |> mutate(model = paste0(model, " [conv]")))
pw_alt <- get_pairwise_comparisons(
    scoringutils:::new_scores(
        data.table::as.data.table(bind_rows(nat_scores |> filter(model %in% primary), alt_scores) |>
                                      select(model, reference_date, target_end_date, location, horizon, wis)),
        metrics = "wis"),
    compare = "model", metric = "wis", baseline = baseline) |>
    as_tibble() |> distinct(model, rwis_alt = wis_scaled_relative_skill)
res$all_rwis <- res$all_rwis |> left_join(pw_alt, by = "model") |>
    left_join(alt_scores |> group_by(model) |>
                  summarize(cov50_alt = 100 * mean(cov50), cov95_alt = 100 * mean(cov95)), by = "model")
ca <- res$all_rwis |> filter(kind == "converted")
res$alt_cor <- cor(log(ca$rwis), log(ca$rwis_alt), method = "spearman")

# =====================================================================================
# 8. Ensembles
# =====================================================================================
designated <- meta |> filter(designated_model, !str_detect(model, "^FluSight-")) |> pull(model)
nat_members <- ed_fc |> filter(model %in% designated)
conv_members_all <- conv_sel |> filter(model %in% designated)
conv_members_raw <- conv_raw |> filter(model %in% designated)
hosp_only <- setdiff(conv_models, ed_models)
res$ens_members <- list(native = sort(unique(nat_members$model)),
                        converted = sort(unique(conv_members_all$model)),
                        converted_hosp_only = sort(intersect(unique(conv_members_all$model), hosp_only)))

med_ens <- function(d, name) {
    d |> group_by(reference_date, target_end_date, location, horizon, quantile_level) |>
        summarize(predicted = median(predicted), n_members = n(), .groups = "drop") |>
        mutate(model = name)
}
E_nat <- med_ens(nat_members, "Native ensemble (rebuilt)")
E_conv <- med_ens(conv_members_all, "Converted ensemble")
E_pool <- med_ens(bind_rows(nat_members, conv_members_all |> filter(model %in% hosp_only)),
                  "Pooled: native + converted admissions-only")
E_pool_raw <- med_ens(bind_rows(nat_members, conv_members_raw |> filter(model %in% hosp_only)),
                      "Pooled (no mapping uncertainty)")
conv_members_alt <- conv_alt |> filter(model %in% designated)
E_conv_alt <- med_ens(conv_members_alt, "Converted ensemble (1-week ratio)")
E_pool_alt <- med_ens(bind_rows(nat_members, conv_members_alt |> filter(model %in% hosp_only)),
                      "Pooled (1-week ratio)")
E_half <- bind_rows(E_nat, E_conv) |>
    group_by(reference_date, target_end_date, location, horizon, quantile_level) |>
    filter(n() == 2) |>
    summarize(predicted = mean(predicted), .groups = "drop") |>
    mutate(model = "50/50: native ensemble + converted ensemble")
res$ens_size <- bind_rows(E_nat, E_conv, E_pool) |> filter(quantile_level == 0.5) |>
    group_by(model) |> summarize(median_members = median(n_members), min = min(n_members),
                                 max = max(n_members))

ens_scores <- bind_rows(
    score_ed(bind_rows(E_nat, E_conv, E_pool, E_pool_raw, E_half, E_conv_alt, E_pool_alt) |>
                 select(-n_members)),
    nat_scores |> filter(model == "FluSight-ensemble") |> mutate(model = "FluSight-ensemble (actual)"),
    conv_scores |> filter(model == "FluSight-ensemble [conv]") |>
        mutate(model = "FluSight admissions ensemble, converted")
)
ens_units <- ens_scores |> count(across(all_of(unit_keys))) |>
    filter(n == n_distinct(ens_scores$model)) |> select(-n)
res$n_ens_units <- nrow(ens_units)
ens_pair <- ens_scores |> semi_join(ens_units, by = unit_keys) |>
    inner_join(base_scores, by = unit_keys) |>
    inner_join(ens_scores |> filter(model == "Native ensemble (rebuilt)") |>
                   select(all_of(unit_keys), wis_enat = wis, wis_log_enat = wis_log), by = unit_keys)
res$ens <- bind_rows(
    ratio_ci(ens_pair, wis, wis_base, "model") |> mutate(metric = "rWIS vs baseline", scale = "natural"),
    ratio_ci(ens_pair, wis_log, wis_log_base, "model") |> mutate(metric = "rWIS vs baseline", scale = "log"),
    ratio_ci(ens_pair, wis, wis_enat, "model") |> mutate(metric = "WIS vs native ensemble", scale = "natural"),
    ratio_ci(ens_pair, wis_log, wis_log_enat, "model") |> mutate(metric = "WIS vs native ensemble", scale = "log")
)
res$ens_cov <- ens_pair |> group_by(model) |>
    summarize(cov50 = 100 * mean(cov50), cov95 = 100 * mean(cov95))
res$ens_h <- ratio_ci(ens_pair, wis, wis_enat, c("model", "horizon"))
res$ens_phase <- ratio_ci(ens_pair |> add_phase(), wis, wis_enat, c("model", "phase"))

# =====================================================================================
# 9. Figures
# =====================================================================================
short <- \(m) m |> str_replace("UGA_flucast-", "UGA-") |> str_replace("LosAlamos-", "LANL-") |>
    str_replace("FluSight-", "FS-") |> str_replace("MOBS-EpyStrain_Flu", "MOBS-EpyStrain") |>
    str_replace("NEU_ISI-FluBcast", "NEU-FluBcast")

# mapping selection on prior seasons
gA <- res$prior_by_d |> mutate(cand = paste0("k = ", k)) |>
    ggplot(aes(d, mean_abs_err, colour = cand, linetype = btype)) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.5) +
    scale_colour_manual(values = c("#2a78d6", "#eb6834", "#1baf7a"), name = "Anchor window") +
    labs(x = "Weeks from anchor to target (d)", y = "Mean |log error| (prior seasons)", linetype = NULL) +
    guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 2))
gB <- b_est |> mutate(cand = paste0("k = ", k)) |>
    ggplot(aes(d, b, colour = cand)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
    geom_line(linewidth = 0.7) + geom_point(size = 1.5) + ylim(0, 1.1) +
    scale_colour_manual(values = c("#2a78d6", "#eb6834", "#1baf7a"), name = NULL) +
    labs(x = "Weeks from anchor to target (d)", y = "Estimated elasticity b") +
    theme(legend.position = "none")
ggsave("figs/p2-mapping.png", plot_grid(gA, gB, rel_widths = c(1.4, 1), labels = c("A", "B")),
       width = 10, height = 4.2, dpi = 200, bg = "white")

# validation scatter: native vs converted rWIS
vs <- res$val_rwis |> filter(variant %in% c("native", sel_variant)) |>
    select(model, kind, est, lo, hi) |>
    pivot_wider(names_from = kind, values_from = c(est, lo, hi))
lim <- range(c(vs$lo_native, vs$hi_native, vs$lo_converted, vs$hi_converted))
gV <- ggplot(vs, aes(est_native, est_converted)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_hline(yintercept = 1, colour = "grey75") + geom_vline(xintercept = 1, colour = "grey75") +
    geom_errorbar(aes(ymin = lo_converted, ymax = hi_converted), width = 0, colour = "grey55") +
    geom_errorbar(aes(xmin = lo_native, xmax = hi_native), width = 0, colour = "grey55", orientation = "y") +
    geom_point(size = 2.5, colour = col_ink) +
    ggrepel::geom_text_repel(aes(label = short(model)), size = 3, seed = 1, min.segment.length = 0) +
    scale_x_log10(limits = lim) + scale_y_log10(limits = lim) + coord_equal() +
    labs(x = "Relative WIS of native ED forecast", y = "Relative WIS of converted admissions forecast")
ggsave("figs/p2-validation.png", gV, width = 6.2, height = 6, dpi = 200, bg = "white")

# penalty by horizon and phase (pooled over models)
gH <- res$penalty_h_pooled |> ggplot(aes(factor(horizon), est)) +
    geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(ymin = lo, ymax = hi), colour = col_conv) +
    labs(x = "Horizon (weeks)", y = "WIS converted / WIS native")
gP <- res$penalty_phase_pooled |> ggplot(aes(phase, est)) +
    geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(ymin = lo, ymax = hi), colour = col_conv) +
    labs(x = "ED epidemic phase", y = NULL)
ggsave("figs/p2-penalty-strata.png", plot_grid(gH, gP, labels = c("A", "B")),
       width = 9, height = 3.8, dpi = 200, bg = "white")

# all models dot plot
ad <- res$all_rwis |> mutate(lab = fct_reorder(short(model), -rwis),
                             group = factor(group, c("Native ED forecast", "Converted (also forecast ED)",
                                                     "Converted (admissions only)")))
gAll <- ggplot(ad, aes(rwis, lab, colour = group, shape = group)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_point(size = 2.4) +
    scale_colour_manual(values = c(col_nat, col_conv, col_conv), name = NULL) +
    scale_shape_manual(values = c(16, 17, 1), name = NULL) +
    scale_x_log10() +
    labs(x = "Relative WIS on the ED target (pairwise, vs native FluSight-baseline)", y = NULL) +
    theme(axis.text.y = element_text(size = 7.5)) + guides(colour = guide_legend(nrow = 1))
ggsave("figs/p2-all-models.png", gAll, width = 8, height = 10, dpi = 200, bg = "white")

# admissions skill vs converted ED skill
gHC <- ggplot(hv, aes(rwis_hosp, rwis, colour = group, shape = group)) +
    geom_hline(yintercept = 1, colour = "grey75") + geom_vline(xintercept = 1, colour = "grey75") +
    geom_point(size = 2.4) +
    scale_colour_manual(values = c(col_conv, col_conv), name = NULL) +
    scale_shape_manual(values = c(17, 1), name = NULL) +
    scale_x_log10() + scale_y_log10() +
    labs(x = "Relative WIS on admissions (own target)", y = "Relative WIS after conversion to ED")
ggsave("figs/p2-hosp-vs-conv.png", gHC, width = 6.5, height = 5.5, dpi = 200, bg = "white")

# ensembles
ge <- res$ens |> filter(scale == "natural") |>
    mutate(lab = fct_reorder(model, -est * (metric == "rWIS vs baseline"), .fun = min)) |>
    ggplot(aes(est, lab)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_pointrange(aes(xmin = lo, xmax = hi), colour = col_ink, size = 0.3) +
    facet_wrap(~metric, scales = "free_x") +
    labs(x = "Ratio of mean WIS (natural scale)", y = NULL)
ggsave("figs/p2-ensembles.png", ge, width = 10, height = 4, dpi = 200, bg = "white")

# the real FluSight NHSN (admissions) ensemble, before and after conversion, next to the
# real FluSight ED ensemble; 1-week-ahead median and 95% interval, example states
ex_states <- c("06", "48", "36", "50")
ex_h <- 1
qq <- c(0.025, 0.5, 0.975)
lab_hosp <- "FluSight admissions ensemble (NHSN)"
lab_conv <- "FluSight admissions ensemble, converted to ED"
lab_ed <- "FluSight ED ensemble (NSSP)"
ex_wide <- function(d, lab) {
    d |> filter(model == "FluSight-ensemble", location %in% ex_states, horizon == ex_h,
                quantile_level %in% qq) |>
        select(target_end_date, location, quantile_level, predicted) |>
        pivot_wider(names_from = quantile_level, values_from = predicted, names_prefix = "q") |>
        mutate(series = lab) |>
        left_join(locs |> select(location, location_name), by = "location")
}
ex_obs <- function(tgt) {
    truth |> filter(target == tgt, location %in% ex_states,
                    between(target_end_date, min(rounds) + 7 * ex_h, max(rounds) + 7 * ex_h)) |>
        left_join(locs |> select(location, location_name), by = "location")
}
ex_cols <- setNames(c(col_conv, col_conv, col_nat), c(lab_hosp, lab_conv, lab_ed))
ex_panel <- function(d, obs, scale_y, ylab, title) {
    ggplot(d, aes(target_end_date)) +
        geom_ribbon(aes(ymin = scale_y * q0.025, ymax = scale_y * q0.975, fill = series), alpha = 0.18) +
        geom_line(aes(y = scale_y * q0.5, colour = series), linewidth = 0.7) +
        geom_point(data = obs, aes(y = scale_y * observed), size = 1, colour = col_ink) +
        facet_wrap(~location_name, nrow = 1, scales = "free_y") +
        scale_colour_manual(values = ex_cols, name = NULL) +
        scale_fill_manual(values = ex_cols, name = NULL) +
        scale_x_date(date_labels = "%b") +
        labs(x = NULL, y = ylab, title = title) +
        theme(plot.title = element_text(size = 11, face = "plain"),
              legend.text = element_text(margin = margin(r = 18)))
}
g_top <- ex_panel(ex_wide(hosp_fc, lab_hosp), ex_obs("hosp"), 1, "Admissions per week",
                  "A. Original admissions forecast (NHSN scale)")
g_bot <- ex_panel(bind_rows(ex_wide(conv_sel, lab_conv), ex_wide(ed_fc, lab_ed)), ex_obs("ed"), 100,
                  "Flu share of ED visits (%)",
                  "B. Same forecast converted to ED, vs the ED ensemble (NSSP scale)")
ggsave("figs/p2-fs-ensembles.png", plot_grid(g_top, g_bot, ncol = 1, align = "v"),
       width = 11, height = 7.5, dpi = 200, bg = "white")

# matching scores for the two real FluSight ensembles by horizon (all 49 jurisdictions)
fs_pair <- conv_scores |> filter(model == "FluSight-ensemble [conv]") |>
    select(all_of(unit_keys), target_end_date, wis_conv = wis, cov50_conv = cov50, cov95_conv = cov95) |>
    inner_join(nat_scores |> filter(model == "FluSight-ensemble") |>
                   select(all_of(unit_keys), wis_ed = wis, cov50_ed = cov50, cov95_ed = cov95),
               by = unit_keys)
res$fs_ens_h <- ratio_ci(fs_pair, wis_conv, wis_ed, "horizon")
res$fs_ens_all <- ratio_ci(fs_pair, wis_conv, wis_ed, character(0))
res$fs_ens_cov <- fs_pair |> summarize(across(starts_with("cov"), \(x) 100 * mean(x)))

saveRDS(res, "data/part2_results.rds")
message("Part 2 done")
print(res$prior_selection)
print(res$oracle_rwis)
print(res$variant_summary, width = Inf)
print(res$val_tau)
print(res$ens |> filter(scale == "natural"), width = Inf)
