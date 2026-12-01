# Part 3: converting NHSN hospital-admission forecasts into NSSP ED-visit forecasts.
#
# Mapping, applied to every quantile of an admission forecast:
#   log(ED_hat + ce) = log(Ebar + ce) + b_d * [log(H_hat + ch) - log(Hbar + ch)]
#   Ebar, Hbar = mean of the last k weeks of ED / admissions as published by the forecast
#   deadline, ending at the latest week both series have (the anchor week a);
#   d = weeks from a to the target week; b_d estimated by d on the 2022-23 to 2024-25 seasons.
# The window k and whether to estimate b_d (vs b_d = 1) are chosen on those prior seasons.
# Converted forecasts are then widened by the prior-season mapping errors (by d and state size).
#
# Evaluation: 2025-26, 49 jurisdictions, horizons 0-3, final data as of 2026-07-08.
# Requires R/00-data.R. Outputs: data/conversion_results.rds, figs/conv-*.png

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
    library(cowplot)
})
dir.create("figs", showWarnings = FALSE)
set.seed(20261117)

ce <- 1e-4        # ED proportion offset (reporting resolution)
ch <- 1           # admissions count offset
big_pop <- 5e6    # state-size tier for mapping uncertainty
baseline <- "FluSight-baseline"
primary <- c("UGA_flucast-INFLAenza", "FluSight-ensemble", "NAU-vulPES", "CMU-TimeSeries",
             "LosAlamos-ThinMint", "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
partial_dual <- c("CU-ensemble", "MOBS-EpyStrain_Flu", "NEU_ISI-FluBcast")   # forecast ED for part of the season
unit_keys <- c("reference_date", "location", "horizon")
res <- list()

# ---- data ----------------------------------------------------------------------------
locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location)
meta <- read_csv("data/model_meta.csv", show_col_types = FALSE)
fc_all <- read_parquet("data/fc_both.parquet")
ed_fc <- fc_all |> filter(target == "ed") |> select(-target)
hosp_fc <- fc_all |> filter(target == "hosp") |> select(-target)
rm(fc_all)
rounds <- sort(unique(ed_fc$reference_date)); n_d <- length(rounds)
qlev <- sort(unique(hosp_fc$quantile_level))
ed_truth <- truth |> filter(target == "ed") |> select(target_end_date, location, observed)

# moving-block bootstrap over forecast dates (4-week blocks), for ensemble CIs
boot_w <- t(replicate(2000, {
    starts <- sample.int(n_d - 3, ceiling(n_d / 4), replace = TRUE)
    tabulate(head(as.vector(outer(0:3, starts, `+`)), n_d), n_d)
}))
ratio_ci <- function(d, num, den, by) {
    d |> mutate(di = match(reference_date, rounds)) |>
        group_by(across(all_of(by)), di) |>
        summarize(num = sum({{ num }}), den = sum({{ den }}), .groups = "drop") |>
        group_by(across(all_of(by))) |>
        summarize(est = sum(num) / sum(den),
                  draws = list({ N <- D <- numeric(n_d); N[di] <- num; D[di] <- den
                  as.vector(boot_w %*% N) / as.vector(boot_w %*% D) }), .groups = "drop") |>
        mutate(lo = map_dbl(draws, quantile, 0.025), hi = map_dbl(draws, quantile, 0.975)) |>
        select(-draws)
}

# =====================================================================================
# 1. Choose the mapping on prior seasons (convert observed admissions, compare with ED)
# =====================================================================================
prior_seasons <- tribble(~season, ~start, ~end,
                         "2022-23", "2022-10-01", "2023-05-31",
                         "2023-24", "2023-10-01", "2024-05-31",
                         "2024-25", "2024-10-01", "2025-05-31") |>
    mutate(across(c(start, end), as.Date))
roll_mean <- \(x, k) as.numeric(stats::filter(x, rep(1 / k, k), sides = 1))
prior <- truth |> pivot_wider(names_from = target, values_from = observed) |>
    left_join(locs |> select(location, population), by = "location") |>
    filter(!is.na(ed), !is.na(hosp)) |>
    cross_join(prior_seasons) |>
    filter(between(target_end_date, start, end)) |>
    group_by(location, season) |>
    arrange(target_end_date, .by_group = TRUE) |>
    mutate(hosp_sm = (lag(hosp) + hosp + lead(hosp)) / 3) |>   # smoothed: stands in for a forecast
    ungroup()
prior_pairs <- map_dfr(1:3, \(k) {
    prior |>
        group_by(location, season) |>
        mutate(Ebar = roll_mean(ed, k), Hbar = roll_mean(hosp, k)) |>
        reframe(map_dfr(1:6, \(dd) tibble(
            population = population, d = dd, Ebar = Ebar, Hbar = Hbar,
            E_t = lead(ed, dd), H_sm = lead(hosp_sm, dd),
            gap_ok = as.integer(lead(target_end_date, dd) - target_end_date) == 7 * dd))) |>
        filter(gap_ok, !is.na(Ebar), !is.na(E_t), !is.na(H_sm)) |>
        mutate(k = k, y = log(E_t + ce) - log(Ebar + ce), x = log(H_sm + ch) - log(Hbar + ch))
})
b_est <- prior_pairs |> group_by(k, d) |> summarize(b = sum(x * y) / sum(x^2), .groups = "drop")
cand_err <- prior_pairs |> left_join(b_est, by = c("k", "d")) |>
    mutate(err_ratio = y - x, err_elastic = y - b * x) |>
    pivot_longer(c(err_ratio, err_elastic), names_to = "btype", names_prefix = "err_", values_to = "err")
sel <- cand_err |> filter(d <= 4) |> group_by(k, btype) |>
    summarize(mean_abs_err = mean(abs(err)), .groups = "drop") |> slice_min(mean_abs_err, n = 1)
k_sel <- sel$k; elastic <- sel$btype == "elastic"
message("Selected mapping: k = ", k_sel, ", ", sel$btype)
res$b_est <- b_est |> filter(k == k_sel)

# mapping-uncertainty quantiles (centred) by d and state size
noise_q <- cand_err |>
    filter(k == k_sel, btype == sel$btype) |>
    mutate(tier = if_else(population >= big_pop, "large", "small")) |>
    group_by(d, tier) |>
    reframe(quantile_level = qlev, e = quantile(err, qlev) - median(err))

# =====================================================================================
# 2. Real-time anchors and the conversion
# =====================================================================================
read_vint <- \(f) read_csv(f, show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location, target_end_date >= as.Date("2025-08-01")) |>
    select(as_of, target_end_date, location, value)
ed_vint <- read_vint("data/ed_vintages.csv")
h_vint <- read_vint("data/hosp_vintages.csv")

# latest release on or before the deadline, skipping a location's release if its series is
# stale (e.g. the 2026-03-04 NHSN file ends in Sept 2025 for LA and MS)
latest_series <- \(v, due) v |> filter(as_of <= due, !is.na(value)) |>
    group_by(as_of, location) |> filter(max(target_end_date) >= as_of - 14) |>
    group_by(location) |> filter(as_of == max(as_of)) |> ungroup()

anchors_for <- function(k) map_dfr(rounds, \(t) {
    E <- latest_series(ed_vint, t - 3); H <- latest_series(h_vint, t - 3)   # due Wednesday
    a <- inner_join(E |> group_by(location) |> summarize(aE = max(target_end_date)),
                    H |> group_by(location) |> summarize(aH = max(target_end_date)), by = "location") |>
        transmute(location, a = pmin(aE, aH))
    win <- \(S, nm) a |> inner_join(S, by = "location", relationship = "many-to-many") |>
        filter(target_end_date <= a, target_end_date > a - 7 * k) |>
        group_by(location, a) |> summarize(!!nm := mean(value), .groups = "drop")
    inner_join(win(E, "Ebar"), win(H, "Hbar"), by = c("location", "a")) |> mutate(reference_date = t)
})

# defaults = the selected mapping; k = 1, ratio = TRUE, noise = FALSE is the simplest alternative
convert <- function(h, k = k_sel, ratio = !elastic, noise = TRUE) {
    out <- h |>
        inner_join(anchors_for(k), by = c("reference_date", "location")) |>
        mutate(d = as.integer(target_end_date - a) / 7,
               b = if (ratio) 1 else b_est$b[b_est$k == k][pmin(d, 6)],
               L = log(Ebar + ce) + b * (log(pmax(predicted, 0) + ch) - log(Hbar + ch)))
    if (noise) {   # widen: combine own spread with prior-season mapping error, on the log scale
        out <- out |>
            left_join(locs |> select(location, population), by = "location") |>
            mutate(tier = if_else(population >= big_pop, "large", "small"), dn = pmin(d, 6)) |>
            left_join(noise_q, by = c(dn = "d", "tier", "quantile_level")) |>
            group_by(model, reference_date, location, horizon) |>
            mutate(m = L[quantile_level == 0.5],
                   L = m + sign(quantile_level - 0.5) * sqrt((L - m)^2 + e^2)) |>
            ungroup()
    }
    out |> mutate(predicted = pmax(exp(L) - ce, 0)) |>
        select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted)
}

score_ed <- function(f) {
    f |> inner_join(ed_truth, by = c("target_end_date", "location")) |>
        as_forecast_quantile(forecast_unit = c("model", "target_end_date", unit_keys)) |>
        score(metrics = list(wis = wis, disp = dispersion_quantile, over = overprediction_quantile,
                             under = underprediction_quantile,
                             cov95 = \(...) interval_coverage(..., interval_range = 95))) |>
        as_tibble()
}

# =====================================================================================
# 3. Same models: own ED forecast vs converted admission forecast
# =====================================================================================
nat_scores <- score_ed(ed_fc |> filter(model %in% primary))
base_scores <- nat_scores |> filter(model == baseline) |> select(all_of(unit_keys), wis_base = wis)

conv_fc <- convert(hosp_fc |> filter(model %in% primary))
val <- bind_rows(nat_scores |> mutate(variant = "native"),
                 score_ed(conv_fc) |> mutate(variant = "converted"),
                 score_ed(convert(hosp_fc |> filter(model %in% primary), noise = FALSE)) |>
                     mutate(variant = "no_widening"))                # sensitivity: skip step 4
complete_units <- val |> count(across(all_of(unit_keys))) |>    # all 8 models, all 3 versions
    filter(n == 3 * length(primary)) |> select(-n)
val <- val |> semi_join(complete_units, by = unit_keys) |> inner_join(base_scores, by = unit_keys)
res$n_complete_units <- nrow(complete_units)

res$val_rwis <- val |> group_by(model, variant) |> summarize(rwis = sum(wis) / sum(wis_base), .groups = "drop")
res$penalty <- res$val_rwis |> pivot_wider(names_from = variant, values_from = rwis) |>
    mutate(penalty = converted / native, penalty_nw = no_widening / native)
res$cov95 <- val |> filter(model != baseline) |> group_by(variant) |> summarize(cov95 = 100 * mean(cov95))
rk <- res$penalty |> filter(model != baseline)
res$val_tau <- cor(rk$native, rk$converted, method = "kendall")
res$components <- val |> filter(variant != "no_widening") |> group_by(model, variant) |>
    summarize(across(c(wis, disp, over, under), mean), .groups = "drop")

# where the loss happens (7 teams): by horizon and by phase of each state's ED season
geo_mean <- \(x) exp(mean(log(x)))
ed_peak <- ed_truth |> filter(between(target_end_date, min(rounds), max(rounds) + 21)) |>
    group_by(location) |> slice_max(observed, n = 1, with_ties = FALSE) |> ungroup() |>
    select(location, peak = target_end_date)
loss <- val |> filter(model != baseline, variant != "no_widening") |>
    select(model, all_of(unit_keys), target_end_date, variant, wis) |>
    pivot_wider(names_from = variant, values_from = wis) |>
    left_join(ed_peak, by = "location") |>
    mutate(phase = case_when(target_end_date < peak - 7 ~ "growth",
                             target_end_date > peak + 7 ~ "decline", TRUE ~ "peak"))
res$loss_horizon <- loss |> group_by(horizon, model) |> summarize(p = sum(converted) / sum(native), .groups = "drop") |>
    group_by(horizon) |> summarize(penalty = geo_mean(p))
res$loss_phase <- loss |> group_by(phase) |> summarize(n = n(), extra = sum(converted - native)) |>
    mutate(share = 100 * extra / sum(extra), pct_n = 100 * n / sum(n))
# converting the OBSERVED admissions (real-time anchors, no widening): drift in the ED:admissions ratio
h_obs <- truth |> filter(target == "hosp") |> select(target_end_date, location, predicted = observed)
res$oracle_month <- complete_units |>
    mutate(target_end_date = reference_date + 7 * horizon, model = "observed", quantile_level = 0.5) |>
    inner_join(h_obs, by = c("target_end_date", "location")) |>
    convert(noise = FALSE) |>
    inner_join(ed_truth, by = c("target_end_date", "location")) |>
    mutate(month = floor_date(target_end_date, "month")) |>
    group_by(month) |>
    summarize(n = n(), bias = 100 * (exp(median(log(predicted + ce) - log(observed + ce))) - 1))

# example for the report: FluSight ensembles, 1 week ahead, eight states
ex_states <- c("06", "48", "36", "50", "12", "17", "53", "08")   # CA, TX, NY, VT, FL, IL, WA, CO
res$example <- bind_rows(conv_fc |> mutate(series = "converted"), ed_fc |> mutate(series = "native")) |>
    filter(model == "FluSight-ensemble", horizon == 1, location %in% ex_states,
           quantile_level %in% c(0.025, 0.5, 0.975)) |>
    select(series, target_end_date, location, quantile_level, predicted) |>
    pivot_wider(names_from = quantile_level, values_from = predicted, names_prefix = "q") |>
    left_join(locs |> select(location, location_name), by = "location")
res$example_obs <- ed_truth |>
    filter(location %in% ex_states, between(target_end_date, min(rounds) + 7, max(rounds) + 7)) |>
    left_join(locs |> select(location, location_name), by = "location")

# =====================================================================================
# 4. All admission models with >= 75% of forecasts, converted
# =====================================================================================
conv_models <- hosp_fc |> distinct(model, reference_date, location, horizon) |> count(model) |>
    filter(n >= 0.75 * n_d * 4 * 49,
           !str_detect(model, "^FluSight-") | model %in% c("FluSight-ensemble", baseline)) |>
    pull(model)
res$n_conv_models <- length(conv_models)
conv_sel <- convert(hosp_fc |> filter(model %in% conv_models))
conv_scores <- score_ed(conv_sel |> mutate(model = paste0(model, " [conv]")))

all_scores <- bind_rows(nat_scores |> mutate(kind = "native"), conv_scores |> mutate(kind = "converted"))
pairwise_rwis <- \(s) get_pairwise_comparisons(
    scoringutils:::new_scores(data.table::as.data.table(s |> select(model, all_of(unit_keys), wis)), metrics = "wis"),
    compare = "model", metric = "wis", baseline = baseline) |>
    as_tibble() |> distinct(model, rwis = wis_scaled_relative_skill)
res$all_rwis <- all_scores |> distinct(model, kind) |>
    left_join(pairwise_rwis(all_scores), by = "model") |>
    mutate(source_model = str_remove(model, " \\[conv\\]$"),
           group = case_when(kind == "native" ~ "Native ED forecast",
                             source_model %in% c(primary, partial_dual) ~ "Converted (also forecast ED)",
                             TRUE ~ "Converted (admissions only)")) |>
    arrange(rwis)

# does admissions skill predict converted ED skill?
hosp_rwis <- hosp_fc |> filter(model %in% conv_models) |>
    inner_join(truth |> filter(target == "hosp") |> select(-target), by = c("target_end_date", "location")) |>
    as_forecast_quantile(forecast_unit = c("model", "target_end_date", unit_keys)) |>
    score(metrics = list(wis = wis)) |>
    pairwise_rwis() |> rename(rwis_hosp = rwis)
hv <- res$all_rwis |> filter(kind == "converted") |> inner_join(hosp_rwis, by = c(source_model = "model"))
res$hosp_vs_conv_cor <- cor(hv$rwis, hv$rwis_hosp, method = "spearman")

# FluSight admissions ensemble, converted, vs the FluSight ED ensemble (all 49 jurisdictions)
fs <- conv_scores |> filter(model == "FluSight-ensemble [conv]") |>
    select(all_of(unit_keys), wis_conv = wis, cov95_conv = cov95) |>
    inner_join(nat_scores |> filter(model == "FluSight-ensemble") |>
                   select(all_of(unit_keys), wis_ed = wis, cov95_ed = cov95), by = unit_keys)
res$fs_ens <- fs |> summarize(ratio = sum(wis_conv) / sum(wis_ed),
                              cov95_conv = 100 * mean(cov95_conv), cov95_ed = 100 * mean(cov95_ed))
fs_nw <- score_ed(convert(hosp_fc |> filter(model == "FluSight-ensemble"), noise = FALSE)) |>
    inner_join(fs |> select(all_of(unit_keys), wis_ed), by = unit_keys)
res$fs_ens_nw <- fs_nw |> summarize(ratio = sum(wis) / sum(wis_ed), cov95_conv = 100 * mean(cov95))

# =====================================================================================
# 5. Ensembles with converted members (median of designated models)
# =====================================================================================
designated <- meta |> filter(designated_model, !str_detect(model, "^FluSight-")) |> pull(model)
hosp_only <- setdiff(conv_models, unique(ed_fc$model))
nat_members <- ed_fc |> filter(model %in% designated)
med_ens <- \(d, name) d |> group_by(reference_date, target_end_date, location, horizon, quantile_level) |>
    summarize(predicted = median(predicted), .groups = "drop") |> mutate(model = name)
conv_alt <- convert(hosp_fc |> filter(model %in% intersect(designated, hosp_only)), k = 1, ratio = TRUE, noise = FALSE)
conv_sel_nw <- convert(hosp_fc |> filter(model %in% intersect(designated, hosp_only)), noise = FALSE)
E_nat <- med_ens(nat_members, "native")
E_conv <- med_ens(conv_sel |> filter(model %in% designated), "Converted ensemble on its own")
ens <- bind_rows(
    E_nat, E_conv,
    med_ens(bind_rows(nat_members, conv_sel |> filter(model %in% intersect(designated, hosp_only))),
            "Add converted models to the ED ensemble"),
    med_ens(bind_rows(nat_members, conv_sel_nw), "Add converted models without widening"),
    med_ens(bind_rows(nat_members, conv_alt), "Add converted models (simpler 1-week ratio mapping)"),
    bind_rows(E_nat, E_conv) |> group_by(reference_date, target_end_date, location, horizon, quantile_level) |>
        filter(n() == 2) |> summarize(predicted = mean(predicted), .groups = "drop") |>
        mutate(model = "Average the ED and converted ensembles 50/50")
) |> score_ed()
ens_units <- ens |> count(across(all_of(unit_keys))) |> filter(n == n_distinct(ens$model)) |> select(-n)
res$ens <- ens |> semi_join(ens_units, by = unit_keys) |>
    inner_join(ens |> filter(model == "native") |> select(all_of(unit_keys), wis_nat = wis), by = unit_keys) |>
    filter(model != "native") |>
    ratio_ci(wis, wis_nat, "model")

saveRDS(res, "data/conversion_results.rds")
print(res[c("b_est", "penalty", "cov95", "val_tau", "fs_ens", "fs_ens_nw", "ens")])

# =====================================================================================
# Figures
# =====================================================================================
col_nat <- "#2a78d6"; col_conv <- "#eb6834"; col_grey <- "#8a8a8a"; col_ink <- "#1a1a1a"
theme_set(theme_half_open(font_size = 12) + background_grid(major = "x", colour.major = "grey90") +
              theme(legend.position = "top", legend.justification = "left",
                    plot.title.position = "plot", strip.background = element_blank(),
                    strip.text = element_text(face = "bold"),
                    plot.title = element_text(size = 13, face = "bold"),
                    legend.text = element_text(margin = margin(r = 16))))
short <- \(m) m |> str_replace("^UGA_flucast-", "UGA-") |> str_replace("^LosAlamos-", "LANL-") |>
    str_replace("^FluSight-", "FluSight ") |> str_remove(" \\[conv\\]$")
save <- \(p, f, w, h) ggsave(file.path("figs", f), p, width = w, height = h, dpi = 200, bg = "white")

# ---- What a converted forecast looks like ----
ex_cols <- c("Admissions ensemble, converted to ED" = col_conv, "ED ensemble (submitted)" = col_nat)
p <- res$example |>
    mutate(series = recode(series, converted = names(ex_cols)[1], native = names(ex_cols)[2])) |>
    ggplot(aes(target_end_date)) +
    geom_ribbon(aes(ymin = 100 * q0.025, ymax = 100 * q0.975, fill = series), alpha = 0.15) +
    geom_line(aes(y = 100 * q0.5, colour = series), linewidth = 0.8) +
    geom_point(data = res$example_obs, aes(y = 100 * observed), size = 1.1, colour = col_ink) +
    facet_wrap(~location_name, nrow = 2, scales = "free_y") +
    scale_colour_manual(values = ex_cols, name = NULL) + scale_fill_manual(values = ex_cols, name = NULL) +
    scale_x_date(date_labels = "%b") +
    labs(x = NULL, y = "Flu share of ED visits (%)",
         subtitle = "1-week-ahead median (line) and 95% interval (band); dots are the observed values") +
    background_grid(major = "y", colour.major = "grey90")
save(p, "conv-example.png", 11, 6.5)

# ---- Same models: own ED vs converted ----
own <- "Own ED forecast"; cnv <- "Converted"; cnw <- "Converted, no widening"
p <- res$penalty |> mutate(name = fct_reorder(short(model), -native)) |>
    ggplot(aes(y = name)) +
    geom_vline(xintercept = 1, colour = col_grey, linetype = "22") +
    geom_segment(aes(x = native, xend = pmax(converted, no_widening), yend = name), colour = "grey80", linewidth = 1.2) +
    geom_point(aes(x = no_widening, colour = cnw), size = 3.2, shape = 21, fill = "white", stroke = 1.3) +
    geom_point(aes(x = native, colour = own), size = 3.5) +
    geom_point(aes(x = converted, colour = cnv), size = 3.5) +
    geom_text(aes(x = pmax(native, converted, no_widening) + 0.03, label = sprintf("%+.0f%%", 100 * (penalty - 1))),
              hjust = 0, size = 3.6, colour = "grey25") +
    scale_colour_manual(values = setNames(c(col_nat, col_conv, col_conv), c(own, cnv, cnw)),
                        breaks = c(own, cnv, cnw), name = NULL) +
    guides(colour = guide_legend(override.aes = list(shape = c(16, 16, 21)))) +
    scale_x_continuous(limits = c(0.6, 1.38), breaks = seq(0.6, 1.3, 0.1)) +
    labs(x = "Relative WIS on ED (lower is better; 1 = FluSight baseline)", y = NULL)
save(p, "conv-same-models.png", 9, 4.6)

# ---- Leaderboard: submitted ED forecasts and converted admission-only models ----
sub <- "Submitted ED forecast"; aoc <- "Admissions-only model, converted"
p <- res$all_rwis |> filter(group != "Converted (also forecast ED)") |>
    mutate(name = fct_reorder(short(model), -rwis), grp = if_else(kind == "native", sub, aoc)) |>
    ggplot(aes(rwis, name, colour = grp)) +
    geom_vline(xintercept = 1, colour = col_grey, linetype = "22") +
    geom_segment(aes(x = 0.6, xend = rwis, yend = name), linewidth = 0.4, alpha = 0.35) +
    geom_point(size = 2.8) +
    scale_colour_manual(values = setNames(c(col_nat, col_conv), c(sub, aoc)), breaks = c(sub, aoc), name = NULL) +
    scale_x_continuous(limits = c(0.6, NA), expand = expansion(mult = c(0, 0.03))) +
    labs(x = "Relative WIS on ED (lower is better; 1 = FluSight baseline)", y = NULL) +
    theme(axis.text.y = element_text(size = 10))
save(p, "conv-leaderboard.png", 8.5, 9)

# ---- Ensembles ----
ens_ord <- c("Add converted models to the ED ensemble", "Add converted models without widening",
             "Average the ED and converted ensembles 50/50",
             "Add converted models (simpler 1-week ratio mapping)", "Converted ensemble on its own")
p <- res$ens |> mutate(name = factor(model, rev(ens_ord)), across(c(est, lo, hi), \(x) 100 * (x - 1))) |>
    ggplot(aes(est, name)) +
    geom_vline(xintercept = 0, colour = col_ink) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.18, colour = "grey45", orientation = "y") +
    geom_point(size = 3.5, colour = col_conv) +
    geom_text(aes(label = sprintf("%+.0f%%", est)), vjust = -1.1, size = 3.6, colour = "grey20") +
    scale_x_continuous(limits = c(-5, 48)) +
    labs(x = "% worse than the submitted ED ensemble (95% CI)", y = NULL)
save(p, "conv-ensembles.png", 9, 4.2)

# ---- WIS components: own ED forecast vs converted, per model ----
pooled_lab <- "All 7 teams (pooled)"
cmp <- bind_rows(res$components,
                 res$components |> filter(model != baseline) |> group_by(variant) |>
                     summarize(across(c(wis, disp, over, under), mean)) |> mutate(model = pooled_lab)) |>
    group_by(model) |> mutate(across(c(wis, disp, over, under), \(x) 100 * x / wis[variant == "native"])) |>
    ungroup()
ord <- cmp |> filter(variant == "converted", model != pooled_lab) |> arrange(wis) |> pull(model)
cmp <- cmp |> mutate(name = factor(if_else(model == pooled_lab, model, short(model)), c(short(ord), pooled_lab)),
                     forecast = factor(recode(variant, native = "Own ED", converted = "Converted"),
                                       c("Converted", "Own ED")))
comp_cols <- c(Dispersion = "#a3acb9", Overprediction = "#c8553d", Underprediction = "#2e8b8b")
long <- cmp |> pivot_longer(c(disp, over, under), names_to = "component", values_to = "pct") |>
    mutate(component = factor(recode(component, disp = "Dispersion", over = "Overprediction",
                                     under = "Underprediction"), names(comp_cols)))
pa <- ggplot(long, aes(pct, forecast, fill = component)) +
    geom_col(width = 0.75, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
    geom_text(data = cmp, aes(wis, forecast, label = sprintf("%.0f", wis)), inherit.aes = FALSE,
              hjust = -0.2, size = 3.2, colour = "grey25") +
    facet_grid(name ~ ., switch = "y") +
    scale_fill_manual(values = comp_cols, name = NULL) +
    scale_x_continuous(limits = c(0, 150), breaks = seq(0, 150, 25), expand = expansion(mult = c(0, 0.01))) +
    labs(x = "Mean WIS (own ED forecast = 100)", y = NULL, title = "A. WIS split into its three parts") +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
          panel.spacing.y = unit(2, "pt"), axis.text.y = element_text(size = 9, colour = "grey35"),
          legend.text = element_text(margin = margin(r = 14)))
pb <- long |> select(name, component, forecast, pct) |>
    pivot_wider(names_from = forecast, values_from = pct) |>
    ggplot(aes(Converted - `Own ED`, component, fill = component)) +
    geom_vline(xintercept = 0, colour = col_ink) +
    geom_col(width = 0.7) +
    facet_grid(name ~ ., switch = "y") +
    scale_fill_manual(values = comp_cols, guide = "none") +
    scale_y_discrete(limits = rev(names(comp_cols))) +
    labs(x = "Change after converting (points, own ED WIS = 100)", y = NULL, title = "B. What changed") +
    theme(strip.text.y.left = element_blank(), panel.spacing.y = unit(2, "pt"),
          axis.text.y = element_text(size = 9, colour = "grey35"), legend.position = "none")
p <- plot_grid(get_legend(pa),
               plot_grid(pa + theme(legend.position = "none"), pb, nrow = 1, rel_widths = c(1.35, 1),
                         align = "h", axis = "tb"),
               ncol = 1, rel_heights = c(0.05, 1))
save(p, "conv-components.png", 12, 9)
message("Conversion done")
