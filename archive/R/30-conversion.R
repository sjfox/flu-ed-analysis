# Part 3: converting NHSN hospital-admission forecasts into NSSP ED-visit forecasts.
#
# Mapping (1-week plain ratio), applied to every quantile of an admission forecast:
#   ED_hat = (E_a + ce) * (H_hat + ch) / (H_a + ch) - ce
#   a = the latest week both series have in the data published by the forecast deadline
#   (the anchor week); E_a, H_a = ED and admissions in week a. ED is assumed to change by
#   the same proportion as admissions. No settings are fitted and no widening is applied.
#
# Anchor values come from one of two sources, on the same anchor week a:
#   real-time: as published by the forecast deadline (what a forecaster could have used)
#   final:     the final data (2026-07-08), i.e. with all later revisions filled in
#
# Evaluation: 2025-26, 49 jurisdictions (no Missouri or Wyoming), horizons 0-3, final data as of
# 2026-07-08. Forecasts from anchor weeks whose first-reported admissions were under 10% of
# the final value (reporting failures) are not scored.
# Requires R/00-data.R. Outputs: data/conversion_results.rds, archive/figs/conv-*.png

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
    library(cowplot)
})
dir.create("archive/figs", showWarnings = FALSE)
set.seed(20261117)

ce <- 1e-4        # ED proportion offset (reporting resolution), avoids dividing by zero
ch <- 1           # admissions count offset
baseline <- "FluSight-baseline"
primary <- c("UGA_flucast-INFLAenza", "FluSight-ensemble", "NAU-vulPES", "CMU-TimeSeries",
             "LosAlamos-ThinMint", "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
partial_dual <- c("CU-ensemble", "MOBS-EpyStrain_Flu", "NEU_ISI-FluBcast")   # forecast ED for part of the season
unit_keys <- c("reference_date", "location", "horizon")
anchor_lab <- c(rt = "real-time", final = "final")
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
# 1. Anchors and the conversion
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

# real-time anchors: the latest week both series have at the deadline (Wednesday), and
# its values as published then
anchors_rt <- map_dfr(rounds, \(t) {
    E <- latest_series(ed_vint, t - 3); H <- latest_series(h_vint, t - 3)
    a <- inner_join(E |> group_by(location) |> summarize(aE = max(target_end_date)),
                    H |> group_by(location) |> summarize(aH = max(target_end_date)), by = "location") |>
        transmute(location, a = pmin(aE, aH))
    at_a <- \(S, nm) a |> inner_join(S |> select(location, target_end_date, value),
                                     by = c("location", a = "target_end_date")) |> rename(!!nm := value)
    inner_join(at_a(E, "E_a"), at_a(H, "H_a"), by = c("location", "a")) |> mutate(reference_date = t)
})
# final anchors: same anchor weeks, final values
anchors_final <- anchors_rt |> select(reference_date, location, a) |>
    inner_join(truth |> filter(target == "ed") |> select(location, a = target_end_date, E_a = observed),
               by = c("location", "a")) |>
    inner_join(truth |> filter(target == "hosp") |> select(location, a = target_end_date, H_a = observed),
               by = c("location", "a"))
stopifnot(nrow(anchors_final) == nrow(anchors_rt))
anchors <- list(rt = anchors_rt, final = anchors_final)
anchor_cmp <- inner_join(anchors_rt, anchors_final, by = c("reference_date", "location", "a"),
                         suffix = c("_rt", "_final")) |>
    mutate(h_ratio = (H_a_rt + ch) / (H_a_final + ch))
res$anchor_shift <- anchor_cmp |>
    summarize(n = n(), ed = 100 * median((E_a_final + ce) / (E_a_rt + ce) - 1),
              hosp = 100 * median((H_a_final + ch) / (H_a_rt + ch) - 1),
              n_hosp_below_half = sum(h_ratio < 0.5), n_hosp_below_75 = sum(h_ratio < 0.75))
# Reporting failures: anchor weeks whose first-reported admissions were under 10% of the
# final value (in 2025-26, two Alabama weeks). Forecasts made from these anchors are not
# scored, for any model or forecast (ED forecasts included), throughout Part 3.
failed_cut <- 0.10
failed <- anchor_cmp |> filter(h_ratio < failed_cut) |> select(reference_date, location)
res$failed <- anchor_cmp |> filter(h_ratio < failed_cut) |>
    left_join(locs |> select(location, location_name), by = "location") |>
    select(reference_date, location_name, a, H_a_rt, H_a_final, h_ratio)
res$failed_cut <- failed_cut
res$next_lowest_ratio <- min(anchor_cmp$h_ratio[anchor_cmp$h_ratio >= failed_cut])

convert <- function(h, anchor = "rt") {
    h |> inner_join(anchors[[anchor]], by = c("reference_date", "location")) |>
        mutate(predicted = pmax((E_a + ce) * (pmax(predicted, 0) + ch) / (H_a + ch) - ce, 0)) |>
        select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted)
}

score_ed <- function(f, drop_failed = TRUE) {
    if (drop_failed) f <- f |> anti_join(failed, by = c("reference_date", "location"))
    f |> inner_join(ed_truth, by = c("target_end_date", "location")) |>
        as_forecast_quantile(forecast_unit = c("model", "target_end_date", unit_keys)) |>
        score(metrics = list(wis = wis, disp = dispersion_quantile, over = overprediction_quantile,
                             under = underprediction_quantile,
                             cov95 = \(...) interval_coverage(..., interval_range = 95))) |>
        as_tibble()
}

# =====================================================================================
# 2. Same models: own ED forecast vs converted admission forecast (both anchors)
# =====================================================================================
nat_scores <- score_ed(ed_fc |> filter(model %in% primary))
base_scores <- nat_scores |> filter(model == baseline) |> select(all_of(unit_keys), wis_base = wis)

conv_fc <- list()
conv_fc$rt <- convert(hosp_fc |> filter(model %in% primary), "rt")
conv_fc$final <- convert(hosp_fc |> filter(model %in% primary), "final")
val <- bind_rows(nat_scores |> mutate(variant = "native"),
                 score_ed(conv_fc$rt) |> mutate(variant = "rt"),
                 score_ed(conv_fc$final) |> mutate(variant = "final"))
complete_units <- val |> count(across(all_of(unit_keys))) |>    # all 8 models, all 3 versions
    filter(n == 3 * length(primary)) |> select(-n)
val <- val |> semi_join(complete_units, by = unit_keys) |> inner_join(base_scores, by = unit_keys)
res$n_complete_units <- nrow(complete_units)

res$val_rwis <- val |> group_by(model, variant) |> summarize(rwis = sum(wis) / sum(wis_base), .groups = "drop")
res$penalty <- res$val_rwis |> pivot_wider(names_from = variant, values_from = rwis) |>
    mutate(penalty = rt / native, penalty_final = final / native)
# the same comparison including the forecasts made from the failed anchors
val_all <- bind_rows(score_ed(ed_fc |> filter(model %in% primary), FALSE) |> mutate(variant = "native"),
                     score_ed(conv_fc$rt, FALSE) |> mutate(variant = "rt"),
                     score_ed(conv_fc$final, FALSE) |> mutate(variant = "final"))
val_all <- val_all |> semi_join(val_all |> count(across(all_of(unit_keys))) |> filter(n == 3 * length(primary)),
                                by = unit_keys) |>
    inner_join(val_all |> filter(model == baseline, variant == "native") |>
                   select(all_of(unit_keys), wis_base = wis), by = unit_keys)
res$n_units_all <- n_distinct(paste(val_all$reference_date, val_all$location, val_all$horizon))
res$penalty_all <- val_all |> group_by(model, variant) |>
    summarize(rwis = sum(wis) / sum(wis_base), .groups = "drop") |>
    pivot_wider(names_from = variant, values_from = rwis) |>
    mutate(penalty = rt / native, penalty_final = final / native)
rka <- res$penalty_all |> filter(model != baseline)
res$val_tau_all <- cor(rka$native, rka$rt, method = "kendall")
res$cov95 <- val |> filter(model != baseline) |> group_by(variant) |> summarize(cov95 = 100 * mean(cov95))
rk <- res$penalty |> filter(model != baseline)
res$val_tau <- c(rt = cor(rk$native, rk$rt, method = "kendall"), final = cor(rk$native, rk$final, method = "kendall"))
res$components <- val |> group_by(model, variant) |>
    summarize(across(c(wis, disp, over, under), mean), .groups = "drop")

# where the loss happens (7 teams): by horizon and by phase of each state's ED season
geo_mean <- \(x) exp(mean(log(x)))
ed_peak <- ed_truth |> filter(between(target_end_date, min(rounds), max(rounds) + 21)) |>
    group_by(location) |> slice_max(observed, n = 1, with_ties = FALSE) |> ungroup() |>
    select(location, peak = target_end_date)
loss <- val |> filter(model != baseline) |>
    select(model, all_of(unit_keys), target_end_date, variant, wis) |>
    pivot_wider(names_from = variant, values_from = wis) |>
    left_join(ed_peak, by = "location") |>
    mutate(phase = case_when(target_end_date < peak - 7 ~ "growth",
                             target_end_date > peak + 7 ~ "decline", TRUE ~ "peak")) |>
    pivot_longer(c(rt, final), names_to = "anchor", values_to = "converted")
res$loss_horizon <- loss |> group_by(anchor, horizon, model) |>
    summarize(p = sum(converted) / sum(native), .groups = "drop") |>
    group_by(anchor, horizon) |> summarize(penalty = geo_mean(p), .groups = "drop")
res$loss_phase <- loss |> group_by(anchor, phase, model) |>
    summarize(n = n(), p = sum(converted) / sum(native), .groups = "drop") |>
    group_by(anchor, phase) |> summarize(n = sum(n) / n_distinct(model), penalty = geo_mean(p), .groups = "drop") |>
    group_by(anchor) |> mutate(pct_n = 100 * n / sum(n)) |> ungroup()
# converting the OBSERVED admissions (a perfect admission forecast): drift in the ED:admissions ratio
h_obs <- truth |> filter(target == "hosp") |> select(target_end_date, location, predicted = observed)
obs_units <- complete_units |>
    mutate(target_end_date = reference_date + 7 * horizon, model = "observed", quantile_level = 0.5) |>
    inner_join(h_obs, by = c("target_end_date", "location"))
res$oracle_month <- map_dfr(names(anchor_lab), \(an) convert(obs_units, an) |> mutate(anchor = an)) |>
    anti_join(failed, by = c("reference_date", "location")) |>
    inner_join(ed_truth, by = c("target_end_date", "location")) |>
    mutate(month = floor_date(target_end_date, "month")) |>
    group_by(anchor, month) |>
    summarize(n = n(), bias = 100 * (exp(median(log(predicted + ce) - log(observed + ce))) - 1), .groups = "drop")

# example for the report: FluSight ensembles, 1 week ahead, eight states
ex_states <- c("06", "48", "36", "50", "12", "17", "53", "08")   # CA, TX, NY, VT, FL, IL, WA, CO
res$example <- bind_rows(conv_fc$rt |> mutate(series = "rt"), conv_fc$final |> mutate(series = "final"),
                         ed_fc |> mutate(series = "native")) |>
    filter(model == "FluSight-ensemble", horizon == 1, location %in% ex_states,
           quantile_level %in% c(0.025, 0.5, 0.975)) |>
    select(series, target_end_date, location, quantile_level, predicted) |>
    pivot_wider(names_from = quantile_level, values_from = predicted, names_prefix = "q") |>
    left_join(locs |> select(location, location_name), by = "location")
res$example_obs <- ed_truth |>
    filter(location %in% ex_states, between(target_end_date, min(rounds) + 7, max(rounds) + 7)) |>
    left_join(locs |> select(location, location_name), by = "location")

# =====================================================================================
# 3. All admission models with >= 75% of forecasts, converted (real-time anchors)
# =====================================================================================
conv_models <- hosp_fc |> distinct(model, reference_date, location, horizon) |> count(model) |>
    filter(n >= 0.75 * n_d * 4 * 49,
           !str_detect(model, "^FluSight-") | model %in% c("FluSight-ensemble", baseline)) |>
    pull(model)
res$n_conv_models <- length(conv_models)
conv_sel <- convert(hosp_fc |> filter(model %in% conv_models), "rt")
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
# the same leaderboard on the log scale (log(x + c), with Part 2's ED offset c)
ed_off <- readRDS("data/cross_target_results.rds")$log_offsets[["ed"]]
score_ed_log <- \(f) f |> anti_join(failed, by = c("reference_date", "location")) |>
    inner_join(ed_truth, by = c("target_end_date", "location")) |>
    mutate(predicted = log(predicted + ed_off), observed = log(observed + ed_off)) |>
    as_forecast_quantile(forecast_unit = c("model", "target_end_date", unit_keys)) |>
    score(metrics = list(wis = wis)) |> as_tibble()
all_scores_log <- bind_rows(score_ed_log(ed_fc |> filter(model %in% primary)) |> mutate(kind = "native"),
                            score_ed_log(conv_sel |> mutate(model = paste0(model, " [conv]"))) |> mutate(kind = "converted"))
res$all_rwis_log <- res$all_rwis |> select(-rwis) |>
    left_join(pairwise_rwis(all_scores_log), by = "model") |> arrange(rwis)

# does admissions skill predict converted ED skill?
hosp_rwis <- hosp_fc |> filter(model %in% conv_models) |>
    inner_join(truth |> filter(target == "hosp") |> select(-target), by = c("target_end_date", "location")) |>
    as_forecast_quantile(forecast_unit = c("model", "target_end_date", unit_keys)) |>
    score(metrics = list(wis = wis)) |>
    pairwise_rwis() |> rename(rwis_hosp = rwis)
hv <- res$all_rwis |> filter(kind == "converted") |> inner_join(hosp_rwis, by = c(source_model = "model"))
res$hosp_vs_conv_cor <- cor(hv$rwis, hv$rwis_hosp, method = "spearman")

# FluSight admissions ensemble, converted, vs the FluSight ED ensemble (all 49 jurisdictions)
fs_ed <- nat_scores |> filter(model == "FluSight-ensemble") |> select(all_of(unit_keys), wis_ed = wis, cov95_ed = cov95)
res$fs_ens <- map_dfr(names(anchor_lab), \(an)
    score_ed(convert(hosp_fc |> filter(model == "FluSight-ensemble"), an)) |>
        inner_join(fs_ed, by = unit_keys) |>
        summarize(ratio = sum(wis) / sum(wis_ed), cov95_conv = 100 * mean(cov95), cov95_ed = 100 * mean(cov95_ed)) |>
        mutate(anchor = an))

# =====================================================================================
# 4. Ensembles with converted members (median of designated models)
# =====================================================================================
designated <- meta |> filter(designated_model, !str_detect(model, "^FluSight-")) |> pull(model)
hosp_only <- setdiff(conv_models, unique(ed_fc$model))
nat_members <- ed_fc |> filter(model %in% designated)
med_ens <- \(d, name) d |> group_by(reference_date, target_end_date, location, horizon, quantile_level) |>
    summarize(predicted = median(predicted), .groups = "drop") |> mutate(model = name)
conv_final_members <- convert(hosp_fc |> filter(model %in% intersect(designated, hosp_only)), "final")
E_nat <- med_ens(nat_members, "native")
E_conv <- med_ens(conv_sel |> filter(model %in% designated), "Converted ensemble on its own")
ens <- bind_rows(
    E_nat, E_conv,
    med_ens(bind_rows(nat_members, conv_sel |> filter(model %in% intersect(designated, hosp_only))),
            "Add converted models to the ED ensemble"),
    med_ens(bind_rows(nat_members, conv_final_members), "Add converted models (final anchors)"),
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
print(res[c("anchor_shift", "penalty", "cov95", "val_tau", "fs_ens", "loss_horizon", "loss_phase", "ens")])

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
save <- \(p, f, w, h) ggsave(file.path("archive/figs", f), p, width = w, height = h, dpi = 200, bg = "white")

# ---- What a converted forecast looks like ----
ex_cols <- c("ED ensemble (submitted)" = col_nat,
             "Admissions ensemble, converted (real-time anchors)" = col_conv,
             "Admissions ensemble, converted (final anchors)" = col_ink)
ex <- res$example |>
    mutate(series = recode(series, native = names(ex_cols)[1], rt = names(ex_cols)[2], final = names(ex_cols)[3]),
           series = factor(series, names(ex_cols)))
p <- ggplot(ex, aes(target_end_date)) +
    geom_ribbon(data = filter(ex, series != names(ex_cols)[3]),
                aes(ymin = 100 * q0.025, ymax = 100 * q0.975, fill = series), alpha = 0.15) +
    geom_line(aes(y = 100 * q0.5, colour = series, linetype = series), linewidth = 0.8) +
    geom_point(data = res$example_obs, aes(y = 100 * observed), size = 1.1, colour = col_ink) +
    facet_wrap(~location_name, nrow = 2, scales = "free_y") +
    scale_colour_manual(values = ex_cols, name = NULL) + scale_fill_manual(values = ex_cols, name = NULL, guide = "none") +
    scale_linetype_manual(values = c("solid", "solid", "22"), name = NULL) +
    guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
    scale_x_date(date_labels = "%b") +
    labs(x = NULL, y = "Flu share of ED visits (%)",
         subtitle = "1-week-ahead median (line) and 95% interval (band); dots are the observed values") +
    background_grid(major = "y", colour.major = "grey90")
save(p, "conv-example.png", 11, 7)

# ---- Same models: own ED vs converted (real-time and final anchors) ----
own <- "Own ED forecast"; cnv <- "Converted (real-time anchors)"; cfn <- "Converted (final anchors)"
p <- res$penalty |> mutate(name = fct_reorder(short(model), -native)) |>
    ggplot(aes(y = name)) +
    geom_vline(xintercept = 1, colour = col_grey, linetype = "22") +
    geom_segment(aes(x = pmin(native, rt, final), xend = pmax(native, rt, final), yend = name),
                 colour = "grey80", linewidth = 1.2) +
    geom_point(aes(x = final, colour = cfn), size = 3.2, shape = 21, fill = "white", stroke = 1.3) +
    geom_point(aes(x = native, colour = own), size = 3.5) +
    geom_point(aes(x = rt, colour = cnv), size = 3.5) +
    geom_text(aes(x = pmax(native, rt, final) + 0.03,
                  label = sprintf("%+.0f%% / %+.0f%%", 100 * (penalty - 1), 100 * (penalty_final - 1))),
              hjust = 0, size = 3.4, colour = "grey25") +
    scale_colour_manual(values = setNames(c(col_nat, col_conv, col_conv), c(own, cnv, cfn)),
                        breaks = c(own, cnv, cfn), name = NULL) +
    guides(colour = guide_legend(override.aes = list(shape = c(16, 16, 21)))) +
    scale_x_continuous(limits = c(0.6, 1.45), breaks = seq(0.6, 1.3, 0.1)) +
    labs(x = "Relative WIS on ED (lower is better; 1 = FluSight baseline)", y = NULL)
save(p, "conv-same-models.png", 9.5, 4.6)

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
ens_ord <- c("Add converted models to the ED ensemble", "Add converted models (final anchors)",
             "Average the ED and converted ensembles 50/50", "Converted ensemble on its own")
ens_rng <- 100 * (range(c(res$ens$lo, res$ens$hi)) - 1)
p <- res$ens |> mutate(name = factor(model, rev(ens_ord)), across(c(est, lo, hi), \(x) 100 * (x - 1))) |>
    ggplot(aes(est, name)) +
    geom_vline(xintercept = 0, colour = col_ink) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.18, colour = "grey45", orientation = "y") +
    geom_point(size = 3.5, colour = col_conv) +
    geom_text(aes(label = sprintf("%+.0f%%", est)), vjust = -1.1, size = 3.6, colour = "grey20") +
    scale_x_continuous(limits = c(min(-5, floor(ens_rng[1]) - 2), ceiling(ens_rng[2]) + 3)) +
    labs(x = "% worse than the submitted ED ensemble (95% CI)", y = NULL)
save(p, "conv-ensembles.png", 9, 3.8)

# ---- WIS components: own ED forecast vs converted, per model ----
pooled_lab <- "All 7 teams (pooled)"
fc_lev <- c(native = "Own ED", rt = "Converted, real-time anchors", final = "Converted, final anchors")
cmp <- bind_rows(res$components,
                 res$components |> filter(model != baseline) |> group_by(variant) |>
                     summarize(across(c(wis, disp, over, under), mean)) |> mutate(model = pooled_lab)) |>
    group_by(model) |> mutate(across(c(wis, disp, over, under), \(x) 100 * x / wis[variant == "native"])) |>
    ungroup()
ord <- cmp |> filter(variant == "rt", model != pooled_lab) |> arrange(wis) |> pull(model)
cmp <- cmp |> mutate(name = factor(if_else(model == pooled_lab, model, short(model)), c(short(ord), pooled_lab)),
                     forecast = factor(fc_lev[variant], rev(fc_lev)))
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
    scale_x_continuous(limits = c(0, 170), breaks = seq(0, 150, 25), expand = expansion(mult = c(0, 0.01))) +
    labs(x = "Mean WIS (own ED forecast = 100)", y = NULL, title = "A. WIS split into its three parts") +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
          panel.spacing.y = unit(4, "pt"), axis.text.y = element_text(size = 8, colour = "grey35"),
          legend.text = element_text(margin = margin(r = 14)))
chg <- long |> select(name, component, variant, pct) |>
    pivot_wider(names_from = variant, values_from = pct) |>
    pivot_longer(c(rt, final), names_to = "anchor", values_to = "conv") |>
    mutate(change = conv - native,
           anchor = factor(c(rt = "Real-time anchors", final = "Final anchors")[anchor],
                           c("Real-time anchors", "Final anchors")))
pb <- ggplot(chg, aes(change, component, fill = component, alpha = anchor)) +
    geom_vline(xintercept = 0, colour = col_ink) +
    geom_col(width = 0.75, position = position_dodge(width = 0.8)) +
    facet_grid(name ~ ., switch = "y") +
    scale_fill_manual(values = comp_cols, guide = "none") +
    scale_alpha_manual(values = c("Real-time anchors" = 1, "Final anchors" = 0.4), name = NULL,
                       guide = guide_legend(override.aes = list(fill = "grey40"))) +
    scale_y_discrete(limits = rev(names(comp_cols))) +
    labs(x = "Change after converting (points, own ED WIS = 100)", y = NULL, title = "B. What changed") +
    theme(strip.text.y.left = element_blank(), panel.spacing.y = unit(4, "pt"),
          axis.text.y = element_text(size = 8, colour = "grey35"), legend.position = "bottom")
p <- plot_grid(get_legend(pa),
               plot_grid(pa + theme(legend.position = "none"), pb, nrow = 1, rel_widths = c(1.35, 1),
                         align = "h", axis = "tb"),
               ncol = 1, rel_heights = c(0.04, 1))
save(p, "conv-components.png", 12, 11)
message("Conversion done")
