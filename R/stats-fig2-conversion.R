# Headline statistics for the write-up, from the same data as Figure 2 (R/fig2-conversion.R).
# Natural scale, as in Figure 2. Requires R/00-data.R. Prints each statistic to the console.

source("R/01-style.R")
suppressPackageStartupMessages({
    library(arrow)
    library(scoringutils)
})

baseline <- "FluSight-baseline"
primary <- names(model_colors)   # the 8 models in the FluSight ED evaluation that also forecast admissions
unit_keys <- c("reference_date", "location", "horizon")

locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location)
fc_all <- read_parquet("data/fc_both.parquet")

# pairwise relative skill against the baseline (same as Figure 2)
pairwise_rwis <- \(s, by = NULL) get_pairwise_comparisons(
    scoringutils:::new_scores(data.table::as.data.table(s |> select(model, all_of(unit_keys), wis)), metrics = "wis"),
    compare = "model", by = by, metric = "wis", baseline = baseline) |>
    as_tibble() |> distinct(model, across(all_of(by)), rwis = wis_scaled_relative_skill)

# =====================================================================================
# Panel A: season-wide relative WIS on both targets (the 8 models, every forecast submitted)
# =====================================================================================
fu <- c("model", "target", "target_end_date", unit_keys)
scores <- fc_all |>
    filter(model %in% primary) |>
    inner_join(truth, by = c("target", "target_end_date", "location")) |>
    select(all_of(fu), quantile_level, predicted, observed) |>
    as_forecast_quantile(forecast_unit = fu) |>
    score(metrics = list(wis = wis)) |>
    as_tibble()
rel_overall <- scores |> group_by(target) |> group_modify(\(d, k) pairwise_rwis(d)) |> ungroup() |>
    pivot_wider(names_from = target, values_from = rwis, names_prefix = "rwis_")

# same check as Figure 2: the ED values reproduce Table 1 of the FluSight ED evaluation report
table1 <- c("UGA_flucast-INFLAenza" = 0.67, "FluSight-ensemble" = 0.69, "NAU-vulPES" = 0.71,
            "CMU-TimeSeries" = 0.72, "LosAlamos-ThinMint" = 0.81, "UGA_flucast-Copycat" = 0.87,
            "FluSight-baseline" = 1, "LosAlamos-DoSiDo" = 1.15)
if (!isTRUE(all.equal(round(rel_overall$rwis_ed, 2), unname(table1[rel_overall$model]))))
    stop("Panel A ED relative WIS does not reproduce Table 1 of the FluSight ED report")

# gap between targets, as % of the ED value (> 0: relatively worse on admissions);
# the biggest gap is the largest ratio either way (the panel's axes are on the log scale)
gap <- rel_overall |>
    filter(model != baseline) |>   # 1 on both targets by construction
    mutate(pct_diff = 100 * (rwis_hosp / rwis_ed - 1)) |>
    arrange(desc(abs(log(rwis_hosp / rwis_ed))))
cat("Season-wide relative WIS by target (panel A):\n")
print(gap |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = Inf)
top <- gap[1, ]
cat(sprintf("\nBiggest gap between targets: %s, relative WIS %.2f on ED vs %.2f on admissions (%+.1f%% on admissions relative to ED)\n",
            top$model, top$rwis_ed, top$rwis_hosp, top$pct_diff))

# =====================================================================================
# Panel B: converted admission forecasts on the ED leaderboard (same method as Figure 2:
# real-time anchors, two Alabama reporting-failure rounds dropped from every forecast)
# =====================================================================================
ce <- 1e-4        # ED proportion offset (reporting resolution)
ch <- 1           # admissions count offset
ed_fc <- fc_all |> filter(target == "ed") |> select(-target)
hosp_fc <- fc_all |> filter(target == "hosp") |> select(-target)
rounds <- sort(unique(ed_fc$reference_date))
ed_truth <- truth |> filter(target == "ed") |> select(target_end_date, location, observed)

# ---- anchors: the latest week both series have at the deadline, as published then ----
read_vint <- \(f) read_csv(f, show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location, target_end_date >= as.Date("2025-08-01")) |>
    select(as_of, target_end_date, location, value)
ed_vint <- read_vint("data/ed_vintages.csv")
h_vint <- read_vint("data/hosp_vintages.csv")
latest_series <- \(v, due) v |> filter(as_of <= due, !is.na(value)) |>
    group_by(as_of, location) |> filter(max(target_end_date) >= as_of - 14) |>
    group_by(location) |> filter(as_of == max(as_of)) |> ungroup()
anchors <- map_dfr(rounds, \(t) {
    E <- latest_series(ed_vint, t - 3); H <- latest_series(h_vint, t - 3)
    a <- inner_join(E |> group_by(location) |> summarize(aE = max(target_end_date)),
                    H |> group_by(location) |> summarize(aH = max(target_end_date)), by = "location") |>
        transmute(location, a = pmin(aE, aH))
    at_a <- \(S, nm) S |> transmute(location, a = target_end_date, !!nm := value)
    a |> inner_join(at_a(E, "E_a"), by = c("location", "a")) |>
        inner_join(at_a(H, "H_a"), by = c("location", "a")) |>
        mutate(reference_date = t)
})
failed <- anchors |>
    inner_join(truth |> filter(target == "hosp") |> select(location, a = target_end_date, H_final = observed),
               by = c("location", "a")) |>
    filter((H_a + ch) / (H_final + ch) < 0.10) |>
    select(reference_date, location)
stopifnot(nrow(failed) == 2, all(failed$location == "01"))

convert <- \(h) h |> inner_join(anchors, by = c("reference_date", "location")) |>
    mutate(odds = (E_a + ce) / (1 - E_a - ce) * (pmax(predicted, 0) + ch) / (H_a + ch),
           predicted = pmax(odds / (1 + odds) - ce, 0)) |>
    select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted)

score_ed <- \(f) f |>
    anti_join(failed, by = c("reference_date", "location")) |>
    inner_join(ed_truth, by = c("target_end_date", "location")) |>
    as_forecast_quantile(forecast_unit = c("model", "target_end_date", unit_keys)) |>
    score(metrics = list(wis = wis)) |>
    as_tibble()

native_scores <- score_ed(ed_fc |> filter(model %in% primary))
native_rwis <- pairwise_rwis(native_scores)
# a converted model is scored in a 9-model comparison: the 8 submitted ED forecasts plus itself
conv_rwis_of <- \(m) {
    s1 <- score_ed(convert(hosp_fc |> filter(model == m)) |> mutate(model = paste0(m, " [conv]")))
    pairwise_rwis(bind_rows(native_scores, s1)) |> filter(model == s1$model[1]) |> pull(rwis)
}

# converted vs submitted relative WIS for the 8 models that forecast both targets
conv_vs_native <- native_rwis |>
    rename(rwis_native = rwis) |>
    mutate(rwis_conv = map_dbl(model, conv_rwis_of),
           pct_increase = 100 * (rwis_conv / rwis_native - 1)) |>
    arrange(pct_increase)
cat("\nConverted vs submitted ED relative WIS (panel B, the 8 models):\n")
print(conv_vs_native |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = Inf)

# ---- converted FluSight ensemble vs the submitted FluSight ED ensemble ----
ens <- conv_vs_native |> filter(model == "FluSight-ensemble")
cat(sprintf("\nConverted FluSight ensemble vs submitted ED ensemble: relative WIS %.3f vs %.3f (%.1f%% larger)\n",
            ens$rwis_conv, ens$rwis_native, ens$pct_increase))

# ---- range across the models ----
rng <- conv_vs_native |> slice(c(1, n()))
cat(sprintf("Converted vs submitted, 8 models: %+.1f%% (%s) to %+.1f%% (%s)\n",
            rng$pct_increase[1], rng$model[1], rng$pct_increase[2], rng$model[2]))
