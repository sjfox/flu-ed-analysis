# How much do data revisions cost the FluSight ensemble? (ED visits, 2025-26 season)
#
# Estimand: the share of the ensemble's total WIS that would disappear if the first
# reports it was built on had equalled the final values ("revision cost"; negative means
# the revisions happened to help).
#
# For a forecast with reference date t the forecaster saw data through week t-7. Its
# reporting errors, on the log scale (positive = first report too low):
#   r1 = log(final / reported) for week t-7, first report
#   r2 = log(final / reported) for week t-14, as shown in the same release (second report)
#
# Method: pass-through + re-scoring
#   1. Pass-through. Regress the median's signed log error on r1 and r2, controlling for the
#      true epidemic (state, final level, final growth into t-7, final change from t-7 to the
#      target week; splines). kappa = -(slope on r1) is the share of the latest-week
#      reporting error the forecast carries (1 = all of it, 0 = fully corrected).
#   2. Counterfactual. Multiply every quantile by exp(kappa * r1), i.e. move the forecast to
#      where it would have been had the first report been right, re-score against final
#      data, and compare total WIS. r2's pass-through is near zero, so it is left out.
#   3. Uncertainty. 95% bootstrap over forecast dates (revisions in a week share one
#      reporting process across states); each replicate re-estimates kappa.
#
# Validation on the FluSight baseline. Its median is the latest first report and its
# quantiles are that value plus past weekly changes, so adding (final - reported) to every
# quantile gives its exact counterfactual. The pass-through step recovers kappa = 1 for it.
# The obvious alternative, regressing log WIS on r1 with the same controls (with or
# without interactions), gets the baseline's true revision cost wrong, even in sign, so it
# is reported only as that check.
#
# States only (no US); Missouri and Wyoming excluded. Archived side analysis, not part of
# either run_all.R. Run from the repo root after archive/R/00-data.R (it needs data/ed_wis.csv,
# which only the archive data step writes), then archive/R/revision-impact-fig.R.
# Outputs: archive/figs/revision-impact-cost.csv, data/revision_impact_results.rds

source("R/01-style.R")
out <- "archive/figs"
suppressPackageStartupMessages({ library(arrow); library(splines); library(scoringutils) })
set.seed(20261210)
n_boot <- as.integer(Sys.getenv("N_BOOT", "500"))
res <- 1e-4        # ED reporting resolution (0.01 percentage points, as a proportion)
mods <- c(ens = "FluSight-ensemble", base = "FluSight-baseline")
hz <- 0:3
k_grid <- seq(0, 1.5, by = 0.05)

# ---- reporting errors as seen at each forecast date --------------------------------------
vint <- read_csv("data/ed_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% c(excluded_locs, "US"))
final <- vint |> filter(as_of == max(as_of)) |> select(location, target_end_date, final = value)
seen <- vint |>
    mutate(lag = as.integer((data_through - target_end_date) / 7)) |>
    filter(lag %in% 0:1) |>
    transmute(reference_date = data_through + 7, location, lag, target_end_date, reported = value) |>
    inner_join(final, by = c("location", "target_end_date")) |>
    pivot_wider(id_cols = c(reference_date, location), names_from = lag,
                values_from = c(reported, final), names_glue = "{.value}{lag}") |>
    drop_na() |>
    mutate(r1 = log((final0 + res) / (reported0 + res)),
           r2 = log((final1 + res) / (reported1 + res)),
           llevel = log(final0 + res),
           g_past = log((final0 + res) / (final1 + res)))

# ---- forecasts (all quantiles) ------------------------------------------------------------
key <- c("model", "reference_date", "location", "horizon")
fc <- read_parquet("data/fc_both.parquet") |>
    filter(target == "ed", model %in% mods, horizon %in% hz, !location %in% c(excluded_locs, "US")) |>
    select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted) |>
    inner_join(final |> rename(observed = final), by = c("location", "target_end_date")) |>
    inner_join(seen |> select(reference_date, location, reported0, final0, r1),
               by = c("reference_date", "location"))

score_wis <- \(d) d |>
    as_forecast_quantile(forecast_unit = key) |>
    score(metrics = list(wis = wis)) |> as_tibble() |> select(all_of(key), wis)

wis_obs <- score_wis(fc)
chk <- read_csv("data/ed_wis.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    inner_join(wis_obs, by = key, suffix = c("_hub", "_me"))
stopifnot(max(abs(chk$wis_hub - chk$wis_me)) < 1e-8)   # same scores as the hub evaluation

dat <- wis_obs |>
    inner_join(fc |> filter(quantile_level == 0.5) |> select(all_of(key), q50 = predicted), by = key) |>
    inner_join(seen, by = c("reference_date", "location")) |>
    mutate(target_end_date = reference_date + 7 * horizon) |>
    inner_join(final |> rename(final_target = final), by = c("location", "target_end_date")) |>
    mutate(g_fut = log((final_target + res) / (final0 + res)),
           phase = if_else(g_fut > 0, "Rising", "Falling"),
           err = log((q50 + res) / (final_target + res)),
           lwis = log(wis),
           location = factor(location)) |>
    filter(wis > 0)

cat("forecasts per model x horizon:\n"); print(count(dat, model, horizon) |> pivot_wider(names_from = horizon, values_from = n))
cat("\nlatest-week first-report error (% of final value):\n")
print(dat |> filter(model == mods[["ens"]], horizon == 0) |>
          summarize(median = 100 * median(1 - exp(-r1)), p10 = 100 * quantile(1 - exp(-r1), .1),
                    p90 = 100 * quantile(1 - exp(-r1), .9), pct_too_low = 100 * mean(r1 > 0)))

# ---- counterfactual WIS ---------------------------------------------------------------------
# ensemble: one re-scoring per kappa on the grid; bootstrap replicates interpolate between them
cf_ens <- map_dfr(k_grid, \(k) {
    d <- fc |> filter(model == mods[["ens"]])
    d$predicted <- d$predicted * exp(k * d$r1)
    score_wis(d) |> mutate(k = k)
}) |> rename(wis_cf = wis)
# baseline: exact counterfactual
cf_base <- fc |> filter(model == mods[["base"]]) |>
    mutate(predicted = pmax(predicted + final0 - reported0, 0)) |>
    score_wis() |> rename(wis_cf = wis)

# date x phase totals, so bootstrap replicates only need sums
tot <- \(d, ...) d |> group_by(horizon, reference_date, phase, ...) |>
    summarize(wis = sum(wis), wis_cf = sum(wis_cf), .groups = "drop")
ens_rows <- dat |> filter(model == mods[["ens"]]) |> select(all_of(key), wis, phase)
S_ens <- tot(inner_join(ens_rows, cf_ens, by = key), k)
S_base <- tot(dat |> filter(model == mods[["base"]]) |> select(all_of(key), wis, phase) |>
                  inner_join(cf_base, by = key))

cost_at <- function(S, kk = NULL) {         # cost (share of WIS) overall and by phase
    if (!is.null(kk)) {                     # interpolate the kappa grid
        kk <- min(max(kk, min(k_grid)), max(k_grid))
        lo <- k_grid[findInterval(kk, k_grid, rightmost.closed = TRUE)]
        hi <- min(lo + 0.05, max(k_grid)); w <- if (hi > lo) (kk - lo) / (hi - lo) else 0
        S <- S |> filter(near(k, lo) | near(k, hi)) |>
            mutate(wt = if_else(near(k, lo), 1 - w, w)) |>
            group_by(reference_date, phase) |>
            summarize(wis = mean(wis), wis_cf = sum(wt * wis_cf) / sum(wt), .groups = "drop")
    }
    bind_rows(S |> mutate(phase = "All weeks"), S) |>
        group_by(phase) |> summarize(cost = 1 - sum(wis_cf) / sum(wis), wis = sum(wis))
}

# ---- pass-through, regression check, bootstrap ---------------------------------------------
ctrl <- "location + ns(llevel, 3) + ns(g_past, 3) + ns(g_fut, 3)"
f_err <- as.formula(paste("err ~ r1 + r2 +", ctrl))
f_wis <- as.formula(paste("lwis ~ ns(r1, 3) + ns(r2, 3) +", ctrl))
kappa <- \(d) -coef(lm(f_err, data = d))[["r1"]]
reg_cost <- \(d) { m <- lm(f_wis, data = d)
    1 - sum(d$wis * exp(predict(m, mutate(d, r1 = 0, r2 = 0)) - predict(m, d))) / sum(d$wis) }

boot_h <- function(h) {
    de <- dat |> filter(model == mods[["ens"]], horizon == h)
    db <- dat |> filter(model == mods[["base"]], horizon == h)
    Se <- S_ens |> filter(horizon == h); Sb <- S_base |> filter(horizon == h)
    one <- function(dates) {
        pick <- \(d) d[unlist(split(seq_len(nrow(d)), d$reference_date)[as.character(dates)]), ]
        pickS <- \(S) bind_rows(map(dates, \(x) S[S$reference_date == x, ]))
        k <- kappa(pick(de))
        tibble(k_ens = k, k_base = kappa(pick(db)),
               reg_base = reg_cost(pick(db)), reg_ens = reg_cost(pick(de))) |>
            bind_cols(cost_at(pickS(Se), k) |> select(phase, cost) |>
                          pivot_wider(names_from = phase, values_from = cost, names_prefix = "ens_"),
                      cost_at(pickS(Sb)) |> select(phase, cost) |>
                          pivot_wider(names_from = phase, values_from = cost, names_prefix = "base_"))
    }
    dates <- sort(unique(de$reference_date))
    est <- one(dates)
    bs <- map_dfr(seq_len(n_boot), \(b) tryCatch(one(sample(dates, replace = TRUE)), error = \(e) NULL))
    est |> pivot_longer(everything(), values_to = "est") |>
        left_join(bs |> pivot_longer(everything()) |> group_by(name) |>
                      summarize(lo = quantile(value, .025, na.rm = TRUE),
                                hi = quantile(value, .975, na.rm = TRUE)), by = "name") |>
        mutate(horizon = h)
}
B <- map_dfr(hz, boot_h)

# pooled over horizons 0-3 (point estimates; kappa by horizon)
k_hat <- B |> filter(name == "k_ens") |> select(horizon, est)
pooled_ens <- map_dfr(hz, \(h) S_ens |> filter(horizon == h) |>
                          (\(S) { k <- k_hat$est[k_hat$horizon == h]
                                  cost_at(S, k) |> mutate(wis_cf = wis * (1 - cost)) })()) |>
    group_by(phase) |> summarize(cost = 1 - sum(wis_cf) / sum(wis))
pooled_base <- cost_at(S_base)

# full pass-through for the ensemble (kappa = 1), for reference
full_ens <- map_dfr(hz, \(h) cost_at(S_ens |> filter(horizon == h), 1) |> mutate(horizon = h))

pct <- \(x) round(100 * x, 1)
cat("\nkappa (pass-through of the latest week's first-report error):\n")
print(B |> filter(name %in% c("k_ens", "k_base")) |> mutate(across(est:hi, \(x) round(x, 2))))
cat("\nrevision cost, % of WIS (pass-through re-scoring for the ensemble, exact for the baseline):\n")
print(B |> filter(str_detect(name, "^(ens|base)_")) |> mutate(across(est:hi, pct)) |> arrange(name, horizon), n = 40)
cat("\nregression check (log-WIS regression) vs the baseline's exact cost:\n")
print(B |> filter(name %in% c("reg_base", "base_All weeks", "reg_ens")) |> mutate(across(est:hi, pct)) |> arrange(name, horizon))
cat("\npooled h0-3, ensemble:\n"); print(pooled_ens |> mutate(cost = pct(cost)))
cat("pooled h0-3, baseline (exact):\n"); print(pooled_base |> mutate(cost = pct(cost)))
cat("\nensemble at full pass-through (kappa = 1):\n"); print(full_ens |> mutate(cost = pct(cost)) |> select(horizon, phase, cost))
cat("\nWIS share by phase (ensemble):\n"); print(dat |> filter(model == mods[["ens"]]) |> group_by(phase) |>
    summarize(n = n(), wis_share = pct(sum(wis) / sum(dat$wis[dat$model == mods[["ens"]]])), med_r1 = pct(median(1 - exp(-r1)))))

write_csv(B, file.path(out, "revision-impact-cost.csv"))
saveRDS(list(dat = dat, B = B, S_ens = S_ens, S_base = S_base, pooled_ens = pooled_ens,
             pooled_base = pooled_base, full_ens = full_ens, k_grid = k_grid),
        "data/revision_impact_results.rds")
