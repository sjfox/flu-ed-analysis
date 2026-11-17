# Does ED (NSSP) backfill limit the NHSN -> ED conversion, and would correcting it help?
#
# Re-runs the Part 2 validation (8 Table 1 models, complete-case units) with the ED
# anchor taken from:
#   reported   ED as available at the deadline (Part 2 primary)
#   corrected  reported ED x real-time backfill factor by report week; the factor is the
#              pooled median ratio (latest value / value when first reported at that lag)
#              over weeks that are >= 4 weeks old at the deadline (only revisions already
#              visible at the time; no correction until enough history exists)
#   final      final ED values (oracle: the best any backfill correction could do)
#   both_final final ED and final NHSN values (also removes admission revisions)
# for the pre-specified mapping (k = 3, elastic, + mapping uncertainty) and the 1-week ratio.
#
# Requires data/part2_results.rds (R/07). Outputs data/backfill_results.rds.

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
})
set.seed(20261118)

ce <- 1e-4; ch <- 1; big_pop <- 5e6; B <- 2000; block_len <- 4
settled_wk <- 4     # weeks after which a value is treated as settled for estimating backfill
primary <- c("UGA_flucast-INFLAenza", "FluSight-ensemble", "NAU-vulPES", "CMU-TimeSeries",
             "LosAlamos-ThinMint", "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
unit_keys <- c("reference_date", "location", "horizon")

p2 <- readRDS("data/part2_results.rds")
b_est <- p2$b_est; noise_q <- p2$noise_q
k_sel <- p2$selected$k; elastic_sel <- p2$selected$btype != "ratio (b = 1)"
c_ed_log <- readRDS("data/part1_results.rds")$offsets |> filter(target == "ed") |> pull(c)

locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location)
fc <- read_parquet("data/fc_both.parquet") |> filter(model %in% primary)
rounds <- sort(unique(fc$reference_date)); n_d <- length(rounds)
ed_fc <- fc |> filter(target == "ed") |> select(-target)
hosp_fc <- fc |> filter(target == "hosp") |> select(-target)

ed_vint <- read_csv("data/ed_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location, target_end_date >= as.Date("2025-06-01")) |>
    select(as_of, data_through, target_end_date, location, value)
h_vint <- read_csv("data/hosp_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(target_end_date >= as.Date("2025-08-01")) |>
    select(as_of, target_end_date, location, value)
final_ed <- truth |> filter(target == "ed") |> select(target_end_date, location, final = observed)
final_h <- truth |> filter(target == "hosp") |> select(target_end_date, location, final = observed)

latest_series <- function(v, due) {
    v |> filter(as_of <= due, !is.na(value)) |>
        group_by(as_of, location) |> filter(max(target_end_date) >= as_of - 14) |>
        group_by(location) |> filter(as_of == max(as_of)) |>
        mutate(lag = as.integer(max(target_end_date) - target_end_date) / 7 + 1) |>
        ungroup()
}

# real-time backfill factors by report lag (1-3), from revisions visible at the deadline
backfill_factor <- function(due) {
    v <- ed_vint |> filter(as_of <= due)
    latest <- latest_series(v, due) |> select(location, target_end_date, latest = value, lag)
    first_at <- v |> mutate(lag = as.integer(data_through - target_end_date) / 7 + 1) |>
        filter(lag %in% 1:3) |>
        distinct(location, target_end_date, lag, .keep_all = TRUE) |>
        select(location, target_end_date, lag, first = value)
    first_at |>
        inner_join(latest |> filter(lag > settled_wk) |> select(location, target_end_date, latest),
                   by = c("location", "target_end_date")) |>
        filter(first > 0) |>
        group_by(lag) |>
        summarize(factor = median(latest / first), n = n(), .groups = "drop")
}

anchors_for <- function(t, k, ed_mode, h_mode) {
    due <- t - 3
    E <- latest_series(ed_vint, due); H <- latest_series(h_vint, due)
    a <- inner_join(E |> group_by(location) |> summarize(aE = max(target_end_date)),
                    H |> group_by(location) |> summarize(aH = max(target_end_date)), by = "location") |>
        mutate(a = pmin(aE, aH))
    if (ed_mode == "corrected") {
        bf <- backfill_factor(due)
        E <- E |> left_join(bf |> select(lag, factor), by = "lag") |>
            mutate(value = value * coalesce(factor, 1))
    }
    if (ed_mode %in% c("final", "both_final")) {
        E <- E |> select(-value) |> inner_join(final_ed |> rename(value = final), by = c("target_end_date", "location"))
    }
    if (h_mode == "final") {
        H <- H |> select(-value) |> inner_join(final_h |> rename(value = final), by = c("target_end_date", "location"))
    }
    win <- \(S, nm) a |> select(location, a) |>
        inner_join(S |> select(location, target_end_date, value), by = "location", relationship = "many-to-many") |>
        filter(target_end_date <= a, target_end_date > a - 7 * k) |>
        group_by(location, a) |> summarize(!!nm := mean(value), .groups = "drop")
    inner_join(win(E, "Ebar"), win(H, "Hbar"), by = c("location", "a")) |> mutate(reference_date = t)
}

convert <- function(h, anchors, k, elastic, noise) {
    bb <- b_est |> filter(k == !!k)
    out <- h |>
        inner_join(anchors, by = c("reference_date", "location")) |>
        mutate(d = as.integer(target_end_date - a) / 7,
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
        select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted)
}

ed_truth <- final_ed |> rename(observed = final)
score_ed <- function(f) {
    f <- f |> inner_join(ed_truth, by = c("target_end_date", "location"))
    fu <- c("model", "reference_date", "target_end_date", "location", "horizon")
    nat <- f |> as_forecast_quantile(forecast_unit = fu) |>
        score(metrics = list(wis = wis)) |> as_tibble()
    lg <- f |> mutate(predicted = log(predicted + c_ed_log), observed = log(observed + c_ed_log)) |>
        as_forecast_quantile(forecast_unit = fu) |> score(metrics = list(wis_log = wis)) |> as_tibble()
    med <- f |> filter(quantile_level == 0.5) |>
        transmute(model, reference_date, location, horizon,
                  log_err = log(predicted + ce) - log(observed + ce))
    nat |> left_join(lg, by = fu) |> left_join(med, by = c("model", unit_keys))
}

boot_w <- t(replicate(B, {
    starts <- sample.int(n_d - block_len + 1, ceiling(n_d / block_len), replace = TRUE)
    tabulate(head(as.vector(outer(0:(block_len - 1), starts, `+`)), n_d), n_d)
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

# ---- run -------------------------------------------------------------------------------
res <- list()
res$factors <- map_dfr(rounds, \(t) backfill_factor(t - 3) |> mutate(reference_date = t))

mappings <- tribble(~mapping, ~k, ~elastic, ~noise,
                    "Pre-specified (k = 3, elastic, + uncertainty)", k_sel, elastic_sel, TRUE,
                    "1-week ratio", 1, FALSE, FALSE)
modes <- tribble(~anchor, ~ed_mode, ~h_mode,
                 "ED as reported (Part 2)", "reported", "reported",
                 "ED backfill-corrected (real time)", "corrected", "reported",
                 "ED final (perfect correction)", "final", "reported",
                 "ED and NHSN final", "both_final", "final")

native <- score_ed(ed_fc)
conv <- pmap_dfr(mappings, \(mapping, k, elastic, noise) {
    pmap_dfr(modes, \(anchor, ed_mode, h_mode) {
        anc <- map_dfr(rounds, \(t) anchors_for(t, k, ed_mode, h_mode))
        convert(hosp_fc, anc, k, elastic, noise) |> score_ed() |>
            mutate(mapping = mapping, anchor = anchor)
    })
})

units_all <- conv |> filter(anchor == modes$anchor[1], mapping == mappings$mapping[1]) |>
    inner_join(native |> select(model, all_of(unit_keys)), by = c("model", unit_keys)) |>
    count(across(all_of(unit_keys))) |> filter(n == length(primary)) |> select(-n)
pair <- conv |>
    semi_join(units_all, by = unit_keys) |>
    inner_join(native |> select(model, all_of(unit_keys), wis_nat = wis, wis_log_nat = wis_log),
               by = c("model", unit_keys)) |>
    filter(model != "FluSight-baseline")

# penalty (converted / native) pooled over the 7 models, and per model
res$penalty <- bind_rows(
    ratio_ci(pair, wis, wis_nat, c("mapping", "anchor")) |> mutate(scale = "natural"),
    ratio_ci(pair, wis_log, wis_log_nat, c("mapping", "anchor")) |> mutate(scale = "log"))
res$penalty_model <- pair |> group_by(mapping, anchor, model) |>
    summarize(penalty = sum(wis) / sum(wis_nat), .groups = "drop")
res$penalty_h <- ratio_ci(pair, wis, wis_nat, c("mapping", "anchor", "horizon"))
# gain from each anchor choice relative to "as reported", same mapping
base <- pair |> filter(anchor == modes$anchor[1]) |>
    select(mapping, model, all_of(unit_keys), wis_rep = wis)
res$gain <- pair |> filter(anchor != modes$anchor[1]) |>
    inner_join(base, by = c("mapping", "model", unit_keys)) |>
    ratio_ci(wis, wis_rep, c("mapping", "anchor"))
# bias of converted medians (median log error) by horizon
res$bias <- pair |> group_by(mapping, anchor, horizon) |>
    summarize(median_log_err = median(log_err), .groups = "drop")
res$n_units <- nrow(units_all)

saveRDS(res, "data/backfill_results.rds")
options(width = 200)
print(res$factors |> group_by(lag) |> summarize(median = median(factor), min = min(factor), max = max(factor), rounds = n()))
print(res$penalty |> arrange(scale, mapping, anchor))
print(res$gain)
print(res$bias |> filter(horizon %in% c(0, 3)) |> pivot_wider(names_from = horizon, values_from = median_log_err))
