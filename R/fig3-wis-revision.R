# Alternative to Figure 3: do data revisions go with worse WIS? (NSSP ED forecasts, 2025-26)
# For review alongside R/fig3-underprediction.R; no figure yet, results print to the console
# (or logs/fig3-wis-revision.log via run_all.R).
#
# Unit: one state s on one forecast date t (states only; Missouri and Wyoming excluded),
# for the FluSight ensemble and, as a reference, the FluSight baseline.
#   Y = log of WIS averaged over horizons 0-3 (% of ED visits; all four horizons required)
#   R = |log((F + e) / (P + e))|, the relative size of the revision of the latest week the
#       forecaster saw (week t-7): P its first report, F its final value, e = 0.0001 (0.01%,
#       the reporting resolution). State-weeks with a first report or final value of 0 are
#       dropped, since a relative change from 0 is not meaningful.
#   L = log(F + e), the flu level that week
#   Phase = Rising if the final value in the forecast week (t) is above F, otherwise Falling.
#       This uses later data: it describes when revisions mattered, not something a
#       forecaster could know in real time.
# Models (OLS, heteroskedasticity-robust HC1 standard errors). Each state has its own
# intercept and its own slope on flu level; the revision slope is shared across states:
#   1. Shared slope:     Y = a_s + g_s L + b R
#   2. Slope by phase:   Y = a_s + g_s L + b_rise R 1[Rising] + b_fall R 1[Falling]
# Y is on the log scale, so a revision of size R multiplies WIS by exp(b R). Removing that
# factor from every state-week gives the share of the season's WIS linked to revisions:
#   share = sum(WIS * (1 - exp(-b R))) / sum(WIS)  (by phase: sum over that phase's weeks)
# Positive: revisions added to WIS; negative: they reduced it. Intervals for the multiplier
# and share are computed at the ends of the slope's 95% CI.
# Caveat: in an earlier check on the FluSight baseline, whose true revision effect is known
# exactly by re-scoring, model 2 had the right sign in both phases but overstated each by
# about 2-6x. Growth is not controlled for. Requires R/00-data.R.

source("R/01-style.R")
suppressPackageStartupMessages({
    library(arrow)
    library(scoringutils)
})

mods <- c("FluSight-ensemble", "FluSight-baseline")
e <- 1e-4

# ---- data -----------------------------------------------------------------------------
read_ed <- \(f) read_csv(f, show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% c(excluded_locs, "US"))
vint <- read_ed("data/ed_vintages.csv")
final <- vint |> filter(as_of == max(as_of)) |> select(location, target_end_date, final = value)

# first report and final value of the latest week seen (t-7), keyed by forecast date t
rev1 <- read_ed("data/ed_revisions.csv") |>
    filter(report_week == 1) |>
    transmute(location, reference_date = target_end_date + 7, P = reported_value, F = final_value)

# WIS of each forecast against the final data, averaged over horizons 0-3
fc <- read_parquet("data/fc_both.parquet") |>
    filter(target == "ed", model %in% mods, horizon %in% 0:3, !location %in% c(excluded_locs, "US")) |>
    inner_join(final |> rename(observed = final), by = c("location", "target_end_date"))
wis <- fc |>
    select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted, observed) |>
    as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date", "location", "horizon")) |>
    score(metrics = list(wis = wis)) |>
    as_tibble() |>
    summarize(wis = mean(100 * wis), n_h = n(), .by = c(model, reference_date, location)) |>
    filter(n_h == 4, wis > 0)

dat <- wis |>
    inner_join(rev1, by = c("reference_date", "location")) |>
    inner_join(final |> rename(reference_date = target_end_date, F_t = final), by = c("location", "reference_date")) |>
    filter(P > 0, F > 0) |>
    mutate(Y = log(wis),
           R = abs(log((F + e) / (P + e))),
           L = log(F + e),
           phase = factor(if_else(F_t > F, "Rising", "Falling"), c("Rising", "Falling")),
           location = factor(location))

# ---- models ---------------------------------------------------------------------------
# revision terms of a fit, with HC1 SEs and 95% CIs
rev_terms <- function(m) {
    b <- coef(m); V <- sandwich::vcovHC(m, type = "HC1")
    i <- grep("^R$|^R:|:R$", names(b))
    tibble(term = names(b)[i], slope = b[i], se = sqrt(diag(V)[names(b)[i]])) |>
        mutate(term = if_else(term == "R", "All weeks", str_remove_all(term, "R:|phase|:R")),
               lo = slope - 1.96 * se, hi = slope + 1.96 * se, p = 2 * pnorm(-abs(slope / se)))
}
# share of the season's WIS linked to revisions, for state-weeks d and slope b
share <- \(d, b, d_all) 100 * sum(d$wis * (1 - exp(-b * d$R))) / sum(d_all$wis)

fit_models <- function(d) {
    d <- droplevels(d)
    mR <- median(d$R)
    m1 <- lm(Y ~ location + location:L + R, data = d)
    m2 <- lm(Y ~ location + location:L + R:phase, data = d)
    summarize_fit <- function(m, label) {
        rev_terms(m) |> rowwise() |>
            mutate(dk = list(if (term == "All weeks") d else filter(d, phase == term)),
                   n = nrow(dk),
                   wis_mult_typical = exp(slope * mR),
                   wis_mult_lo = exp(lo * mR), wis_mult_hi = exp(hi * mR),
                   share_pct = share(dk, slope, d), share_lo = share(dk, lo, d), share_hi = share(dk, hi, d)) |>
            ungroup() |> select(-dk) |> mutate(model_spec = label, .before = 1)
    }
    out <- bind_rows(summarize_fit(m1, "1. Shared slope"), summarize_fit(m2, "2. Slope by phase"))
    net2 <- share(d, ifelse(d$phase == "Rising", out$slope[out$term == "Rising"], out$slope[out$term == "Falling"]), d)
    list(data = d, m1 = m1, m2 = m2, table = out, net_phase = net2, median_R = mR,
         adj_r2 = c(shared = summary(m1)$adj.r.squared, phase = summary(m2)$adj.r.squared))
}
res <- map(set_names(mods), \(mm) fit_models(filter(dat, model == mm)))

# ---- summary --------------------------------------------------------------------------
options(width = 200)
f2 <- \(x) sprintf("%.2f", x); f1 <- \(x) sprintf("%+.1f%%", x)
for (mm in mods) {
    r <- res[[mm]]; d <- r$data
    cat(strrep("=", 88), "\n", mm, "\n", strrep("=", 88), "\n", sep = "")
    cat(sprintf("%d state-weeks, %d states, %d forecast dates; %d rising, %d falling\n",
                nrow(d), n_distinct(d$location), n_distinct(d$reference_date),
                sum(d$phase == "Rising"), sum(d$phase == "Falling")))
    cat(sprintf("Median relative revision R = %.3f (about %.1f%%); first report too low in %.0f%% of state-weeks\n",
                r$median_R, 100 * (exp(r$median_R) - 1), 100 * mean(d$F > d$P)))
    cat(sprintf("Share of season WIS in rising weeks: %.0f%%\n", 100 * sum(d$wis[d$phase == "Rising"]) / sum(d$wis)))
    cat(sprintf("Adjusted R^2: shared %.3f, by phase %.3f\n\n", r$adj_r2[["shared"]], r$adj_r2[["phase"]]))
    r$table |>
        transmute(Model = model_spec, Weeks = term, n,
                  `Slope (95% CI)` = sprintf("%s (%s, %s)", f2(slope), f2(lo), f2(hi)),
                  p = format.pval(p, digits = 2, eps = 1e-4),
                  `WIS x at median R` = sprintf("%.2f (%.2f, %.2f)", wis_mult_typical, wis_mult_lo, wis_mult_hi),
                  `Share of season WIS` = sprintf("%s (%s, %s)", f1(share_pct), f1(share_lo), f1(share_hi))) |>
        as.data.frame() |> print(row.names = FALSE, right = FALSE)
    cat(sprintf("\nNet share of season WIS from model 2 (rising + falling): %s\n\n", f1(r$net_phase)))
}
