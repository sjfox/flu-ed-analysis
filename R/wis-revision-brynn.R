# Elasticity of WIS with respect to revision size, ED visits (NSSP) and hospital admissions
# (NHSN), 2025-26: a simpler alternative to R/fig3-wis-revision.R. Starts from a naive
# regression, then checks for confounding with a placebo revision and adds flu-level controls
# (overall and by epidemic phase). Results print to the console; no manuscript figure yet.
#
# Unit: one state s, model m, forecast date t (states and DC; Missouri and Wyoming excluded),
# for the FluSight ensemble and the FluSight baseline.
#   Final data = the latest release in data/ (as_of 2026-10-07) for both targets, as in
#         R/fig3-wis-revision.R; used both for scoring and as the final value F below
#   WIS = WIS averaged over horizons 0-3, scored against the final data; all four horizons
#         required
#   REV = |F - P|, the absolute revision of the latest week the forecaster saw (t-7):
#         P its first report, F its final value. ED in proportion of visits, hospital
#         admissions in counts (the units do not affect the slope).
#         State-weeks with REV = 0 are dropped (log undefined); the count is printed.
# Model, fit separately for each target (OLS; Driscoll-Kraay standard errors, see below):
#   log(WIS) = a_{s,m} + b_{s,m} log(REV)
# i.e. an intercept and a revision slope for each state-model pair. b is an elasticity:
# a 10% larger revision goes with a (1.1^b - 1) x 100% larger WIS.
#
# Placebo test for confounding (by flu level, epidemic phase, etc.): REV_pl = |F - P| for
# week t, the forecast week itself. Its first report comes out after the forecast is made
# and scoring uses final data, so it cannot affect the forecast or its WIS; but it is large
# at the same times REV is. On the state-weeks where both are nonzero, fit
#   real only:    log(WIS) = a_{s,m} + b_{s,m} log(REV)
#   placebo only: log(WIS) = a_{s,m} + c_{s,m} log(REV_pl)
#   joint:        log(WIS) = a_{s,m} + b_{s,m} log(REV) + c_{s,m} log(REV_pl)
# With no confounding, c is near 0 (in the joint model, which also absorbs the correlation
# between revisions in nearby weeks) and b keeps its size. c close to b means the naive slope
# mostly reflects when revisions happen, not their effect.
#
# Level adjustment: add log(level + u), u the reporting resolution (ED 0.0001, hospital
# admissions 1; u keeps weeks with a final value of 0), with its own slope for each
# state-model pair. Two versions of level:
#   LVL7 = final value of week t-7, the week whose revision is REV (as in
#          R/fig3-wis-revision.R). Note F = P +/- REV, so this partly contains the revision.
#   LVLt = final value of the forecast week t, the week whose revision is the placebo.
#   LVLtg = mean final value over the target weeks t, t+7, t+14, t+21 (horizons 0-3), the
#          weeks the WIS is scored on. Like LVLt, a revision of week t-7 cannot change these
#          true values, so controlling for it does not absorb part of the revision's effect.
# All specifications in the comparison are fit on the same placebo sample (REV > 0 and
# REV_pl > 0), so differences come from the specification, not the rows.
#
# By epidemic phase (specs 5 and 8, with specs 7 and 9 as their placebo checks), as in R/fig3-wis-revision.R:
#   Rising if the final value of week t is above that of week t-7 (LVLt > LVL7), else Falling.
#   This uses later data: it describes when revisions mattered, not something a forecaster
#   could know in real time. Each state-model pair gets a revision slope for each phase;
#   series with fewer than min_phase weeks in either phase are dropped.
#   log(WIS) = a_{s,m} + g_{s,m} log(LVLt) + b_rise_{s,m} log(REV) 1[Rising]
#                                          + b_fall_{s,m} log(REV) 1[Falling]   (+ placebo terms)
# Output: console summary of the slopes by target and model, and the slopes in a figure.
# Requires R/00-data.R.

source("R/01-style.R")
suppressPackageStartupMessages({
    library(arrow)
    library(scoringutils)
})

mods <- c("FluSight-ensemble", "FluSight-baseline")
targets <- c(ed = "ED visits (NSSP)", hosp = "Hospital admissions (NHSN)")

# ---- data -----------------------------------------------------------------------------
vint <- bind_rows(
    read_csv("data/ed_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
        mutate(target = "ed"),
    read_csv("data/hosp_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
        mutate(target = "hosp")
)
# final data: latest release of each target
truth <- vint |>
    filter(as_of == max(as_of), .by = target) |>
    distinct(target, location, target_end_date, .keep_all = TRUE) |>
    select(target, location, target_end_date, observed = value)
# first report of each week: the vintage whose last data week is that week
first_report <- vint |>
    filter(target_end_date == data_through) |>
    distinct(target, location, target_end_date, .keep_all = TRUE) |>
    select(target, location, target_end_date, P = value)

# revision of each week
rev_week <- first_report |>
    inner_join(truth |> rename(F = observed), by = c("target", "location", "target_end_date")) |>
    mutate(REV = abs(F - P))
# real: revision of the latest week seen (t-7), keyed by forecast date t
rev <- rev_week |> transmute(target, location, reference_date = target_end_date + 7, P, F, REV)
# placebo: revision of the forecast week t, not yet reported when the forecast was made
rev_pl <- rev_week |> transmute(target, location, reference_date = target_end_date, REV_pl = REV)
# flu level (final value + resolution) of week t-7 and of week t, keyed by forecast date t
res_unit <- c(ed = 1e-4, hosp = 1)
lvl <- truth |>
    transmute(target, location, reference_date = target_end_date, LVLt = observed + res_unit[target]) |>
    left_join(truth |> transmute(target, location, reference_date = target_end_date + 7,
                                 LVL7 = observed + res_unit[target]),
              by = c("target", "location", "reference_date")) |>
    left_join(map_dfr(0:3, \(h) truth |> transmute(target, location, reference_date = target_end_date - 7 * h,
                                                   observed)) |>
                  summarize(LVLtg = mean(observed), n_tg = n(), .by = c(target, location, reference_date)) |>
                  filter(n_tg == 4) |>
                  transmute(target, location, reference_date, LVLtg = LVLtg + res_unit[target]),
              by = c("target", "location", "reference_date"))

# WIS averaged over horizons 0-3
wis <- read_parquet("data/fc_both.parquet") |>
    filter(model %in% mods, horizon %in% 0:3, !location %in% excluded_locs) |>
    inner_join(truth, by = c("target", "location", "target_end_date")) |>
    as_forecast_quantile(observed = "observed", predicted = "predicted", quantile_level = "quantile_level",
                         forecast_unit = c("model", "target", "reference_date", "target_end_date",
                                           "location", "horizon")) |>
    score(metrics = list(wis = wis)) |>
    as_tibble() |>
    summarize(wis = mean(wis), n_h = n(), .by = c(model, target, reference_date, location)) |>
    filter(n_h == 4)

dat_all <- wis |> inner_join(rev, by = c("target", "location", "reference_date"))
dat <- dat_all |>
    filter(REV > 0, wis > 0) |>
    mutate(loc_model = interaction(location, model, drop = TRUE))

# ---- models ---------------------------------------------------------------------------
# Standard errors: Driscoll-Kraay (sandwich::vcovPL), i.e. Newey-West over forecast dates
# applied to the scores summed across state-model series on each date. This allows
#   - autocorrelation within a series: consecutive forecast dates share 3 of their 4 target
#     weeks (horizons 0-3), so errors are correlated at least 3 weeks apart -> lag = 3,
#     Bartlett kernel;
#   - correlation across states and between the two models on the same date (common season
#     timing). This matters for the across-state averages, whose SEs use the full covariance
#     matrix of the slopes rather than assuming states are independent.
# With ~27 forecast dates the HAC estimate itself is noisy; treat the SEs as approximate.
# State-model series with fewer than min_n weeks are dropped from a fit: with as many
# parameters as weeks the residuals are 0 and the robust SE collapses to 0.
# Inverse-variance weights use the OLS SEs (stable); the weighted mean's SE still uses the
# Driscoll-Kraay covariance.
hac_lag <- 3
min_n <- 10

# log(WIS) on state-model intercepts and a state-model slope on log(v) for each v in vars
fit_slopes <- function(d, vars) {
    d <- d |> filter(n() >= min_n, .by = loc_model) |> mutate(loc_model = droplevels(loc_model))
    rhs <- paste0("loc_model:log(", vars, ")", collapse = " + ")
    m <- lm(as.formula(paste("log(wis) ~ 0 + loc_model +", rhs)), data = d)
    V <- sandwich::vcovPL(m, cluster = ~loc_model, order.by = ~reference_date,
                          kernel = "Bartlett", lag = hac_lag, aggregate = TRUE, adjust = TRUE)
    b <- coef(m)
    i <- names(b)[str_detect(names(b), ":log\\(") & !is.na(b)]
    slopes <- tibble(term = i, b = b[i], se = sqrt(diag(V)[i]),
                     se_ols = summary(m)$coefficients[i, "Std. Error"]) |>
        mutate(var = str_match(term, ":log\\((\\w+)\\)$")[, 2],
               loc_model = term |> str_remove(":log\\(\\w+\\)$") |> str_remove("^loc_model")) |>
        separate_wider_delim(loc_model, ".", names = c("location", "model"), too_many = "merge") |>
        left_join(count(d, location, model), by = c("location", "model"))
    list(fit = m, slopes = slopes, V = V[i, i])
}

# summary of state slopes across states; SEs of the means use the full covariance matrix
pct10 <- \(b) 100 * (1.1^b - 1)
summarize_slopes <- function(fit, by) {
    fit$slopes |>
        group_by(across(all_of(by))) |>
        group_modify(\(g, k) {
            Vg <- fit$V[g$term, g$term]
            w_mean <- rep(1 / nrow(g), nrow(g))
            w_ivw <- (1 / g$se_ols^2) / sum(1 / g$se_ols^2)
            # OLS-SE version of the mean, assuming independent states (for comparison)
            tibble(states = nrow(g),
                   mean_b = mean(g$b), mean_se = sqrt(drop(t(w_mean) %*% Vg %*% w_mean)),
                   mean_se_ols = sqrt(sum(g$se_ols^2)) / nrow(g),
                   ivw_b = sum(w_ivw * g$b), ivw_se = sqrt(drop(t(w_ivw) %*% Vg %*% w_ivw)),
                   median_b = median(g$b), q25 = quantile(g$b, 0.25), q75 = quantile(g$b, 0.75),
                   n_pos = sum(g$b > 0), n_sig_pos = sum(g$b - 1.96 * g$se > 0),
                   n_sig_neg = sum(g$b + 1.96 * g$se < 0),
                   se_ratio = median(g$se / g$se_ols))
        }) |>
        ungroup()
}

fits <- dat |> split(~target) |> map(\(d) fit_slopes(d, "REV"))
slopes <- imap_dfr(fits, \(f, tg) mutate(f$slopes, target = tg, .before = 1))
summ <- imap_dfr(fits, \(f, tg) summarize_slopes(f, "model") |> mutate(target = tg, .before = 1))

# ---- placebo test ---------------------------------------------------------------------
dat_pl <- dat |>
    inner_join(rev_pl, by = c("target", "location", "reference_date")) |>
    filter(REV_pl > 0)
specs <- list(`real only` = "REV", `placebo only` = "REV_pl", joint = c("REV", "REV_pl"))
summ_pl <- dat_pl |>
    split(~target) |>
    imap_dfr(\(d, tg) imap_dfr(specs, \(v, sp)
        summarize_slopes(fit_slopes(d, v), c("model", "var")) |> mutate(target = tg, spec = sp, .before = 1)))

# ---- level adjustment, compared with naive and placebo --------------------------------
dat_lv <- dat_pl |>
    inner_join(lvl, by = c("target", "location", "reference_date")) |>
    filter(!is.na(LVL7), !is.na(LVLt), !is.na(LVLtg))
stopifnot(nrow(dat_lv) == nrow(dat_pl))
specs_lv <- list(
    `1 naive`                  = "REV",
    `2 placebo only`           = "REV_pl",
    `3 real + placebo`         = c("REV", "REV_pl"),
    `4 real + level t-7`       = c("REV", "LVL7"),
    `5 real + level t`         = c("REV", "LVLt"),
    `6 real + placebo + lvl t-7` = c("REV", "REV_pl", "LVL7"),
    `7 real + placebo + lvl t` = c("REV", "REV_pl", "LVLt"),
    `8 real + level targets`   = c("REV", "LVLtg"),
    `9 real + placebo + lvl tg` = c("REV", "REV_pl", "LVLtg")
)
summ_lv <- dat_lv |>
    split(~target) |>
    imap_dfr(\(d, tg) imap_dfr(specs_lv, \(v, sp) {
        ft <- fit_slopes(d, v)
        summarize_slopes(ft, c("model", "var")) |>
            mutate(target = tg, spec = sp, adj_r2 = summary(ft$fit)$adj.r.squared, .before = 1)
    }))

# ---- spec 5 (and 7) by epidemic phase ------------------------------------------------
# phase-specific regressors: X_rise = X in rising weeks and 1 otherwise, so that
# log(X_rise) = log(X) 1[Rising]; likewise X_fall
min_phase <- 5
dat_ph <- dat_lv |>
    mutate(phase = if_else(LVLt > LVL7, "Rising", "Falling"),
           REVrise = if_else(phase == "Rising", REV, 1), REVfall = if_else(phase == "Falling", REV, 1),
           PLrise = if_else(phase == "Rising", REV_pl, 1), PLfall = if_else(phase == "Falling", REV_pl, 1)) |>
    filter(sum(phase == "Rising") >= min_phase, sum(phase == "Falling") >= min_phase, .by = c(target, loc_model))
specs_ph <- list(`5 real + level t` = c("REVrise", "REVfall", "LVLt"),
                 `7 real + placebo + lvl t` = c("REVrise", "REVfall", "PLrise", "PLfall", "LVLt"),
                 `8 real + level targets` = c("REVrise", "REVfall", "LVLtg"),
                 `9 real + placebo + lvl tg` = c("REVrise", "REVfall", "PLrise", "PLfall", "LVLtg"))
summ_ph <- dat_ph |>
    split(~target) |>
    imap_dfr(\(d, tg) imap_dfr(specs_ph, \(v, sp)
        summarize_slopes(fit_slopes(d, v), c("model", "var")) |> mutate(target = tg, spec = sp, .before = 1)))

# within state-model correlation of the two log revisions
cor_pl <- dat_pl |>
    summarize(r = cor(log(REV), log(REV_pl)), .by = c(target, model, location)) |>
    summarize(mean_within_state_cor = mean(r, na.rm = TRUE), .by = c(target, model))

# ---- report ---------------------------------------------------------------------------
options(width = 200)
cat("Observations (state x model x forecast date)\n")
dat_all |>
    summarize(total = n(), rev_zero = sum(REV == 0), wis_zero = sum(wis == 0),
              used = sum(REV > 0 & wis > 0), median_rel_rev = median(abs(F - P) / F, na.rm = TRUE),
              .by = c(target, model)) |>
    as.data.frame() |> print(row.names = FALSE)
cat("\nAdjusted R^2: ", paste(sprintf("%s %.3f", names(fits), map_dbl(fits, \(f) summary(f$fit)$adj.r.squared)),
                              collapse = ", "), "\n", sep = "")
cat("\nState-specific elasticities b, summarized across states\n",
    "(effect of a 10% larger revision on WIS in brackets; Driscoll-Kraay SEs, lag ", hac_lag, ";\n",
    " 'OLS CI' = the mean's CI with OLS SEs and independent states, for comparison;\n",
    " 'SE ratio' = median ratio of state slope SEs, Driscoll-Kraay / OLS)\n", sep = "")
f <- \(b, se) sprintf("%.2f (%.2f, %.2f) [%+.1f%%]", b, b - 1.96 * se, b + 1.96 * se, pct10(b))
summ |>
    transmute(target, model, states,
              `Mean b (95% CI)` = f(mean_b, mean_se),
              `OLS CI` = sprintf("(%.2f, %.2f)", mean_b - 1.96 * mean_se_ols, mean_b + 1.96 * mean_se_ols),
              `Inv-var weighted b (95% CI)` = f(ivw_b, ivw_se),
              `Median [IQR]` = sprintf("%.2f [%.2f, %.2f]", median_b, q25, q75),
              `b > 0` = n_pos, `sig > 0` = n_sig_pos, `sig < 0` = n_sig_neg,
              `SE ratio` = sprintf("%.2f", se_ratio)) |>
    as.data.frame() |> print(row.names = FALSE, right = FALSE)


cat("\n", strrep("=", 100), "\nPlacebo test: revision of the forecast week t (not seen by the forecaster)\n",
    strrep("=", 100), "\n", sep = "")
cat("State-weeks with both revisions nonzero: ",
    paste(sprintf("%s %d", names(table(dat_pl$target)), table(dat_pl$target) / length(mods)), collapse = ", "),
    " per model\n", sep = "")
cat("Mean within-state correlation of log(REV) and log(REV_pl):\n")
as.data.frame(cor_pl) |> print(row.names = FALSE, digits = 2)
cat("\n")
summ_pl |>
    mutate(spec = factor(spec, names(specs)),
           var = if_else(var == "REV", "b: week t-7 (seen)", "c: week t (placebo)")) |>
    arrange(target, model, spec, var) |>
    transmute(target, model, spec, slope = var, states,
              `Mean (95% CI)` = f(mean_b, mean_se),
              `OLS CI` = sprintf("(%.2f, %.2f)", mean_b - 1.96 * mean_se_ols, mean_b + 1.96 * mean_se_ols),
              `Inv-var weighted (95% CI)` = f(ivw_b, ivw_se),
              `Median [IQR]` = sprintf("%.2f [%.2f, %.2f]", median_b, q25, q75),
              `sig > 0` = n_sig_pos, `sig < 0` = n_sig_neg) |>
    as.data.frame() |> print(row.names = FALSE, right = FALSE)

cat("\n", strrep("=", 100), "\nLevel adjustment vs naive and placebo (same sample as the placebo test)\n",
    "Mean slope across states, 95% CI from Driscoll-Kraay SEs; sig+/sig- = states with b significantly >0/<0\n",
    strrep("=", 100), "\n", sep = "")
g <- \(b, se) if_else(is.na(b), "", sprintf("%.2f (%.2f, %.2f)", b, b - 1.96 * se, b + 1.96 * se))
lv_tab <- summ_lv |>
    mutate(var = recode(var, REV = "b_real", REV_pl = "c_placebo", LVL7 = "level", LVLt = "level", LVLtg = "level"),
           cell = g(mean_b, mean_se)) |>
    select(target, model, spec, adj_r2, states, var, cell, n_sig_pos, n_sig_neg) |>
    pivot_wider(names_from = var, values_from = c(cell, n_sig_pos, n_sig_neg)) |>
    arrange(target, desc(model), spec)
for (tg in names(targets)) for (mm in mods) {
    cat("\n", targets[[tg]], " - ", mm, "\n", sep = "")
    lv_tab |>
        filter(target == tg, model == mm) |>
        transmute(spec, states, `adj R2` = sprintf("%.3f", adj_r2),
                  `b: real revision (t-7)` = replace_na(cell_b_real, ""),
                  `b sig+/sig-` = if_else(is.na(n_sig_pos_b_real), "", paste0(n_sig_pos_b_real, "/", n_sig_neg_b_real)),
                  `c: placebo (t)` = replace_na(cell_c_placebo, ""),
                  `level slope` = replace_na(cell_level, "")) |>
        as.data.frame() |> print(row.names = FALSE, right = FALSE)
}

cat("\n", strrep("=", 100), "\nSpecs 5 and 8 (and their placebo checks, 7 and 9) by epidemic phase\n",
    "Mean slope across states, 95% CI from Driscoll-Kraay SEs [effect of a 10% larger revision];\n",
    "sig+/sig- = states with the slope significantly >0/<0\n", strrep("=", 100), "\n", sep = "")
dat_ph |>
    filter(model == mods[1]) |>
    summarize(states = n_distinct(location), rising_weeks = sum(phase == "Rising"),
              falling_weeks = sum(phase == "Falling"), .by = target) |>
    as.data.frame() |> print(row.names = FALSE)
summ_ph |>
    filter(!str_starts(var, "LVL")) |>
    mutate(phase = if_else(str_ends(var, "rise"), "Rising", "Falling"),
           term = if_else(str_starts(var, "REV"), "b: real revision (t-7)", "c: placebo (t)")) |>
    arrange(target, desc(model), spec, term, desc(phase)) |>
    transmute(target, model, spec, term, phase, states,
              `Mean (95% CI)` = f(mean_b, mean_se),
              `Median [IQR]` = sprintf("%.2f [%.2f, %.2f]", median_b, q25, q75),
              `sig+/sig-` = paste0(n_sig_pos, "/", n_sig_neg)) |>
    as.data.frame() |> print(row.names = FALSE, right = FALSE)

# ---- figure ---------------------------------------------------------------------------
abbr <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    select(location, abbreviation)
pd <- slopes |>
    left_join(abbr, by = "location") |>
    mutate(target = targets[target],
           abbreviation = fct_reorder(abbreviation, if_else(model == mods[1], b, NA), .na_rm = TRUE))
p <- ggplot(pd, aes(b, abbreviation, colour = model)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_pointrange(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se),
                    position = position_dodge(width = 0.6), size = 0.15, linewidth = 0.4) +
    facet_wrap(~target, scales = "free_x") +
    scale_colour_manual(values = model_colors[mods], labels = short) +
    labs(x = "Elasticity of WIS with respect to revision size (b)", y = NULL) +
    grid_x + theme(legend.position = "top", axis.text.y = element_text(size = 8))
save_fig(p, "wis-revision-naive.png", 10, 10)
