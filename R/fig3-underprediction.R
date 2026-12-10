# Figure 3 and Figure S2. Revisions and underprediction of NSSP ED forecasts.
# Logistic regression: does the eventual revision of the latest reported week (the week before
# the reference date) predict that a model's horizon-0 median (the first week without data)
# falls below the final value? States only, every state-week with a forecast and a defined
# revision; standard errors clustered by forecast date.
#   Figure 3   FluSight ensemble
#   Figure S2  The other 7 models in Fig 2 (one panel each) and their odds ratios
# Requires R/00-data.R. Outputs: figs/fig3-underprediction.png, figs/figS2-underprediction-by-model.png;
# the fitted coefficients and odds ratios are printed to logs/fig3-underprediction.log.

source("R/01-style.R")

ens <- "FluSight-ensemble"
s2_models <- c("UGA_flucast-INFLAenza", "NAU-vulPES", "CMU-TimeSeries", "LosAlamos-ThinMint",
               "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
x_show <- c(-10, 40)   # revision range shown; it holds nearly all state-weeks, the rest stay in the fits

# eventual upward revision of the latest reported week (% of final value), by the forecast it preceded
rev_latest <- read_csv("data/ed_revisions.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(report_week == 1, !location %in% excluded_locs) |>
    transmute(location, reference_date = target_end_date + 7,
              rev = 100 * (final_value - reported_value) / final_value)
# horizon-0 state forecasts: does the median fall below the final value?
und_all <- read_csv("data/ed_forecasts_quantiles.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(horizon == 0, location != "US", model %in% c(ens, s2_models)) |>
    inner_join(rev_latest, by = c("reference_date", "location")) |>
    filter(is.finite(rev)) |>                          # revision undefined when the final value is 0
    mutate(under = as.integer(q0.5 < observed))

# logistic fit, SEs clustered by reference date (states forecast the same week are not
# independent); fitted probability with a 95% interval (link scale) at revisions x
fit_logit <- function(d, x = seq(x_show[1], x_show[2], length.out = 200)) {
    f <- glm(under ~ rev, family = binomial, data = d)
    V <- sandwich::vcovCL(f, cluster = ~reference_date)
    b <- coef(f); se <- sqrt(diag(V))
    X <- cbind(1, x); eta <- drop(X %*% b); s <- sqrt(rowSums((X %*% V) * X))
    list(coefs = tibble(n = nrow(d), share_under = mean(d$under),
                        intercept = b[[1]], intercept_se = se[[1]], p_at0 = plogis(b[[1]]),
                        slope = b[[2]], slope_se = se[[2]], slope_p = 2 * pnorm(-abs(b[[2]] / se[[2]])),
                        or10 = exp(10 * b[[2]]), or10_lo = exp(10 * (b[[2]] - 1.96 * se[[2]])),
                        or10_hi = exp(10 * (b[[2]] + 1.96 * se[[2]]))),
         curve = tibble(rev = x, p = plogis(eta), lo = plogis(eta - 1.96 * s), hi = plogis(eta + 1.96 * s)))
}
# shared layers: reference lines, state-week ticks (top: underpredicted; bottom: not), axes
rug_ticks <- function(d, len, alpha) list(
    geom_rug(data = filter(d, under == 1), sides = "t", alpha = alpha, colour = ds_colors[[1]], length = unit(len, "npc")),
    geom_rug(data = filter(d, under == 0), sides = "b", alpha = alpha, colour = ds_colors[[1]], length = unit(len, "npc")))
ref_lines <- list(geom_hline(yintercept = 0.5, colour = "grey60", linetype = "22"),
                  geom_vline(xintercept = 0, colour = "grey60", linetype = "22"))
prob_scales <- list(scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::percent),
                    scale_x_continuous(breaks = seq(-10, 40, 10)),
                    coord_cartesian(xlim = x_show, ylim = c(0, 1)))

# =====================================================================================
# Figure 3. FluSight ensemble
# =====================================================================================
und <- filter(und_all, model == ens)
fit <- fit_logit(und)
cat("FluSight ensemble:\n"); print(fit$coefs, width = Inf)
cat("\npredicted probability of underprediction by revision size (95% CI):\n")
print(fit_logit(und, seq(-10, 30, 10))$curve)

n_beyond <- sum(und$rev > x_show[2] | und$rev < x_show[1])
f3 <- ggplot(und, aes(rev)) +
    ref_lines + rug_ticks(und, 0.03, 0.15) +
    geom_ribbon(data = fit$curve, aes(ymin = lo, ymax = hi), fill = "grey50", alpha = 0.25) +
    geom_line(data = fit$curve, aes(y = p), linewidth = 1.2, colour = "black") +
    prob_scales +
    annotate("text", x = 1.5, y = 0.97, hjust = 0, vjust = 1, size = 4.6,
             label = sprintf("Odds ratio per 10-point revision: %.2f (95%% CI %.2f-%.2f)\np = %s, n = %d state-weeks",
                             fit$coefs$or10, fit$coefs$or10_lo, fit$coefs$or10_hi,
                             format.pval(fit$coefs$slope_p, digits = 2, eps = 1e-4), nrow(und))) +
    labs(x = "Eventual upward revision of the latest reported week (% of final value)",
         y = "Probability the ensemble median\nunderpredicts the current week",
         caption = sprintf("Ticks: individual state-weeks (top: underpredicted; bottom: not).\n%d state-weeks beyond the axis are included in the fit.", n_beyond)) +
    grid_y + theme(plot.caption = element_text(hjust = 0, size = 12, colour = "grey30"))
save_fig(f3, "fig3-underprediction.png", 9, 6.5)

# =====================================================================================
# Figure S2. The same regression for each of the other models
# =====================================================================================
min_n <- 100   # a regression on fewer state-weeks is not informative
# a model needs enough state-weeks and both outcomes (one that always underpredicts has no slope to estimate)
fits <- und_all |> filter(model %in% s2_models) |>
    filter(n() >= min_n, between(mean(under), 0.001, 0.999), .by = model) |>
    nest(.by = model) |> mutate(res = map(data, fit_logit))
coef_tab <- fits |> transmute(model, coefs = map(res, "coefs")) |> unnest(coefs) |> arrange(or10)
skipped <- und_all |> filter(model %in% s2_models, !model %in% fits$model) |>
    summarize(n = n(), share_under = mean(under), .by = model)
cat("\nOther models (increasing odds ratio):\n"); print(coef_tab, width = Inf)
if (nrow(skipped)) { cat("\nSkipped (too few state-weeks or one outcome only):\n"); print(skipped) }

# one panel per model (increasing odds ratio, reading order), plus a panel comparing the odds ratios
lvl <- coef_tab$model
curves <- fits |> transmute(model, curve = map(res, "curve")) |> unnest(curve)
curve_panel <- function(m) {
    ggplot(filter(curves, model == m), aes(rev)) +
        ref_lines + rug_ticks(filter(und_all, model == m), 0.05, 0.12) +
        geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey50", alpha = 0.25) +
        geom_line(aes(y = p), linewidth = 1) +
        prob_scales +
        labs(x = NULL, y = NULL, title = short(m)) +
        grid_y + theme(axis.text = element_text(size = 11),
                       plot.title = element_text(size = 13, hjust = 0.5, margin = margin(b = 4)))
}
or_panel <- ggplot(coef_tab |> mutate(model = factor(model, rev(lvl))), aes(or10, model)) +
    geom_vline(xintercept = 1, colour = "grey60", linetype = "22") +
    geom_errorbar(aes(xmin = or10_lo, xmax = or10_hi), width = 0, linewidth = 0.8, orientation = "y") +
    geom_point(size = 2.6) +
    scale_x_log10(breaks = c(1, 1.5, 2, 2.5)) +
    scale_y_discrete(labels = short) +
    labs(x = "OR per 10-point revision", y = NULL, title = "Odds ratios (95% CI)") +
    grid_x + theme(axis.text = element_text(size = 11), axis.title.x = element_text(size = 12),
                   plot.title = element_text(size = 13, hjust = 0.5, margin = margin(b = 4)),
                   plot.margin = margin(5, 18, 5, 5))
panels <- c(map(lvl, curve_panel), list(or_panel))
grid8 <- plot_grid(plotlist = panels, ncol = 4, labels = LETTERS[1:8], label_size = 16, align = "h", axis = "b")
figS2 <- plot_grid(
    plot_grid(ggdraw() + draw_label("Probability the median underpredicts the current week", angle = 90, size = 15),
              grid8, nrow = 1, rel_widths = c(0.03, 1)),
    ggdraw() + draw_label("Eventual upward revision of the latest reported week (% of final value), panels A-G", size = 15),
    ggdraw() + draw_label(paste("Panels ordered by increasing odds ratio. 95% CIs clustered by forecast date.",
                                "Ticks: state-weeks (top: underpredicted; bottom: not)."),
                          size = 12, colour = "grey30", x = 0.03, hjust = 0),
    ncol = 1, rel_heights = c(1, 0.05, 0.04))
save_fig(figS2, "figS2-underprediction-by-model.png", 15, 8)

