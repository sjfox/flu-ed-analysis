# Draft manuscript figures, built from the saved results of Parts 1-3 (run those first).
#   Figure 1  NSSP vs NHSN: national first reports vs final values, lead-lag, weeks until
#             values settle, and the typical revision by jurisdiction
#   Figure 2  Converting NHSN forecasts to NSSP: skill on both targets (natural scale), and
#             the ED leaderboard with converted forecasts (real-time anchors)
#   Figure 3  How revisions affect NSSP forecasts (options A-D, one file each)
#   Figure S1 Figure 2 on the log scale: skill on both targets and the ED leaderboard
# Outputs: archive/figs/ms/*.png (superseded by R/fig*.R in the main pipeline)

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(cowplot)
})
out <- "archive/figs/ms"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

R  <- readRDS("data/revisions_results.rds")
X  <- readRDS("data/cross_target_results.rds")
C  <- readRDS("data/conversion_results.rds")

# ---- shared style -----------------------------------------------------------------------
theme_set(theme_half_open(font_size = 15) +
              theme(plot.title = element_text(size = 15, face = "bold", margin = margin(l = 20, b = 6)),
                    plot.title.position = "plot",
                    legend.title = element_blank(),
                    strip.background = element_blank(),
                    strip.text = element_text(face = "bold")))
grid_y <- background_grid(major = "y", colour.major = "grey92")
grid_x <- background_grid(major = "x", colour.major = "grey92")
grid_xy <- background_grid(major = "xy", colour.major = "grey92")

# model colors (fixed per model); ensemble black, baseline grey
model_colors <- c(
    "CMU-TimeSeries"        = "#0072B2",
    "LosAlamos-DoSiDo"      = "#E69F00",
    "LosAlamos-ThinMint"    = "#009E73",
    "NAU-vulPES"            = "#CC79A7",
    "UGA_flucast-Copycat"   = "#56B4E9",
    "UGA_flucast-INFLAenza" = "#A6761D",
    "FluSight-ensemble"     = "#000000",
    "FluSight-baseline"     = "grey60"
)
short <- \(m) m |> str_replace("^UGA_flucast-", "UGA-") |> str_replace("^LosAlamos-", "LANL-") |>
    str_replace("^FluSight-", "FluSight ")
model_labels <- setNames(short(names(model_colors)), names(model_colors))

# dataset colors (not used for models)
ds_colors <- c("NSSP (ED visits)" = "#332288", "NHSN (admissions)" = "#D55E00")
save_fig <- \(p, f, w, h) ggsave(file.path(out, f), p, width = w, height = h, dpi = 300, bg = "white")

# =====================================================================================
# Figure 1. The two datasets
# =====================================================================================
# national series (top) with each week's revision as a bar strip underneath (same y scale for
# both datasets, so the revision sizes can be compared directly)
rev_us <- bind_rows(R$ed$rev_us |> mutate(ds = "NSSP (ED visits)"), R$hosp$rev_us |> mutate(ds = "NHSN (admissions)")) |>
    filter(report_week == 1)
rev_lim <- c(min(0, 100 * min(rev_us$rel_diff, na.rm = TRUE)), 100 * max(rev_us$rel_diff, na.rm = TRUE))
date_lim <- range(rev_us$target_end_date) + c(-4, 4)
nat_panel <- function(ds_name, ylab, scale_y = 1) {
    d <- rev_us |> filter(ds == ds_name)
    top <- ggplot(d, aes(target_end_date)) +
        geom_line(aes(y = final_value / scale_y), colour = "grey20", linewidth = 0.5) +
        geom_point(aes(y = final_value / scale_y, shape = "Final value"), size = 2.2, colour = "grey20") +
        geom_point(aes(y = reported_value / scale_y, shape = "First report"), size = 2.2,
                   colour = ds_colors[[ds_name]], stroke = 0.8) +
        scale_shape_manual(values = c("Final value" = 16, "First report" = 1),
                           breaks = c("First report", "Final value")) +
        scale_x_date(limits = date_lim, date_labels = "%b", date_breaks = "1 month", expand = c(0, 0)) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(c(0, 0.05))) +
        labs(x = NULL, y = ylab, title = paste0(ds_name, ", national")) +
        grid_y + theme(legend.position = c(0.65, 0.85), axis.text.x = element_blank(),
                       axis.ticks.x = element_blank(), plot.margin = margin(5, 8, 0, 5))
    bot <- ggplot(d, aes(target_end_date, 100 * rel_diff)) +
        geom_hline(yintercept = 0, colour = "grey60") +
        geom_col(fill = ds_colors[[ds_name]], width = 5) +
        scale_x_date(limits = date_lim, date_labels = "%b", date_breaks = "1 month", expand = c(0, 0)) +
        scale_y_continuous(limits = rev_lim, breaks = seq(0, 30, 10)) +
        labs(x = NULL, y = "Revised up\n(% of final)") +
        grid_y + theme(plot.margin = margin(12, 8, 5, 5))
    plot_grid(top, bot, ncol = 1, align = "v", axis = "lr", rel_heights = c(2.4, 1))
}
f1a <- nat_panel("NSSP (ED visits)", "Flu share of ED visits (%)")
f1b <- nat_panel("NHSN (admissions)", "Flu admissions (thousands)", 1000)

# lead-lag on the raw scale: median correlation (and IQR across jurisdictions) of the weekly
# values by shift
ll <- X$lead_lag_raw |> filter(series == "level") |>
    group_by(lag) |>
    summarize(med = median(r), lo = quantile(r, 0.25), hi = quantile(r, 0.75), .groups = "drop")
f1c <- ggplot(ll, aes(lag, med)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, fill = "grey40") +
    geom_line(linewidth = 0.9, colour = "grey15") + geom_point(size = 2.2, colour = "grey15") +
    scale_x_continuous(breaks = -4:4) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Weeks by which NSSP leads NHSN", y = "Correlation (median, IQR)", title = "Lead-lag") +
    grid_y

# peak timing: admissions peak week minus ED peak week, every jurisdiction
pk <- X$peak_timing |> count(peak_diff)
f1d <- ggplot(pk, aes(peak_diff, n)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_col(width = 0.7, fill = "grey35") +
    geom_text(aes(label = n), vjust = -0.4, size = 4.2) +
    scale_x_continuous(breaks = seq(min(pk$peak_diff), max(pk$peak_diff))) +
    scale_y_continuous(expand = expansion(c(0, 0.12))) +
    labs(x = "Weeks by which NSSP peaks first", y = "Jurisdictions", title = "Peak timing") +
    grid_y

# weeks until values settle (within 5% of final or the absolute floor, and stay there)
stab_cat <- \(w) cut(w, c(0, 1, 2, 3, 5, Inf), c("1", "2", "3", "4-5", "6+"))
stab <- bind_rows(R$ed$stab |> mutate(dataset = "NSSP (ED visits)"),
                  R$hosp$stab |> mutate(dataset = "NHSN (admissions)")) |>
    mutate(dataset = factor(dataset, names(ds_colors)), cat = stab_cat(weeks_to_stable)) |>
    count(dataset, cat, .drop = FALSE) |>
    group_by(dataset) |> mutate(pct = 100 * n / sum(n)) |> ungroup()
f1e <- ggplot(stab, aes(cat, pct, fill = dataset)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = ds_colors) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(c(0, 0.02))) +
    labs(x = "Weeks until the value settles", y = "State-weeks (%)", title = "Stabilization") +
    grid_y + theme(legend.position = c(0.4, 0.85))

# typical (median) absolute revision of the first report, by jurisdiction
box <- bind_rows(R$ed$state_summ |> mutate(dataset = "NSSP (ED visits)"),
                 R$hosp$state_summ |> mutate(dataset = "NHSN (admissions)")) |>
    mutate(dataset = factor(dataset, names(ds_colors)))
f1f <- ggplot(box, aes(dataset, median_abs_rel, colour = dataset)) +
    geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.5) +
    geom_jitter(width = 0.12, height = 0, size = 1.1, alpha = 0.6) +
    scale_colour_manual(values = ds_colors, guide = "none") +
    scale_x_discrete(labels = \(x) str_replace(x, " \\(", "\n(")) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(c(0, 0.05))) +
    labs(x = NULL, y = "Median revision of first report (%)", title = "Revision size by jurisdiction") +
    grid_y

fig1 <- plot_grid(
    plot_grid(f1a, f1b, nrow = 1, labels = c("A", "B"), label_size = 18),
    plot_grid(f1c, f1d, f1e, f1f, nrow = 1, labels = c("C", "D", "E", "F"), label_size = 18,
              rel_widths = c(1, 1, 1.1, 0.85)),
    ncol = 1, rel_heights = c(1.1, 1))
save_fig(fig1, "fig1-datasets.png", 16, 10.5)

# =====================================================================================
# Figure 2. Converting NHSN forecasts to NSSP
# =====================================================================================
# Model names in B are coloured and act as the legend for both panels; both panels
# share the same log axis; panel letters are patchwork tags.
rwis_breaks <- c(0.4, 0.5, 0.7, 1, 1.4, 2)
f2_theme <- theme(plot.title = element_text(size = 15, face = "bold", margin = margin(l = 26, b = 8)),
                  plot.tag = element_text(size = 19, face = "bold"), plot.tag.position = c(0, 1),
                  plot.tag.location = "plot",
                  axis.title = element_text(size = 13), axis.text = element_text(size = 11.5))
# coloured, bold label for highlighted models; grey for the rest
lab_md <- \(m) ifelse(m %in% names(model_colors),
                      sprintf("<span style='color:%s'>**%s**</span>", model_colors[m], short(m)),
                      sprintf("<span style='color:grey45'>%s</span>", short(m)))

# skill on both targets; used for Fig 2A (natural scale) and Fig S1 (log scale)
skill_scatter <- function(sc, title = "Skill on both targets") {
    big <- X$rel_primary |> filter(scale == sc) |> mutate(model = factor(model, names(model_colors)))
    small <- X$loc_rel_all |> filter(scale == sc) |> mutate(model = factor(model, names(model_colors)))
    lims <- c(0.35, 2.2)   # covers every location on both scales, so Fig 2A and S1 share axes
    ggplot(mapping = aes(colour = model, fill = model)) +
        geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey55") +
        geom_hline(yintercept = 1, colour = "grey88") + geom_vline(xintercept = 1, colour = "grey88") +
        annotate("text", x = lims[1] * 1.06, y = lims[2] * 0.95, label = "Relatively better\non NHSN", hjust = 0, vjust = 1,
                 size = 3.8, colour = "grey45", lineheight = 0.9) +
        annotate("text", x = lims[2] * 0.95, y = lims[1] * 1.06, label = "Relatively better\non NSSP", hjust = 1, vjust = 0,
                 size = 3.8, colour = "grey45", lineheight = 0.9) +
        annotate("text", x = lims[2] * 0.88, y = lims[2] * 0.88 * 1.04, label = "Equal skill", angle = 45, hjust = 1, vjust = 0,
                 size = 3.6, colour = "grey45") +
        geom_point(data = small, aes(hosp, ed), size = 1.6, alpha = 0.3, stroke = 0) +
        geom_point(data = big, aes(rwis_hosp, rwis_ed), shape = 21, size = 4.4, colour = "white", stroke = 0.7) +
        scale_colour_manual(values = model_colors, aesthetics = c("colour", "fill"), guide = "none") +
        scale_x_log10(limits = lims, breaks = rwis_breaks, expand = c(0, 0)) +
        scale_y_log10(limits = lims, breaks = rwis_breaks, expand = c(0, 0)) +
        coord_equal(clip = "off") +
        labs(x = "Relative WIS, NHSN admissions", y = "Relative WIS, NSSP ED visits",
             title = title) +
        grid_xy + f2_theme
}

# leaderboard: every model scored on ED; real-time anchors for the converted forecasts. Condensed
# to the highlighted models plus one row for all other (converted) models. Used for Fig 2B
# (natural scale) and Fig S1B (log scale).
type_scale <- scale_shape_manual(values = c("Submitted NSSP forecast" = 16, "Converted NHSN forecast" = 21),
                                 breaks = c("Submitted NSSP forecast", "Converted NHSN forecast"), name = NULL)
dumbbells <- \(d) d |> group_by(source_model) |> filter(n() == 2) |>
    summarize(lo = min(rwis), hi = max(rwis), row = first(row), .groups = "drop")
leaderboard <- function(rw, title = "NSSP leaderboard with converted NHSN forecasts") {
    lb <- rw |> mutate(type = if_else(kind == "native", "Submitted NSSP forecast", "Converted NHSN forecast"),
                       hl = source_model %in% names(model_colors),
                       colour_key = if_else(hl, source_model, "other"))
    other_lab <- sprintf("Other models, converted (n = %d)", n_distinct(lb$source_model[!lb$hl]))
    hl_order <- lb |> filter(hl) |> group_by(source_model) |> summarize(best = min(rwis)) |>
        arrange(desc(best)) |> pull(source_model)
    lb <- lb |> mutate(row = factor(if_else(hl, source_model, other_lab), c(other_lab, hl_order)))
    xlim <- range(c(0.65, 1.55, lb$rwis * c(0.97, 1.03)))
    ggplot(lb, aes(rwis, row)) +
        geom_hline(yintercept = 1.5, colour = "grey80") +
        geom_vline(xintercept = 1, linetype = "22", colour = "grey55") +
        geom_segment(data = dumbbells(filter(lb, hl)), aes(x = lo, xend = hi, y = row, yend = row),
                     colour = "grey75", linewidth = 1.1) +
        geom_point(data = \(d) filter(d, !hl), aes(shape = type), size = 2.3, stroke = 0.7, colour = "grey50",
                   fill = "white", position = position_jitter(width = 0, height = 0.22, seed = 2)) +
        geom_point(data = \(d) filter(d, hl), aes(colour = colour_key, shape = type), size = 4, stroke = 1.3, fill = "white") +
        scale_colour_manual(values = model_colors, guide = "none") + type_scale +
        guides(shape = guide_legend(override.aes = list(size = 3.5, colour = "grey20"))) +
        scale_y_discrete(limits = c(other_lab, hl_order),
                         labels = \(x) ifelse(x == other_lab, sprintf("<span style='color:grey40'>%s</span>",
                                                                     str_replace(x, ", ", ",<br>")), lab_md(x))) +
        scale_x_log10(limits = xlim, breaks = rwis_breaks) +
        labs(x = "Relative WIS, NSSP ED visits", y = NULL, title = title) +
        grid_x + f2_theme +
        theme(axis.text.y = ggtext::element_markdown(size = 12, lineheight = 1.1), axis.ticks.y = element_blank(),
              legend.position = "inside", legend.position.inside = c(0.98, 0.97), legend.justification = c(1, 1),
              legend.text = element_text(size = 11.5),
              legend.background = element_rect(fill = "white", colour = "grey85"), legend.margin = margin(4, 8, 4, 6))
}

fig2 <- patchwork::wrap_plots(skill_scatter("natural"), leaderboard(C$all_rwis), nrow = 1, widths = c(1, 0.95)) +
    patchwork::plot_annotation(tag_levels = "A")
save_fig(fig2, "fig2-conversion.png", 14, 7)

# Figure S1: the same two panels on the log scale
figS1 <- patchwork::wrap_plots(skill_scatter("log", "Skill on both targets (log scale)"),
                               leaderboard(C$all_rwis_log, "NSSP leaderboard (log scale)"),
                               nrow = 1, widths = c(1, 0.95)) +
    patchwork::plot_annotation(tag_levels = "A")
save_fig(figS1, "figS1-skill-log-scale.png", 14, 7)

# =====================================================================================
# Figure 3. Revisions and underprediction of NSSP forecasts
# =====================================================================================
# Logistic regression: does the eventual revision of the latest reported week (the week
# before the reference date) predict that the ensemble's horizon-0 median (the first week
# without data) falls below
# the final value? States only, every state-week with a forecast and a defined revision.
ens <- "FluSight-ensemble"
rev_latest <- R$ed$rev1_slim |>
    transmute(location, reference_date = target_end_date + 7, rev = 100 * rel_diff)
und <- read_csv("data/ed_forecasts_quantiles.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(model == ens, horizon == 0, location != "US") |>
    inner_join(rev_latest, by = c("reference_date", "location")) |>
    filter(is.finite(rev)) |>                          # revision undefined when the final value is 0
    mutate(under = as.integer(q0.5 < observed))
fit <- glm(under ~ rev, family = binomial, data = und)
# standard errors clustered by reference date (states forecast the same week are not independent)
ct <- lmtest::coeftest(fit, vcov = sandwich::vcovCL(fit, cluster = ~reference_date))
est <- tibble(term = rownames(ct), estimate = ct[, 1], std_error = ct[, 2], z = ct[, 3], p_value = ct[, 4]) |>
    mutate(odds_ratio = exp(estimate), or_lo = exp(estimate - 1.96 * std_error), or_hi = exp(estimate + 1.96 * std_error),
           n = nrow(und))
write_csv(est, file.path(out, "fig3-logistic-estimates.csv"))
print(est)

# fitted probability with a 95% interval (link scale, clustered SEs)
V <- sandwich::vcovCL(fit, cluster = ~reference_date)
grid <- tibble(rev = seq(min(und$rev), max(und$rev), length.out = 200))
X3 <- cbind(1, grid$rev)
eta <- drop(X3 %*% coef(fit)); se <- sqrt(rowSums((X3 %*% V) * X3))
grid <- grid |> mutate(p = plogis(eta), lo = plogis(eta - 1.96 * se), hi = plogis(eta + 1.96 * se))
or10 <- est |> filter(term == "rev") |> mutate(across(c(odds_ratio, or_lo, or_hi), \(x) x^10))
# the x axis shows the range holding nearly all state-weeks; the few beyond it stay in the fit
x_show <- c(-10, 40)
n_beyond <- sum(und$rev > x_show[2] | und$rev < x_show[1])
f3 <- ggplot(und, aes(rev)) +
    geom_hline(yintercept = 0.5, colour = "grey60", linetype = "22") +
    geom_vline(xintercept = 0, colour = "grey60", linetype = "22") +
    geom_rug(data = filter(und, under == 1), sides = "t", alpha = 0.15, colour = ds_colors[[1]], length = unit(0.03, "npc")) +
    geom_rug(data = filter(und, under == 0), sides = "b", alpha = 0.15, colour = ds_colors[[1]], length = unit(0.03, "npc")) +
    geom_ribbon(data = grid, aes(ymin = lo, ymax = hi), fill = "grey50", alpha = 0.25) +
    geom_line(data = grid, aes(y = p), linewidth = 1.2, colour = "black") +
    scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::percent) +
    scale_x_continuous(breaks = seq(-10, 40, 10)) +
    coord_cartesian(xlim = x_show, ylim = c(0, 1)) +
    annotate("text", x = 1.5, y = 0.97, hjust = 0, vjust = 1, size = 4.6,
             label = sprintf("Odds ratio per 10-point revision: %.2f (95%% CI %.2f-%.2f)\np = %s, n = %d state-weeks",
                             or10$odds_ratio, or10$or_lo, or10$or_hi,
                             format.pval(or10$p_value, digits = 2, eps = 1e-4), nrow(und))) +
    labs(x = "Eventual upward revision of the latest reported week (% of final value)",
         y = "Probability the ensemble median\nunderpredicts the current week",
         caption = sprintf("Ticks: individual state-weeks (top: underpredicted; bottom: not).\n%d state-weeks beyond the axis are included in the fit.", n_beyond)) +
    grid_y + theme(plot.caption = element_text(hjust = 0, size = 12, colour = "grey30"))
save_fig(f3, "fig3-underprediction.png", 9, 6.5)

# comparison: the same fit on a signed square-root x axis, showing every state-week
signed_sqrt <- scales::trans_new("signed_sqrt", \(x) sign(x) * sqrt(abs(x)), \(x) sign(x) * x^2)
f3_sqrt <- f3 +
    scale_x_continuous(trans = signed_sqrt, breaks = c(-20, -5, 0, 5, 10, 20, 40, 60, 100)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(caption = "Ticks: individual state-weeks (top: underpredicted; bottom: not).\nSquare-root axis; every state-week is shown.")
save_fig(plot_grid(f3 + labs(title = "Linear axis (zoomed to -10 to 40%)"),
                   f3_sqrt + labs(title = "Square-root axis (all data)"),
                   nrow = 1, labels = c("A", "B"), label_size = 18),
         "../explore/fig3-axis-comparison.png", 18, 6.8)

# predicted probability of underprediction at set revision sizes (ensemble, clustered 95% CI)
Xp <- cbind(1, seq(-10, 30, 10))
eta_p <- drop(Xp %*% coef(fit)); se_p <- sqrt(rowSums((Xp %*% V) * Xp))
write_csv(tibble(revision_pct = Xp[, 2], prob = plogis(eta_p),
                 lo = plogis(eta_p - 1.96 * se_p), hi = plogis(eta_p + 1.96 * se_p)),
          file.path(out, "fig3-predicted-probabilities.csv"))

# =====================================================================================
# Figure S2. The same regression for selected models scored on ED visits
# =====================================================================================
min_n <- 100   # a regression on fewer state-weeks is not informative
s2_models <- c("UGA_flucast-INFLAenza", "NAU-vulPES", "CMU-TimeSeries", "LosAlamos-ThinMint",
               "UGA_flucast-Copycat", "FluSight-baseline", "LosAlamos-DoSiDo")
und_all <- read_csv("data/ed_forecasts_quantiles.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(horizon == 0, location != "US", model %in% s2_models) |>
    inner_join(rev_latest, by = c("reference_date", "location")) |>
    filter(is.finite(rev)) |>
    mutate(under = as.integer(q0.5 < observed))
fit_one <- function(d) {
    f <- glm(under ~ rev, family = binomial, data = d)
    Vm <- sandwich::vcovCL(f, cluster = ~reference_date)
    b <- coef(f); se <- sqrt(diag(Vm)); z <- b / se
    g <- tibble(rev = seq(-10, 40, length.out = 120)); Xg <- cbind(1, g$rev)
    eg <- drop(Xg %*% b); sg <- sqrt(rowSums((Xg %*% Vm) * Xg))
    list(coefs = tibble(n = nrow(d), share_under = mean(d$under),
                        intercept = b[[1]], intercept_se = se[[1]], intercept_p = 2 * pnorm(-abs(z[[1]])),
                        slope = b[[2]], slope_se = se[[2]], slope_p = 2 * pnorm(-abs(z[[2]])),
                        or10 = exp(10 * b[[2]]), or10_lo = exp(10 * (b[[2]] - 1.96 * se[[2]])),
                        or10_hi = exp(10 * (b[[2]] + 1.96 * se[[2]])), p_at0 = plogis(b[[1]])),
         curve = g |> mutate(p = plogis(eg), lo = plogis(eg - 1.96 * sg), hi = plogis(eg + 1.96 * sg)))
}
# a model needs enough state-weeks and both outcomes (one that always underpredicts has no slope to estimate)
fits <- und_all |> filter(n() >= min_n, between(mean(under), 0.001, 0.999), .by = model) |>
    nest(.by = model) |> mutate(res = map(data, fit_one))
coefs <- fits |> transmute(model, coefs = map(res, "coefs")) |> unnest(coefs)
coef_tab <- coefs |> arrange(or10)   # increasing odds ratio
skipped <- und_all |> summarize(n = n(), share_under = mean(under), .by = model) |> filter(!model %in% fits$model)
write_csv(coef_tab, file.path(out, "figS2-logistic-by-model.csv"))
print(coef_tab, width = Inf); print(skipped)

# one panel per model (increasing odds ratio, reading order), plus a panel comparing the odds ratios
lvl <- coef_tab$model
curves <- fits |> transmute(model, curve = map(res, "curve")) |> unnest(curve)
ticks <- und_all |> filter(model %in% lvl)
curve_panel <- function(m) {
    tk <- filter(ticks, model == m)
    ggplot(filter(curves, model == m), aes(rev)) +
        geom_hline(yintercept = 0.5, colour = "grey60", linetype = "22") +
        geom_vline(xintercept = 0, colour = "grey60", linetype = "22") +
        geom_rug(data = filter(tk, under == 1), sides = "t", alpha = 0.12, colour = ds_colors[[1]], length = unit(0.05, "npc")) +
        geom_rug(data = filter(tk, under == 0), sides = "b", alpha = 0.12, colour = ds_colors[[1]], length = unit(0.05, "npc")) +
        geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey50", alpha = 0.25) +
        geom_line(aes(y = p), linewidth = 1) +
        scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::percent) +
        scale_x_continuous(breaks = seq(-10, 40, 10)) +
        coord_cartesian(xlim = c(-10, 40), ylim = c(0, 1)) +
        labs(x = NULL, y = NULL, title = short(m)) +
        grid_y + theme(axis.text = element_text(size = 11),
                       plot.title = element_text(size = 13, hjust = 0.5, margin = margin(b = 4)))
}
or_panel <- ggplot(coef_tab |> mutate(model = factor(model, rev(lvl))), aes(or10, model)) +
    geom_vline(xintercept = 1, colour = "grey60", linetype = "22") +
    geom_errorbarh(aes(xmin = or10_lo, xmax = or10_hi), height = 0, linewidth = 0.8) +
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

message("Manuscript figures written to ", out)
