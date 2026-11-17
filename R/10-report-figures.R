# Simplified figures for the Part 2 report (report-part2-conversion.Rmd).
# Reads results saved by R/07 (part2_results.rds) and R/09 (penalty_results.rds).
# Outputs figs/r2-*.png

suppressPackageStartupMessages({
    library(tidyverse)
    library(cowplot)
})
r <- readRDS("data/part2_results.rds")
pr <- readRDS("data/penalty_results.rds")

col_nat <- "#2a78d6"; col_conv <- "#eb6834"; col_grey <- "#8a8a8a"; col_ink <- "#1a1a1a"
theme_set(theme_half_open(font_size = 12) + background_grid(major = "x", colour.major = "grey90") +
              theme(legend.position = "top", legend.justification = "left",
                    plot.title.position = "plot", strip.background = element_blank(),
                    strip.text = element_text(face = "bold"),
                    plot.title = element_text(size = 13, face = "bold"),
                    plot.subtitle = element_text(size = 11, colour = "grey30")))
short <- \(m) m |> str_replace("^UGA_flucast-", "UGA-") |> str_replace("^LosAlamos-", "LANL-") |>
    str_replace("^FluSight-", "FluSight ") |> str_remove(" \\[conv\\]$")
save <- \(p, f, w, h) ggsave(file.path("figs", f), p, width = w, height = h, dpi = 200, bg = "white")

# ---- 1. What a converted forecast looks like ---------------------------------------------------
ex <- pr$example |> mutate(series = recode(series, converted = "Admissions ensemble, converted to ED",
                                           native = "ED ensemble (submitted)"))
ex_cols <- c("Admissions ensemble, converted to ED" = col_conv, "ED ensemble (submitted)" = col_nat)
p1 <- ggplot(ex, aes(target_end_date)) +
    geom_ribbon(aes(ymin = 100 * q0.025, ymax = 100 * q0.975, fill = series), alpha = 0.15) +
    geom_line(aes(y = 100 * q0.5, colour = series), linewidth = 0.8) +
    geom_point(data = pr$example_obs, aes(y = 100 * observed), size = 1.1, colour = col_ink) +
    facet_wrap(~location_name, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = ex_cols, name = NULL) + scale_fill_manual(values = ex_cols, name = NULL) +
    scale_x_date(date_labels = "%b") +
    labs(x = NULL, y = "Flu share of ED visits (%)",
         subtitle = "1-week-ahead median (line) and 95% interval (band); dots are the observed values") +
    background_grid(major = "y", colour.major = "grey90") +
    theme(legend.text = element_text(margin = margin(r = 16)))
save(p1, "r2-example.png", 11, 4)

# ---- 2. Same models: native vs converted ---------------------------------------------------------
sv <- r$sel_variant
vr <- r$val_rwis |> filter(variant %in% c("native", sv)) |> select(model, kind, est) |>
    pivot_wider(names_from = kind, values_from = est) |>
    mutate(name = fct_reorder(short(model), -native), pct = 100 * (converted / native - 1))
p2 <- ggplot(vr, aes(y = name)) +
    geom_vline(xintercept = 1, colour = col_grey, linetype = "22") +
    geom_segment(aes(x = native, xend = converted, yend = name), colour = "grey70", linewidth = 1.2) +
    geom_point(aes(x = native, colour = "Own ED forecast"), size = 3.5) +
    geom_point(aes(x = converted, colour = "Its admissions forecast, converted to ED"), size = 3.5) +
    geom_text(aes(x = pmax(native, converted) + 0.03, label = sprintf("%+.0f%%", pct)),
              hjust = 0, size = 3.6, colour = "grey25") +
    scale_colour_manual(values = c("Own ED forecast" = col_nat,
                                   "Its admissions forecast, converted to ED" = col_conv),
                        breaks = c("Own ED forecast", "Its admissions forecast, converted to ED"), name = NULL) +
    scale_x_continuous(limits = c(0.6, 1.33), breaks = seq(0.6, 1.2, 0.1)) +
    labs(x = "Relative WIS on ED (lower is better; 1 = FluSight baseline)", y = NULL) +
    theme(legend.text = element_text(margin = margin(r = 16)))
save(p2, "r2-same-models.png", 9, 4.6)

# ---- 3. Loss by horizon ---------------------------------------------------------------------------
hh <- r$penalty_h_pooled |> mutate(across(c(est, lo, hi), \(x) 100 * (x - 1)))
p3 <- ggplot(hh, aes(factor(horizon), est)) +
    geom_col(fill = col_conv, width = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = "grey30") +
    geom_text(aes(label = sprintf("%.0f%%", est)), nudge_x = -0.2, vjust = -0.5, hjust = 1, colour = "grey15", fontface = "bold", size = 4.2) +
    geom_hline(yintercept = 0, colour = col_ink) +
    labs(x = "Weeks ahead (0 = current week)", y = "Converted WIS vs own ED forecast (% worse)") +
    background_grid(major = "y", colour.major = "grey90")
save(p3, "r2-horizon.png", 6, 4)

# ---- 4. Why: models lose their ED-specific edge ------------------------------------------------------
ms <- pr$model_skill |>
    bind_rows(tibble(model = "FluSight-baseline", penalty_log = pr$baseline_penalty$log, ed_vs_hosp = 1)) |>
    mutate(edge = 100 * (1 / ed_vs_hosp - 1), loss = 100 * (penalty_log - 1), name = short(model),
           is_base = model == "FluSight-baseline")
base_loss <- 100 * (pr$baseline_penalty$log - 1)
fit <- lm(loss ~ edge, data = ms)
p4 <- ggplot(ms, aes(edge, loss)) +
    geom_abline(intercept = coef(fit)[1], slope = coef(fit)[2], colour = "grey75", linewidth = 0.8) +
    geom_hline(yintercept = base_loss, colour = col_grey, linetype = "22") +
    annotate("text", x = 26, y = base_loss - 1.6, hjust = 1, size = 3.5, colour = "grey35",
             label = sprintf("Cost of the conversion itself (baseline: %.0f%%)", base_loss)) +
    geom_point(aes(colour = is_base), size = 3.5) +
    ggrepel::geom_text_repel(aes(label = name), size = 3.5, colour = "grey15", seed = 2,
                             box.padding = 0.45, min.segment.length = 0.3) +
    scale_colour_manual(values = c(`FALSE` = col_conv, `TRUE` = col_grey), guide = "none") +
    scale_x_continuous(limits = c(-5, 27)) + scale_y_continuous(limits = c(0, 40)) +
    labs(x = "How much better the model is at ED than at admissions (%, from Part 1)",
         y = "Accuracy lost by converting (% worse)") +
    background_grid(major = "xy", colour.major = "grey90")
save(p4, "r2-why.png", 8, 5)

# ---- 5. Leaderboard: native ED models and converted admission-only models --------------------------
ar <- r$all_rwis |> filter(group != "Converted (also forecast ED)") |>
    mutate(name = fct_reorder(short(model), -rwis),
           grp = if_else(kind == "native", "Submitted ED forecast", "Admissions-only model, converted"))
p5 <- ggplot(ar, aes(rwis, name, colour = grp)) +
    geom_vline(xintercept = 1, colour = col_grey, linetype = "22") +
    geom_segment(aes(x = 0.6, xend = rwis, yend = name), linewidth = 0.4, alpha = 0.35) +
    geom_point(size = 2.8) +
    scale_colour_manual(values = c("Submitted ED forecast" = col_nat, "Admissions-only model, converted" = col_conv),
                        breaks = c("Submitted ED forecast", "Admissions-only model, converted"), name = NULL) +
    scale_x_continuous(limits = c(0.6, NA), expand = expansion(mult = c(0, 0.03))) +
    labs(x = "Relative WIS on ED (lower is better; 1 = FluSight baseline)", y = NULL) +
    theme(legend.text = element_text(margin = margin(r = 16)), axis.text.y = element_text(size = 10))
save(p5, "r2-leaderboard.png", 8.5, 9)

# ---- 6. Ensembles --------------------------------------------------------------------------------
ens_lab <- c("Pooled: native + converted admissions-only" = "Add converted models to the ED ensemble",
             "50/50: native ensemble + converted ensemble" = "Average the ED and converted ensembles 50/50",
             "Pooled (1-week ratio)" = "Add converted models (simpler 1-week ratio mapping)",
             "Converted ensemble" = "Converted ensemble on its own")
en <- r$ens |> filter(metric == "WIS vs native ensemble", scale == "natural", model %in% names(ens_lab)) |>
    mutate(name = factor(ens_lab[model], rev(ens_lab)), across(c(est, lo, hi), \(x) 100 * (x - 1)))
p6 <- ggplot(en, aes(est, name)) +
    geom_vline(xintercept = 0, colour = col_ink) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.18, colour = "grey45", orientation = "y") +
    geom_point(size = 3.5, colour = col_conv) +
    geom_text(aes(label = sprintf("%+.0f%%", est)), vjust = -1.1, size = 3.6, colour = "grey20") +
        scale_x_continuous(limits = c(-5, 48)) +
    labs(x = "% worse than the submitted ED ensemble (95% CI)", y = NULL)
save(p6, "r2-ensembles.png", 9, 3.6)
message("figures written")

# ---- 7. WIS components: own ED forecast vs converted, per model -----------------------------------
cm <- pr$components_model
pooled <- cm |> filter(model != "FluSight-baseline") |> group_by(variant) |>
    summarize(across(c(wis, disp, over, under), mean)) |> mutate(model = "All 7 teams (pooled)")
cmp <- bind_rows(cm |> select(model, variant, wis, disp, over, under), pooled) |>
    group_by(model) |> mutate(base = wis[variant == "native"]) |> ungroup() |>
    mutate(across(c(wis, disp, over, under), \(x) 100 * x / base))
ord <- cmp |> filter(variant == "converted", model != "All 7 teams (pooled)") |> arrange(wis) |> pull(model)
lvl <- c(short(ord), "All 7 teams (pooled)")
comp_cols <- c(Dispersion = "#a3acb9", Overprediction = "#c8553d", Underprediction = "#2e8b8b")
long <- cmp |> pivot_longer(c(disp, over, under), names_to = "component", values_to = "pct") |>
    mutate(component = factor(recode(component, disp = "Dispersion", over = "Overprediction",
                                     under = "Underprediction"), names(comp_cols)),
           name = factor(if_else(model == "All 7 teams (pooled)", model, short(model)), lvl),
           forecast = factor(recode(variant, native = "Own ED", converted = "Converted"), c("Converted", "Own ED")))
pa <- ggplot(long, aes(pct, forecast, fill = component)) +
    geom_col(width = 0.75, colour = "white", linewidth = 0.4,
             position = position_stack(reverse = TRUE)) +
    geom_text(data = cmp |> mutate(name = factor(if_else(model == "All 7 teams (pooled)", model, short(model)), lvl),
                                   forecast = factor(recode(variant, native = "Own ED", converted = "Converted"),
                                                     c("Converted", "Own ED"))),
              aes(wis, forecast, label = sprintf("%.0f", wis)), inherit.aes = FALSE,
              hjust = -0.2, size = 3.2, colour = "grey25") +
    facet_grid(name ~ ., switch = "y") +
    scale_fill_manual(values = comp_cols, name = NULL) +
    scale_x_continuous(limits = c(0, 150), breaks = seq(0, 150, 25), expand = expansion(mult = c(0, 0.01))) +
    labs(x = "Mean WIS (own ED forecast = 100)", y = NULL, title = "A. WIS split into its three parts") +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
          panel.spacing.y = unit(2, "pt"), axis.text.y = element_text(size = 9, colour = "grey35"),
          legend.text = element_text(margin = margin(r = 14)))
delta <- long |> select(name, component, forecast, pct) |>
    pivot_wider(names_from = forecast, values_from = pct) |> mutate(change = Converted - `Own ED`)
pb <- ggplot(delta, aes(change, component, fill = component)) +
    geom_vline(xintercept = 0, colour = col_ink) +
    geom_col(width = 0.7) +
    facet_grid(name ~ ., switch = "y") +
    scale_fill_manual(values = comp_cols, guide = "none") +
    scale_y_discrete(limits = rev(names(comp_cols))) +
    labs(x = "Change after converting (points, own ED WIS = 100)", y = NULL, title = "B. What changed") +
    theme(strip.text.y.left = element_blank(), panel.spacing.y = unit(2, "pt"),
          axis.text.y = element_text(size = 9, colour = "grey35"), legend.position = "none")
leg <- get_legend(pa)
fig7 <- plot_grid(leg, plot_grid(pa + theme(legend.position = "none"), pb, nrow = 1, rel_widths = c(1.35, 1), align = "h", axis = "tb"),
                  ncol = 1, rel_heights = c(0.05, 1))
save(fig7, "r2-components.png", 12, 9)
