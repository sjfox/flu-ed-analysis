# Figure 2 and Figure S1. Converting NHSN admission forecasts into NSSP ED-visit forecasts.
#   A  Skill on both targets: relative WIS on admissions (y) vs on ED (x, as in B) for the 8
#      models that forecast both (large points: overall; small points: each jurisdiction)
#   B  ED leaderboard: each model's submitted ED forecast and its converted admission forecast
#      (real-time anchors), plus every other admission model, converted (scored without two
#      Alabama reporting-failure rounds, see below)
# Figure 2 scores on the natural scale (FluSight convention); Figure S1 repeats both panels on
# the log scale (Bosse et al. 2023, PLoS Comput Biol): log(admission count + 1), their
# convention for counts, and log(ED proportion + 0.0001): ED proportions are reported to 0.01%,
# so 0.0001 is one reporting unit, the analogue of adding one count. The transform is applied to
# every predictive quantile and observation before scoring.
# Outputs: figs/fig2-conversion.png, figs/figS1-skill-log-scale.png; the relative WIS values
# behind both are printed to logs/fig2-conversion.log.
#
# Relative WIS follows the FluSight ED evaluation report (Hines et al., Table 1) exactly:
# pairwise relative skill (scoringutils::get_pairwise_comparisons), i.e. the geometric mean of
# pairwise mean-WIS ratios over the forecasts each pair shares, scaled to FluSight-baseline,
# computed among the 8 primary models on every forecast they submitted. Jurisdiction values
# (A, small points) repeat the comparison within each jurisdiction. The ED values reproduce
# Table 1; admissions use the same method. B uses the same method among the 8 models' submitted
# ED forecasts, and adds each converted model to that pool on its own (a 9-model comparison), so
# the submitted points stay fixed and every converted model is compared against the same pool.
#
# Conversion (1-week ratio on the odds scale), applied to every quantile of an admission forecast:
#   odds(ED_hat) = odds(E_a + ce) * (H_hat + ch) / (H_a + ch),   odds(p) = p / (1 - p)
#   ED_hat = odds(ED_hat) / (1 + odds(ED_hat)) - ce
#   Scaling the odds rather than the proportion keeps ED_hat between 0 and 1 by construction;
#   at realistic ED levels (under ~20%) odds and proportion nearly coincide, so this is close to
#   scaling the proportion by the admissions ratio.
#   a = the latest week both series have in the data published by the forecast deadline (the
#   anchor week); E_a, H_a = ED and admissions in week a as published then.
# Reporting failures: forecast rounds whose anchor-week admissions were first reported at under
# 10% of the final value. In 2025-26 these are two Alabama rounds (reference dates 2026-01-31 and
# 2026-02-21: 8 and 6 admissions first reported vs 250 and 437 final), where the conversion
# ratio is inflated 29x and 58x. Every forecast in B (submitted and converted, all models and
# horizons) is scored without those two location-rounds, so B's submitted values differ slightly
# from A's and from Table 1. Panel A drops nothing.
#
# Evaluation: 2025-26, 49 jurisdictions (no Missouri or Wyoming), horizons 0-3, reference dates
# 2025-11-22 to 2026-05-23, final data as of 2026-07-08. Requires R/00-data.R.

source("R/01-style.R")
suppressPackageStartupMessages({
    library(arrow)
    library(scoringutils)
})

baseline <- "FluSight-baseline"
primary <- names(model_colors)   # the 8 models in the FluSight ED evaluation that also forecast admissions
unit_keys <- c("reference_date", "location", "horizon")
ce <- 1e-4        # ED proportion offset (reporting resolution), avoids dividing by zero
ch <- 1           # admissions count offset

locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
truth <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% locs$location)
fc_all <- read_parquet("data/fc_both.parquet")

# log-scale offsets: one reporting unit of each target (1 admission; 0.01% of ED visits)
to_log <- \(x, target) if_else(target == "hosp", log(x + ch), log(x + ce))

# pairwise relative skill against the baseline, overall or within each `by` group
pairwise_rwis <- \(s, by = NULL) get_pairwise_comparisons(
    scoringutils:::new_scores(data.table::as.data.table(s |> select(model, all_of(unit_keys), wis)), metrics = "wis"),
    compare = "model", by = by, metric = "wis", baseline = baseline) |>
    as_tibble() |> distinct(model, across(all_of(by)), rwis = wis_scaled_relative_skill)

# =====================================================================================
# A. Skill on both targets (the 8 models, every forecast they submitted)
# =====================================================================================
fc <- fc_all |>
    filter(model %in% primary) |>
    inner_join(truth, by = c("target", "target_end_date", "location"))

fu <- c("model", "target", "target_end_date", unit_keys)
scores <- map_dfr(c("log", "natural"), \(sc) {
    f <- if (sc == "log") fc |> mutate(predicted = to_log(predicted, target),
                                       observed = to_log(observed, target)) else fc
    f |> select(all_of(fu), quantile_level, predicted, observed) |>
        as_forecast_quantile(forecast_unit = fu) |>
        score(metrics = list(wis = wis)) |>
        as_tibble() |> mutate(scale = sc)
})
rel_overall <- scores |> group_by(target, scale) |> group_modify(\(d, k) pairwise_rwis(d)) |> ungroup() |>
    pivot_wider(names_from = target, values_from = rwis, names_prefix = "rwis_")
rel_loc <- scores |> group_by(target, scale) |> group_modify(\(d, k) pairwise_rwis(d, "location")) |> ungroup() |>
    filter(model != baseline) |>
    pivot_wider(names_from = target, values_from = rwis)

# the ED values must reproduce Table 1 of the FluSight ED evaluation report
table1 <- c("UGA_flucast-INFLAenza" = 0.67, "FluSight-ensemble" = 0.69, "NAU-vulPES" = 0.71,
            "CMU-TimeSeries" = 0.72, "LosAlamos-ThinMint" = 0.81, "UGA_flucast-Copycat" = 0.87,
            "FluSight-baseline" = 1, "LosAlamos-DoSiDo" = 1.15)
chk <- rel_overall |> filter(scale == "natural")
if (!isTRUE(all.equal(round(chk$rwis_ed, 2), unname(table1[chk$model]))))
    stop("Panel A ED relative WIS does not reproduce Table 1 of the FluSight ED report")

# =====================================================================================
# B. ED leaderboard with converted admission forecasts
# =====================================================================================
ed_fc <- fc_all |> filter(target == "ed") |> select(-target)
hosp_fc <- fc_all |> filter(target == "hosp") |> select(-target)
rm(fc_all)
rounds <- sort(unique(ed_fc$reference_date)); n_d <- length(rounds)
ed_truth <- truth |> filter(target == "ed") |> select(target_end_date, location, observed)

# ---- anchors -----------------------------------------------------------------------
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
# the latest week both series have at the deadline (Wednesday), and its values as published then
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
# reporting failures, dropped from every forecast scored in B
failed <- anchors |>
    inner_join(truth |> filter(target == "hosp") |> select(location, a = target_end_date, H_final = observed),
               by = c("location", "a")) |>
    filter((H_a + ch) / (H_final + ch) < 0.10) |>
    select(reference_date, location)
if (nrow(failed) != 2 || any(failed$location != "01"))
    stop("Expected exactly the two Alabama reporting failures; found ",
         paste(failed$location, failed$reference_date, collapse = ", "))

convert <- \(h, anc = anchors) h |> inner_join(anc, by = c("reference_date", "location")) |>
    mutate(odds = (E_a + ce) / (1 - E_a - ce) * (pmax(predicted, 0) + ch) / (H_a + ch),
           predicted = pmax(odds / (1 + odds) - ce, 0)) |>
    select(model, reference_date, target_end_date, location, horizon, quantile_level, predicted)

# ---- scoring -----------------------------------------------------------------------
score_ed <- \(f, transform = identity) f |>
    anti_join(failed, by = c("reference_date", "location")) |>
    inner_join(ed_truth, by = c("target_end_date", "location")) |>
    mutate(predicted = transform(predicted), observed = transform(observed)) |>
    as_forecast_quantile(forecast_unit = c("model", "target_end_date", unit_keys)) |>
    score(metrics = list(wis = wis)) |>
    as_tibble()
transforms <- list(natural = identity, log = \(x) log(x + ce))

# every admission model with >= 75% of forecasts (FluSight models: ensemble and baseline only)
conv_models <- hosp_fc |> distinct(model, reference_date, location, horizon) |> count(model) |>
    filter(n >= 0.75 * n_d * 4 * 49,
           !str_detect(model, "^FluSight-") | model %in% c("FluSight-ensemble", baseline)) |>
    pull(model)
native_scores <- map(transforms, \(tf) score_ed(ed_fc |> filter(model %in% primary), tf))
native_rwis <- map(native_scores, pairwise_rwis)
conv_fc <- convert(hosp_fc |> filter(model %in% conv_models)) |> mutate(model = paste0(model, " [conv]"))

# each converted model scored in a 9-model comparison: the 8 primary models plus itself
conv_rwis <- function(sc) {
    s_conv <- score_ed(conv_fc, transforms[[sc]])
    map_dfr(split(s_conv, s_conv$model), \(s1)
        pairwise_rwis(bind_rows(native_scores[[sc]], s1)) |> filter(model == s1$model[1]))
}
lb <- imap_dfr(transforms, \(tf, sc) bind_rows(native_rwis[[sc]] |> mutate(kind = "native"),
                                              conv_rwis(sc) |> mutate(kind = "converted")) |>
                   mutate(scale = sc)) |>
    mutate(source_model = str_remove(model, " \\[conv\\]$"))

# =====================================================================================
# Figures
# =====================================================================================
# Model names in B are coloured and act as the legend for both panels; both panels share
# the same log axis; panel letters are patchwork tags.
rwis_breaks <- c(0.4, 0.5, 0.7, 1, 1.4, 2)
f2_theme <- theme(plot.title = element_text(size = 15, face = "bold", margin = margin(l = 26, b = 8)),
                  plot.tag = element_text(size = 19, face = "bold"), plot.tag.position = c(0, 1),
                  plot.tag.location = "plot",
                  axis.title = element_text(size = 13), axis.text = element_text(size = 11.5))
# coloured, bold label for highlighted models; grey for the rest
lab_md <- \(m) ifelse(m %in% names(model_colors),
                      sprintf("<span style='color:%s'>**%s**</span>", model_colors[m], short(m)),
                      sprintf("<span style='color:grey45'>%s</span>", short(m)))

skill_scatter <- function(sc, title = "Skill on both targets") {
    big <- rel_overall |> filter(scale == sc) |> mutate(model = factor(model, names(model_colors)))
    small <- rel_loc |> filter(scale == sc) |> mutate(model = factor(model, names(model_colors)))
    lims <- c(0.35, 2.4)   # covers every location on both scales, so Fig 2A and S1A share axes
    ggplot(mapping = aes(colour = model, fill = model)) +
        geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey55") +
        geom_hline(yintercept = 1, colour = "grey88") + geom_vline(xintercept = 1, colour = "grey88") +
        annotate("text", x = lims[1] * 1.06, y = lims[2] * 0.95, label = "Relatively better\non NSSP", hjust = 0, vjust = 1,
                 size = 3.8, colour = "grey45", lineheight = 0.9) +
        annotate("text", x = lims[2] * 0.95, y = lims[1] * 1.06, label = "Relatively better\non NHSN", hjust = 1, vjust = 0,
                 size = 3.8, colour = "grey45", lineheight = 0.9) +
        annotate("text", x = lims[2] * 0.88, y = lims[2] * 0.88 * 1.04, label = "Equal skill", angle = 45, hjust = 1, vjust = 0,
                 size = 3.6, colour = "grey45") +
        geom_point(data = small, aes(ed, hosp), size = 1.6, alpha = 0.3, stroke = 0) +
        geom_point(data = big, aes(rwis_ed, rwis_hosp), shape = 21, size = 4.4, colour = "white", stroke = 0.7) +
        scale_colour_manual(values = model_colors, aesthetics = c("colour", "fill"), guide = "none") +
        scale_x_log10(limits = lims, breaks = rwis_breaks, expand = c(0, 0)) +
        scale_y_log10(limits = lims, breaks = rwis_breaks, expand = c(0, 0)) +
        coord_equal(clip = "off") +
        labs(x = "Relative WIS, NSSP ED visits", y = "Relative WIS, NHSN admissions", title = title) +
        grid_xy + f2_theme
}

# leaderboard condensed to the highlighted models plus one row for all other (converted) models
types <- c(native = "Submitted NSSP forecast", converted = "Converted NHSN forecast")
type_scale <- scale_shape_manual(values = setNames(c(16, 21), types), breaks = unname(types), name = NULL)
leaderboard <- function(rw, title = "NSSP leaderboard with converted NHSN forecasts") {
    lb <- rw |> mutate(type = factor(unname(types[kind]), unname(types)),
                       hl = source_model %in% names(model_colors),
                       colour_key = if_else(hl, source_model, "other"))
    other_lab <- sprintf("Other models, converted (n = %d)", n_distinct(lb$source_model[!lb$hl]))
    hl_order <- lb |> filter(hl, kind == "native") |> arrange(desc(rwis)) |> pull(source_model)
    rows <- c(other_lab, hl_order)
    # numeric rows; other models spread over their row, one height per model
    other_y <- lb |> filter(!hl) |> distinct(source_model) |> arrange(source_model) |>
        mutate(dy = withr::with_seed(2, runif(n(), -0.25, 0.25)))
    lb <- lb |> left_join(other_y, by = "source_model") |>
        mutate(y = match(if_else(hl, source_model, other_lab), rows) + coalesce(dy, 0))
    segs <- lb |> group_by(source_model, hl, y) |> summarize(lo = min(rwis), hi = max(rwis), .groups = "drop")
    xlim <- range(c(0.65, 1.55, min(lb$rwis) * 0.97, max(lb$rwis) * 1.03))
    ggplot(lb, aes(rwis, y)) +
        geom_hline(yintercept = 1.5, colour = "grey80") +
        geom_vline(xintercept = 1, linetype = "22", colour = "grey55") +
        geom_segment(data = filter(segs, hl), aes(x = lo, xend = hi, y = y, yend = y),
                     colour = "grey75", linewidth = 1.1) +
        geom_point(data = \(d) filter(d, !hl), aes(shape = type), size = 2, stroke = 0.6, colour = "grey50",
                   fill = "white") +
        geom_point(data = \(d) filter(d, hl, kind == "converted"), aes(colour = colour_key, shape = type),
                   size = 3.6, stroke = 1.2, fill = "white") +
        geom_point(data = \(d) filter(d, hl, kind == "native"), aes(colour = colour_key, shape = type), size = 3.6) +
        scale_colour_manual(values = model_colors, guide = "none") + type_scale +
        guides(shape = guide_legend(override.aes = list(size = 3.2, colour = "grey20"))) +
        scale_y_continuous(breaks = seq_along(rows), expand = expansion(add = 0.5),
                           labels = ifelse(rows == other_lab, sprintf("<span style='color:grey40'>%s</span>",
                                                                      str_replace(rows, ", ", ",<br>")), lab_md(rows))) +
        scale_x_log10(limits = xlim, breaks = rwis_breaks) +
        labs(x = "Relative WIS, NSSP ED visits", y = NULL, title = title) +
        grid_x + f2_theme +
        theme(axis.text.y = ggtext::element_markdown(size = 12, lineheight = 1.1), axis.ticks.y = element_blank(),
              legend.position = "inside", legend.position.inside = c(0.98, 0.97), legend.justification = c(1, 1),
              legend.text = element_text(size = 11.5),
              panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank(),
              legend.background = element_rect(fill = "white", colour = "grey85"), legend.margin = margin(4, 8, 4, 6))
}

fig2 <- patchwork::wrap_plots(skill_scatter("natural"), leaderboard(filter(lb, scale == "natural")),
                              nrow = 1, widths = c(1, 0.95)) +
    patchwork::plot_annotation(tag_levels = "A")
save_fig(fig2, "fig2-conversion.png", 14, 7)

figS1 <- patchwork::wrap_plots(skill_scatter("log", "Skill on both targets (log scale)"),
                               leaderboard(filter(lb, scale == "log"), "NSSP leaderboard (log scale)"),
                               nrow = 1, widths = c(1, 0.95)) +
    patchwork::plot_annotation(tag_levels = "A")
save_fig(figS1, "figS1-skill-log-scale.png", 14, 7)

# the numbers behind both figures
cat("Relative WIS on both targets (panel A, the 8 models):\n")
print(rel_overall |> arrange(scale, rwis_ed), n = Inf)
cat("\nNSSP leaderboard (panel B; converted models in a 9-model comparison):\n")
print(lb |> select(scale, model, kind, rwis) |> arrange(scale, kind, rwis), n = Inf)
