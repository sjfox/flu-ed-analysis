# Figure 1. The two datasets: NSSP ED visits vs NHSN hospital admissions, 2025-26.
#   A-B  National first reports vs final values, with each week's revision underneath
#   C    Lead-lag: correlation of the weekly values by shift (median and IQR across jurisdictions)
#   D    Peak timing: weeks by which the ED peak precedes the admissions peak
#   E    Weeks until a state-week's value settles (within 5% of final, or the floor, and stays)
#   F    Typical (median) revision of the first report, by jurisdiction
# Requires R/00-data.R. Output: figs/fig1-datasets.png

source("R/01-style.R")

season_start <- as.Date("2025-11-15")   # horizon -1 week of the first 2025-26 round
season_end   <- as.Date("2026-05-30")   # last target week scored in-season

# =====================================================================================
# Revisions of both targets
# =====================================================================================
# A change counts as "minor" if it is within 5% of the final value or no larger than an
# absolute floor (ED 0.01 pp, NHSN 5 admissions), so small values are not called revised for
# a change of one reporting step. The 1e-9 absorbs floating-point error in ED values.
add_revision_cols <- function(d, floor) {
    d |> mutate(diff = final_value - reported_value,             # > 0: revised up (backfill)
                rel_diff = diff / final_value,
                minor = abs(diff) <= pmax(0.05 * final_value, floor) + 1e-9)
}

# ED: every release of each in-season week (built in R/00-data.R), in % of ED visits
ed_rev <- read_csv("data/ed_revisions.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% excluded_locs) |>
    transmute(location, target_end_date, report_week,
              reported_value = 100 * reported_value, final_value = 100 * final_value) |>
    add_revision_cols(floor = 0.01)

# NHSN: vintages released each Wednesday (data through the previous Saturday)
h_vint <- read_csv("data/hosp_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(!location %in% excluded_locs)
h_final <- h_vint |> filter(as_of == max(as_of)) |> select(location, target_end_date, final_value = value)
hosp_rev <- h_vint |>
    filter(between(target_end_date, season_start, season_end)) |>
    mutate(report_week = as.integer((data_through - target_end_date) / 7) + 1) |>
    filter(report_week >= 1) |>
    select(location, target_end_date, report_week, reported_value = value) |>
    inner_join(h_final, by = c("location", "target_end_date")) |>
    add_revision_cols(floor = 5)

revs <- bind_rows(ed_rev |> mutate(dataset = "NSSP (ED visits)"),
                  hosp_rev |> mutate(dataset = "NHSN (admissions)")) |>
    mutate(dataset = factor(dataset, names(ds_colors)))
first <- revs |> filter(report_week == 1)          # first report: what forecasters saw

# national first report vs final, and each week's revision
rev_us <- first |> filter(location == "US")
# weeks until each state-week settles (within 5% of final or the floor, and stays there)
stab <- revs |>
    filter(location != "US") |>
    group_by(dataset, location, target_end_date) |>
    filter(min(report_week) == 1) |>
    summarize(weeks_to_stable = { bad <- report_week[!minor]
                                  if (length(bad) == 0) 1L else as.integer(max(bad) + 1) },
              .groups = "drop")
# median absolute revision of the first report, by jurisdiction
box <- first |> filter(location != "US") |>
    group_by(dataset, location) |>
    summarize(median_abs_rel = 100 * median(abs(rel_diff), na.rm = TRUE), .groups = "drop")

# =====================================================================================
# Lead-lag and peak timing of the observed series (49 jurisdictions)
# =====================================================================================
locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
in_season <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(between(target_end_date, as.Date("2025-10-04"), as.Date("2026-06-13")), location %in% locs$location) |>
    left_join(locs |> select(location, population), by = "location") |>
    mutate(val = if_else(target == "hosp", observed * 1e5 / population, observed))

# correlation of ED in week t with admissions in week t + k, per jurisdiction (k > 0: ED first)
lead_lag <- in_season |>
    select(target, location, target_end_date, val) |>
    pivot_wider(names_from = target, values_from = val) |>
    arrange(location, target_end_date) |>
    group_by(location) |>
    reframe(map_dfr(-4:4, \(k) {
        sh <- \(x) if (k >= 0) lead(x, k) else lag(x, -k)   # admissions k weeks later
        tibble(lag = k, r = cor(ed, sh(hosp), use = "complete.obs"))
    }))
# peak week of each series: the week with the highest value
peak_timing <- in_season |>
    arrange(target, location, target_end_date) |>
    group_by(target, location) |>
    slice_max(val, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(target, location, peak_week = target_end_date) |>
    pivot_wider(names_from = target, values_from = peak_week, names_prefix = "peak_") |>
    mutate(peak_diff = as.integer(peak_hosp - peak_ed) / 7)

# =====================================================================================
# Figure
# =====================================================================================
# national series (top) with each week's revision as a bar strip underneath (same y scale for
# both datasets, so the revision sizes can be compared directly)
rev_lim <- c(min(0, 100 * min(rev_us$rel_diff, na.rm = TRUE)), 100 * max(rev_us$rel_diff, na.rm = TRUE))
date_lim <- range(rev_us$target_end_date) + c(-4, 4)
nat_panel <- function(ds_name, ylab, scale_y = 1) {
    d <- rev_us |> filter(dataset == ds_name)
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

# lead-lag on the raw scale: median correlation (and IQR across jurisdictions) by shift
ll <- lead_lag |> group_by(lag) |>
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
pk <- peak_timing |> count(peak_diff)
f1d <- ggplot(pk, aes(peak_diff, n)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_col(width = 0.7, fill = "grey35") +
    geom_text(aes(label = n), vjust = -0.4, size = 4.2) +
    scale_x_continuous(breaks = seq(min(pk$peak_diff), max(pk$peak_diff))) +
    scale_y_continuous(expand = expansion(c(0, 0.12))) +
    labs(x = "Weeks by which NSSP peaks first", y = "Jurisdictions", title = "Peak timing") +
    grid_y

# weeks until values settle
stab_pct <- stab |>
    mutate(cat = cut(weeks_to_stable, c(0, 1, 2, 3, 5, Inf), c("1", "2", "3", "4-5", "6+"))) |>
    count(dataset, cat, .drop = FALSE) |>
    group_by(dataset) |> mutate(pct = 100 * n / sum(n)) |> ungroup()
f1e <- ggplot(stab_pct, aes(cat, pct, fill = dataset)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = ds_colors) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(c(0, 0.02))) +
    labs(x = "Weeks until the value settles", y = "State-weeks (%)", title = "Stabilization") +
    grid_y + theme(legend.position = c(0.4, 0.85))

# typical (median) absolute revision of the first report, by jurisdiction
set.seed(1)   # fixed jitter, so the figure is reproducible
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
