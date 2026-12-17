# Figure 1. The two datasets: NSSP ED visits vs NHSN hospital admissions, 2025-26.
#   A-B  National first reports vs final values, with each week's revision underneath
#   C    Lead-lag: correlation of the weekly values by shift (mean and IQR across jurisdictions)
#   D    Peak timing: weeks by which the ED peak precedes the admissions peak
#   E    Typical (mean) revision of the first report, by jurisdiction
#   F    Weeks until a state-week's value settles (within 5% of final, or the floor, and stays)
# In A-B the dotted line is the 5% stability threshold;
# D marks the national peak timing.
# Requires R/00-data.R. Outputs: figs/fig1-datasets.png, figs/figS4-early-admits-peak.png
#   (S4: the jurisdictions whose admissions peak 6+ weeks before ED visits)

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
# mean absolute revision of the first report, by jurisdiction
box <- first |> filter(location != "US") |>
    group_by(dataset, location) |>
    summarize(mean_abs_rel = 100 * mean(abs(rel_diff), na.rm = TRUE), .groups = "drop")

# =====================================================================================
# Lead-lag and peak timing of the observed series (49 jurisdictions)
# =====================================================================================
locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
in_season <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(between(target_end_date, season_start, season_end),
           location %in% locs$location) |>
    left_join(locs |> select(location, population), by = "location") |>
    mutate(val = if_else(target == "hosp", observed * 1e5 / population, observed))
# national series, for the national peak timing (the peak week does not depend on per-capita scaling)
in_season_us <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(between(target_end_date, season_start, season_end), location == "US") |>
    mutate(val = observed)

# correlation of ED in week t with admissions in week t + k, per jurisdiction (k > 0: ED first)
lead_lag_fn <- \(d) d |>
    select(target, location, target_end_date, val) |>
    pivot_wider(names_from = target, values_from = val) |>
    arrange(location, target_end_date) |>
    group_by(location) |>
    reframe(map_dfr(-4:4, \(k) {
        sh <- \(x) if (k >= 0) lead(x, k) else lag(x, -k)   # admissions k weeks later
        tibble(lag = k, r = cor(ed, sh(hosp), use = "complete.obs"))
    }))
lead_lag <- lead_lag_fn(in_season)

# peak week of each series: the week with the highest value
peak_timing_fn <- \(d) d |>
    arrange(target, location, target_end_date) |>
    group_by(target, location) |>
    slice_max(val, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(target, location, peak_week = target_end_date) |>
    pivot_wider(names_from = target, values_from = peak_week, names_prefix = "peak_") |>
    mutate(peak_diff = as.integer(peak_hosp - peak_ed) / 7)
peak_timing    <- peak_timing_fn(in_season)
peak_timing_us <- peak_timing_fn(in_season_us)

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
        geom_point(aes(y = final_value / scale_y, shape = "Final"), size = 2.2, colour = "grey20") +
        geom_point(aes(y = reported_value / scale_y, shape = "First report"), size = 2.2,
                   colour = ds_colors[[ds_name]], stroke = 0.8) +
        scale_shape_manual(values = c("Final" = 16, "First report" = 16),
                           breaks = c("First report", "Final")) +
        scale_x_date(limits = date_lim, date_labels = "%b", date_breaks = "1 month", expand = c(0, 0)) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(c(0, 0.05))) +
        labs(x = NULL, y = ylab) +
        grid_y + theme(legend.position = c(0.65, 0.85), axis.text.x = element_blank(),
                       axis.ticks.x = element_blank(), plot.margin = margin(5, 8, 0, 5))
    bot <- ggplot(d, aes(target_end_date, 100 * rel_diff)) +
        geom_hline(yintercept = 0, colour = "grey60") +
        geom_hline(yintercept = c(-5, 5)[c(-5, 5) >= rev_lim[1]],   # stability threshold
                   linetype = "dotted", colour = "grey30", linewidth = 0.5) +
        geom_col(fill = ds_colors[[ds_name]], width = 5) +
        scale_x_date(limits = date_lim, date_labels = "%b", date_breaks = "1 month", expand = c(0, 0)) +
        scale_y_continuous(limits = rev_lim, breaks = seq(-50, 50, 5)) +
        labs(x = NULL, y = "Revision (%)") +
        grid_y + theme(plot.margin = margin(12, 8, 5, 5))
    plot_grid(top, bot, ncol = 1, align = "v", axis = "lr", rel_heights = c(2.4, 1))
}
f1a <- nat_panel("NSSP (ED visits)", "% ED Visits")
f1b <- nat_panel("NHSN (admissions)", "Weekly hospital admissions")



# lead-lag on the raw scale: median correlation (and IQR across jurisdictions) by shift
ll <- lead_lag |> group_by(lag) |>
    summarize(avg = mean(r), lo = quantile(r, 0.025), hi = quantile(r, 0.975), .groups = "drop")
# which source is ahead, coloured as in A-B: ED to the right of 0, admissions to the left
# (the same-week column, -0.5 to 0.5, is left unshaded)
ed_col <- ds_colors[["NSSP (ED visits)"]]; adm_col <- ds_colors[["NHSN (admissions)"]]
lead_shade <- \(xmin, xmax) list(
    annotate("rect", xmin = 0.5, xmax = xmax, ymin = -Inf, ymax = Inf, fill = ed_col, alpha = 0.10),
    annotate("rect", xmin = xmin, xmax = -0.5, ymin = -Inf, ymax = Inf, fill = adm_col, alpha = 0.10))
f1c <- ggplot(ll, aes(lag, avg)) +
    lead_shade(-Inf, Inf) +
    annotate("text", x = -4.3, y = 1, hjust = 0, vjust = 1, label = "Admits lead",
             colour = adm_col, fontface = "bold", size = 4) +
    annotate("text", x = 4.3, y = 1, hjust = 1, vjust = 1, label = "ED leads",
             colour = ed_col, fontface = "bold", size = 4) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, fill = "grey40") +
    geom_line(linewidth = 0.9, colour = "grey15") + geom_point(size = 2.2, colour = "grey15") +
    scale_x_continuous(breaks = -4:4, expand = c(0, 0)) +
    coord_cartesian(xlim = c(-4.4, 4.4)) +
    scale_y_continuous(limits = c(-0.05, 1)) +
    labs(x = "Weeks % ED leads admits", y = "Correlation") +
    grid_y

# peak timing: admissions peak week minus ED peak week, every jurisdiction
pk <- peak_timing |> count(peak_diff) |>
    mutate(first = case_when(peak_diff > 0 ~ "ED peaks first", peak_diff < 0 ~ "Admits peak first",
                             TRUE ~ "Same week"))
f1d <- ggplot(pk, aes(peak_diff, n)) +
    lead_shade(-Inf, Inf) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_col(aes(fill = first), width = 0.7) +
    scale_fill_manual(values = c("ED peaks first" = ed_col, "Admits peak first" = adm_col,
                                 "Same week" = "grey35"),
                      breaks = c("ED peaks first", "Admits peak first", "Same week")) +
    geom_text(aes(label = n), vjust = -0.4, size = 4.2) +
    geom_point(data = pk |> filter(peak_diff == peak_timing_us$peak_diff), aes(y = n + 0.18 * max(pk$n)),
               shape = 25, size = 3.2, fill = "black") +
    geom_text(data = pk |> filter(peak_diff == peak_timing_us$peak_diff), aes(y = n + 0.27 * max(pk$n)),
              label = "National", size = 4) +
    scale_x_continuous(breaks = seq(min(pk$peak_diff), max(pk$peak_diff))) +
    scale_y_continuous(expand = expansion(c(0, 0.05)), limits = c(0, 1.32 * max(pk$n))) +
    labs(x = "Weeks % ED peaks before admits", y = "Jurisdictions") +
    grid_y + theme(legend.position = c(0.03, 0.85), legend.text = element_text(size = 11),
                   legend.key.size = unit(0.9, "lines"))

# weeks until values settle
stab_pct <- stab |>
    mutate(cat = cut(weeks_to_stable, c(0, 1, 2, 3, Inf), c("1", "2", "3", "4+"))) |>
    count(dataset, cat, .drop = FALSE) |>
    group_by(dataset) |> mutate(pct = 100 * n / sum(n)) |> ungroup()
dodge <- position_dodge(width = 0.8)
f1e <- ggplot(stab_pct, aes(cat, pct, fill = dataset)) +
    geom_col(position = dodge, width = 0.75) +
    geom_text(aes(label = round(pct), colour = dataset), position = dodge, vjust = -0.4, size = 3.4,
              show.legend = FALSE) +
    scale_fill_manual(values = ds_colors, labels = c("NSSP (ED visits)" = "ED", "NHSN (admissions)" = "Admits")) +
    scale_colour_manual(values = ds_colors) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(c(0, 0.02))) +
    labs(x = "Stabilization delay (weeks)", y = "Jurisdiction-weeks (%)") +
    grid_y + theme(legend.position = c(0.4, 0.85))

# mean absolute revision of the first report, by jurisdiction
set.seed(1)   # fixed jitter, so the figure is reproducible
f1f <- ggplot(box, aes(dataset, mean_abs_rel, colour = dataset)) +
    geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.5) +
    geom_jitter(width = 0.12, height = 0, size = 1.1, alpha = 0.6) +
    scale_colour_manual(values = ds_colors, guide = "none") +
    scale_x_discrete(labels = c("ED", "Admits")) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(c(0, 0.05))) +
    labs(x = NULL, y = "Mean revision (%)") +
    grid_y

fig1 <- plot_grid(
    plot_grid(f1a, f1b, nrow = 1, labels = c("A", "B"), label_size = 18),
    plot_grid(f1c, f1d, f1f, f1e, nrow = 1, labels = c("C", "D", "E", "F"), label_size = 18,
              rel_widths = c(1, 1, 0.8, 1.2)),
    ncol = 1, rel_heights = c(1.3, 1))
save_fig(fig1, "fig1-datasets.png", 12, 8)

# =====================================================================================
# Supplementary figure: jurisdictions whose admissions peak 6+ weeks before ED visits
# =====================================================================================
early <- peak_timing |> filter(peak_diff <= -6) |>
    left_join(locs |> select(location, location_name), by = "location")
ds_lab <- c(ed = "ED visits (%)", hosp = "Weekly admissions")
early_d <- in_season |>
    filter(location %in% early$location) |>
    left_join(early |> select(location, location_name), by = "location") |>
    mutate(series = factor(ds_lab[target], ds_lab),
           observed = if_else(target == "ed", 100 * observed, observed))   # ED as a percentage
early_pk <- early |>
    pivot_longer(c(peak_ed, peak_hosp), names_to = "target", names_prefix = "peak_",
                 values_to = "peak_week") |>
    mutate(series = factor(ds_lab[target], ds_lab),
           panel = sprintf("%s (admits peak %d weeks first)", location_name, -peak_diff))
early_d <- early_d |> left_join(early_pk |> distinct(location, panel), by = "location")
tgt_colors <- setNames(unname(ds_colors), ds_lab)

figS4 <- ggplot(early_d, aes(target_end_date, observed, colour = series)) +
    geom_vline(data = early_pk, aes(xintercept = peak_week, colour = series),
               linetype = "dashed", linewidth = 0.5) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
    facet_grid(series ~ panel, scales = "free_y", switch = "y") +
    scale_colour_manual(values = tgt_colors, guide = "none") +
    scale_x_date(date_labels = "%b", date_breaks = "1 month") +
    scale_y_continuous(limits = c(0, NA), expand = expansion(c(0, 0.05))) +
    labs(x = NULL, y = NULL) +
    grid_y + theme(strip.placement = "outside", panel.spacing = unit(1, "lines"))
save_fig(figS4, "figS4-early-admits-peak.png", 11, 6)
