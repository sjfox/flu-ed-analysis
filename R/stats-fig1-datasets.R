# Headline statistics for the write-up, from the same data as Figure 1 (R/fig1-datasets.R).
# Requires R/00-data.R. Prints each statistic to the console.

suppressPackageStartupMessages(library(tidyverse))

season_start <- as.Date("2025-11-15")   # same in-season window as Figure 1
season_end   <- as.Date("2026-05-30")

# final (as_of 2026-07-08) in-season series for the 49 evaluation jurisdictions (no national),
# admissions per 100k as in Figure 1 (per-capita scaling does not change a correlation)
locs <- read_csv("data/locations_eval.csv", show_col_types = FALSE, col_types = cols(location = "c"))
in_season <- read_csv("data/truth_final.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(between(target_end_date, season_start, season_end), location %in% locs$location) |>
    left_join(locs |> select(location, population), by = "location") |>
    mutate(val = if_else(target == "hosp", observed * 1e5 / population, observed))

# =====================================================================================
# Correlation of ED visits and admissions in the same week, per jurisdiction
# (lag 0 of Figure 1C)
# =====================================================================================
cor_by_loc <- in_season |>
    select(target, location, target_end_date, val) |>
    pivot_wider(names_from = target, values_from = val) |>
    group_by(location) |>
    summarize(r = cor(ed, hosp, use = "complete.obs"), n_weeks = sum(!is.na(ed) & !is.na(hosp)),
              .groups = "drop")

# mean across jurisdictions (as plotted in Figure 1C, whose band is the same quantiles) with the 2.5% and 97.5% empirical
# quantiles of the jurisdiction correlations
r_ci <- quantile(cor_by_loc$r, c(0.025, 0.975))
cat(sprintf("ED vs admissions correlation (same week), %d jurisdictions: mean %.3f (95%% interval %.3f-%.3f)\n",
            nrow(cor_by_loc), mean(cor_by_loc$r), r_ci[1], r_ci[2]))

# =====================================================================================
# Revisions of both targets: every release of each in-season week (as in Figure 1)
# =====================================================================================
# A change is "minor" if it is within 5% of the final value or no larger than an absolute
# floor (ED 0.01 pp, NHSN 5 admissions); the 1e-9 absorbs floating-point error in ED values.
add_revision_cols <- function(d, floor) {
    d |> mutate(diff = final_value - reported_value,             # > 0: revised up (backfill)
                rel_diff = diff / final_value,
                minor = abs(diff) <= pmax(0.05 * final_value, floor) + 1e-9)
}
rev_locs <- c(locs$location, "US")

ed_rev <- read_csv("data/ed_revisions.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% rev_locs) |>
    transmute(location, target_end_date, report_week,
              reported_value = 100 * reported_value, final_value = 100 * final_value) |>   # % of ED visits
    add_revision_cols(floor = 0.01)

h_vint <- read_csv("data/hosp_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location %in% rev_locs)
h_final <- h_vint |> filter(as_of == max(as_of)) |> select(location, target_end_date, final_value = value)
hosp_rev <- h_vint |>
    filter(between(target_end_date, season_start, season_end)) |>
    mutate(report_week = as.integer((data_through - target_end_date) / 7) + 1) |>
    filter(report_week >= 1) |>
    select(location, target_end_date, report_week, reported_value = value) |>
    inner_join(h_final, by = c("location", "target_end_date")) |>
    add_revision_cols(floor = 5)

revs <- bind_rows(ed_rev |> mutate(dataset = "ED"), hosp_rev |> mutate(dataset = "Admissions"))
datasets <- c("ED", "Admissions")

# =====================================================================================
# Direction of revision: first report vs final value, per location-week
# (49 jurisdictions, no national)
# =====================================================================================
rev_dir <- revs |>
    filter(report_week == 1, location != "US") |>
    mutate(direction = case_when(diff > 1e-9 ~ "up", diff < -1e-9 ~ "down", TRUE ~ "unchanged")) |>
    count(dataset, direction) |>
    group_by(dataset) |> mutate(pct = 100 * n / sum(n), total = sum(n)) |> ungroup()

for (ds in datasets) {
    d <- rev_dir |> filter(dataset == ds)
    p <- \(x) { v <- d$pct[d$direction == x]; if (length(v)) v else 0 }
    cat(sprintf("%s first reports revised upward: %.1f%% of %d location-weeks (unchanged %.1f%%, downward %.1f%%)\n",
                ds, p("up"), d$total[1], p("unchanged"), p("down")))
}

# =====================================================================================
# Weeks until a value is stable, per location-week (Figure 1F's rule): one more than the
# last release that was not yet within 5% of final (or the floor)
# =====================================================================================
stab <- revs |>
    group_by(dataset, location, target_end_date) |>
    filter(min(report_week) == 1) |>
    summarize(weeks_to_stable = { bad <- report_week[!minor]
                                  if (length(bad) == 0) 1L else as.integer(max(bad) + 1) },
              .groups = "drop")

stab_us <- stab |> filter(location == "US")
for (ds in datasets) {
    w <- stab_us$weeks_to_stable[stab_us$dataset == ds]
    q <- quantile(w, c(0.025, 0.975), type = 1)   # 95% empirical quantiles over weeks (type 1: whole weeks)
    cat(sprintf("%s national weeks to stable: median %g (95%% interval %g-%g) over %d weeks\n",
                ds, median(w), q[1], q[2], length(w)))
}

# share of non-national location-weeks that took 4 or more weeks (Figure 1F's "4+")
for (ds in datasets) {
    w <- stab$weeks_to_stable[stab$dataset == ds & stab$location != "US"]
    cat(sprintf("%s location-weeks taking 4+ weeks to stabilize: %.1f%% (%d of %d)\n",
                ds, 100 * mean(w >= 4), sum(w >= 4), length(w)))
}

# =====================================================================================
# Absolute revision size of the first report, as % of the final value (as in Figure 1E):
# admissions minus ED, paired by location-week (49 jurisdictions, no national).
# Mean and 95% empirical quantiles of the paired differences, in percentage points.
# =====================================================================================
rev_size <- revs |>
    filter(report_week == 1, location != "US", final_value != 0) |>   # % of a final 0 is undefined
    transmute(dataset, location, target_end_date, abs_pct = 100 * abs(rel_diff)) |>
    pivot_wider(names_from = dataset, values_from = abs_pct) |>
    filter(!is.na(ED), !is.na(Admissions)) |>
    mutate(d = Admissions - ED)

q <- quantile(rev_size$d, c(0.025, 0.975))
cat(sprintf(paste0("First-report revisions (absolute, %% of final) were %.1f pp larger for admissions than ED ",
                   "(95%% interval %.1f to %.1f pp; %d location-weeks; ED mean %.1f%%, admissions %.1f%%)\n"),
            mean(rev_size$d), q[1], q[2], nrow(rev_size), mean(rev_size$ED), mean(rev_size$Admissions)))
