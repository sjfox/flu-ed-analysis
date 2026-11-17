# Build a vintage (as-reported) history of the FluSight ED-visit target
# ("wk inc flu prop ed visits") for the 2025-26 season and compute revisions
# relative to the final value.
#
# Sources (both in the FluSight-forecast-hub repo):
#   * auxiliary-data/target-data-archive/target-ed-visits-prop_<data-through>.csv
#       file date = most recent target week in that snapshot (early season)
#   * target-data/time-series.csv (hubverse format), as_of = release Wednesday
#       (data through as_of - 4 days), available from 2025-12-17 onward
#
# Output: data/ed_vintages.csv, data/ed_revisions.csv

suppressPackageStartupMessages(library(tidyverse))

hub <- Sys.getenv("FLUSIGHT_HUB", "/Users/spencerfox/projects/FluSight-forecast-hub")
out_dir <- "data"

season_start <- as.Date("2025-11-15")   # horizon -1 week of the first 2025-26 round
season_end   <- as.Date("2026-05-30")   # last target week scored in-season
final_as_of  <- as.Date("2026-10-07")   # most recent vintage = "final" value

# ---- archived snapshots (early season) ----
arch_files <- list.files(
    file.path(hub, "auxiliary-data/target-data-archive"),
    "^target-ed-visits-prop_.*\\.csv$", full.names = TRUE
)
arch <- map_dfr(arch_files, \(f) {
    read_csv(f, show_col_types = FALSE, col_types = cols(location = "c")) |>
        transmute(
            data_through = as.Date(str_extract(basename(f), "\\d{4}-\\d{2}-\\d{2}")),
            target_end_date = date, location, location_name, value
        )
})

# ---- hubverse time series (as_of = Wednesday release) ----
ts <- read_csv(
    file.path(hub, "target-data/time-series.csv"), show_col_types = FALSE,
    col_types = cols(location = "c")
) |>
    filter(target == "wk inc flu prop ed visits") |>
    distinct(as_of, target_end_date, location, .keep_all = TRUE) |>  # 2026-05-27 is duplicated
    group_by(as_of) |>
    mutate(data_through = max(target_end_date)) |>
    ungroup() |>
    transmute(data_through, as_of, target_end_date, location, location_name, value = observation)

# prefer the hubverse series where both exist; keep archive only for earlier snapshots
vint <- bind_rows(
    ts,
    arch |> filter(!data_through %in% ts$data_through) |> mutate(as_of = data_through + 4)
) |>
    arrange(data_through, location, target_end_date)

final <- ts |>
    filter(as_of == final_as_of) |>
    select(target_end_date, location, final_value = value)

# check how much values still moved between the last two vintages (is "final" final?)
penult <- ts |> filter(as_of == as.Date("2026-07-08")) |>
    select(target_end_date, location, penult = value)
stab_check <- final |>
    inner_join(penult, by = c("target_end_date", "location")) |>
    filter(between(target_end_date, season_start, season_end)) |>
    summarize(
        n = n(), n_changed = sum(abs(final_value - penult) > 1e-9),
        max_abs_change = max(abs(final_value - penult))
    )
message("Change between 2026-07-08 and final vintage (season weeks): ")
print(stab_check)

revisions <- vint |>
    filter(between(target_end_date, season_start, season_end)) |>
    mutate(report_week = as.integer((data_through - target_end_date) / 7) + 1) |>
    inner_join(final, by = c("target_end_date", "location")) |>
    mutate(
        diff = final_value - value,          # >0 backfill (revised up), <0 backdrain
        rel_diff = diff / final_value
    ) |>
    rename(reported_value = value)

loc_info <- read_csv(file.path(hub, "auxiliary-data/locations.csv"), show_col_types = FALSE) |>
    select(location, abbreviation, location_name, population)

revisions <- revisions |>
    select(-location_name) |>
    left_join(loc_info, by = "location")

write_csv(vint, file.path(out_dir, "ed_vintages.csv"))
write_csv(revisions, file.path(out_dir, "ed_revisions.csv"))

message("vintages: ", n_distinct(vint$data_through),
        "; data-through dates: ", paste(range(vint$data_through), collapse = " to "))
message("missing weekly snapshots in season: ",
        paste(setdiff(as.character(seq(season_start, season_end, 7)),
                      as.character(unique(vint$data_through))), collapse = ", "))
