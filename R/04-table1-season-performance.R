# Recreate Table 1 of the FluSight ED report: season-level performance of the
# 2025-26 FluSight influenza ED-visit forecasts ("wk inc flu prop ed visits").
#
#   * Relative WIS (pairwise, scaled to FluSight-baseline)
#   * 50% and 95% prediction interval coverage
#   * % of possible forecasts submitted (inclusion criterion: >= 75%)
#
# Evaluation set (report Methods):
#   * reference dates 2025-11-22 .. 2026-05-23 (submissions Nov 19 - May 20)
#   * horizons 0-3
#   * 50 states + DC, excluding the US national forecast, Missouri and Wyoming
#   * truth = final target data published 2026-07-08 (time-series.csv as_of)
#
# Output: data/table1_season_performance.csv (printed to console as well)

suppressPackageStartupMessages({
    library(tidyverse)
    library(scoringutils)
})

hub <- Sys.getenv("FLUSIGHT_HUB", "/Users/spencerfox/projects/FluSight-forecast-hub")
out_file <- "data/table1_season_performance.csv"

target_name <- "wk inc flu prop ed visits"
rounds <- seq(as.Date("2025-11-22"), as.Date("2026-05-23"), by = 7)
horizons <- 0:3
final_as_of <- as.Date("2026-07-08")
excluded_locs <- c("US", "29", "56")   # national, Missouri, Wyoming
baseline <- "FluSight-baseline"
min_submitted <- 0.75

# Model-type labels used in the table
model_types <- c(
    "UGA_flucast-INFLAenza" = "STAT", "FluSight-ensemble" = "ENS",
    "NAU-vulPES" = "ENS, STAT", "CMU-TimeSeries" = "ENS, STAT",
    "LosAlamos-ThinMint" = "STAT", "UGA_flucast-Copycat" = "STAT",
    "FluSight-baseline" = "STAT", "LosAlamos-DoSiDo" = "STAT"
)

# ---- locations: 50 states + DC ---------------------------------------------
locs <- read_csv(file.path(hub, "auxiliary-data/locations.csv"),
                 show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(location != "US") |>
    filter(as.integer(location) <= 56)   # drop territories (e.g. PR = 72)
eval_locs <- setdiff(locs$location, excluded_locs)
stopifnot(length(eval_locs) == 49)

# ---- forecasts ---------------------------------------------------------------
read_round <- function(path) {
    d <- if (str_ends(path, "parquet")) arrow::read_parquet(path) else
        read_csv(path, show_col_types = FALSE,
                 col_types = cols(location = "c", output_type_id = "c", .default = "?"))
    d |>
        mutate(location = as.character(location), output_type_id = as.character(output_type_id),
               target = as.character(target), output_type = as.character(output_type)) |>
        filter(target == target_name, output_type == "quantile") |>
        transmute(reference_date = as.Date(reference_date),
                  target_end_date = as.Date(target_end_date),
                  location, horizon = as.integer(horizon),
                  quantile_level = round(as.numeric(output_type_id), 4),
                  predicted = as.numeric(value))
}

model_dirs <- list.dirs(file.path(hub, "model-output"), recursive = FALSE)
fc <- map_dfr(model_dirs, \(dir) {
    files <- list.files(dir, "\\.(csv|parquet)$", full.names = TRUE)
    files <- files[as.Date(str_sub(basename(files), 1, 10)) %in% rounds]
    if (length(files) == 0) return(NULL)
    map_dfr(files, read_round) |> mutate(model = basename(dir))
}) |>
    filter(horizon %in% horizons, reference_date %in% rounds) |>
    distinct()

# ---- % of possible forecasts submitted -------------------------------------
# denominator: every round x horizon x evaluated location
n_possible <- length(rounds) * length(horizons) * length(eval_locs)
submitted <- fc |>
    filter(location %in% eval_locs) |>
    distinct(model, reference_date, horizon, location) |>
    count(model, name = "n_submitted") |>
    mutate(pct_submitted = 100 * n_submitted / n_possible)

included <- submitted |> filter(pct_submitted >= 100 * min_submitted) |> pull(model)
message("Models with any ED forecast: ", nrow(submitted),
        "; meeting >= ", 100 * min_submitted, "% criterion: ", length(included))

# ---- truth -------------------------------------------------------------------
truth <- read_csv(file.path(hub, "target-data/time-series.csv"), show_col_types = FALSE,
                  col_types = cols(location = "c")) |>
    filter(target == target_name, as_of == final_as_of) |>
    distinct(target_end_date, location, observed = observation)

# ---- score -------------------------------------------------------------------
scores <- fc |>
    filter(model %in% included, location %in% eval_locs) |>
    inner_join(truth, by = c("target_end_date", "location")) |>
    as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date",
                                           "location", "horizon")) |>
    score(metrics = list(
        wis = wis,
        interval_coverage_50 = \(...) interval_coverage(..., interval_range = 50),
        interval_coverage_95 = \(...) interval_coverage(..., interval_range = 95)
    ))

# pairwise relative WIS (geometric mean of pairwise mean-WIS ratios on shared
# targets), scaled so the baseline = 1
rel_wis <- get_pairwise_comparisons(scores, compare = "model", metric = "wis",
                                    baseline = baseline) |>
    as_tibble() |>
    distinct(model, rel_wis = wis_scaled_relative_skill)

table1 <- scores |>
    as_tibble() |>
    group_by(model) |>
    summarize(cov50 = 100 * mean(interval_coverage_50),
              cov95 = 100 * mean(interval_coverage_95), .groups = "drop") |>
    left_join(rel_wis, by = "model") |>
    left_join(submitted, by = "model") |>
    arrange(rel_wis) |>
    transmute(
        Model = if_else(model %in% names(model_types),
                        paste0(model, " (", model_types[model], ")"), model),
        `Relative WIS` = round(rel_wis, 2),
        `50% Coverage (%)` = round(cov50, 2),
        `95% Coverage (%)` = round(cov95, 2),
        `% of Forecasts Submitted` = round(pct_submitted)
    )

print(table1, width = Inf)
write_csv(table1, out_file)
