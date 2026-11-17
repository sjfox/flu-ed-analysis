# Score 2025-26 FluSight ED-visit forecasts ("wk inc flu prop ed visits") for the
# models evaluated in the hub's season ED WIS report
# (reports/Flu_ED_Visit_Forecasts_WIS_27 May 2026.html) against the final data.
#
# Output: data/ed_forecasts_quantiles.csv (median + 50/95% bounds),
#         data/ed_wis.csv (WIS per model/reference_date/location/horizon)

suppressPackageStartupMessages({
    library(tidyverse)
    library(scoringutils)
})

hub <- Sys.getenv("FLUSIGHT_HUB", "/Users/spencerfox/projects/FluSight-forecast-hub")

models <- c(
    "FluSight-baseline", "FluSight-ensemble",
    "CFA_Pyrenew-Pyrenew_E_Flu", "CFA_Pyrenew-Pyrenew_HE_Flu", "CMU-TimeSeries",
    "CU-ensemble", "DMAPRIME-HYB", "LosAlamos-DoSiDo", "LosAlamos-ThinMint",
    "MOBS-EpyStrain_Flu", "MetroCast-ensemble", "NAU-vulPES", "NEU_ISI-FluBcast",
    "UGA_flucast-Copycat", "UGA_flucast-INFLAenza", "UGuelph-CompositeCurve"
)

rounds <- seq(as.Date("2025-11-22"), as.Date("2026-05-30"), by = 7)

read_round <- function(path) {
    d <- if (str_ends(path, "parquet")) arrow::read_parquet(path) else
        read_csv(path, show_col_types = FALSE,
                 col_types = cols(location = "c", output_type_id = "c", .default = "?"))
    d |>
        mutate(location = as.character(location), output_type_id = as.character(output_type_id),
               reference_date = as.Date(reference_date), target_end_date = as.Date(target_end_date)) |>
        filter(target == "wk inc flu prop ed visits", output_type == "quantile") |>
        transmute(reference_date, target_end_date, location, horizon = as.integer(horizon),
                  quantile_level = as.numeric(output_type_id), predicted = as.numeric(value))
}

fc <- map_dfr(models, \(m) {
    files <- list.files(file.path(hub, "model-output", m), full.names = TRUE)
    files <- files[as.Date(str_sub(basename(files), 1, 10)) %in% rounds]
    map_dfr(files, read_round) |> mutate(model = m)
})

final <- read_csv("data/ed_vintages.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(as_of == max(as_of)) |>
    select(target_end_date, location, observed = value)

fc_obs <- fc |>
    inner_join(final, by = c("target_end_date", "location")) |>
    filter(location != "29")   # Missouri: no ED data until June 2026

scores <- fc_obs |>
    as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date",
                                           "location", "horizon")) |>
    score(metrics = list(wis = wis, ae_median = ae_median_quantile,
                         interval_coverage_50 = \(...) interval_coverage(..., interval_range = 50),
                         interval_coverage_95 = \(...) interval_coverage(..., interval_range = 95))) |>
    as_tibble()

# compact quantile summary (for bias/error analyses)
q_summ <- fc_obs |>
    filter(quantile_level %in% c(0.025, 0.25, 0.5, 0.75, 0.975)) |>
    mutate(q = paste0("q", quantile_level)) |>
    select(-quantile_level) |>
    pivot_wider(names_from = q, values_from = predicted)

write_csv(scores, "data/ed_wis.csv")
write_csv(q_summ, "data/ed_forecasts_quantiles.csv")

scores |>
    count(model, horizon) |>
    pivot_wider(names_from = horizon, values_from = n) |>
    print(n = 30)
