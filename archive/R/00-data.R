# Shared data inputs for all three parts (2025-26 FluSight season).
#
# Steps
#   1. ED (NSSP) vintages and revisions        -> ed_vintages.csv, ed_revisions.csv
#   2. Score ED forecasts against final data   -> ed_wis.csv, ed_forecasts_quantiles.csv (medians)
#   3. Dual-target (ED + NHSN) inputs          -> fc_both.parquet, truth_final.csv,
#                                                 hosp_vintages.csv, model_meta.csv,
#                                                 locations_eval.csv
#   4. Location table                          -> locations.csv
# All outputs go to data/. This is the only script that reads the FluSight hub: by default
# a clone next to this repo (../FluSight-forecast-hub), or the folder in $FLUSIGHT_HUB.
# Releases after last_release are ignored, so results do not change as the hub updates.

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(scoringutils)
})

hub <- Sys.getenv("FLUSIGHT_HUB", "../FluSight-forecast-hub")
if (!dir.exists(file.path(hub, "model-output")))
    stop("FluSight hub not found at '", hub, "'. Clone https://github.com/cdcepi/FluSight-forecast-hub ",
         "next to this repo, or set FLUSIGHT_HUB to its folder.")
last_release <- as.Date("2026-10-07")   # latest data release used (hub commit 189bba74)
out_dir <- "data"
write_csv(read_csv(file.path(hub, "auxiliary-data/locations.csv"), show_col_types = FALSE,
                   col_types = cols(location = "c")),
          file.path(out_dir, "locations.csv"))
dir.create(out_dir, showWarnings = FALSE)

# =====================================================================================
# 1. ED vintage history and revisions relative to the final value
#    Sources: auxiliary-data/target-data-archive/target-ed-visits-prop_<date>.csv
#    (early season; file date = last target week) and target-data/time-series.csv
#    (as_of = release Wednesday, data through as_of - 4 days; from 2025-12-17).
# =====================================================================================
local({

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
        filter(target == "wk inc flu prop ed visits", as_of <= last_release) |>
        distinct(as_of, target_end_date, location, .keep_all = TRUE) |>  # 2026-05-27 is duplicated
        group_by(as_of) |>
        mutate(data_through = max(target_end_date)) |>
        ungroup() |>
        transmute(data_through, as_of, target_end_date, location, location_name, value = observation)

    # prefer the hubverse series where both exist; keep archive only for earlier snapshots
    vint <- bind_rows(
        ts,
        arch |> filter(!data_through %in% ts$data_through) |> mutate(as_of = data_through + 4) |>
            filter(as_of <= last_release)
    ) |>
        arrange(data_through, location, target_end_date)

    final <- ts |>
        filter(as_of == final_as_of) |>
        select(target_end_date, location, final_value = value)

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
})

# =====================================================================================
# 2. Score ED forecasts ("wk inc flu prop ed visits") for the models in the hub's
#    season ED WIS report against the final data
# =====================================================================================
local({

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
        filter(!location %in% c("29", "56"))   # Missouri and Wyoming are excluded from the evaluation

    scores <- fc_obs |>
        as_forecast_quantile(forecast_unit = c("model", "reference_date", "target_end_date",
                                               "location", "horizon")) |>
        score(metrics = list(wis = wis)) |>
        as_tibble()

    # forecast medians (for the error-by-revision table)
    q_summ <- fc_obs |> filter(quantile_level == 0.5) |> select(-quantile_level) |> rename(q0.5 = predicted)

    write_csv(scores, "data/ed_wis.csv")
    write_csv(q_summ, "data/ed_forecasts_quantiles.csv")

})

# =====================================================================================
# 3. Inputs for Parts 2 and 3:
#    quantile forecasts for both targets (all models, horizons 0-3, 49 evaluation
#    jurisdictions), final truth (as_of 2026-07-08), real-time NHSN vintages, metadata
# =====================================================================================
local({

    targets <- c(ed = "wk inc flu prop ed visits", hosp = "wk inc flu hosp")
    rounds <- seq(as.Date("2025-11-22"), as.Date("2026-05-23"), by = 7)
    horizons <- 0:3
    final_as_of <- as.Date("2026-07-08")
    excluded_locs <- c("US", "29", "56")   # national, Missouri, Wyoming

    # ---- locations -----------------------------------------------------------------
    locs <- read_csv(file.path(hub, "auxiliary-data/locations.csv"), show_col_types = FALSE,
                     col_types = cols(location = "c")) |>
        filter(location != "US") |>
        filter(as.integer(location) <= 56, !location %in% excluded_locs) |>
        select(location, abbreviation, location_name, population)
    stopifnot(nrow(locs) == 49)
    write_csv(locs, file.path(out_dir, "locations_eval.csv"))

    # ---- forecasts -------------------------------------------------------------------
    read_round <- function(path) {
        d <- if (str_ends(path, "parquet")) read_parquet(path) else
            read_csv(path, show_col_types = FALSE, col_types = cols(.default = "c"))
        d |>
            mutate(across(everything(), as.character)) |>
            filter(target %in% targets, output_type == "quantile",
                   location %in% locs$location, horizon %in% as.character(horizons)) |>
            transmute(target = names(targets)[match(target, targets)],
                      reference_date = as.Date(reference_date),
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
        filter(reference_date %in% rounds) |>
        distinct(model, target, reference_date, location, horizon, quantile_level, .keep_all = TRUE)

    # drop forecasts that don't have the full 23-quantile set (malformed submissions)
    n_q <- fc |> count(model, target, reference_date, location, horizon)
    message("forecasts without 23 quantiles (dropped): ", sum(n_q$n != 23))
    fc <- fc |> semi_join(n_q |> filter(n == 23),
                          by = c("model", "target", "reference_date", "location", "horizon"))
    write_parquet(fc, file.path(out_dir, "fc_both.parquet"))
    message("forecast rows: ", nrow(fc), "; models: ", n_distinct(fc$model))

    # ---- final truth (both targets, all weeks) -----------------------------------------
    ts <- read_csv(file.path(hub, "target-data/time-series.csv"), show_col_types = FALSE,
                   col_types = cols(location = "c")) |>
        filter(as_of <= last_release)
    truth <- ts |>
        filter(as_of == final_as_of, target %in% targets) |>
        distinct(target, target_end_date, location, .keep_all = TRUE) |>
        transmute(target = names(targets)[match(target, targets)], target_end_date, location,
                  observed = observation)
    write_csv(truth, file.path(out_dir, "truth_final.csv"))

    # ---- NHSN real-time vintages ----------------------------------------------------
    # hubverse time series (as_of = Wednesday release); archive files are named by the
    # last data week (Saturday) and are released the following Wednesday (+4 days)
    hv_ts <- ts |>
        filter(target == targets[["hosp"]], target_end_date >= as.Date("2022-09-01")) |>
        distinct(as_of, target_end_date, location, .keep_all = TRUE) |>
        transmute(as_of, target_end_date, location, value = observation)

    arch_files <- list.files(file.path(hub, "auxiliary-data/target-data-archive"),
                             "^target-hospital-admissions_.*\\.csv$", full.names = TRUE)
    arch_files <- arch_files[as.Date(str_extract(basename(arch_files), "\\d{4}-\\d{2}-\\d{2}")) >=
                                 as.Date("2025-10-01")]
    hv_arch <- map_dfr(arch_files, \(f) {
        read_csv(f, show_col_types = FALSE, col_types = cols(location = "c")) |>
            transmute(as_of = as.Date(str_extract(basename(f), "\\d{4}-\\d{2}-\\d{2}")) + 4,
                      target_end_date = as.Date(date), location, value = as.numeric(value))
    })

    hosp_vint <- bind_rows(
        hv_ts |> mutate(source = "time-series"),
        hv_arch |> filter(!as_of %in% hv_ts$as_of, as_of <= last_release) |> mutate(source = "archive")
    ) |>
        filter(location == "US" | suppressWarnings(as.integer(location)) <= 56) |>   # states, DC and US
        group_by(as_of) |>
        mutate(data_through = max(target_end_date)) |>
        ungroup()
    write_csv(hosp_vint, file.path(out_dir, "hosp_vintages.csv"))
    message("NHSN vintages (as_of): ", paste(sort(unique(hosp_vint$as_of)), collapse = ", "))

    # ---- model metadata ------------------------------------------------------------
    meta_files <- list.files(file.path(hub, "model-metadata"), "\\.ya?ml$", full.names = TRUE)
    # a few metadata files are not valid YAML, so pull the top-level fields by regex
    meta_field <- function(lines, key) {
        l <- str_subset(lines, paste0("^", key, ":"))
        if (length(l) == 0) return(NA_character_)
        str_trim(str_remove_all(str_remove(l[1], paste0("^", key, ":")), "^\\s*[\"']|[\"']\\s*$"))
    }
    meta <- map_dfr(meta_files, \(f) {
        lines <- suppressWarnings(readLines(f, warn = FALSE))
        tibble(model = str_remove(basename(f), "\\.ya?ml$"),
               designated_model = tolower(meta_field(lines, "designated_model")) == "true")
    })
    write_csv(meta, file.path(out_dir, "model_meta.csv"))
})
