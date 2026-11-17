# Shared inputs for the ED (NSSP) vs hospital admissions (NHSN) analyses
# (R/06-cross-target-skill.R and R/07-convert-nhsn-to-ed.R).
#
# Outputs (data/):
#   fc_both.parquet       quantile forecasts, both targets, all models, 2025-26 rounds,
#                         horizons 0-3, 49 evaluation jurisdictions
#   truth_final.csv       final observed values (as_of 2026-07-08), both targets, all weeks
#   hosp_vintages.csv     NHSN admissions as available in real time (as_of = release Wednesday)
#   model_meta.csv        designated_model flag and data inputs from model metadata
#   locations_eval.csv    the 49 evaluation jurisdictions with population

suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
})

hub <- Sys.getenv("FLUSIGHT_HUB", "/Users/spencerfox/projects/FluSight-forecast-hub")
out_dir <- "data"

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
               col_types = cols(location = "c"))
truth <- ts |>
    filter(as_of == final_as_of, target %in% targets) |>
    distinct(target, target_end_date, location, .keep_all = TRUE) |>
    transmute(target = names(targets)[match(target, targets)], target_end_date, location,
              observed = observation)
write_csv(truth, file.path(out_dir, "truth_final.csv"))

# how much did season values move after 2026-07-08?
latest <- ts |> filter(as_of == max(as_of), target %in% targets) |>
    distinct(target, target_end_date, location, .keep_all = TRUE) |>
    transmute(target = names(targets)[match(target, targets)], target_end_date, location,
              latest = observation)
chk <- truth |>
    inner_join(latest, by = c("target", "target_end_date", "location")) |>
    filter(between(target_end_date, min(rounds), max(rounds) + 21), location %in% locs$location) |>
    group_by(target) |>
    summarize(n = n(), n_changed = sum(abs(observed - latest) > 1e-9),
              max_rel_change = max(abs(observed - latest) / pmax(observed, 1e-9)))
message("Season values changed between ", final_as_of, " and ", max(ts$as_of), ":")
print(chk)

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
    hv_arch |> filter(!as_of %in% hv_ts$as_of) |> mutate(source = "archive")
) |>
    filter(location %in% locs$location) |>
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
           designated_model = tolower(meta_field(lines, "designated_model")) == "true",
           data_inputs = meta_field(lines, "data_inputs"),
           methods = meta_field(lines, "methods"))
})
write_csv(meta, file.path(out_dir, "model_meta.csv"))
