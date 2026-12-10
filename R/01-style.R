# Shared style for the manuscript figures. Sourced by R/fig*.R (run from the repo root).

suppressPackageStartupMessages({
    library(tidyverse)
    library(cowplot)
})
out <- "figs"
dir.create(out, showWarnings = FALSE)

theme_set(theme_half_open(font_size = 15) +
              theme(plot.title = element_text(size = 15, face = "bold", margin = margin(l = 20, b = 6)),
                    plot.title.position = "plot",
                    legend.title = element_blank(),
                    strip.background = element_blank(),
                    strip.text = element_text(face = "bold")))
grid_y <- background_grid(major = "y", colour.major = "grey92")
grid_x <- background_grid(major = "x", colour.major = "grey92")
grid_xy <- background_grid(major = "xy", colour.major = "grey92")

# model colors (fixed per model); ensemble black, baseline grey
model_colors <- c(
    "CMU-TimeSeries"        = "#0072B2",
    "LosAlamos-DoSiDo"      = "#E69F00",
    "LosAlamos-ThinMint"    = "#009E73",
    "NAU-vulPES"            = "#CC79A7",
    "UGA_flucast-Copycat"   = "#56B4E9",
    "UGA_flucast-INFLAenza" = "#A6761D",
    "FluSight-ensemble"     = "#000000",
    "FluSight-baseline"     = "grey60"
)
short <- \(m) m |> str_replace("^UGA_flucast-", "UGA-") |> str_replace("^LosAlamos-", "LANL-") |>
    str_replace("^FluSight-", "FluSight ")

# dataset colors (not used for models)
ds_colors <- c("NSSP (ED visits)" = "#8F7FD9", "NHSN (admissions)" = "#D55E00")
save_fig <- \(p, f, w, h) ggsave(file.path(out, f), p, width = w, height = h, dpi = 300, bg = "white")

# Missouri and Wyoming are excluded from the evaluation (the national series still includes them)
excluded_locs <- c("29", "56")
