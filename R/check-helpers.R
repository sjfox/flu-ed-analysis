# Verify lc_slopes() reproduces marginaleffects::avg_slopes() on a subset
suppressPackageStartupMessages({library(tidyverse); library(marginaleffects); library(sandwich)})
source("R/helpers.R")
d <- read_csv("data/analysis_wis_revision.csv", show_col_types = FALSE, col_types = cols(location = "c")) |>
    filter(mod_name %in% c("Baseline", "Ensemble", "UGA-Copycat"), location %in% c("01", "06", "36", "48", "US")) |>
    mutate(mod_name = factor(mod_name, c("Baseline", "Ensemble", "UGA-Copycat")), location = factor(location))
f <- lm(lwis ~ mod_name:location + ldiff:mod_name:location - 1, data = d)
a <- avg_slopes(f, variables = "ldiff", by = "mod_name")
b <- lc_slopes(f, d, "ldiff", by = "mod_name")
print(cbind(me = a$estimate, lc = b$estimate, me_se = a$std.error, lc_se = b$std.error))
a2 <- avg_slopes(f, variables = "ldiff", by = "mod_name", hypothesis = difference ~ reference,
                 vcov = vcovCL(f, cluster = ~ location + reference_date, type = "HC1"))
d$cl <- paste(d$location, d$reference_date)
a3 <- avg_slopes(f, variables = "ldiff", by = "mod_name", hypothesis = difference ~ reference,
                 vcov = vcovCL(f, cluster = d$cl, type = "HC1"))
b3 <- lc_slopes(f, d, "ldiff", by = "mod_name", reference = "Baseline", cluster = d$cl)
print(cbind(me = a3$estimate, lc = b3$estimate, me_se = a3$std.error, lc_se = b3$std.error))
