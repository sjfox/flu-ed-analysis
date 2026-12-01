# FluSight ED-visit forecasts, 2025–26

Analyses of FluSight's 2025–26 influenza forecasts for the emergency-department (ED) visit
target (NSSP) and its relationship to the hospital-admission target (NHSN), in three parts:

1. **Data revisions**: how much each week's first report changes later, for both targets,
   and how that affects forecasts.
2. **ED vs admission forecasts**: how the two data streams relate, and whether models that
   forecast both targets are equally good at each.
3. **Converting admission forecasts to ED**: a simple conversion method and how well it works.

The results are written up in `report.html`, a single self-contained file that opens in
any browser.

## Setup

1. Clone the FluSight forecast hub **next to this repo**:

   ```bash
   git clone https://github.com/cdcepi/FluSight-forecast-hub ../FluSight-forecast-hub
   ```

   To keep the hub somewhere else, set `FLUSIGHT_HUB` to its folder. The report was made
   with the hub as of 7 October 2026 (commit `189bba74`). The analysis ignores data releases
   after that date (`last_release` in `R/00-data.R`), so a newer hub gives the same data.
   Forecasts are read from whatever is in the hub, so results could differ slightly if a
   team later resubmits a 2025–26 forecast.

2. Install R (tested with R 4.4.1) and the packages:

   ```r
   install.packages(c("tidyverse", "arrow", "scoringutils", "cowplot", "ggrepel",
                      "data.table", "rmarkdown", "knitr"))
   ```

   Tested with scoringutils 2.1.2. `R/30-conversion.R` uses an internal scoringutils
   function, so a much newer version may need a small change.

## Running

From the repo folder:

```bash
Rscript run_all.R               # everything (about 5 minutes), then render report.html
Rscript run_all.R conversion    # one or more parts, then the report
Rscript run_all.R report        # just re-render the report
```

Each script runs in its own R session and writes its log to `logs/`. `data/` is not in git:
the `data` step rebuilds it from the hub (about 95 MB), and it must run before the three
parts, which are independent of each other.

| Script | What it does | Outputs |
|---|---|---|
| `R/00-data.R` | Reads the hub: weekly releases of both targets, forecasts, final data, locations | `data/*.csv`, `data/fc_both.parquet` |
| `R/10-revisions.R` | Part 1: data revisions | `data/revisions_results.rds`, `figs/rev-*.png` |
| `R/20-cross-target.R` | Part 2: ED vs admission forecasts | `data/cross_target_results.rds`, `figs/xt-*.png` |
| `R/30-conversion.R` | Part 3: converting admission forecasts to ED | `data/conversion_results.rds`, `figs/conv-*.png` |
| `report.Rmd` + `sections/*.Rmd` | The report; numbers in the text come from the `.rds` files | `report.html` |

## Data notes

* **Final values.** Part 1 measures revisions against the 7 October 2026 release. Parts 2
  and 3 score forecasts against the 8 July 2026 release, as the official FluSight
  evaluation does.
* **Real-time data.** Weekly releases come from the hub's `target-data/time-series.csv`
  and, for releases missing there, from `auxiliary-data/target-data-archive/`.
