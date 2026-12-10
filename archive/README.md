# FluSight ED-visit forecasts, 2025–26 (archived analysis)

> **Archived.** This folder holds the full exploratory analysis and the HTML report
> (`archive/report.html`) that preceded the manuscript. It is kept for reference and is not
> needed for the manuscript figures, which are built by `run_all.R` in the repo root.
> Everything here still runs **from the repo root**: `Rscript archive/run_all.R` rebuilds
> `data/` (including the extra files only these scripts use: `ed_wis.csv`, `model_meta.csv`,
> and the full set of ED forecast medians), the `.rds` results, `archive/figs/` and
> `archive/report.html`. Its data step writes a superset of what the manuscript figures
> read, so the two pipelines can share `data/`.


Analyses of FluSight's 2025–26 influenza forecasts for the emergency-department (ED) visit
target (NSSP) and its relationship to the hospital-admission target (NHSN), in three parts:

1. **Data revisions**: how much each week's first report changes later, for both targets,
   and how that affects forecasts.
2. **ED vs admission forecasts**: how the two data streams relate, and whether models that
   forecast both targets are equally good at each.
3. **Converting admission forecasts to ED**: a simple conversion method and how well it works.

The results are written up in `archive/report.html`, a single self-contained file that opens in
any browser.

## Setup

1. Clone the FluSight forecast hub **next to this repo**:

   ```bash
   git clone https://github.com/cdcepi/FluSight-forecast-hub ../FluSight-forecast-hub
   ```

   To keep the hub somewhere else, set `FLUSIGHT_HUB` to its folder. The report was made
   with the hub as of 7 October 2026 (commit `189bba74`). The analysis ignores data releases
   after that date (`last_release` in `archive/R/00-data.R`), so a newer hub gives the same data.
   Forecasts are read from whatever is in the hub, so results could differ slightly if a
   team later resubmits a 2025–26 forecast.

2. Install R (tested with R 4.4.1) and the packages:

   ```r
   install.packages(c("tidyverse", "arrow", "scoringutils", "cowplot", "ggrepel",
                      "data.table", "rmarkdown", "knitr"))
   ```

   Tested with scoringutils 2.1.2. `archive/R/30-conversion.R` uses an internal scoringutils
   function, so a much newer version may need a small change.

## Running

From the repo folder:

```bash
Rscript archive/run_all.R               # everything (about 5 minutes), then render report.html
Rscript archive/run_all.R conversion    # one or more parts, then the report
Rscript archive/run_all.R report        # just re-render the report
```

Each script runs in its own R session and writes its log to `logs/archive/`. `data/` is not in git:
the `data` step rebuilds it from the hub (about 95 MB), and it must run before the three
parts, which are independent of each other.

| Script | What it does | Outputs |
|---|---|---|
| `archive/R/00-data.R` | Reads the hub: weekly releases of both targets, forecasts, final data, locations | `data/*.csv`, `data/fc_both.parquet` |
| `archive/R/10-revisions.R` | Part 1: data revisions | `data/revisions_results.rds`, `archive/figs/rev-*.png` |
| `archive/R/20-cross-target.R` | Part 2: ED vs admission forecasts | `data/cross_target_results.rds`, `archive/figs/xt-*.png` |
| `archive/R/30-conversion.R` | Part 3: converting admission forecasts to ED | `data/conversion_results.rds`, `archive/figs/conv-*.png` |
| `archive/report.Rmd` + `archive/sections/*.Rmd` | The report; numbers in the text come from the `.rds` files | `archive/report.html` |

### Later side analyses

Not run by `archive/run_all.R`; run them by hand from the repo root after the archive data step.

| Script / file | What it is |
|---|---|
| `archive/R/revision-impact.R`, `archive/R/revision-impact-fig.R` | How much ED data revisions cost the FluSight ensemble (share of WIS), by pass-through and re-scoring. Writes `archive/figs/revision-impact.png`, `archive/figs/revision-impact-cost.csv`, `data/revision_impact_results.rds`. The other `archive/figs/revision-impact-*.csv` files are from an earlier version of the script. |
| `archive/R/40-manuscript-figs.R` | First draft of the manuscript figures, superseded by `R/fig*.R`. |
| `archive/reports/*.html` | Standalone notes on revision-impact models and on revisions vs ensemble accuracy in rising vs falling weeks (no source kept). |
| `archive/figs/explore/` | Exploratory figures made while drafting Figures 1 and 3. |

## Data notes

* **Final values.** Part 1 measures revisions against the 7 October 2026 release. Parts 2
  and 3 score forecasts against the 8 July 2026 release, as the official FluSight
  evaluation does.
* **Real-time data.** Weekly releases come from the hub's `target-data/time-series.csv`
  and, for releases missing there, from `auxiliary-data/target-data-archive/`.
