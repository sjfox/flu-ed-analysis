# FluSight ED-visit forecasts, 2025–26: manuscript figures

Code for the manuscript figures on FluSight's 2025–26 influenza forecasts for the
emergency-department (ED) visit target (NSSP) and its relationship to the hospital-admission
target (NHSN): three main figures (Figs 1–3) and two supplementary figures (Figs S1–S2).
The earlier exploratory analysis, HTML report and side analyses (including the
revision-cost analysis) are in [`archive/`](archive/README.md).

## Setup

1. Clone the FluSight forecast hub **next to this repo**:

   ```bash
   git clone https://github.com/cdcepi/FluSight-forecast-hub ../FluSight-forecast-hub
   ```

   To keep the hub somewhere else, set `FLUSIGHT_HUB` to its folder. The figures were made
   with the hub as of 7 October 2026 (commit `189bba74`). The analysis ignores data releases
   after that date (`last_release` in `R/00-data.R`), so a newer hub gives the same data.
   Forecasts are read from whatever is in the hub, so results could differ slightly if a
   team later resubmits a 2025–26 forecast.

2. Install R (tested with R 4.4.1) and the packages:

   ```r
   install.packages(c("tidyverse", "arrow", "scoringutils", "cowplot", "patchwork", "ggtext",
                      "data.table", "sandwich", "lmtest"))
   ```

   Tested with scoringutils 2.1.2. `R/fig2-conversion.R` uses an internal scoringutils
   function, so a much newer version may need a small change.

## Running

From the repo folder:

```bash
Rscript run_all.R               # data, then every figure
Rscript run_all.R fig2          # one or more steps: data, fig1, fig2, fig3, fig3wis
```

Each script runs in its own R session and writes its log to `logs/`; the numbers behind
each figure (relative WIS values, regression coefficients and odds ratios) are printed there. `data/` is not in git:
the `data` step rebuilds it from the hub, and it must run before the figure scripts, which
are independent of each other.

| Script | What it makes | Outputs |
|---|---|---|
| `R/00-data.R` | Reads the hub: weekly releases of both targets, forecasts, final data, locations | `data/*.csv`, `data/fc_both.parquet` |
| `R/01-style.R` | Shared theme, model colors and helpers (sourced by the figure scripts) | |
| `R/fig1-datasets.R` | Figure 1: the two datasets (revisions, lead-lag, peak timing, stabilization) | `figs/fig1-datasets.png` |
| `R/fig2-conversion.R` | Figure 2 and Figure S1: skill on both targets and the ED leaderboard with converted admission forecasts (natural and log scale; panel B is scored without two Alabama reporting-failure rounds) | `figs/fig2-conversion.png`, `figs/figS1-skill-log-scale.png` |
| `R/fig3-underprediction.R` | Figure 3 and Figure S2: revisions and underprediction (logistic regression, ensemble and the other 7 models) | `figs/fig3-underprediction.png`, `figs/figS2-underprediction-by-model.png` |
| `R/fig3-wis-revision.R` | Under review as an alternative to Figure 3: regression of log WIS on the relative size of the latest week's revision, with one shared slope and with separate slopes for rising and falling weeks (ensemble and baseline). No figure yet | coefficients and WIS shares printed to `logs/fig3-wis-revision.log` |

## Data notes

* **Final values.** Revisions (Fig 1, Fig 3, Fig S2) are measured against the 7 October 2026
  release. Forecast skill (Fig 2, Fig S1) is scored against the 8 July 2026 release, as the
  official FluSight evaluation does.
* **Real-time data.** Weekly releases come from the hub's `target-data/time-series.csv`
  and, for releases missing there, from `auxiliary-data/target-data-archive/`.
* **Jurisdictions.** Missouri and Wyoming are excluded from the evaluation; the national
  series still includes them.
