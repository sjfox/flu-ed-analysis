# Build the manuscript figures. Run from the repo root.
#
#   Rscript run_all.R               # data, then every figure
#   Rscript run_all.R fig2          # one or more steps
#
# Each script runs in its own R session; output goes to logs/<script>.log. "data" must run
# first; the figure scripts read only data/ and are independent of each other.
# The earlier exploratory analysis and report are in archive/ (see archive/README.md).

steps <- c(data = "R/00-data.R", fig1 = "R/fig1-datasets.R",
           fig2 = "R/fig2-conversion.R", fig3 = "R/fig3-underprediction.R",
           fig3wis = "R/fig3-wis-revision.R")   # model results only, for choosing Fig 3's model

args <- commandArgs(trailingOnly = TRUE)
bad <- setdiff(args, names(steps))
if (length(bad)) stop("Unknown step: ", paste(bad, collapse = ", "),
                      ". Choose from: ", paste(names(steps), collapse = ", "))
run <- if (length(args) == 0) names(steps) else intersect(names(steps), args)

dir.create("logs", showWarnings = FALSE)
for (s in run) {
    log <- file.path("logs", sub("\\.R$", ".log", basename(steps[[s]])))
    message(format(Sys.time(), "%H:%M:%S"), "  ", steps[[s]], " -> ", log)
    if (system2(file.path(R.home("bin"), "Rscript"), steps[[s]], stdout = log, stderr = log) != 0)
        stop(s, " failed; see ", log)
}
message(format(Sys.time(), "%H:%M:%S"), "  done; figures in figs/")
