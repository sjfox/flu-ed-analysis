# ARCHIVED pipeline: the full exploratory analysis and report.html. Run from the repo root.
#
#   Rscript archive/run_all.R               # everything
#   Rscript archive/run_all.R conversion    # one or more parts, then the report
#   Rscript archive/run_all.R report        # just re-render the report
#
# Each script runs in its own R session; output goes to logs/archive/<script>.log.
# "data" must run first; "conversion" reads the log offsets saved by "cross_target"; "manuscript"
# (the earlier combined figure script; writes archive/figs/ms) reads the saved results of all three.

steps <- c(data = "archive/R/00-data.R", revisions = "archive/R/10-revisions.R",
           cross_target = "archive/R/20-cross-target.R", conversion = "archive/R/30-conversion.R",
           manuscript = "archive/R/40-manuscript-figs.R")

args <- commandArgs(trailingOnly = TRUE)
bad <- setdiff(args, c(names(steps), "report"))
if (length(bad)) stop("Unknown step: ", paste(bad, collapse = ", "),
                      ". Choose from: ", paste(c(names(steps), "report"), collapse = ", "))
# "manuscript" (the earlier combined figure script, superseded by R/fig*.R) runs only when named
run <- if (length(args) == 0) setdiff(names(steps), "manuscript") else intersect(names(steps), args)

dir.create("logs/archive", recursive = TRUE, showWarnings = FALSE)
for (s in run) {
    log <- file.path("logs/archive", sub("\\.R$", ".log", basename(steps[[s]])))
    message(format(Sys.time(), "%H:%M:%S"), "  ", steps[[s]], " -> ", log)
    if (system2(file.path(R.home("bin"), "Rscript"), steps[[s]], stdout = log, stderr = log) != 0)
        stop(s, " failed; see ", log)
}
message(format(Sys.time(), "%H:%M:%S"), "  report.Rmd -> report.html")
rmarkdown::render("archive/report.Rmd", knit_root_dir = getwd(), quiet = TRUE)   # chunks run from the repo root
