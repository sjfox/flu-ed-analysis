# Run the analysis and render report.html.
#
#   Rscript run_all.R               # everything
#   Rscript run_all.R conversion    # one or more parts, then the report
#   Rscript run_all.R report        # just re-render the report
#
# Each script runs in its own R session; output goes to logs/<script>.log.
# "data" must run first; the three parts are independent of each other.

steps <- c(data = "R/00-data.R", revisions = "R/10-revisions.R",
           cross_target = "R/20-cross-target.R", conversion = "R/30-conversion.R")

args <- commandArgs(trailingOnly = TRUE)
bad <- setdiff(args, c(names(steps), "report"))
if (length(bad)) stop("Unknown step: ", paste(bad, collapse = ", "),
                      ". Choose from: ", paste(c(names(steps), "report"), collapse = ", "))
run <- if (length(args) == 0) names(steps) else intersect(names(steps), args)

dir.create("logs", showWarnings = FALSE)
for (s in run) {
    log <- file.path("logs", sub("\\.R$", ".log", basename(steps[[s]])))
    message(format(Sys.time(), "%H:%M:%S"), "  ", steps[[s]], " -> ", log)
    if (system2(file.path(R.home("bin"), "Rscript"), steps[[s]], stdout = log, stderr = log) != 0)
        stop(s, " failed; see ", log)
}
message(format(Sys.time(), "%H:%M:%S"), "  report.Rmd -> report.html")
rmarkdown::render("report.Rmd", quiet = TRUE)
