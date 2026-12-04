# Run with Rscript run_all.R, or source("run_all.R") from the package folder.
if (!file.exists("event_study.R")) {
  stop("Set the working directory to the extracted ECN380_Final_Paper folder.")
}
for (pkg in c("readxl","quantreg","jsonlite")) if (!requireNamespace(pkg, quietly=TRUE)) stop("Install the R package ",pkg,".")
dir.create("results", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(script, arguments, log) {
  status <- system2(rscript, shQuote(c(script, arguments)), stdout = log, stderr = log)
  if (status != 0L) stop("Analysis failed. See ", log)
}
inputs <- c("inputs/BAMLC0A0CM.csv", "inputs/Boehm_Kroner_NonYieldShock.xlsx")
jk <- "inputs/shocks_fed_jk_t.csv"
run("event_study.R", c(inputs, "results", jk, "inputs/monetary-policy-surprises.zip"),
    "results/event_study_log.txt")
run("feedback_checks.R", c(inputs, jk, "inputs/FRED_DAAA_DBAA_VIXCLS.zip"),
    "results/feedback_checks.txt")
run("review_checks.R", character(), "results/review_log.txt")
run("equity_extension.R", character(), "results/equity_extension_log.txt")
figures <- c("paired_timing.pdf","spread_response.pdf","spread_diagnostics.pdf","cross_market.pdf","horizon_response.pdf")
stopifnot(all(file.copy(file.path("results",figures),figures,overwrite=TRUE)))
message("Analysis completed. See results/.")
