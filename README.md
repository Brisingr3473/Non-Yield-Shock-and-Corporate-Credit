# Stata replication

Place this directory in the existing private replication package and name it
`stata`. Open the package root as your working directory in Stata and run:

```stata
do stata/run_all.do
```

Use Stata 17 or newer and configure Stata's Python integration with a Python
3.9+ interpreter. The helper uses only the Python standard library to read
the original ZIP and JSON inputs and prepare dated windows. All model fitting,
resampling and statistical output run in Stata. No R installation is required.
The currency check runs when `inputs/fx_check.csv` from the currency addendum
is present.

| R source | Stata counterpart |
| --- | --- |
| event_study.R | event_study.do |
| feedback_checks.R | feedback_checks.do |
| review_checks.R | review_checks.do and the earlier-benchmark section of equity_extension.do |
| equity_extension.R | equity_extension.do, with benchmark_core.do |
| currency_check.R | currency_check.do, with benchmark_core.do |
| run_all.R | run_all.do |

Results go to `stata_results/`. The final benchmark is `three_windows.csv`.
Other diagnostics and inference appear in the named logs. Graph layouts,
bootstrap draws, and Stata's quantile interpolation can differ from R.
The supplement covers the statistical analyses and main Stata graphs. It
does not mirror every R output file, historical audit display or figure layout.

The installed Stata license had expired, so the do-files could not be run
end to end here. The input helper was run against the private inputs and
key benchmark slopes were checked against the final R CSVs. This ZIP contains
code only. Keep the historical licensed spread data and any event-level or
daily intermediate files that contain them in the private replication copy.
