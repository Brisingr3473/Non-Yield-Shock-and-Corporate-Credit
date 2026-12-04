* Run from the replication package root. Stata 17+ and Python 3.9+.
version 17.0
set more off
do stata/event_study.do inputs stata_results
python script stata/prepare_stata.py
do stata/load_windows.do
do stata/feedback_checks.do
do stata/review_checks.do
do stata/equity_extension.do
capture confirm file "inputs/fx_check.csv"
if !_rc do stata/currency_check.do
