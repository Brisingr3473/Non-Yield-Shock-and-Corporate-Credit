tempfile audit
import delimited using "stata_results/event_audit.csv", clear asdouble
rename date date_string
gen date = daily(date_string,"YMD")
keep if status=="complete"
drop date_string
save "`audit'"
import delimited using "stata_results/dated_windows.csv", clear asdouble
foreach v in date prev after {
    rename `v' `v'_string
    gen `v' = daily(`v'_string,"YMD")
    drop `v'_string
}
merge 1:1 date using "`audit'", assert(master match) gen(source)
gen byte event = source==3
assert abs(next_bp-bp1)<1e-8 if event
assert abs(through_log-log0-log1)<1e-8 if event
quietly count if event
assert r(N)==230
gen month_id = mofd(date)
gen year_id = year(date)
gen byte matched = event & !missing(stock0,stock1,vixcls0,vixcls1)
format date prev after %tdCCYY-NN-DD
compress
save "stata_results/windows_private.dta", replace
