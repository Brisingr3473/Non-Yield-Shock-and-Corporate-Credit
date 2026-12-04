do stata/benchmark_core.do
use "stata_results/windows_private.dta", clear
capture log close
log using "stata_results/currency_check.log", text replace
set seed 3804
gen byte fx_event = matched & !missing(stocklag,fxlag,fx0,fx1)
quietly summarize date if fx_event
keep if fx_event | (ordinary & inrange(date,r(min),r(max)) & !missing(stock0,stock1,vixcls0,vixcls1,fx0,fx1))
count if event
assert r(N)==211
tempname tab
tempfile estimates
postfile `tab' str10 sample str5 unit str10 window double(observed stocks predicted gap lo hi change change_lo change_hi) using "`estimates'"
foreach unit in bp log {
    benchmark_table, handle(`tab') sample(FX) unit(`unit') reps(1999) fx
}
postclose `tab'
preserve
use "`estimates'", clear
export delimited using "stata_results/currency_models.csv", replace
restore
quietly summarize year_id if ordinary
local first = r(min)+5
local last = r(max)
tempname validation
tempfile scores
postfile `validation' str5 unit str10 model double(n rmse) using "`scores'"
foreach unit in bp log {
    foreach model in stock both {
        local fx ""
        if "`model'"=="both" local fx "fx0 fx1"
        gen double squared = .
        forvalues yr=`first'/`last' {
            local cutoff = mdy(1,1,`yr')
            quietly regress `unit'1 stock0 stock1 `fx' if ordinary & after<`cutoff'
            quietly predict double forecast if ordinary & year_id==`yr' & prev>=`cutoff', xb
            quietly replace squared = (`unit'1-forecast)^2 if !missing(forecast)
            drop forecast
        }
        quietly summarize squared
        post `validation' ("`unit'") ("`model'") (r(N)) (sqrt(r(mean)))
        drop squared
    }
}
postclose `validation'
use "`scores'", clear
export delimited using "stata_results/currency_validation.csv", replace
log close
