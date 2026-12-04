do stata/benchmark_core.do
capture log close
log using "stata_results/equity_extension.log", text replace
set seed 3803
tempname tab
tempfile estimates
postfile `tab' str10 sample str5 unit str10 window double(observed stocks predicted gap lo hi change change_lo change_hi) using "`estimates'"
foreach sample in Full Recent {
    use "stata_results/windows_private.dta", clear
    if "`sample'"=="Recent" keep if date>=td(14dec2016)
    quietly summarize date if matched
    keep if matched | (ordinary & inrange(date,r(min),r(max)) & !missing(stock0,stock1,vixcls0,vixcls1))
    foreach unit in bp log {
        benchmark_table, handle(`tab') sample(`sample') unit(`unit') reps(3999)
    }
}
postclose `tab'
use "`estimates'", clear
export delimited using "stata_results/three_windows.csv", replace

use "stata_results/windows_private.dta", clear
quietly summarize date if matched
keep if matched | (ordinary & inrange(date,r(min),r(max)) & !missing(stock0,stock1,vixcls0,vixcls1))
capture program drop timing
program define timing, rclass
    tempvar normalized_bp normalized_stock normalized_vixcls
    foreach series in bp stock vixcls {
        quietly summarize `series'0 if ordinary
        local n = r(N)
        local sum = r(sum)
        local squares = (r(N)-1)*r(Var)+r(N)*r(mean)^2
        quietly summarize `series'1 if ordinary
        local sigma = sqrt((`squares'+(r(N)-1)*r(Var)+r(N)*r(mean)^2- ///
            (`sum'+r(sum))^2/(`n'+r(N)))/(`n'+r(N)-1))
        local sign = cond("`series'"=="stock",1,-1)
        quietly gen double `normalized_`series'' = `sign'*(`series'1-`series'0)/`sigma'
    }
    foreach asset in stock vixcls {
        tempvar contrast
        quietly gen double `contrast' = `normalized_bp'-`normalized_`asset''
        quietly regress `contrast' ny if event
        return scalar `asset' = _b[ny]
    }
end
bootstrap equity=r(stock) volatility=r(vixcls), reps(3999) cluster(month_id) nodots: timing
estat bootstrap, percentile
preserve
keep if ordinary & prev>=td(01aug2018) & after<=td(31jul2025) & (after<td(01dec2023) | prev>=td(01dec2023))
gen byte post = prev>=td(01dec2023)
bootstrap lag_shift=_b[1.post#c.stock0], reps(3999) strata(post) cluster(month_id) nodots: ///
    regress bp1 i.post##c.(stock0 stock1)
estat bootstrap, percentile
restore
regress bp1 ny stock0 stock1 vixcls0 vixcls1 if event, vce(hc3)
keep if event
foreach y in through_log next_bp {
    foreach quantile in .25 .50 .75 {
        bootstrap slope=_b[ny], reps(1999) nodots: qreg `y' ny, quantile(`quantile')
        estat bootstrap, percentile
    }
}
log close

* Earlier benchmark fits the two-day log outcome directly. This is a
* separate specification from summing the daily predictions in Table 4.
use "stata_results/windows_private.dta", clear
gen double cumulative = log0+log1
capture program drop prior_benchmark
program define prior_benchmark, rclass
    syntax varname
    tempvar prediction gap
    quietly regress `varlist' stock0 stock1 if ordinary
    quietly predict double `prediction' if event, xb
    quietly gen double `gap' = `varlist'-`prediction'
    quietly regress `gap' ny if event
    return scalar gap = _b[ny]
end
log using "stata_results/earlier_equity_benchmark.log", text replace
foreach sample in full recent {
    preserve
    if "`sample'"=="recent" keep if date>=td(14dec2016)
    quietly summarize date if matched
    keep if matched | (ordinary & inrange(date,r(min),r(max)) & !missing(stock0,stock1,vixcls0,vixcls1))
    foreach outcome in bp1 cumulative {
        bootstrap gap=r(gap), reps(3999) cluster(month_id) nodots: prior_benchmark `outcome'
        estat bootstrap, percentile
    }
    restore
}
log close
