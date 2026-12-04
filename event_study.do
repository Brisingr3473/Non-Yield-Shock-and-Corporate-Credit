* ECN 380. Run from the package directory with the original OAS CSV in inputs/.
* Optional arguments: input directory and results directory.
version 17.0
clear all
set more off
set type double
args input results
if `"`input'"' == "" local input "inputs"
if `"`results'"' == "" local results "stata_results"
capture mkdir "`results'"
capture log close
log using "`results'/analysis.log", text replace

tempfile oas jk sf estimates
import delimited using "`input'/BAMLC0A0CM.csv", clear varnames(1) case(lower) asdouble
gen date = daily(observation_date,"YMD")
assert !missing(date)
isid date
capture confirm numeric variable bamlc0a0cm
if _rc destring bamlc0a0cm, replace
assert bamlc0a0cm > 0 if !missing(bamlc0a0cm)
keep if inrange(dow(date),1,5) & !missing(bamlc0a0cm)
sort date
quietly summarize date
local first = r(min)
local last = r(max)
gen before_prior_date = date[_n-2]
gen prior_date = date[_n-1]
gen next_date = date[_n+1]
rename bamlc0a0cm spread
gen prior = spread[_n-1]
gen following = spread[_n+1]
gen before_prior = spread[_n-2]
gen pre_bp = 100*(prior-before_prior)
gen day_bp = 100*(spread-prior)
gen next_bp = 100*(following-spread)
gen through_bp = 100*(following-prior)
gen pre_log = 100*(ln(prior)-ln(before_prior))
gen day_log = 100*(ln(spread)-ln(prior))
gen next_log = 100*(ln(following)-ln(spread))
gen through_log = 100*(ln(following)-ln(prior))
gen next_minus_day_bp = next_bp-day_bp
gen next_minus_day_log = next_log-day_log
drop spread prior following before_prior observation_date
save "`oas'"

import delimited using "`input'/shocks_fed_jk_t.csv", clear varnames(1) case(lower) asdouble
gen date = daily(substr(start,1,10),"YMD")
assert !missing(date)
sort date start
by date: keep if _n == 1
capture confirm numeric variable sp500
if _rc {
    replace sp500 = "" if inlist(lower(sp500),"na","nan")
    destring sp500, replace
}
gen byte jk_valid = !missing(sp500,pc1,mp_median,cbi_median)
assert abs(mp_median+cbi_median-pc1)<1e-5 if jk_valid
rename (start mp_median cbi_median) (jk_start jk_mp jk_cbi)
keep date jk_start jk_mp jk_cbi jk_valid
save "`jk'"

import delimited using "`input'/mps.csv", clear varnames(1) case(lower) asdouble
rename date date_text
gen date = daily(date_text,"YMD")
assert !missing(date)
isid date
foreach v in stmt me pc {
    capture confirm numeric variable `v'
    if _rc {
        replace `v' = "" if inlist(lower(`v'),"na","nan")
        destring `v', replace
    }
    rename `v' sf_`v'
}
keep date sf_*
save "`sf'"

import excel using "`input'/Boehm_Kroner_NonYieldShock.xlsx", sheet("Data") firstrow clear
rename (Date_Daily Fed_NonYield_Shock) (raw_date ny)
capture confirm numeric variable raw_date
if _rc {
    gen date = daily(substr(raw_date,1,10),"YMD")
}
else {
    local date_format : format raw_date
    gen date = raw_date
    if substr("`date_format'",1,3) == "%tc" replace date = dofc(raw_date)
    if substr("`date_format'",1,3) != "%td" & substr("`date_format'",1,3) != "%tc" {
        replace date = raw_date + td(30dec1899) if raw_date > 30000
    }
}
assert inrange(date,td(01jan1990),td(31dec2030)) & !missing(ny)
isid date
drop raw_date
merge 1:1 date using "`oas'", keep(master match)
gen str32 status = "complete"
replace status = "missing adjacent close" if _merge==3 & missing(through_bp)
replace status = "no same-date weekday close" if _merge==1
replace status = "outside OAS coverage" if !inrange(date,`first',`last')
drop _merge
merge 1:1 date using "`jk'", keep(master match) nogen
replace jk_valid = 0 if missing(jk_valid)
merge 1:1 date using "`sf'", keep(master match) nogen
format date before_prior_date prior_date next_date %tdCCYY-NN-DD
sort date
export delimited using "`results'/event_audit.csv", replace
tab status
keep if status=="complete"
assert abs(day_bp+next_bp-through_bp)<1e-8

* Compute the HC3 variance of the NY slope. Residualizing NY on the other
* regressors gives its component of the sandwich variance directly.
capture program drop ec_regr
program define ec_regr
    syntax varname [if], HANDLE(name) SAMPLE(string) SPECification(string) [CONTROLS(varlist)]
    marksample touse
    quietly regress `varlist' ny `controls' if `touse'
    local b = _b[ny]
    local n = e(N)
    local df = e(df_r)
    local r2 = e(r2)
    tempvar used resid leverage z weight
    quietly gen byte `used' = e(sample)
    quietly predict double `resid' if `used', residuals
    quietly predict double `leverage' if `used', hat
    quietly regress ny `controls' if `used'
    local ss = e(rss)
    quietly predict double `z' if `used', residuals
    quietly gen double `weight' = (`z'*`resid'/(1-`leverage'))^2 if `used'
    quietly summarize `weight', meanonly
    local se = sqrt(r(sum))/`ss'
    local margin = invttail(`df',.025)*`se'
    post `handle' ("`sample'") ("`specification'") ("`varlist'") ///
        (`n') (`b') (`se') (`b'-`margin') (`b'+`margin') ///
        (2*ttail(`df',abs(`b'/`se'))) (`r2')
end

local outcomes day_log next_log through_log day_bp next_bp through_bp
tempname h
postfile `h' str55 sample str42 specification str24 outcome ///
    double(n beta se lo hi p r2) using "`estimates'", replace
foreach y of local outcomes {
    ec_regr `y', handle(`h') sample("Baseline") spec("Non-yield only")
    ec_regr `y' if !inlist(date,td(22jan2008),td(08oct2008)), ///
        handle(`h') sample("Omit two 2008 events") spec("Non-yield only")
    ec_regr `y' if !inlist(year(date),2008,2009), ///
        handle(`h') sample("Omit 2008-09") spec("Non-yield only")
    ec_regr `y' if !inlist(date,td(15oct1998),td(22jan2008),td(18jun2025)), ///
        handle(`h') sample("Omit three timing flags") spec("Non-yield only")

    foreach model in base mp cbi both {
        local opts ""
        local label "Non-yield only"
        if "`model'"=="mp" local opts "controls(jk_mp)"
        if "`model'"=="mp" local label "Policy control"
        if "`model'"=="cbi" local opts "controls(jk_cbi)"
        if "`model'"=="cbi" local label "Information control"
        if "`model'"=="both" local opts "controls(jk_mp jk_cbi)"
        if "`model'"=="both" local label "Policy and information controls"
        ec_regr `y' if jk_valid, handle(`h') sample("Valid JK decomposition") ///
            spec("`label'") `opts'
    }
    foreach group in all pc {
        local condition "!missing(sf_stmt,sf_me)"
        local label "All events with both SF Fed controls"
        if "`group'"=="pc" local condition "!missing(sf_stmt,sf_me,sf_pc)"
        if "`group'"=="pc" local label "Recorded press-conference surprise"
        ec_regr `y' if `condition', handle(`h') sample("`label'") spec("Non-yield only")
        ec_regr `y' if `condition', handle(`h') sample("`label'") ///
            spec("Statement surprise") controls(sf_stmt)
        ec_regr `y' if `condition', handle(`h') sample("`label'") ///
            spec("Monetary event surprise") controls(sf_me)
    }
}
foreach y in next_minus_day_bp next_minus_day_log pre_bp pre_log {
    ec_regr `y', handle(`h') sample("Baseline") spec("Non-yield only")
}
postclose `h'

summarize ny day_bp next_bp through_bp, detail
correlate ny jk_mp jk_cbi if jk_valid
foreach y in next_bp through_log {
    quietly regress `y' jk_mp jk_cbi if jk_valid
    local rss = e(rss)
    quietly regress `y' ny jk_mp jk_cbi if jk_valid
    display "Partial R-squared (non-yield), `y': " 1-e(rss)/`rss'
}
use "`estimates'", clear
export delimited using "`results'/regressions_stata.csv", replace
preserve
keep if sample=="Baseline" & inlist(outcome,"day_bp","next_bp","through_bp")
gen row = cond(outcome=="day_bp",3,cond(outcome=="next_bp",2,1))
twoway (rcap lo hi row, horizontal) (scatter row beta), ///
    ylabel(3 "Announcement day" 2 "Next close only" 1 "Through next close", angle(0)) ///
    ytitle("") xtitle("OAS change (bp) per one-SD shock") xline(0, lpattern(dash)) legend(off)
graph export "`results'/spread_response.pdf", replace
restore
log close
