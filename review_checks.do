use "stata_results/windows_private.dta", clear
capture log close
log using "stata_results/review_checks.log", text replace
gen byte recent = event & !missing(sp5000,sp5001,vixcls0,vixcls1)
gen byte vix_long = event & !missing(vixcls0,vixcls1)
foreach sample in recent vix_long {
    local assets "bp vixcls"
    if "`sample'"=="recent" local assets "bp vixcls sp500"
    foreach asset of local assets {
        gen double timing = `asset'1-`asset'0
        foreach outcome in `asset'0 `asset'1 timing {
            regress `outcome' ny if `sample', vce(hc3)
        }
        drop timing
    }
}
gen byte conf = !missing(sf_pc)
gen byte post2008 = year_id>=2008
gen byte post2011 = year_id>=2011
foreach outcome in next_bp through_log {
    regress `outcome' c.ny##i.conf c.sf_me##i.conf if event, vce(hc3)
    regress `outcome' c.ny##i.post2008 if event, vce(hc3)
    regress `outcome' c.ny##i.post2011 if event, vce(hc3)
}
regress next_bp c.ny##i.conf c.sf_me##i.conf if event & inrange(date,td(27apr2011),td(31dec2018)), vce(hc3)
regress next_bp ny if event & !missing(dgs21,dgs101), vce(hc3)
regress next_bp ny dgs21 dgs101 if event, vce(hc3)
regress next_bp ny sp5001 vixcls1 if recent, vce(hc3)
regress next_bp ny sp5000 sp5001 vixcls0 vixcls1 if recent, vce(hc3)
regress next_bp ny if event & !release, vce(hc3)
gen double gradegap = bamlc0a4cbbb1-bamlc0a1caaa1
gen double gradecum = gradegap+bamlc0a4cbbb0-bamlc0a1caaa0
gen byte grades = event & !missing(gradecum)
foreach y in bamlc0a1caaa1 bamlc0a4cbbb1 gradegap gradecum next_bp {
    regress `y' ny if grades, vce(hc3)
}
gen byte later_cutoff = date>=td(01dec2023)
gen double timing = next_bp-day_bp
regress timing c.ny##i.later_cutoff if event & date>=td(01aug2018), vce(hc3)

tempname horizon
tempfile estimates
postfile `horizon' double(h n beta se lo hi family_lo family_hi) using "`estimates'"
forvalues h=0/5 {
    quietly regress h`h'log ny if event, vce(hc3)
    local q = invttail(e(df_r),.025)
    local family = invttail(e(df_r),.025/6)
    post `horizon' (`h') (e(N)) (_b[ny]) (_se[ny]) (_b[ny]-`q'*_se[ny]) (_b[ny]+`q'*_se[ny]) ///
        (_b[ny]-`family'*_se[ny]) (_b[ny]+`family'*_se[ny])
}
postclose `horizon'
preserve
use "`estimates'", clear
export delimited using "stata_results/horizons.csv", replace
twoway (rcap family_lo family_hi h) (rcap lo hi h) (scatter beta h), ///
    yline(0) legend(off) xtitle("Reported closes after announcement") ytitle("Cumulative OAS (log points)")
graph export "stata_results/horizon_response.pdf", replace
restore

keep if event
set seed 380
capture program drop ec_wild
program define ec_wild, rclass
    syntax varname
    tempvar simulated
    quietly gen double `simulated' = `varlist' * cond(runiform()<.5,-1,1)
    quietly regress `simulated' ny, vce(hc3)
    return scalar abs_t=abs(_b[ny]/_se[ny])
end
foreach y in through_log next_bp through_bp {
    quietly summarize `y', detail
    display "`y' excess kurtosis " r(kurtosis)-3
    gen double capped = max(r(p1),min(r(p99),`y'))
    regress capped ny, vce(hc3)
    drop capped
    quietly count if abs(`y')<1e-9
    display "Zero moves: " r(N)
    qreg `y' ny, quantile(.5)
    quietly regress `y' ny, vce(hc3)
    local observed = abs(_b[ny]/_se[ny])
    quietly summarize `y'
    gen double nul = `y'-r(mean)
    predict double cooks, cooksd
    gsort -cooks
    list date cooks in 1
    gen double loo = .
    forvalues j=1/`=_N' {
        quietly regress `y' ny if _n!=`j'
        quietly replace loo=_b[ny] in `j'
    }
    summarize loo
    preserve
    quietly simulate abs_t=r(abs_t), reps(9999) nodots: ec_wild nul
    quietly count if abs_t>=`observed' & !missing(abs_t)
    display "Wild bootstrap p: " (1+r(N))/10000
    restore
    drop loo cooks nul
}
twoway (scatter next_bp ny) (lfit next_bp ny), legend(off) xtitle("Non-yield shock (SD units)")
graph export "stata_results/spread_scatter.pdf", replace
histogram next_bp, discrete frequency
graph export "stata_results/spread_histogram.pdf", replace
log close
