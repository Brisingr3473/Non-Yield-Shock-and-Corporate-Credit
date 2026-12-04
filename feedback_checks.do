use "stata_results/windows_private.dta", clear
capture log close
log using "stata_results/feedback_checks.log", text replace
quietly summarize initial if event, detail
gen byte high = initial>r(p50)
gen log_initial = ln(initial)
egen initial_std = std(log_initial) if event
gen cum_log = log0+log1
gen cum_bp = bp0+bp1
gen next = bp1
gen byte rec = inrange(mofd(prev),tm(2001m4),tm(2001m11)) | ///
    inrange(mofd(prev),tm(2008m1),tm(2009m6)) | inrange(mofd(prev),tm(2020m3),tm(2020m4))
gen byte gfc = inrange(mofd(prev),tm(2008m1),tm(2009m6))
gen byte bench = ordinary & inrange(date,td(05feb1997),td(30jul2025))
foreach y in next cum_bp cum_log {
    regress `y' c.ny##c.initial_std if event, vce(hc3)
    foreach state in high rec {
        forvalues omit=0/1 {
            if "`state'"=="high" & `omit' continue
            gen double scaled = .
            forvalues group=0/1 {
                quietly summarize `y' if bench & `state'==`group' & (!`omit' | !gfc)
                local sigma = r(sd)
                replace scaled = `y'/`sigma' if `state'==`group'
                regress `y' ny if event & `state'==`group' & (!`omit' | !gfc), vce(hc3)
                display "Scaled slope: " _b[ny]/`sigma'
            }
            regress `y' c.ny##i.`state' if event & (!`omit' | !gfc), vce(hc3)
            regress scaled c.ny##i.`state' if event & (!`omit' | !gfc), vce(hc3)
            drop scaled
        }
    }
}
gen double ny_negative = min(ny,0) if event
gen double ny_positive = max(ny,0) if event
gen double logvix = ln(vixprior)
egen vix_std = std(logvix) if event
foreach y in next_bp through_log {
    regress `y' ny ny_negative if event, vce(hc3)
    regress `y' ny_positive ny_negative if event, vce(hc3)
    regress `y' c.ny##c.vix_std if event, vce(hc3)
    regress `y' ny jk_mp jk_cbi if event & jk_valid, vce(hc3)
}
foreach unit in bp log {
    forvalues h=0/5 {
        regress h`h'`unit' ny if event, vce(hc3)
    }
}
gen byte moody = event & !missing(daaa0,daaa1,dbaa0,dbaa1)
foreach group in daaa dbaa {
    gen double `group'_cum = `group'0+`group'1
    regress `group'1 ny if moody, vce(hc3)
    regress `group'_cum ny if moody, vce(hc3)
}
gen double gap_next = dbaa1-daaa1
gen double gap_cum = dbaa_cum-daaa_cum
foreach y in gap_next gap_cum {
    regress `y' ny if moody, vce(hc3)
}
log close
