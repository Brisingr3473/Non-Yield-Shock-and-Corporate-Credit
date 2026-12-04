* Both models use identical rows. Bootstrap resamples whole months jointly.
capture program drop matched_benchmark
program define matched_benchmark, rclass
    syntax, UNIT(string) [FX]
    tempvar fit0 fit1 benchmark0 benchmark1 y0 y1 total
    quietly gen double `y0' = `unit'0
    quietly gen double `y1' = `unit'1
    quietly regress `y1' stock0 stock1 if ordinary
    quietly gen double `fit0' = _b[stock0]*stocklag + _b[stock1]*stock0 if event
    quietly gen double `fit1' = _b[stock0]*stock0 + _b[stock1]*stock1 if event
    quietly gen double `benchmark0' = `fit0'
    quietly gen double `benchmark1' = `fit1'
    if "`fx'"!="" {
        quietly regress `y1' stock0 stock1 fx0 fx1 if ordinary
        quietly replace `benchmark0' = _b[stock0]*stocklag + _b[stock1]*stock0 + ///
            _b[fx0]*fxlag + _b[fx1]*fx0 if event
        quietly replace `benchmark1' = _b[stock0]*stock0 + _b[stock1]*stock1 + ///
            _b[fx0]*fx0 + _b[fx1]*fx1 if event
    }
    foreach measure in observed stock predicted {
        if "`measure'"=="observed" local variables "`y0' `y1'"
        if "`measure'"=="stock" local variables "`fit0' `fit1'"
        if "`measure'"=="predicted" local variables "`benchmark0' `benchmark1'"
        local j = 0
        foreach v of local variables {
            quietly regress `v' ny if event
            local `measure'`j' = _b[ny]
            local ++j
        }
        return scalar `measure'_day = ``measure'0'
        return scalar `measure'_next = ``measure'1'
        return scalar `measure'_total = ``measure'0'+``measure'1'
    }
    return scalar gap_day = `observed0'-`predicted0'
    return scalar gap_next = `observed1'-`predicted1'
    return scalar gap_total = `observed0'+`observed1'-`predicted0'-`predicted1'
    return scalar change_day = `predicted0'-`stock0'
    return scalar change_next = `predicted1'-`stock1'
    return scalar change_total = `predicted0'+`predicted1'-`stock0'-`stock1'
end

capture program drop benchmark_table
program define benchmark_table
    syntax, HANDLE(name) SAMPLE(string) UNIT(string) REPS(integer) [FX]
    tempfile draws
    quietly matched_benchmark, unit(`unit') `fx'
    foreach k in day next total {
        foreach stat in observed stock predicted gap change {
            local `stat'_`k' = r(`stat'_`k')
        }
    }
    quietly bootstrap gap_day=r(gap_day) gap_next=r(gap_next) gap_total=r(gap_total) ///
        change_day=r(change_day) change_next=r(change_next) change_total=r(change_total), ///
        reps(`reps') cluster(month_id) nodots saving("`draws'",replace): ///
        matched_benchmark, unit(`unit') `fx'
    preserve
    use "`draws'", clear
    local j=0
    foreach k in day next total {
        local ++j
        local gapvar "_bs_`j'"
        capture confirm variable `gapvar'
        if _rc local gapvar "gap_`k'"
        quietly centile `gapvar', centile(2.5 97.5)
        local lo=r(c_1)
        local hi=r(c_2)
        local c = `j'+3
        local changevar "_bs_`c'"
        capture confirm variable `changevar'
        if _rc local changevar "change_`k'"
        quietly centile `changevar', centile(2.5 97.5)
        post `handle' ("`sample'") ("`unit'") ("`k'") ///
            (`observed_`k'') (`stock_`k'') (`predicted_`k'') (`gap_`k'') ///
            (`lo') (`hi') (`change_`k'') (r(c_1)) (r(c_2))
    }
    restore
end
