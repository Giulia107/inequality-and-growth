/*==========================================================================
  gr_programs.do
  Programs for the Grigoli & Robles (2017) two-step mean-group method.

    gr_restrict   sample restrictions: longest spell, >= $Tmin years, drop
                  countries whose net Gini is stationary; optional year cap
    gr_step1      country-by-country regression of ln GDP pc on the net Gini
    gr_steps23    year-by-year cross-sections (step 2), mean-group averages
                  and the average relationship with its turning points
    gr_estimate   runs all of the above on the panel in memory

  Results are returned in r() and written to $work/<tag>_*.dta.
==========================================================================*/

* --------------------------------------------------------------------------
capture program drop gr_restrict
program define gr_restrict, rclass
    syntax [, ENDyear(integer 0)]

    xtset country_id year
    sort country_id year

    * (i) longest run of consecutive years (the earliest one if tied)
    by country_id: gen byte _new = (_n == 1) | (year - year[_n-1] != 1)
    by country_id: gen int _spell = sum(_new)
    bysort country_id _spell: gen int _len = _N
    bysort country_id: egen int _maxlen = max(_len)
    bysort country_id _spell: egen int _start = min(year)
    bysort country_id: egen int _first = min(cond(_len == _maxlen, _start, .))
    keep if _len == _maxlen & _start == _first
    drop _new _spell _len _maxlen _start _first

    * (ii) at least $Tmin years of Gini data
    bysort country_id: egen int _T = total(!missing(gini_disp))
    drop if _T < $Tmin
    drop _T

    * (iii) stationarity screen: ADF with BIC lag choice, with and without trend
    sort country_id year
    xtset country_id year
    gen byte gini_stationary = 0
    local dropped ""
    quietly levelsof country_id, local(clist)
    foreach c of local clist {
        quietly count if country_id == `c' & !missing(gini_disp)
        local T_c = r(N)
        local maxlag_c = min(4, floor(12 * ((`T_c' / 100)^0.25)))
        if `maxlag_c' < 0 local maxlag_c = 0

        foreach spec in ct tr {
            local trendvar = cond("`spec'" == "tr", "year", "")
            local best = .
            local opt_`spec' = 0
            forvalues p = 0/`maxlag_c' {
                if `T_c' - `p' - 2 < 8 continue
                local rhs "L.gini_disp"
                forvalues j = 1/`p' {
                    local rhs "`rhs' L`j'.D.gini_disp"
                }
                capture quietly regress D.gini_disp `rhs' `trendvar' if country_id == `c'
                if _rc continue
                if e(N) > 0 & e(rss) > 0 {
                    local bic = e(N) * ln(e(rss) / e(N)) + (e(df_m) + 1) * ln(e(N))
                    if `best' == . | `bic' < `best' {
                        local best = `bic'
                        local opt_`spec' = `p'
                    }
                }
            }
        }
        local p_ct = .
        local p_tr = .
        capture quietly dfuller gini_disp if country_id == `c', lags(`opt_ct')
        if !_rc local p_ct = r(p)
        capture quietly dfuller gini_disp if country_id == `c', lags(`opt_tr') trend
        if !_rc local p_tr = r(p)
        if `p_ct' < $adf_alpha & `p_tr' < $adf_alpha {
            quietly replace gini_stationary = 1 if country_id == `c'
            quietly levelsof country if country_id == `c', local(nm) clean
            local dropped `"`dropped' "`nm'""'
        }
    }
    drop if gini_stationary == 1
    drop gini_stationary

    if `endyear' > 0 keep if year <= `endyear'

    quietly levelsof country_id
    return scalar n_countries = r(r)
    return local dropped `"`dropped'"'
end

* --------------------------------------------------------------------------
capture program drop gr_step1
program define gr_step1
    gen double beta_i = .
    gen double se_beta_i = .
    gen int T_i = .
    quietly levelsof country_id, local(clist)
    foreach c of local clist {
        quietly count if country_id == `c' & !missing(ln_gdp_pc, gini_disp)
        local Tc = r(N)
        if `Tc' >= $Tmin {
            quietly regress ln_gdp_pc gini_disp if country_id == `c'
            quietly replace beta_i = _b[gini_disp] if country_id == `c'
            quietly replace se_beta_i = _se[gini_disp] if country_id == `c'
            quietly replace T_i = `Tc' if country_id == `c'
        }
    }
    keep if !missing(beta_i)
end

* --------------------------------------------------------------------------
* gr_steps23: data in memory = step-1 base (one row per country-year, with beta_i)
* --------------------------------------------------------------------------
capture program drop gr_steps23
program define gr_steps23, rclass
    syntax , TAG(string) [CONTROLS(string) FORCEorder(integer -1)]
    if "`controls'" == "" local controls "$controls"

    tempfile base yearly
    save `base'

    * ---------------- step 2: year-by-year cross-sections ----------------
    gen double g1 = gini_disp
    gen double g2 = gini_disp^2
    gen double g3 = gini_disp^3

    local postvars "int year byte poly_order int n_cs double c0 c1 c2 c3 t_c0 t_c1 t_c2 t_c3"
    foreach v of local controls {
        local postvars "`postvars' b_`v' t_`v'"
    }
    tempname H
    postfile `H' `postvars' using `yearly', replace

    if `forceorder' >= 0 local orders "`forceorder'"
    else local orders "3 2 1 0"

    quietly levelsof year, local(ylist)
    foreach s of local ylist {
        preserve
        quietly keep if year == `s'
        quietly drop if missing(beta_i, gini_disp)
        foreach v of local controls {
            quietly drop if missing(`v')
        }
        quietly count
        local ncs = r(N)
        if `ncs' >= $min_cs_obs {
            foreach k of local orders {
                local poly ""
                forvalues j = 1/`k' {
                    local poly "`poly' g`j'"
                }
                quietly regress beta_i `poly' `controls'
                local accept = (`forceorder' >= 0 | `k' == 0)
                if !`accept' {
                    quietly test g`k'
                    local accept = (r(p) <= $gts_alpha)
                }
                if `accept' {
                    local pexp "(`s') (`k') (`ncs') (_b[_cons])"
                    forvalues j = 1/3 {
                        if `j' <= `k' local pexp "`pexp' (_b[g`j'])"
                        else local pexp "`pexp' (.)"
                    }
                    local pexp "`pexp' (_b[_cons]/_se[_cons])"
                    forvalues j = 1/3 {
                        if `j' <= `k' local pexp "`pexp' (_b[g`j']/_se[g`j'])"
                        else local pexp "`pexp' (.)"
                    }
                    foreach v of local controls {
                        local pexp "`pexp' (_b[`v']) (_b[`v']/_se[`v'])"
                    }
                    post `H' `pexp'
                    continue, break
                }
            }
        }
        restore
    }
    postclose `H'

    * ---------------- step 3: mean-group averages ----------------
    use `yearly', clear
    sort year
    save "$work/`tag'_yearly.dta", replace
    quietly count
    local n_years = r(N)
    foreach j in 1 2 3 {
        quietly replace c`j' = 0 if missing(c`j')
        quietly replace t_c`j' = 0 if missing(t_c`j')
    }
    foreach v in c0 c1 c2 c3 {
        quietly summarize `v', meanonly
        local mg_`v' = r(mean)
        quietly summarize t_`v'
        local mgt_`v' = sqrt(r(N)) * r(mean)
    }
    foreach v of local controls {
        quietly summarize b_`v', meanonly
        local mg_`v' = r(mean)
        quietly summarize t_`v'
        local mgt_`v' = sqrt(r(N)) * r(mean)
    }

    * general-to-specific on the mean-group polynomial terms
    local order = 3
    if `forceorder' >= 0 {
        local order = `forceorder'
    }
    else {
        local z = invnormal(1 - $gts_alpha / 2)
        foreach j in 3 2 1 {
            if abs(`mgt_c`j'') < `z' & `order' == `j' {
                local order = `j' - 1
            }
        }
    }
    forvalues j = 1/3 {
        if `j' > `order' local mg_c`j' = 0
    }

    * ---------------- average relationship and turning points ----------------
    use `base', clear
    collapse (mean) gini_disp `controls', by(country_id)
    local theta0 = `mg_c0'
    foreach v of local controls {
        quietly summarize `v', meanonly
        local theta0 = `theta0' + `mg_`v'' * r(mean)
    }
    quietly summarize gini_disp, meanonly
    local gmin = floor(r(min))
    local gmax = ceil(r(max))

    clear
    quietly set obs 500
    gen double gini = `gmin' + (`gmax' - `gmin') * (_n - 1) / 499
    gen double rel = `theta0' * gini + `mg_c1' * gini^2 + `mg_c2' * gini^3 + `mg_c3' * gini^4
    quietly summarize gini, meanonly
    local gbar = r(mean)
    quietly replace rel = rel - (`theta0' * `gbar' + `mg_c1' * `gbar'^2 + `mg_c2' * `gbar'^3 + `mg_c3' * `gbar'^4)
    gen double der = `theta0' + 2 * `mg_c1' * gini + 3 * `mg_c2' * gini^2 + 4 * `mg_c3' * gini^3
    gen double tp = gini[_n-1] - der[_n-1] * (gini - gini[_n-1]) / (der - der[_n-1]) ///
        if _n > 1 & ((der[_n-1] > 0 & der <= 0) | (der[_n-1] < 0 & der >= 0))
    gen str13 tp_type = cond(der[_n-1] > 0, "local maximum", "local minimum") if !missing(tp)
    save "$work/`tag'_relationship.dta", replace

    local tp_min = .
    local tp_max = .
    quietly summarize tp if tp_type == "local minimum", meanonly
    if r(N) > 0 local tp_min = r(min)
    quietly summarize tp if tp_type == "local maximum", meanonly
    if r(N) > 0 local tp_max = r(min)

    * mean-group table
    clear
    local terms "c0 c1 c2 c3 `controls'"
    local nt : word count `terms'
    quietly set obs `nt'
    gen str32 term = ""
    gen double coef = .
    gen double t = .
    local i = 0
    foreach v of local terms {
        local ++i
        quietly replace term = "`v'" in `i'
        quietly replace coef = `mg_`v'' in `i'
        quietly replace t = `mgt_`v'' in `i'
    }
    forvalues j = 1/3 {
        if `j' > `order' quietly replace coef = . if term == "c`j'"
        if `j' > `order' quietly replace t = . if term == "c`j'"
    }
    gen double p = 2 * (1 - normal(abs(t)))
    save "$work/`tag'_meangroup.dta", replace

    return scalar n_years = `n_years'
    return scalar order = `order'
    return scalar theta0 = `theta0'
    return scalar tp_min = `tp_min'
    return scalar tp_max = `tp_max'
    foreach g in 30 40 50 60 {
        return scalar eff`g' = `theta0' + 2 * `mg_c1' * `g' + 3 * `mg_c2' * `g'^2 + 4 * `mg_c3' * `g'^3
    }
end

* --------------------------------------------------------------------------
capture program drop gr_estimate
program define gr_estimate, rclass
    syntax , TAG(string) [ENDyear(integer 0) CONTROLS(string) FORCEorder(integer -1)]

    gr_restrict, endyear(`endyear')
    local dropped `"`r(dropped)'"'
    save "$work/`tag'_restricted.dta", replace
    gr_step1
    quietly levelsof country_id
    local n_gr = r(r)
    save "$work/`tag'_base.dta", replace
    gr_steps23, tag(`tag') controls(`controls') forceorder(`forceorder')

    return add
    return scalar n_countries = `n_gr'
    return local dropped `"`dropped'"'
end
