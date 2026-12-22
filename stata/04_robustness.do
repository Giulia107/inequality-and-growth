/*==========================================================================
  04_robustness.do
  Robustness of the G&R turning points:
    - years up to 2010              - no outlier screen
    - forced linear / quadratic / cubic polynomial in step 2
    - extra controls: education quality, capital-account openness
    - leave-one-out on high-leverage countries
==========================================================================*/

tempname R
tempfile rob
postfile `R' str32 specification int(countries_gr years mg_poly_order) ///
    double(turning_point_min turning_point_max eff30 eff40 eff50 eff60) using `rob', replace

capture program drop post_row
program define post_row
    args handle label
    post `handle' ("`label'") (r(n_countries)) (r(n_years)) (r(order)) ///
        (r(tp_min)) (r(tp_max)) (r(eff30)) (r(eff40)) (r(eff50)) (r(eff60))
end

use "$clean/panel_main.dta", clear
gr_estimate, tag(main)
post_row `R' "Main"

use "$clean/panel_main.dta", clear
gr_estimate, tag(end2010) endyear(2010)
post_row `R' "Years up to 2010"

use "$clean/panel_full.dta", clear
gr_estimate, tag(nooutlier)
post_row `R' "No outlier screen"

local k = 0
foreach lab in "Forced linear" "Forced quadratic" "Forced cubic" {
    local ++k
    use "$clean/panel_main.dta", clear
    gr_estimate, tag(forced`k') forceorder(`k')
    post_row `R' "`lab'"
}

use "$clean/panel_main.dta", clear
gr_estimate, tag(edu) controls($controls edu_quality)
post_row `R' "+ education quality"

use "$clean/panel_main.dta", clear
gr_estimate, tag(kaopen) controls($controls kaopen)
post_row `R' "+ capital-account openness"

postclose `R'
use `rob', clear
format turning_point_min-eff60 %8.2f
list, clean noobs
export delimited using "$tab/gr_robustness_stata.csv", replace

* --------------------------------------------------------------------------
* Leave-one-out: drop each high-leverage country and re-run steps 2-3
*   candidates: |beta_i - mean| > 2 sd, average Gini below p5 or above p95,
*   or Cook's distance > 4/N in a cubic regression of beta_i on average Gini
* --------------------------------------------------------------------------
use "$work/main_base.dta", clear
bysort country_id: egen double avg_gini = mean(gini_disp)
by country_id: keep if _n == 1
keep country_id country beta_i avg_gini
quietly summarize beta_i
gen byte flag_beta = abs(beta_i - r(mean)) > 2 * r(sd)
quietly summarize avg_gini, detail
gen byte flag_gini = avg_gini < r(p5) | avg_gini > r(p95)
gen double ag2 = avg_gini^2
gen double ag3 = avg_gini^3
quietly regress beta_i avg_gini ag2 ag3
predict double cook_d, cooksd
gen byte flag_cook = cook_d > 4 / e(N)
keep if flag_beta | flag_gini | flag_cook
list country beta_i avg_gini cook_d flag_beta flag_gini flag_cook, clean noobs
export delimited country beta_i avg_gini cook_d flag_beta flag_gini flag_cook ///
    using "$tab/gr_loo_candidates_stata.csv", replace
quietly levelsof country_id, local(cands)

tempname L
tempfile loo
postfile `L' str40 dropped_country byte mg_poly_order double(turning_point_min turning_point_max) ///
    using `loo', replace
foreach c of local cands {
    use "$work/main_base.dta", clear
    quietly levelsof country if country_id == `c', local(nm) clean
    drop if country_id == `c'
    gr_steps23, tag(loo)
    post `L' ("`nm'") (r(order)) (r(tp_min)) (r(tp_max))
}
postclose `L'
use `loo', clear
format turning_point_min turning_point_max %6.1f
list, clean noobs
export delimited using "$tab/gr_leave_one_out_stata.csv", replace
