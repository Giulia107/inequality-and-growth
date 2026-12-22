/*==========================================================================
  03_gr_main.do
  Main Grigoli & Robles estimates on the main sample, and the two figures.
==========================================================================*/

use "$clean/panel_main.dta", clear
gr_estimate, tag(main)

di as result _n "Countries after the G&R restrictions: " r(n_countries)
di as result `"Dropped because the net Gini is stationary: `r(dropped)'"'
di as result "Year-by-year regressions: " r(n_years) "   mean-group polynomial order: " r(order)
di as result "Turning points: local minimum at Gini " %5.1f r(tp_min) ", local maximum at Gini " %5.1f r(tp_max)
di as result "Effect of +1 Gini point on ln GDP pc at Gini 30/40/50/60: " ///
    %6.2f r(eff30) " " %6.2f r(eff40) " " %6.2f r(eff50) " " %6.2f r(eff60)

* Tables
use "$work/main_meangroup.dta", clear
list, clean noobs
export delimited using "$tab/gr_mean_group_stata.csv", replace

use "$work/main_yearly.dta", clear
tab poly_order
export delimited using "$tab/gr_yearly_coefficients_stata.csv", replace

use "$work/main_base.dta", clear
bysort country_id: keep if _n == 1
keep country iso3c beta_i se_beta_i T_i
export delimited using "$tab/gr_step1_betas_stata.csv", replace

* Figures
use "$work/main_relationship.dta", clear
twoway (line rel gini, lcolor("37 99 235") lwidth(medthick)) ///
       (scatter rel gini if !missing(tp), mcolor("217 119 6") msize(large)), ///
       xtitle("Net Gini (disposable income)") ytitle("ln GDP per capita (centred)") ///
       legend(off) graphregion(color(white)) plotregion(color(white))
graph export "$fig/stata_fig1_average_relationship.png", replace width(1600)

twoway (line der gini, lcolor("37 99 235") lwidth(medthick)), yline(0, lcolor(gs10)) ///
       xtitle("Net Gini (disposable income)") ytitle("Effect of +1 Gini point on ln GDP pc") ///
       legend(off) graphregion(color(white)) plotregion(color(white))
graph export "$fig/stata_fig2_marginal_effect.png", replace width(1600)
