/*==========================================================================
  06_bd_extension.do
  Banerjee & Duflo (2003) style check on 5-year periods (1991-95, ..., 2021-25):
  average annual growth (%) on the previous period's average net Gini,
  with country and period fixed effects. Periods need at least 3 years of data.
==========================================================================*/

use "$clean/panel_main.dta", clear
keep if year >= 1991
gen int period = floor((year - 1991) / 5) * 5 + 1995
sort country_id year
collapse (mean) gini = gini_disp trade_openness terms_of_trade total_investment population_growth ///
         (firstnm) ln_beg = ln_gdp_pc (lastnm) ln_end = ln_gdp_pc ///
         (min) y0 = year (max) y1 = year (count) n = year, by(country_id period)
drop if n < 3
gen double growth = 100 * (ln_end - ln_beg) / (y1 - y0)
xtset country_id period, delta(5)
gen double gini_lag = L.gini
gen double gini_lag_sq = gini_lag^2
drop if missing(growth, gini_lag, trade_openness, terms_of_trade, total_investment, population_growth)
local ctr "trade_openness terms_of_trade total_investment population_growth i.period"

tempname B
tempfile bd
postfile `B' str10 model str12 term double(coef se p) int(N countries) using `bd', replace
quietly regress growth gini_lag `ctr' i.country_id, vce(cluster country_id)
post `B' ("linear") ("gini_lag") (_b[gini_lag]) (_se[gini_lag]) ///
    (2 * ttail(e(df_r), abs(_b[gini_lag] / _se[gini_lag]))) (e(N)) (e(N_clust))
quietly regress growth gini_lag gini_lag_sq `ctr' i.country_id, vce(cluster country_id)
foreach v in gini_lag gini_lag_sq {
    post `B' ("quadratic") ("`v'") (_b[`v']) (_se[`v']) ///
        (2 * ttail(e(df_r), abs(_b[`v'] / _se[`v']))) (e(N)) (e(N_clust))
}
postclose `B'
use `bd', clear
list, clean noobs
export delimited using "$tab/bd_extension_stata.csv", replace
