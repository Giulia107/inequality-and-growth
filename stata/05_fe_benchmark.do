/*==========================================================================
  05_fe_benchmark.do
  G&R equation (1): pooled regression of ln GDP pc on a Gini polynomial with
  country fixed effects and a linear trend, on the G&R-restricted sample.
  For comparison only: this estimator ignores heterogeneity across countries.
==========================================================================*/

use "$work/main_restricted.dta", clear
drop if missing(ln_gdp_pc, gini_disp, trade_openness, terms_of_trade, total_investment, population_growth)
gen double g2 = gini_disp^2
gen double g3 = gini_disp^3
local ctr "trade_openness terms_of_trade total_investment population_growth year"

tempname F
tempfile fe
postfile `F' str10 model str10 term double(coef se p) int(N countries) using `fe', replace
local poly1 "gini_disp"
local poly2 "gini_disp g2"
local poly3 "gini_disp g2 g3"
local k = 0
foreach m in linear quadratic cubic {
    local ++k
    quietly regress ln_gdp_pc `poly`k'' `ctr' i.country_id, vce(cluster country_id)
    local G = e(N_clust)
    foreach v of local poly`k' {
        post `F' ("`m'") ("`v'") (_b[`v']) (_se[`v']) (2 * ttail(e(df_r), abs(_b[`v'] / _se[`v']))) (e(N)) (`G')
    }
}
postclose `F'
use `fe', clear
list, clean noobs
export delimited using "$tab/fe_benchmark_stata.csv", replace
