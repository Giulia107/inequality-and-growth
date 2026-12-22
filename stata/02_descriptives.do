/*==========================================================================
  02_descriptives.do
  Descriptive statistics for the main sample -> output/tables/descriptive_statistics_stata.csv
==========================================================================*/

use "$clean/panel_main.dta", clear

local vars "gini_disp gini_mkt gdp_pc ln_gdp_pc initial_gdp trade_openness terms_of_trade total_investment population_growth"
tempname D
tempfile desc
postfile `D' str24 variable double(N mean sd min p25 p50 p75 max) using `desc', replace
foreach v of local vars {
    quietly summarize `v', detail
    post `D' ("`v'") (r(N)) (r(mean)) (r(sd)) (r(min)) (r(p25)) (r(p50)) (r(p75)) (r(max))
}
postclose `D'
use `desc', clear
format mean-max %12.3f
list, clean noobs
export delimited using "$tab/descriptive_statistics_stata.csv", replace
