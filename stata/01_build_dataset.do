/*==========================================================================
  01_build_dataset.do
  Builds the annual country panel (1990-2023) from the raw source files.

  Sources (data/raw)
    swiid9_91_summary.csv          SWIID 9.91: net and market Gini
    pwt110.xlsx                    Penn World Table 11.0: real GDP (rgdpo) and population
    wb_trade_terms_of_trade.csv    World Bank WDI: trade (% of GDP), net barter terms of trade
    weo_investment_expenditure.csv IMF WEO: total investment and government expenditure (% of GDP)
    wb_population_growth.csv       World Bank WDI: population growth (annual %)
    lee_lee_2025.dta               Lee & Lee (2025): education quality (robustness only)
    chinn_ito_kaopen_2023.xls      Chinn-Ito index of capital-account openness (robustness only)

  Output
    data/clean/panel_full.dta   all country-years (4,532 obs, 171 countries)
    data/clean/panel_main.dta   after the outlier screen (4,137 obs, 169 countries)
==========================================================================*/

* ---------------------------------------------------------------------------
* Helper: rename the year columns of a wide CSV to y1960, y1961, ...
* (import delimited names numeric headers v5, v6, ... and keeps the year in the label)
* ---------------------------------------------------------------------------
capture program drop rename_years
program define rename_years
    syntax varlist
    foreach v of local varlist {
        local lab : variable label `v'
        if `"`lab'"' == "" local lab "`v'"
        if regexm(`"`lab'"', "([12][0-9][0-9][0-9])") {
            rename `v' y`=regexs(1)'
        }
        else {
            drop `v'
        }
    }
end

* ---------------------------------------------------------------------------
* 1. SWIID: net and market Gini, with ISO3 codes from the crosswalk
* ---------------------------------------------------------------------------
import delimited "$root/data/crosswalk/swiid_iso3c.csv", clear varnames(1) encoding("utf-8") stringcols(_all)
rename swiid_country country
tempfile cw
save `cw'

import delimited "$raw/swiid9_91_summary.csv", clear varnames(1) encoding("utf-8") asdouble
keep country year gini_disp gini_mkt
merge m:1 country using `cw', keep(match) nogenerate
keep if inrange(year, 1990, 2023)
tempfile swiid
save `swiid'

* ---------------------------------------------------------------------------
* 2. Penn World Table: GDP per capita = rgdpo / pop
* ---------------------------------------------------------------------------
import excel "$raw/pwt110.xlsx", sheet("Data") firstrow clear
keep countrycode year rgdpo pop
gen double gdp_pc = rgdpo / pop
drop if missing(gdp_pc)
rename countrycode iso3c
keep iso3c year gdp_pc
tempfile pwt
save `pwt'

* Initial income: ln GDP per capita in the first PWT year from 1990 onwards
keep if year >= 1990
sort iso3c year
by iso3c: keep if _n == 1
gen double initial_gdp = ln(gdp_pc)
keep iso3c initial_gdp
tempfile initial
save `initial'

* ---------------------------------------------------------------------------
* 3. World Bank: trade openness and terms of trade
* ---------------------------------------------------------------------------
import delimited "$raw/wb_trade_terms_of_trade.csv", clear varnames(1) encoding("utf-8") stringcols(_all)
keep if inlist(seriescode, "NE.TRD.GNFS.ZS", "TT.PRI.MRCH.XD.WD")
gen series = cond(seriescode == "NE.TRD.GNFS.ZS", "trade_openness", "terms_of_trade")
keep countrycode series v*
rename_years v*
destring y*, replace force
reshape long y, i(countrycode series) j(year)
drop if missing(y)
reshape wide y, i(countrycode year) j(series) string
rename ytrade_openness trade_openness
rename yterms_of_trade terms_of_trade
rename countrycode iso3c
tempfile trade
save `trade'

* ---------------------------------------------------------------------------
* 4. IMF WEO: total investment and general government expenditure
* ---------------------------------------------------------------------------
import delimited "$raw/weo_investment_expenditure.csv", clear varnames(1) encoding("utf-8") stringcols(_all)
keep if inlist(weosubjectcode, "NID_NGDP", "GGX_NGDP")
gen series = cond(weosubjectcode == "NID_NGDP", "total_investment", "government_expenditure")
keep iso series v*
rename_years v*
destring y*, replace ignore(",") force
reshape long y, i(iso series) j(year)
drop if missing(y)
reshape wide y, i(iso year) j(series) string
rename ytotal_investment total_investment
rename ygovernment_expenditure government_expenditure
rename iso iso3c
tempfile weo
save `weo'

* ---------------------------------------------------------------------------
* 5. World Bank: population growth
* ---------------------------------------------------------------------------
import delimited "$raw/wb_population_growth.csv", clear varnames(1) encoding("utf-8") stringcols(_all)
keep countrycode v*
rename_years v*
destring y*, replace force
reshape long y, i(countrycode) j(year)
drop if missing(y)
rename y population_growth
rename countrycode iso3c
tempfile popg
save `popg'

* ---------------------------------------------------------------------------
* 6. Robustness controls: education quality and capital-account openness
* ---------------------------------------------------------------------------
use "$raw/lee_lee_2025.dta", clear
keep CountryCode Year Tscore1519_ML
rename (CountryCode Year Tscore1519_ML) (iso3c year edu_quality)
drop if missing(edu_quality)
tempfile edu
save `edu'

import excel "$raw/chinn_ito_kaopen_2023.xls", firstrow clear
keep ccode year kaopen
rename ccode iso3c
drop if missing(kaopen)
tempfile ka
save `ka'

* ---------------------------------------------------------------------------
* 7. Merge
*    A country-year is kept when SWIID and PWT have the Gini and GDP and the
*    trade, WEO and population files each have a record for it.
* ---------------------------------------------------------------------------
use `swiid', clear
merge 1:1 iso3c year using `pwt', keep(match) nogenerate
drop if missing(gini_disp, gdp_pc)
merge 1:1 iso3c year using `trade', keep(match) nogenerate
merge 1:1 iso3c year using `weo',   keep(match) nogenerate
merge 1:1 iso3c year using `popg',  keep(match) nogenerate
merge 1:1 iso3c year using `edu',   keep(master match) nogenerate
merge 1:1 iso3c year using `ka',    keep(master match) nogenerate
merge m:1 iso3c using `initial',    keep(master match) nogenerate

gen double ln_gdp_pc = ln(gdp_pc)

label var gini_disp              "Net (disposable-income) Gini, SWIID"
label var gini_mkt               "Market-income Gini, SWIID"
label var gdp_pc                 "Real GDP per capita (PWT rgdpo/pop)"
label var ln_gdp_pc              "ln real GDP per capita"
label var initial_gdp            "ln GDP per capita in the first year from 1990"
label var trade_openness         "Trade, % of GDP (WDI)"
label var terms_of_trade         "Net barter terms of trade, 2015 = 100 (WDI)"
label var total_investment       "Total investment, % of GDP (WEO)"
label var government_expenditure "General government expenditure, % of GDP (WEO)"
label var population_growth      "Population growth, annual % (WDI)"
label var edu_quality            "Education quality, test score age 15-19 (Lee & Lee 2025)"
label var kaopen                 "Capital-account openness (Chinn-Ito)"

* ---------------------------------------------------------------------------
* 8. Outlier screen: boxplot (1.5 x IQR) rule on GDP per capita, investment and
*    population growth. Missing values are never flagged as outliers.
* ---------------------------------------------------------------------------
gen byte outlier_iqr = 0
foreach v in gdp_pc total_investment population_growth {
    quietly summarize `v', detail
    local lo = r(p25) - 1.5 * (r(p75) - r(p25))
    local hi = r(p75) + 1.5 * (r(p75) - r(p25))
    replace outlier_iqr = 1 if !missing(`v') & (`v' < `lo' | `v' > `hi')
}
label var outlier_iqr "1 = outside the 1.5 x IQR range for GDP pc, investment or population growth"

encode country, gen(country_id)
order country iso3c country_id year
sort country year
xtset country_id year
compress
save "$clean/panel_full.dta", replace

quietly count
local N = r(N)
quietly levelsof country
di as result "Full panel: `N' observations, `r(r)' countries"

drop if outlier_iqr == 1
quietly count
local N = r(N)
quietly levelsof country
di as result "Main sample: `N' observations, `r(r)' countries"
save "$clean/panel_main.dta", replace
