/*==========================================================================
  Inequality and growth: a non-linear relationship?
  Master do-file: runs the whole project from the raw data to the results.

  How to run
    1. Put the raw files in data/raw/ (see data/README.md for the sources).
    2. Open Stata, set the working directory to the repository root, e.g.
           cd "~/Desktop/inequality-and-growth"
    3. do stata/00_master.do

  Tested with Stata 16 or later. No user-written packages are needed.
==========================================================================*/

clear all
set more off
set varabbrev off
version 16

* If Stata was started inside the stata/ folder (e.g. by double-clicking the
* do-file), move up to the repository root.
local here = subinstr("`c(pwd)'", char(92), "/", .)
if substr("`here'", -6, .) == "/stata" {
    quietly cd ..
}
capture confirm file "stata/gr_programs.do"
if _rc {
    di as error "Set the working directory to the repository root first, e.g."
    di as error `"    cd "~/Desktop/inequality-and-growth""'
    exit 601
}

global root  "`c(pwd)'"
global raw   "$root/data/raw"
global clean "$root/data/clean"
global out   "$root/output"
global tab   "$out/tables"
global fig   "$out/figures"
global work  "$out/stata_work"

foreach d in "$clean" "$out" "$tab" "$fig" "$work" {
    capture mkdir "`d'"
}

capture log close
log using "$out/stata_log.txt", replace text

* Settings used by every G&R run (Grigoli & Robles 2017)
global Tmin       20      // minimum years per country after the longest-spell rule
global adf_alpha  0.01    // stationarity screen: drop countries whose Gini is I(0)
global gts_alpha  0.05    // general-to-specific choice of the polynomial order
global min_cs_obs 30      // minimum countries in a year-by-year regression
global controls   "initial_gdp trade_openness terms_of_trade total_investment population_growth"

do "$root/stata/gr_programs.do"        // defines the G&R programs
do "$root/stata/01_build_dataset.do"   // raw files -> data/clean/panel_full.dta, panel_main.dta
do "$root/stata/02_descriptives.do"    // descriptive statistics
do "$root/stata/03_gr_main.do"         // main G&R estimates and figures
do "$root/stata/04_robustness.do"      // robustness checks and leave-one-out
do "$root/stata/05_fe_benchmark.do"    // pooled fixed-effects benchmark (G&R eq. 1)
do "$root/stata/06_bd_extension.do"    // Banerjee-Duflo style 5-year panel

log close
