# Inequality and growth: is the relationship non-linear?

Does income inequality help or hurt economic development, and does the answer depend on how unequal a country already is?
This project estimates the relationship between the **net Gini** and **GDP per capita** for **99 countries (1990–2023)** with the two-step mean-group method of **Grigoli & Robles (2017)**. It is written in **Stata**, with a full Python replication.

📄 **[Read the report (PDF)](report/Inequality_and_Growth.pdf)**

![Average relationship between inequality and income](output/figures/fig1_average_relationship.png)

## Key findings

- **The relationship is cubic, not linear.** In 22 of 34 yearly cross-sections the cubic term is significant, and all three polynomial terms are highly significant in the mean-group average (|t| > 11).
- **Two turning points.** Higher inequality goes with lower income below a net Gini of **38.5**, with higher income between 38.5 and **54.1**, and with sharply lower income above 54.1.
- **Robust to the composition of the sample.** Dropping any one of 14 high-leverage countries keeps the turning points between 37.8 and 40.4 and between 52.2 and 54.5. Skipping the outlier screen or adding capital-account openness also leaves them in the same place.
- **Not robust to a shorter period or to education quality.** With data only up to 2010, or with an education-quality control (fewer years and countries), the polynomial terms lose significance and no turning point remains.
- **Simpler methods find little.** A pooled fixed-effects regression gives only a small negative linear effect, and a Banerjee–Duflo 5-year panel finds no significant relationship.

| Marginal effect | Robustness of the turning points |
|---|---|
| ![Marginal effect](output/figures/fig2_marginal_effect.png) | ![Robustness](output/figures/fig3_robustness_turning_points.png) |

## Data

An annual panel of **4,532 country-years for 171 countries (1990–2023)**, built from six public sources:

| Variable | Source |
|---|---|
| Net and market Gini | SWIID 9.91 (Solt) |
| Real GDP per capita, initial income | Penn World Table 11.0 |
| Trade openness, terms of trade, population growth | World Bank WDI |
| Total investment, government expenditure | IMF World Economic Outlook |
| Education quality (robustness) | Lee & Lee (2025) |
| Capital-account openness (robustness) | Chinn–Ito index |

The main sample drops country-years outside 1.5 × IQR for GDP per capita, investment or population growth: **4,137 observations, 169 countries**. The G&R restrictions (longest spell of consecutive years, at least 20 years, non-stationary Gini) leave **99 countries**.

## Method

1. **Step 1.** For each country, regress ln GDP per capita on the net Gini over time: one slope β<sub>i</sub> per country.
2. **Step 2.** For each year, regress the β<sub>i</sub> on a polynomial in the Gini plus controls (initial income, trade openness, terms of trade, investment, population growth). The polynomial order is chosen general-to-specific (cubic → quadratic → linear → none, 5% level).
3. **Mean group.** Average the 34 yearly coefficients and t-statistics, then rebuild the average relationship and find its turning points.

Robustness checks: years up to 2010, no outlier screen, forced linear/quadratic/cubic polynomial, extra controls, and leave-one-out on high-leverage countries. Benchmarks: pooled fixed effects (G&R eq. 1) and a Banerjee–Duflo (2003) 5-year panel.

## Repository structure

```
├── stata/
│   ├── 00_master.do          # runs everything
│   ├── 01_build_dataset.do   # raw files -> annual panel, outlier screen
│   ├── 02_descriptives.do
│   ├── 03_gr_main.do         # main G&R estimates and figures
│   ├── 04_robustness.do      # robustness checks and leave-one-out
│   ├── 05_fe_benchmark.do    # pooled fixed effects
│   ├── 06_bd_extension.do    # Banerjee-Duflo 5-year panel
│   └── gr_programs.do        # G&R programs used by 03 and 04
├── python/                   # the same pipeline in Python (produces every number and figure in the report)
├── data/crosswalk/           # SWIID country names -> ISO3 codes
├── data/README.md            # where to download the raw data
├── output/tables/            # results (CSV)
├── output/figures/
└── report/
```

## How to run

1. Download the raw files into `data/raw/` (see [data/README.md](data/README.md)).
2. **Stata (16 or later):** open Stata in the repository root and run `do stata/00_master.do`. No extra packages are needed.
3. **Python:** `pip install -r requirements.txt`, then `python python/run_analysis.py`.

The Stata tables are saved with a `_stata` suffix next to the Python ones, so the two can be compared directly.

## About this project

This analysis started as a group project at the University of Edinburgh (2026). I later rebuilt the whole pipeline on my own: one master do-file with relative paths, a single build script from the raw files, a Python replication, and the robustness checks, which had not actually been run in the group version. While rebuilding I also corrected two data problems:

- **Country matching.** Two countries (Republic of the Congo and Hong Kong) had been lost because their SWIID names did not match. A crosswalk to ISO3 codes now matches every country.
- **Outlier screen.** In Stata a missing value counts as larger than any number, so `x > upper` is true when `x` is missing. The group version therefore dropped 209 country-years with missing investment as "outliers". The screen now flags only observed values.

The main results barely change after these corrections: the turning points moved from 38.4 and 54.1 to 38.5 and 54.1.

**Tools:** Stata · Python (pandas, statsmodels, scipy, matplotlib)

## References

- Grigoli, F. & Robles, A. (2017). *Inequality Overhang*. IMF Working Paper 17/76.
- Banerjee, A. & Duflo, E. (2003). Inequality and growth: what can the data say? *Journal of Economic Growth*, 8(3), 267–299.
- Solt, F. (2020). Measuring income inequality across countries and over time: the Standardized World Income Inequality Database. *Social Science Quarterly*, 101(3), 1183–1199.
- Feenstra, R., Inklaar, R. & Timmer, M. (2015). The next generation of the Penn World Table. *American Economic Review*, 105(10), 3150–3182.
- Lee, H. & Lee, J.-W. (2025). An extended dataset of educational quality across countries (1970–2023). *Data*, 10(8), 130.
- Chinn, M. & Ito, H. (2006). What matters for financial development? *Journal of Development Economics*, 81(1), 163–192.
