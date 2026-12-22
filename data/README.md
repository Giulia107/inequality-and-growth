# Data

The raw files are not included in this repository. All of them are free to download. Save them in `data/raw/` with the file names below.

| File name in `data/raw/` | Source and how to get it |
|---|---|
| `swiid9_91_summary.csv` | **SWIID 9.91** (Frederick Solt), <https://fsolt.org/swiid/>. Download version 9.91 and take `swiid9_91_summary.csv` from the zip. |
| `pwt110.xlsx` | **Penn World Table 11.0**, <https://www.rug.nl/ggdc/productivity/pwt/>. Excel file, sheet `Data`. |
| `wb_trade_terms_of_trade.csv` | **World Bank WDI**, <https://databank.worldbank.org/source/world-development-indicators>. Series `NE.TRD.GNFS.ZS` (trade, % of GDP) and `TT.PRI.MRCH.XD.WD` (net barter terms of trade), all countries, 1960–2025, CSV with years in columns. |
| `wb_population_growth.csv` | **World Bank WDI**, indicator `SP.POP.GROW`, <https://data.worldbank.org/indicator/SP.POP.GROW>. CSV download; delete the metadata lines above the header row. |
| `weo_investment_expenditure.csv` | **IMF World Economic Outlook** database (2025 edition), <https://www.imf.org/en/Publications/WEO>. "By countries", subjects `NID_NGDP` (total investment) and `GGX_NGDP` (general government total expenditure), all countries, 1980–2030, saved as CSV. |
| `lee_lee_2025.dta` | **Lee & Lee (2025)**, educational quality dataset, <https://zenodo.org/records/16778072>. Saved in Stata format (variables `CountryCode`, `Year`, `Tscore1519_ML`). |
| `chinn_ito_kaopen_2023.xls` | **Chinn–Ito index** (2023 update), <https://web.pdx.edu/~ito/Chinn-Ito_website.htm>. |

`crosswalk/swiid_iso3c.csv` maps SWIID country names to ISO3 codes so the sources can be merged on codes rather than names.

The build scripts (`stata/01_build_dataset.do`, `python/build_dataset.py`) create `data/clean/panel_full.dta` (Stata) and `data/panel_full.csv` (Python). These files are not committed either.
