"""Build the annual country panel from the raw source files (Python replication of stata/01_build_dataset.do)."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
FIRST_YEAR, LAST_YEAR = 1990, 2023


def wb_long(path, idv, name):
    d = pd.read_csv(path)
    yrs = [c for c in d.columns if c[:4].isdigit()]
    out = d.melt(id_vars=idv, value_vars=yrs, var_name="year", value_name=name)
    out["year"] = out.year.str[:4].astype(int)
    out[name] = pd.to_numeric(out[name].replace("..", np.nan), errors="coerce")
    return out.dropna(subset=[name])


def load_sources():
    swiid = pd.read_csv(RAW / "swiid9_91_summary.csv")[["country", "year", "gini_disp", "gini_mkt"]]
    cw = pd.read_csv(ROOT / "data" / "crosswalk" / "swiid_iso3c.csv")
    swiid = swiid.merge(cw, left_on="country", right_on="swiid_country").drop(columns="swiid_country")

    pwt = pd.read_excel(RAW / "pwt110.xlsx", sheet_name="Data")
    pwt = pwt.assign(gdp_pc=pwt.rgdpo / pwt["pop"])[["countrycode", "year", "gdp_pc"]]
    pwt = pwt.rename(columns={"countrycode": "iso3c"}).dropna()

    trade = wb_long(RAW / "wb_trade_terms_of_trade.csv", ["Country Code", "Series Code"], "v")
    trade = trade.pivot_table(index=["Country Code", "year"], columns="Series Code", values="v").reset_index()
    trade = trade.rename(columns={"Country Code": "iso3c", "NE.TRD.GNFS.ZS": "trade_openness",
                                  "TT.PRI.MRCH.XD.WD": "terms_of_trade"})

    weo = pd.read_csv(RAW / "weo_investment_expenditure.csv")
    weo = weo[weo["WEO Subject Code"].isin(["NID_NGDP", "GGX_NGDP"])]
    weo = weo.melt(id_vars=["ISO", "WEO Subject Code"], value_vars=[c for c in weo.columns if c.isdigit()],
                   var_name="year", value_name="v")
    weo["v"] = pd.to_numeric(weo.v.astype(str).str.replace(",", "").str.strip(), errors="coerce")
    weo["year"] = weo.year.astype(int)
    weo = weo.dropna(subset=["v"]).pivot_table(index=["ISO", "year"], columns="WEO Subject Code", values="v").reset_index()
    weo = weo.rename(columns={"ISO": "iso3c", "NID_NGDP": "total_investment", "GGX_NGDP": "government_expenditure"})

    pop = wb_long(RAW / "wb_population_growth.csv", ["Country Code"], "population_growth")
    pop = pop.rename(columns={"Country Code": "iso3c"})[["iso3c", "year", "population_growth"]]
    return swiid, pwt, trade, weo, pop


def load_extra_controls():
    """Robustness controls: education quality (Lee & Lee 2025) and capital-account openness (Chinn-Ito)."""
    ll = pd.read_stata(RAW / "lee_lee_2025.dta")[["CountryCode", "Year", "Tscore1519_ML"]]
    ll = ll.rename(columns={"CountryCode": "iso3c", "Year": "year", "Tscore1519_ML": "edu_quality"})
    ka = pd.read_excel(RAW / "chinn_ito_kaopen_2023.xls")[["ccode", "year", "kaopen"]]
    ka = ka.rename(columns={"ccode": "iso3c"})
    return ll.dropna(), ka.dropna()


def build():
    swiid, pwt, trade, weo, pop = load_sources()
    d = swiid[swiid.year.between(FIRST_YEAR, LAST_YEAR)].merge(pwt, on=["iso3c", "year"])
    d = d.dropna(subset=["gini_disp", "gdp_pc"])
    # a country-year is kept when each source has a record for it (values may still be missing)
    d = d.merge(trade, on=["iso3c", "year"]).merge(weo, on=["iso3c", "year"]).merge(pop, on=["iso3c", "year"])
    ll, ka = load_extra_controls()
    d = d.merge(ll, on=["iso3c", "year"], how="left").merge(ka, on=["iso3c", "year"], how="left")
    d["ln_gdp_pc"] = np.log(d.gdp_pc)
    first = pwt[pwt.year >= FIRST_YEAR].sort_values("year").groupby("iso3c").gdp_pc.first()
    d["initial_gdp"] = np.log(d.iso3c.map(first))
    d = d.sort_values(["country", "year"]).reset_index(drop=True)

    # IQR (boxplot) rule; missing values are never treated as outliers
    flag = pd.Series(False, index=d.index)
    for v in ["gdp_pc", "total_investment", "population_growth"]:
        q1, q3 = stata_pctile(d[v], 25), stata_pctile(d[v], 75)
        iqr = q3 - q1
        flag |= d[v].notna() & ((d[v] < q1 - 1.5 * iqr) | (d[v] > q3 + 1.5 * iqr))
    d["outlier_iqr"] = flag.astype(int)
    return d


def stata_pctile(x, p):
    """Percentile as computed by Stata's summarize, detail."""
    x = np.sort(x.dropna().values)
    n = len(x)
    nq = n * p / 100
    i = int(np.floor(nq))
    if nq == i:
        return (x[i - 1] + x[i]) / 2
    return x[i]


if __name__ == "__main__":
    d = build()
    print(len(d), d.country.nunique(), "| after outlier screen:", (d.outlier_iqr == 0).sum(),
          d[d.outlier_iqr == 0].country.nunique())
