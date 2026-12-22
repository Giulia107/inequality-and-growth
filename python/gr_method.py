"""Grigoli & Robles (2017) two-step mean-group method.

Python replication of stata/03_gr_main.do, used to check the Stata results
and to draw the figures in the report.
"""
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import norm
from statsmodels.tsa.stattools import adfuller

warnings.filterwarnings("ignore")

CONTROLS = ["initial_gdp", "trade_openness", "terms_of_trade", "total_investment", "population_growth"]
TMIN, ADF_ALPHA, GTS_ALPHA, MIN_CS_OBS = 20, 0.01, 0.05, 30


# ----------------------------------------------------------------- sample
def longest_spell(d):
    """Keep each country's longest run of consecutive years (the earliest one if tied)."""
    out = []
    for _, g in d.sort_values("year").groupby("country"):
        sid = np.cumsum(np.r_[True, np.diff(g.year.values) != 1])
        lens = pd.Series(sid).map(pd.Series(sid).value_counts()).values
        out.append(g[sid == sid[lens == lens.max()].min()])
    return pd.concat(out)


def bic_lag(y, maxlag, trend):
    """BIC choice of the ADF lag length (each lag on its own estimation sample, as in the do-file)."""
    best, opt = None, 0
    dy = y.diff()
    for p in range(maxlag + 1):
        if y.notna().sum() - p - 2 < 8:
            continue
        X = pd.DataFrame({"L": y.shift(1)})
        for j in range(1, p + 1):
            X[f"d{j}"] = dy.shift(j)
        if trend:
            X["t"] = np.arange(len(y), dtype=float)
        X = sm.add_constant(X)
        ok = X.notna().all(1) & dy.notna()
        if ok.sum() == 0:
            continue
        r = sm.OLS(dy[ok], X[ok]).fit()
        n, k = r.nobs, r.df_model + 1
        bic = n * np.log(r.ssr / n) + k * np.log(n)
        if best is None or bic < best:
            best, opt = bic, p
    return opt


def stationarity_screen(d, maxlag=4):
    """True for countries whose net Gini is stationary (ADF p < 1% with and without trend)."""
    flags = {}
    for c, g in d.groupby("country"):
        y = g.sort_values("year").gini_disp.reset_index(drop=True).astype(float)
        mlc = max(0, min(maxlag, int(np.floor(12 * (y.notna().sum() / 100) ** 0.25))))
        p_c = adfuller(y.dropna(), maxlag=bic_lag(y, mlc, False), autolag=None, regression="c")[1]
        p_t = adfuller(y.dropna(), maxlag=bic_lag(y, mlc, True), autolag=None, regression="ct")[1]
        flags[c] = (p_c < ADF_ALPHA) and (p_t < ADF_ALPHA)
    return flags


def restrict(d, end_year=None):
    """G&R restrictions: longest spell, at least TMIN years, non-stationary Gini; optional year cap."""
    d = longest_spell(d)
    T = d.groupby("country").gini_disp.transform(lambda s: s.notna().sum())
    d = d[T >= TMIN]
    flags = stationarity_screen(d)
    dropped = sorted(c for c, f in flags.items() if f)
    d = d[~d.country.isin(dropped)]
    if end_year:
        d = d[d.year <= end_year]
    return d.copy(), dropped


# ----------------------------------------------------------------- steps
def step1(d):
    """Country-by-country time-series regression of ln GDP per capita on the net Gini."""
    rows = []
    for c, g in d.groupby("country"):
        g = g.dropna(subset=["ln_gdp_pc", "gini_disp"])
        if len(g) >= TMIN:
            r = sm.OLS(g.ln_gdp_pc.astype(float), sm.add_constant(g.gini_disp.astype(float))).fit()
            rows.append({"country": c, "beta_i": r.params["gini_disp"], "se_beta_i": r.bse["gini_disp"], "T_i": len(g)})
    b = pd.DataFrame(rows)
    return d.merge(b, on="country"), b


def step2(base, controls=CONTROLS, force_order=None):
    """Year-by-year cross-section of beta_i on a Gini polynomial and controls.

    The polynomial order is chosen general-to-specific (cubic -> quadratic -> linear -> none)
    unless force_order is given.
    """
    base = base.copy()
    base["g1"] = base.gini_disp.astype(float)
    base["g2"], base["g3"] = base.g1 ** 2, base.g1 ** 3
    rows = []
    for s, cs in base.groupby("year"):
        cs = cs.dropna(subset=["beta_i", "g1"] + controls)
        if len(cs) < MIN_CS_OBS:
            continue
        rec = {"year": s, "n_cs": len(cs)}
        orders = [force_order] if force_order is not None else range(3, -1, -1)
        # A control with no variation in a year (terms of trade = 100 for every country
        # in its base year 2015) is collinear with the constant: drop it, as Stata does.
        ctl = [v for v in controls if cs[v].nunique() > 1]
        for order in orders:
            X = sm.add_constant(cs[[f"g{k}" for k in range(1, order + 1)] + ctl].astype(float), has_constant="add")
            r = sm.OLS(cs.beta_i.astype(float), X).fit()
            if force_order is not None or order == 0 or r.pvalues[f"g{order}"] <= GTS_ALPHA:
                rec["poly_order"] = order
                rec["c0"], rec["t_c0"] = r.params["const"], r.tvalues["const"]
                for k in range(1, 4):
                    rec[f"c{k}"] = r.params.get(f"g{k}", np.nan)
                    rec[f"t_c{k}"] = r.tvalues.get(f"g{k}", np.nan)
                for v in controls:
                    if v in ctl:
                        rec[f"b_{v}"], rec[f"t_{v}"] = r.params[v], r.tvalues[v]
                    else:
                        rec[f"b_{v}"], rec[f"t_{v}"] = 0.0, np.nan
                break
        rows.append(rec)
    return pd.DataFrame(rows)


def mean_group(yc, controls=CONTROLS, gts=True):
    """Mean-group averages and t-statistics; insignificant top polynomial terms are dropped."""
    yc = yc.copy()
    for k in (1, 2, 3):
        yc[f"c{k}"] = yc[f"c{k}"].fillna(0)
        yc[f"t_c{k}"] = yc[f"t_c{k}"].fillna(0)
    names = ["c0", "c1", "c2", "c3"] + [f"b_{v}" for v in controls]
    tn = ["t_c0", "t_c1", "t_c2", "t_c3"] + [f"t_{v}" for v in controls]
    mg = pd.DataFrame({"coef": [yc[n].mean() for n in names],
                       "t": [np.sqrt(yc[t].notna().sum()) * yc[t].mean() for t in tn]}, index=names)
    order = 3
    if gts:
        z = norm.ppf(1 - GTS_ALPHA / 2)
        for k in (3, 2, 1):
            if abs(mg.loc[f"c{k}", "t"]) < z:
                mg.loc[f"c{k}", ["coef", "t"]] = np.nan
                order = k - 1
            else:
                break
    mg["p"] = 2 * (1 - norm.cdf(mg.t.abs()))
    return mg, order


def relationship(base, mg, order, controls=CONTROLS, npts=500):
    """Average conditional relationship between the net Gini and ln GDP per capita, and its turning points."""
    cavg = base.groupby("country")[["gini_disp"] + controls].mean()
    theta0 = mg.loc["c0", "coef"] + sum(mg.loc[f"b_{v}", "coef"] * cavg[v].mean() for v in controls)
    gmin, gmax = np.floor(cavg.gini_disp.min()), np.ceil(cavg.gini_disp.max())
    x = gmin + (gmax - gmin) * np.arange(npts) / (npts - 1)
    c = [mg.loc[f"c{k}", "coef"] if k <= order else 0 for k in (1, 2, 3)]

    def f(v):
        return theta0 * v + c[0] * v ** 2 + c[1] * v ** 3 + c[2] * v ** 4

    def der(v):
        return theta0 + 2 * c[0] * v + 3 * c[1] * v ** 2 + 4 * c[2] * v ** 3

    y, dy = f(x) - f(x.mean()), der(x)
    tps = []
    for i in range(1, npts):
        if (dy[i - 1] > 0 >= dy[i]) or (dy[i - 1] < 0 <= dy[i]):
            xt = x[i - 1] - dy[i - 1] * (x[i] - x[i - 1]) / (dy[i] - dy[i - 1])
            tps.append((xt, "local maximum" if dy[i - 1] > 0 else "local minimum"))
    return {"theta0": theta0, "grid": x, "fit": y, "der": dy, "turning_points": tps, "der_fn": der,
            "country_avg": cavg}


def run(d, end_year=None, controls=CONTROLS, force_order=None, gts=True):
    """Full G&R estimation on an annual panel. Returns a dict of results."""
    r, dropped = restrict(d, end_year)
    base, betas = step1(r)
    yc = step2(base, controls, force_order)
    mg, order = mean_group(yc, controls, gts)
    if force_order is not None:
        order = force_order
    rel = relationship(base, mg, order, controls)
    return {"restricted": r, "dropped_stationary": dropped, "base": base, "betas": betas,
            "yearly": yc, "mg": mg, "order": order, "rel": rel}


def run_from_base(base, controls=CONTROLS):
    """Steps 2-3 only, on an existing step-1 base (used for leave-one-out)."""
    yc = step2(base, controls)
    mg, order = mean_group(yc, controls)
    return {"yearly": yc, "mg": mg, "order": order, "rel": relationship(base, mg, order, controls)}
