"""Run the full analysis in Python: data build, G&R main results, robustness checks,
fixed-effects benchmark and Banerjee-Duflo extension. Writes tables to output/tables
and figures to output/figures. Mirrors stata/00_master.do.
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

import build_dataset
import gr_method as gr

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TAB, FIG = ROOT / "output" / "tables", ROOT / "output" / "figures"
TAB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
INK, MUTED, BLUE, ORANGE, GRID = "#1f2937", "#6b7280", "#2563eb", "#d97706", "#e5e7eb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False})


def summary_row(label, res, n_obs, n_countries):
    tps = res["rel"]["turning_points"]
    tmin = next((x for x, t in tps if t == "local minimum"), np.nan)
    tmax = next((x for x, t in tps if t == "local maximum"), np.nan)
    der = res["rel"]["der_fn"]
    return {"specification": label, "obs_in": n_obs, "countries_in": n_countries,
            "countries_gr": res["base"].country.nunique() if "base" in res else np.nan,
            "years": len(res["yearly"]), "mg_poly_order": res["order"],
            "turning_point_min": round(tmin, 1), "turning_point_max": round(tmax, 1),
            "effect_gini30": round(float(der(30)), 2), "effect_gini40": round(float(der(40)), 2),
            "effect_gini50": round(float(der(50)), 2), "effect_gini60": round(float(der(60)), 2)}


def loo_candidates(base):
    """High-leverage countries: extreme beta_i, extreme average Gini, or large Cook's distance."""
    c = base.groupby("country").agg(beta_i=("beta_i", "first"), avg_gini=("gini_disp", "mean")).reset_index()
    flag_beta = (c.beta_i - c.beta_i.mean()).abs() > 2 * c.beta_i.std()
    p5, p95 = build_dataset.stata_pctile(c.avg_gini, 5), build_dataset.stata_pctile(c.avg_gini, 95)
    flag_gini = (c.avg_gini < p5) | (c.avg_gini > p95)
    X = sm.add_constant(np.column_stack([c.avg_gini, c.avg_gini ** 2, c.avg_gini ** 3]))
    cook = sm.OLS(c.beta_i, X).fit().get_influence().cooks_distance[0]
    c["cook_d"] = cook
    flag_cook = c.cook_d > 4 / len(c)
    return c[flag_beta | flag_gini | flag_cook].sort_values("country")


def fe_benchmark(r):
    """G&R equation (1): pooled fixed-effects regression, for comparison only."""
    d = r.dropna(subset=["ln_gdp_pc", "gini_disp"] + gr.CONTROLS).copy()
    d["g2"], d["g3"] = d.gini_disp ** 2, d.gini_disp ** 3
    out = []
    for name, poly in [("linear", "gini_disp"), ("quadratic", "gini_disp + g2"), ("cubic", "gini_disp + g2 + g3")]:
        m = smf.ols(f"ln_gdp_pc ~ {poly} + {' + '.join(gr.CONTROLS[1:])} + year + C(country)", d).fit(
            cov_type="cluster", cov_kwds={"groups": d.country.astype("category").cat.codes})
        G = d.country.nunique()
        for v in ["gini_disp", "g2", "g3"]:
            if v in m.params:
                out.append({"model": name, "term": v, "coef": m.params[v], "se": m.bse[v],
                            "p": 2 * stats.t.sf(abs(m.params[v] / m.bse[v]), G - 1), "N": int(m.nobs), "countries": G})
    return pd.DataFrame(out)


def banerjee_duflo(d):
    """B&D-style 5-year panel: growth on lagged Gini (and its square) with country fixed effects."""
    d = d.copy()
    d = d[d.year >= 1991]
    d["period"] = ((d.year - 1991) // 5) * 5 + 1995       # 1991-95, 1996-2000, ..., 2021-25
    g = d.sort_values("year").groupby(["country", "period"])
    p = g.agg(gini=("gini_disp", "mean"), ln_beg=("ln_gdp_pc", "first"), ln_end=("ln_gdp_pc", "last"),
              n=("year", "size"), y0=("year", "first"), y1=("year", "last"),
              initial_gdp=("initial_gdp", "first"), trade_openness=("trade_openness", "mean"),
              terms_of_trade=("terms_of_trade", "mean"), total_investment=("total_investment", "mean"),
              population_growth=("population_growth", "mean")).reset_index()
    p = p[p.n >= 3]
    p["growth"] = 100 * (p.ln_end - p.ln_beg) / (p.y1 - p.y0)
    p = p.sort_values(["country", "period"])
    p["gini_lag"] = p.groupby("country").gini.shift()
    p.loc[p.groupby("country").period.diff() != 5, "gini_lag"] = np.nan
    p["gini_lag_sq"] = p.gini_lag ** 2
    p = p.dropna(subset=["growth", "gini_lag", "trade_openness", "terms_of_trade", "total_investment",
                         "population_growth"])
    ctr = "trade_openness + terms_of_trade + total_investment + population_growth + C(period)"
    out = []
    for name, f in [("linear", "gini_lag"), ("quadratic", "gini_lag + gini_lag_sq")]:
        m = smf.ols(f"growth ~ {f} + {ctr} + C(country)", p).fit(
            cov_type="cluster", cov_kwds={"groups": p.country.astype("category").cat.codes})
        G = p.country.nunique()
        for v in ["gini_lag", "gini_lag_sq"]:
            if v in m.params:
                out.append({"model": name, "term": v, "coef": m.params[v], "se": m.bse[v],
                            "p": 2 * stats.t.sf(abs(m.params[v] / m.bse[v]), G - 1), "N": int(m.nobs), "countries": G})
    return pd.DataFrame(out), p


def figures(main, rows, loo_tab):
    rel = main["rel"]
    # Fig 1: average relationship
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.plot(rel["grid"], rel["fit"], color=BLUE, lw=2)
    for x, t in rel["turning_points"]:
        y = np.interp(x, rel["grid"], rel["fit"])
        ax.plot(x, y, "o", color=ORANGE, ms=8, mec="white", mew=2)
        ax.annotate(f"{'min' if 'min' in t else 'max'} at Gini {x:.1f}", (x, y), xytext=(6, 8 if 'max' in t else -14),
                    textcoords="offset points", color=INK, fontsize=9)
    ax.set_xlabel("Net Gini (disposable income)")
    ax.set_ylabel("ln GDP per capita (centred)")
    ax.grid(axis="y", color=GRID)
    fig.tight_layout(); fig.savefig(FIG / "fig1_average_relationship.png", dpi=200); plt.close(fig)

    # Fig 2: marginal effect
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.axhline(0, color=MUTED, lw=1)
    ax.plot(rel["grid"], rel["der"], color=BLUE, lw=2)
    ax.fill_between(rel["grid"], rel["der"], 0, where=rel["der"] < 0, color=ORANGE, alpha=.15, lw=0)
    ax.fill_between(rel["grid"], rel["der"], 0, where=rel["der"] >= 0, color=BLUE, alpha=.12, lw=0)
    ax.set_xlabel("Net Gini (disposable income)")
    ax.set_ylabel("Effect of +1 Gini point on ln GDP pc")
    ax.grid(axis="y", color=GRID)
    fig.tight_layout(); fig.savefig(FIG / "fig2_marginal_effect.png", dpi=200); plt.close(fig)

    # Fig 3: robustness of turning points
    r = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    yy = np.arange(len(r))[::-1]
    ax.scatter(r.turning_point_min, yy, color=ORANGE, s=40, label="local minimum", zorder=3)
    ax.scatter(r.turning_point_max, yy, color=BLUE, s=40, label="local maximum", zorder=3)
    ax.set_yticks(yy, r.specification)
    for y, (_, row) in zip(yy, r.iterrows()):
        if np.isnan(row.turning_point_min) and np.isnan(row.turning_point_max):
            ax.text(31, y, "no turning point", va="center", color=MUTED, fontsize=8, style="italic")
    ax.set_xlabel("Turning point (net Gini)")
    ax.set_xlim(20, 60)
    ax.grid(axis="x", color=GRID)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "fig3_robustness_turning_points.png", dpi=200); plt.close(fig)

    # Fig 4: leave-one-out
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    l = loo_tab.sort_values("turning_point_max")
    ax.scatter(l.turning_point_min, l.dropped_country, color=ORANGE, s=30, label="local minimum", zorder=3)
    ax.scatter(l.turning_point_max, l.dropped_country, color=BLUE, s=30, label="local maximum", zorder=3)
    tps = dict((t, x) for x, t in rel["turning_points"])
    for t, col in [("local minimum", ORANGE), ("local maximum", BLUE)]:
        if t in tps:
            ax.axvline(tps[t], color=col, lw=1, ls="--")
    ax.set_xlabel("Turning point (net Gini), dropping one country at a time")
    ax.tick_params(axis="y", labelsize=7)
    ax.grid(axis="x", color=GRID)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "fig4_leave_one_out.png", dpi=200); plt.close(fig)


def main():
    full = build_dataset.build()
    full.to_csv(ROOT / "data" / "panel_full.csv", index=False)
    d = full[full.outlier_iqr == 0].copy()
    print(f"Panel: {len(full)} obs, {full.country.nunique()} countries; main sample {len(d)} obs, "
          f"{d.country.nunique()} countries")

    rows_d = []
    for v in ["gini_disp", "gini_mkt", "gdp_pc", "ln_gdp_pc", "initial_gdp", "trade_openness", "terms_of_trade",
              "total_investment", "population_growth"]:
        x = d[v].dropna()
        rows_d.append({"variable": v, "N": len(x), "mean": x.mean(), "sd": x.std(), "min": x.min(),
                       "p25": build_dataset.stata_pctile(x, 25), "p50": build_dataset.stata_pctile(x, 50),
                       "p75": build_dataset.stata_pctile(x, 75), "max": x.max()})
    pd.DataFrame(rows_d).round(3).to_csv(TAB / "descriptive_statistics.csv", index=False)

    main_res = gr.run(d)
    main_res["mg"].round(4).to_csv(TAB / "gr_mean_group.csv")
    main_res["yearly"].round(4).to_csv(TAB / "gr_yearly_coefficients.csv", index=False)
    main_res["betas"].round(4).to_csv(TAB / "gr_step1_betas.csv", index=False)
    pd.DataFrame(main_res["rel"]["turning_points"], columns=["gini", "type"]).round(2).to_csv(
        TAB / "gr_turning_points.csv", index=False)

    rows = [summary_row("Main", main_res, len(d), d.country.nunique())]
    specs = [("Years up to 2010", dict(end_year=2010), d),
             ("No outlier screen", {}, full),
             ("Forced linear", dict(force_order=1, gts=False), d),
             ("Forced quadratic", dict(force_order=2, gts=False), d),
             ("Forced cubic", dict(force_order=3, gts=False), d),
             ("+ education quality", dict(controls=gr.CONTROLS + ["edu_quality"]), d),
             ("+ capital-account openness", dict(controls=gr.CONTROLS + ["kaopen"]), d)]
    for label, kw, data in specs:
        res = gr.run(data, **kw)
        rows.append(summary_row(label, res, len(data), data.country.nunique()))
        print(f"  {label}: done")
    rob = pd.DataFrame(rows)
    rob.to_csv(TAB / "gr_robustness.csv", index=False)

    cands = loo_candidates(main_res["base"])
    loo = []
    for c in cands.country:
        res = gr.run_from_base(main_res["base"][main_res["base"].country != c])
        tps = res["rel"]["turning_points"]
        loo.append({"dropped_country": c, "mg_poly_order": res["order"],
                    "turning_point_min": next((round(x, 1) for x, t in tps if t == "local minimum"), np.nan),
                    "turning_point_max": next((round(x, 1) for x, t in tps if t == "local maximum"), np.nan)})
    loo = pd.DataFrame(loo)
    loo.to_csv(TAB / "gr_leave_one_out.csv", index=False)
    cands.round(4).to_csv(TAB / "gr_loo_candidates.csv", index=False)

    fe = fe_benchmark(main_res["restricted"])
    fe.round(5).to_csv(TAB / "fe_benchmark.csv", index=False)
    bd, _ = banerjee_duflo(d)
    bd.round(5).to_csv(TAB / "bd_extension.csv", index=False)

    figures(main_res, rows, loo)
    print(rob.to_string(index=False))
    print(loo.to_string(index=False))
    print(fe.round(4).to_string(index=False))
    print(bd.round(4).to_string(index=False))
    print("Dropped as stationary:", main_res["dropped_stationary"])


if __name__ == "__main__":
    main()
