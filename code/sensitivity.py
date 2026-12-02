"""Sensitivity analyses + Table 1/2 data for the manuscript."""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

R = "data/results/"
D = "data/"
X = pd.read_csv(R + "model_frame.csv")
rev = pd.read_csv(R + "revision_long.csv.gz")
gd = pd.read_csv(D + "globocan2024_mortality_incidence.csv")
out = []


def summ(p, label):
    p = pd.Series(p).dropna()
    return dict(setting=label, n=len(p), median_pct=round(p.median(), 1), median_abs=round(p.abs().median(), 1),
                gt25=round(100 * (p.abs() > 25).mean(), 1))


# main
out.append(summ(X.pct_anch, "Main: GBD anchored 2024 vs GLOBOCAN all cancers (C00-97), deaths"))
# 1 GLOBOCAN excl NMSC
out.append(summ(100 * (X.neo_anch / X.glo_exNMSC - 1), "GLOBOCAN excluding NMSC"))
# 2 crude rate with GLOBOCAN population as denominator == same ratio unless pop differs; use GBD rate? GBD population unknown -> same as deaths.
# instead: VR = method 1 only
X["vr1"] = X.method_mortality.astype(str).str[0].eq("1").astype(int)
for lab, col in [("VR = methods 1-2", "vr"), ("VR = method 1 only", "vr1")]:
    m = smf.ols(f"abs_ln_anch ~ {col} + sdi10 + lpop", data=X).fit(cov_type="HC3")
    ci = m.conf_int().loc[col]
    print(f"{lab}: coef {m.params[col]:.3f} ({ci[0]:.3f} to {ci[1]:.3f}), P={m.pvalues[col]:.3g}")
# 3 exclude pop < 1 million
big = X[X.glo_pop >= 1e6]
out.append(summ(big.pct_anch, "Countries with population >= 1 million"))
m = smf.ols("abs_ln_anch ~ vr + sdi10 + lpop", data=big).fit(cov_type="HC3")
print(f"pop>=1M (n={len(big)}): VR coef {m.params['vr']:.3f} ({m.conf_int().loc['vr',0]:.3f} to {m.conf_int().loc['vr',1]:.3f}) P={m.pvalues['vr']:.3g}")
# 4 revision index window: 2019 only
r19 = rev[(rev.metric == "Deaths") & (rev.year == 2019) & (rev.cause == "neo")].set_index("location_name").lnr.abs()
X["rev19"] = X.location_name.map(r19)
m = smf.ols("rev19 ~ vr + sdi10 + lpop", data=X).fit(cov_type="HC3")
print(f"Cancer revision 2019 only: VR coef {m.params['vr']:.3f} ({m.conf_int().loc['vr',0]:.3f} to {m.conf_int().loc['vr',1]:.3f}) P={m.pvalues['vr']:.3g}")
# 5 flips with raw GBD 2021 CVD and raw GBD 2021 cancer
f1 = ((X.neo_f21raw >= X.cvd_f21raw) != (X.glo_all >= X.cvd_f21raw)).sum()
print("Flips with GBD 2021 raw forecast (cancer & CVD):", f1, "| GBD n:", int((X.neo_f21raw >= X.cvd_f21raw).sum()), "GLOBOCAN n:", int((X.glo_all >= X.cvd_f21raw).sum()))
f2 = ((X.neo_anch >= X.cvd_anch) != (X.glo_exNMSC >= X.cvd_anch)).sum()
print("Flips using GLOBOCAN excl NMSC:", f2)
# raw GBD 2021 as GBD source
out.append(summ(X.pct_f21raw, "GBD 2021 raw forecast for 2024"))
S = pd.DataFrame(out); print(S.to_string(index=False)); S.to_csv(R + "sensitivity_summary.csv", index=False)

# ---------- Table 1: revision summary ----------
est = rev[rev.year <= 2021]
def t(d):
    return pd.Series(dict(country_years=len(d), median_pct=d.pct.median(), q1=d.pct.quantile(.25), q3=d.pct.quantile(.75),
                          median_abs=d.abs_pct.median(), gt25=100 * (d.abs_pct > 25).mean(),
                          outside_ui=100 * d.outside_ui21.mean(), no_overlap=100 * (~d.ui_overlap).mean()))
T1a = est.groupby(["cause", "metric"]).apply(t, include_groups=False)
fc = rev[rev.year == 2023]
T1b = fc.groupby(["cause", "metric"]).apply(t, include_groups=False)
T1 = pd.concat({"Revision 1990-2021": T1a, "Forecast deviation 2023": T1b}).round(1)
print("\nTable 1\n", T1.to_string()); T1.to_csv(R + "table1_revision.csv")

# Table 2: GBD vs GLOBOCAN by subgroup
def t2(d):
    p = d.pct_anch
    return pd.Series(dict(n=len(d), glo_M=d.glo_all.sum() / 1e6, gbd_M=d.neo_anch.sum() / 1e6, median_pct=p.median(), q1=p.quantile(.25), q3=p.quantile(.75),
                          median_abs=p.abs().median(), gt25=100 * (p.abs() > 25).mean(), no_overlap=100 * d.noov_anch.mean()))
X["vr_lab"] = np.where(X.vr == 1, "VR (methods 1-2)", "No VR (methods 3-4)")
X["sdi_t"] = pd.qcut(X.sdi, 3, labels=["Low SDI tertile", "Middle SDI tertile", "High SDI tertile"])
rows = [("All countries", X)] + [(k, g) for k, g in X.groupby("vr_lab")] + [(str(k), g) for k, g in X.groupby("sdi_t", observed=True)] + [(k, g) for k, g in X.groupby("super_region")]
T2 = pd.DataFrame({k: t2(g) for k, g in rows}).T.round(1)
print("\nTable 2\n", T2.to_string()); T2.to_csv(R + "table2_gbd_globocan.csv")
print("SDI tertile cut points:", pd.qcut(X.sdi, 3, retbins=True)[1].round(3))

# regression table for Fig 4
reg = []
for y, lab in [("abs_ln_anch", "GBD (anchored 2024) vs GLOBOCAN"), ("abs_ln_raw", "GBD 2021 forecast vs GLOBOCAN"), ("rev_neo", "Cancer revision, GBD 2023 vs 2021"), ("rev_cvd", "CVD revision, GBD 2023 vs 2021")]:
    m = smf.ols(f"{y} ~ vr + sdi10 + lpop", data=X).fit(cov_type="HC3")
    for v, vl in [("vr", "Vital registration (yes vs no)"), ("sdi10", "SDI (per 0.1)"), ("lpop", "Population (per 10-fold)")]:
        reg.append(dict(outcome=lab, term=vl, coef=m.params[v], lo=m.conf_int().loc[v, 0], hi=m.conf_int().loc[v, 1], p=m.pvalues[v], r2=m.rsquared, n=int(m.nobs)))
RG = pd.DataFrame(reg); RG.to_csv(R + "regression_results.csv", index=False); print(RG.round(3).to_string(index=False))
X.to_csv(R + "model_frame.csv", index=False)
