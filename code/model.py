"""Correlates of (a) GBD vs GLOBOCAN discrepancy and (b) GBD 2021->2023 revision magnitude."""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

D = "data/results/"
X = pd.read_csv(D + "gbd_vs_globocan2024.csv")
rev = pd.read_csv(D + "revision_long.csv.gz")

X["vr"] = X.method_mortality.astype(str).str[0].isin(["1", "2"]).astype(int)
X["hdi"] = pd.to_numeric(X.hdi_value, errors="coerce")
X["lpop"] = np.log10(X.glo_pop)
X["abs_ln_anch"] = np.log(X.ratio_anch).abs()
X["abs_ln_raw"] = np.log(X.ratio_f21raw).abs()
X["ln_anch"] = np.log(X.ratio_anch)
X["sr"] = X.super_region.replace({"Central Europe, Eastern Europe, and Central Asia": "CEECA",
                                   "Latin America and Caribbean": "LAC", "North Africa and Middle East": "NAME",
                                   "Southeast Asia, East Asia, and Oceania": "SEAO", "Sub-Saharan Africa": "SSA",
                                   "High-income": "HI", "South Asia": "SA"})

# revision magnitude per country: |ln(GBD23/GBD21)| for cancer deaths averaged over 2010-2021
r = rev[(rev.metric == "Deaths") & rev.year.between(2010, 2021)]
rm = r.groupby(["location_name", "cause"]).lnr.apply(lambda x: x.abs().mean()).unstack()
rm.columns = ["rev_cvd", "rev_neo"]
X = X.merge(rm, left_on="location_name", right_index=True, how="left")

fmt = lambda m, k: f"{k}: " + ", ".join(
    f"{p}={100*(np.exp(m.params[p])-1):+.1f}% [{100*(np.exp(m.conf_int().loc[p,0])-1):+.1f},{100*(np.exp(m.conf_int().loc[p,1])-1):+.1f}] p={m.pvalues[p]:.3f}"
    for p in m.params.index if p != "Intercept")

print("n =", X.dropna(subset=["hdi"]).shape[0])
print("\nOutcome |ln(GBD/GLOBOCAN)|, coefficients shown as multiplicative change in (1+|gap|) approx")
for y in ["abs_ln_anch", "abs_ln_raw"]:
    m1 = smf.ols(f"{y} ~ vr + hdi + lpop", data=X).fit(cov_type="HC3")
    print(f"\n[{y}] VR + HDI + log pop:  R2={m1.rsquared:.2f}")
    print(m1.summary2().tables[1][["Coef.", "[0.025", "0.975]", "P>|z|"]].round(3).to_string())
    m2 = smf.ols(f"{y} ~ vr + hdi + lpop + C(sr, Treatment('HI'))", data=X).fit(cov_type="HC3")
    print(f"[{y}] + super-region: R2={m2.rsquared:.2f}")
    print(m2.summary2().tables[1][["Coef.", "[0.025", "0.975]", "P>|z|"]].round(3).to_string())

print("\nDoes the newer GBD round diverge more from GLOBOCAN? paired |ln| anchored(2023) vs raw GBD 2021:")
d = X.abs_ln_anch - X.abs_ln_raw
from scipy.stats import wilcoxon
for grp, sub in [("all", X), ("VR", X[X.vr == 1]), ("non-VR", X[X.vr == 0])]:
    dd = sub.abs_ln_anch - sub.abs_ln_raw
    print(f" {grp}: n={len(sub)} median diff={dd.median():+.3f}, worse in {100*(dd>0).mean():.0f}% of countries, Wilcoxon p={wilcoxon(dd).pvalue:.2g}")

print("\nRevision magnitude (cancer deaths, mean |ln| 2010-2021) vs data source/HDI:")
m3 = smf.ols("rev_neo ~ vr + hdi + lpop", data=X).fit(cov_type="HC3")
print(m3.summary2().tables[1][["Coef.", "[0.025", "0.975]", "P>|z|"]].round(3).to_string(), "R2=", round(m3.rsquared, 2))
print("Spearman: revision size vs GBD/GLOBOCAN gap (cancer):",
      round(X.rev_neo.rank().corr(X.abs_ln_anch.rank()), 2))
X.to_csv(D + "model_frame.csv", index=False)
