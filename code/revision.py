"""Analyses 1-2: GBD 2021 vs GBD 2023 revisions (1990-2021) and GBD 2021 forecast vs GBD 2023 estimate (2022-2023)."""
import numpy as np
import pandas as pd

D = "data/"
OUT = D + "results/"

g = pd.read_csv(D + "gbd2023_neo_cvd_1990_2023.csv")
f = pd.read_csv(D + "foresight_gbd2021_neo_cvd_1990_2050.csv")
h = pd.read_csv(D + "gbd_location_hierarchy.tsv", sep="\t")
cmap = {"Neoplasms": "neo", "Cardiovascular diseases": "cvd"}

g = g[~g.location_name.str.contains("SDI")]
g["cause"] = g.cause_name.map(cmap)
g["metric"] = np.select([(g.age_name == "Age-standardized") & (g.metric_name == "Rate"),
                         (g.age_name == "All ages") & (g.metric_name == "Number")], ["ASR", "Deaths"], None)
g = g[g.metric.notna()][["location_id", "location_name", "year", "cause", "metric", "val", "lower", "upper"]]

f["Location"] = f.Location.replace({"Taiwan (Province of China)": "Taiwan", "Turkey": "Türkiye"})
f["cause"] = f.Cause.map(cmap)
f["metric"] = f.Measure.map({"Deaths per 100,000": "ASR", "Deaths": "Deaths"})
f = f.rename(columns={"Location": "location_name", "Year": "year", "Value": "val", "Lower": "lower", "Upper": "upper"})
f = f[["location_name", "year", "cause", "metric", "val", "lower", "upper"]]

m = g.merge(f, on=["location_name", "year", "cause", "metric"], suffixes=("_23", "_21"))
assert m.location_id.nunique() == 204
m = m.merge(h, on="location_id")
m["lnr"] = np.log(m.val_23 / m.val_21)
m["pct"] = 100 * (m.val_23 / m.val_21 - 1)
m["abs_pct"] = m.pct.abs()
m["outside_ui21"] = (m.val_23 < m.lower_21) | (m.val_23 > m.upper_21)
m["ui_overlap"] = ~((m.lower_23 > m.upper_21) | (m.upper_23 < m.lower_21))
m["period"] = np.where(m.year <= 2021, "estimate", "forecast")
m.to_csv(OUT + "revision_long.csv.gz", index=False)

pd.set_option("display.width", 220)


def summ(d):
    return pd.Series(dict(n=len(d), med_pct=d.pct.median(), med_abs_pct=d.abs_pct.median(),
                          p90_abs_pct=d.abs_pct.quantile(.9), gt10=100 * (d.abs_pct > 10).mean(),
                          gt25=100 * (d.abs_pct > 25).mean(), outside_ui21=100 * d.outside_ui21.mean(),
                          no_ui_overlap=100 * (~d.ui_overlap).mean()))


est = m[m.period == "estimate"]
print("=== Analysis 1: GBD 2023 vs GBD 2021, same years 1990-2021 (country-years) ===")
print(est.groupby(["metric", "cause"]).apply(summ, include_groups=False).round(1).to_string())
print("\nBy year (Deaths):")
yy = est[(est.metric == "Deaths") & est.year.isin([1990, 2000, 2010, 2019, 2021])]
print(yy.groupby(["cause", "year"]).apply(summ, include_groups=False).round(1).to_string())
print("\nBy super-region, 2019, Deaths:")
print(est[(est.metric == "Deaths") & (est.year == 2019)].groupby(["super_region", "cause"]).apply(summ, include_groups=False)
      [["med_pct", "med_abs_pct", "gt25", "outside_ui21"]].round(1).to_string())

# trend revisions: % change 2000->2019 in each round
tr = est[est.metric == "ASR"].pivot_table(index=["location_name", "cause"], columns="year", values=["val_21", "val_23"])
t = pd.DataFrame({"chg21": 100 * (tr[("val_21", 2019)] / tr[("val_21", 2000)] - 1),
                  "chg23": 100 * (tr[("val_23", 2019)] / tr[("val_23", 2000)] - 1)}).reset_index()
t["sign_flip"] = np.sign(t.chg21) != np.sign(t.chg23)
t["diff_pp"] = t.chg23 - t.chg21
print("\nTrend 2000-2019 (ASR) revision:")
print(t.groupby("cause").agg(n=("location_name", "size"), sign_flip=("sign_flip", "sum"),
                             med_abs_diff_pp=("diff_pp", lambda x: x.abs().median()),
                             gt10pp=("diff_pp", lambda x: (x.abs() > 10).sum())).to_string())
print(t[t.sign_flip].sort_values("cause")[["location_name", "cause", "chg21", "chg23"]].round(1).to_string(index=False))

# classification agreement: cancer >= CVD
cl = est[est.metric == "ASR"].pivot_table(index=["location_name", "year"], columns="cause", values=["val_21", "val_23"])
c21 = cl[("val_21", "neo")] >= cl[("val_21", "cvd")]
c23 = cl[("val_23", "neo")] >= cl[("val_23", "cvd")]
cc = pd.DataFrame({"c21": c21, "c23": c23}).reset_index()
print("\nCancer>=CVD classification (ASR), discordant countries by year:")
for y in [1990, 2000, 2010, 2019, 2021]:
    d = cc[cc.year == y]
    disc = d[d.c21 != d.c23]
    print(y, "GBD21 n=", int(d.c21.sum()), "GBD23 n=", int(d.c23.sum()), "discordant:", len(disc), list(disc.location_name))

fc = m[m.period == "forecast"]
print("\n=== Analysis 2: GBD 2021 forecast vs GBD 2023 estimate, 2022-2023 ===")
print(fc.groupby(["metric", "cause", "year"]).apply(summ, include_groups=False).round(1).to_string())
# compare forecast error with in-sample revision of 2021
cmp = m[(m.year.isin([2021, 2023]))].groupby(["metric", "cause", "year"]).abs_pct.median().unstack()
print("\nMedian |%| revision in 2021 (estimate) vs 2023 (forecast):\n", cmp.round(1))
print("\nLargest 2023 forecast deviations (Deaths):")
x = fc[(fc.metric == "Deaths") & (fc.year == 2023)].copy()
x = x.reindex(x.lnr.abs().sort_values(ascending=False).index)
print(x[["location_name", "cause", "val_21", "val_23", "pct", "outside_ui21"]].head(15).round(1).to_string(index=False))
t.to_csv(OUT + "trend_revision.csv", index=False)
