"""Analysis 3: GBD vs GLOBOCAN 2024 all-cancer deaths, and consequence for cancer>=CVD classification."""
import unicodedata
import numpy as np
import pandas as pd

D = "data/"
OUT = D + "results/"
norm = lambda s: unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower().replace(",", "").replace(".", "").strip()

g = pd.read_csv(D + "gbd2023_neo_cvd_1990_2023.csv")
g = g[~g.location_name.str.contains("SDI")]
f = pd.read_csv(D + "foresight_gbd2021_neo_cvd_1990_2050.csv")
f["Location"] = f.Location.replace({"Taiwan (Province of China)": "Taiwan", "Turkey": "Türkiye"})
h = pd.read_csv(D + "gbd_location_hierarchy.tsv", sep="\t")
gd = pd.read_csv(D + "globocan2024_mortality_incidence.csv")
gm = pd.read_csv(D + "globocan2024_country_meta.csv")
gm = gm[gm.country_code < 900]

manual = {"Bosnia Herzegovina": "Bosnia and Herzegovina", "Cape Verde": "Cabo Verde",
          "Congo, Republic of": "Congo", "Congo, Democratic Republic of": "Democratic Republic of the Congo",
          "Korea, Democratic People's Republic of": "Democratic People's Republic of Korea",
          "Korea, Republic of": "Republic of Korea", "The Republic of the Gambia": "Gambia",
          "Gaza Strip and West Bank": "Palestine", "Iran, Islamic Republic of": "Iran (Islamic Republic of)",
          "The Netherlands": "Netherlands", "Tanzania, United Republic of": "United Republic of Tanzania",
          "Venezuela": "Venezuela (Bolivarian Republic of)",
          # GBD France includes overseas departments
          "France (metropolitan)": "France", "France, Guadeloupe": "France", "France, La Réunion": "France",
          "France, Martinique": "France", "French Guyana": "France"}
gbd_names = g[["location_id", "location_name"]].drop_duplicates()
key = {norm(n): n for n in gbd_names.location_name}
gm["gbd_name"] = gm.label.map(lambda s: manual.get(s, key.get(norm(s))))
gm = gm[gm.gbd_name.notna()]

# GLOBOCAN deaths, both sexes; code 39 = all cancers C00-97 (incl. NMSC, matches GBD neoplasm scope better)
q = gd[(gd.type == 1) & (gd.sex == 0) & (gd.cancer_code.isin([39, 40]))].merge(gm[["country_code", "gbd_name"]], on="country_code")
q = q.groupby(["gbd_name", "cancer_code", "ages_group"], as_index=False)[["total", "ui_low", "ui_high", "total_pop"]].sum()
glo = q.pivot_table(index="gbd_name", columns=["cancer_code", "ages_group"], values=["total", "ui_low", "ui_high", "total_pop"])
G = pd.DataFrame({"glo_all": glo[("total", 39, "0_17")], "glo_lo": glo[("ui_low", 39, "0_17")], "glo_hi": glo[("ui_high", 39, "0_17")],
                  "glo_exNMSC": glo[("total", 40, "0_17")], "glo_lt70": glo[("total", 39, "0_13")], "glo_pop": glo[("total_pop", 39, "0_17")]})
G.index.name = "location_name"
meta = gm.drop_duplicates("gbd_name").set_index("gbd_name")[["method_mortality", "method_incidence", "hdi_value", "hdi_label", "income_label"]]
meta.loc["France", ["method_mortality", "hdi_label"]] = gm[gm.label == "France (metropolitan)"][["method_mortality", "hdi_label"]].values[0]

# GBD 2024: raw GBD 2021 forecast, and anchored to GBD 2023 level (GBD23[2023] * F21[2024]/F21[2023])
fd = f[(f.Measure == "Deaths") & (f.Age == "All ages")].pivot_table(index="Location", columns=["Cause", "Year"], values=["Value", "Lower", "Upper"])
g23 = g[(g.age_name == "All ages") & (g.metric_name == "Number") & (g.year == 2023)].pivot_table(index="location_name", columns="cause_name", values=["val", "lower", "upper"])
g23lt = g[(g.age_name == "<70 years") & (g.metric_name == "Number") & (g.year == 2023)].pivot_table(index="location_name", columns="cause_name", values="val")
rows = []
for loc in G.index:
    r = dict(location_name=loc)
    for c, ab in (("Neoplasms", "neo"), ("Cardiovascular diseases", "cvd")):
        grow = fd.loc[loc, ("Value", c, 2024)] / fd.loc[loc, ("Value", c, 2023)]
        r[f"{ab}_f21raw"] = fd.loc[loc, ("Value", c, 2024)]
        r[f"{ab}_f21raw_lo"] = fd.loc[loc, ("Lower", c, 2024)]
        r[f"{ab}_f21raw_hi"] = fd.loc[loc, ("Upper", c, 2024)]
        r[f"{ab}_anch"] = g23.loc[loc, ("val", c)] * grow
        r[f"{ab}_anch_lo"] = g23.loc[loc, ("lower", c)] * grow
        r[f"{ab}_anch_hi"] = g23.loc[loc, ("upper", c)] * grow
        r[f"{ab}_g23_2023"] = g23.loc[loc, ("val", c)]
    r["neo_lt70_share_g23"] = g23lt.loc[loc, "Neoplasms"] / g23.loc[loc, ("val", "Neoplasms")]
    rows.append(r)
B = pd.DataFrame(rows).set_index("location_name")
X = G.join(B).join(meta)
lid = gbd_names.set_index("location_name").location_id
X["location_id"] = X.index.map(lid)
X = X.reset_index().merge(h, on="location_id", how="left")
X["glo_lt70_share"] = X.glo_lt70 / X.glo_all

for v in ("anch", "f21raw"):
    X[f"ratio_{v}"] = X[f"neo_{v}"] / X.glo_all
    X[f"pct_{v}"] = 100 * (X[f"ratio_{v}"] - 1)
    X[f"noov_{v}"] = (X[f"neo_{v}_lo"] > X.glo_hi) | (X[f"neo_{v}_hi"] < X.glo_lo)
X["mq"] = X.method_mortality.astype(str).str[0].map({"1": "1 national VR trend", "2": "2 VR rates (nat/subnat)",
                                                     "3": "3 incidence x M:I", "4": "4 scaled to regional", "5": "5 neighbouring"})
X.to_csv(OUT + "gbd_vs_globocan2024.csv", index=False)


def s(d, v):
    p = d[f"pct_{v}"]
    return pd.Series(dict(n=len(d), med_pct=p.median(), med_abs=p.abs().median(), q1=p.quantile(.25), q3=p.quantile(.75),
                          gt25=100 * (p.abs() > 25).mean(), gt50=100 * (p.abs() > 50).mean(), no_ui_overlap=100 * d[f"noov_{v}"].mean()))


pd.set_option("display.width", 220)
print("matched countries:", len(X))
print("Global sums 2024: GLOBOCAN", round(X.glo_all.sum() / 1e6, 2), "M; GBD anchored", round(X.neo_anch.sum() / 1e6, 2), "M; GBD21 raw", round(X.neo_f21raw.sum() / 1e6, 2), "M")
for v in ("anch", "f21raw"):
    print(f"\n== GBD ({v}) vs GLOBOCAN 2024, all-ages cancer deaths ==")
    print(s(X, v).round(1).to_string())
    print(X.groupby("mq").apply(lambda d: s(d, v), include_groups=False).round(1).to_string())
print("\nBy super-region (anchored):")
print(X.groupby("super_region").apply(lambda d: s(d, "anch"), include_groups=False).round(1).to_string())
print("\nBy HDI (anchored):")
print(X.groupby("hdi_label").apply(lambda d: s(d, "anch"), include_groups=False).round(1).to_string())
print("\nSpearman rho GBD vs GLOBOCAN crude rate:", round((X.neo_anch / X.glo_pop).rank().corr((X.glo_all / X.glo_pop).rank()), 3))
print("\nLargest discrepancies (anchored):")
Y = X.reindex(X.pct_anch.abs().sort_values(ascending=False).index)
print(Y[["location_name", "mq", "glo_all", "neo_anch", "pct_anch", "pct_f21raw"]].head(20).round(0).to_string(index=False))
print("\n<70 share of cancer deaths: GBD2023(2023) vs GLOBOCAN 2024, median pp diff:",
      round(100 * (X.neo_lt70_share_g23 - X.glo_lt70_share).median(), 1),
      "| IQR", (100 * (X.neo_lt70_share_g23 - X.glo_lt70_share)).quantile([.25, .75]).round(1).tolist())

# consequence: cancer >= CVD (all-ages deaths), CVD from GBD in both
X["dom_gbd"] = X.neo_anch >= X.cvd_anch
X["dom_glo"] = X.glo_all >= X.cvd_anch
print("\nCancer >= CVD (all-ages deaths, 2024; CVD = GBD anchored):")
print(" GBD cancer:", int(X.dom_gbd.sum()), " GLOBOCAN cancer:", int(X.dom_glo.sum()),
      " discordant:", int((X.dom_gbd != X.dom_glo).sum()))
print(X[X.dom_gbd != X.dom_glo][["location_name", "neo_anch", "glo_all", "cvd_anch", "dom_gbd", "dom_glo"]].round(0).to_string(index=False))
