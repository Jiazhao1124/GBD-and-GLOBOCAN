"""Step 5: supplementary tables S1 (country level), S2 (full regression results) and S4 (name mappings)."""
import pandas as pd
import statsmodels.formula.api as smf
D = "data/"
R = D + "results/"
X = pd.read_csv(R + "model_frame.csv")
meta = pd.read_csv(D + "globocan2024_country_meta.csv")

# S1: country-level values (ISO3 from GLOBOCAN; France uses metropolitan France's code)
manual = {"Bosnia Herzegovina": "Bosnia and Herzegovina", "Cape Verde": "Cabo Verde",
          "Congo, Republic of": "Congo", "Congo, Democratic Republic of": "Democratic Republic of the Congo",
          "Korea, Democratic People's Republic of": "Democratic People's Republic of Korea",
          "Korea, Republic of": "Republic of Korea", "The Republic of the Gambia": "Gambia",
          "Gaza Strip and West Bank": "Palestine", "Iran, Islamic Republic of": "Iran (Islamic Republic of)",
          "The Netherlands": "Netherlands", "Tanzania, United Republic of": "United Republic of Tanzania",
          "Venezuela": "Venezuela (Bolivarian Republic of)", "France (metropolitan)": "France"}
iso = dict(zip(meta.label.map(lambda s: manual.get(s, s)), meta.iso3))
X["iso3"] = X.location_name.map(iso)
X.to_csv(R + "model_frame.csv", index=False)  # iso3 is used to join the map boundaries in figures_R_lancet.R
s1 = X[["location_name", "iso3", "super_region", "method_mortality", "vr", "sdi", "glo_all", "glo_lo", "glo_hi",
        "neo_anch", "neo_anch_lo", "neo_anch_hi", "pct_anch", "neo_f21raw", "pct_f21raw", "cvd_anch", "rev_neo", "rev_cvd"]]
s1.sort_values("location_name").to_csv(R + "TableS1_country_level.csv", index=False)

# S2: Model 1 (VR + SDI + log10 population) and Model 2 (+ super-region), HC3 standard errors
outcomes = {"abs_ln_anch": "GBD (anchored 2024) vs GLOBOCAN", "abs_ln_raw": "GBD 2021 forecast vs GLOBOCAN",
            "rev_neo": "Cancer revision index", "rev_cvd": "CVD revision index"}
rows = []
for y, lab in outcomes.items():
    for mname, f in [("Model 1", f"{y} ~ vr + sdi10 + lpop"),
                     ("Model 2 (+ super-region)", f"{y} ~ C(sr, Treatment('HI')) + vr + sdi10 + lpop")]:
        m = smf.ols(f, data=X).fit(cov_type="HC3")
        ci = m.conf_int()
        for t in m.params.index:
            if t == "Intercept":
                continue
            rows.append([lab, mname, t, round(m.params[t], 3), round(ci.loc[t, 0], 3), round(ci.loc[t, 1], 3),
                         round(m.pvalues[t], 4), int(m.nobs), round(m.rsquared, 3)])
pd.DataFrame(rows, columns=["outcome", "model", "term", "coef", "ci_low", "ci_high", "p", "n", "r2"]).to_csv(R + "TableS2_regression_full.csv", index=False)
print("S1:", len(s1), "countries; S2:", len(rows), "rows")

# S4: GLOBOCAN-to-GBD name mappings applied manually (all other countries matched on standardised names)
pd.DataFrame([(k, v) for k, v in manual.items() if k != "France (metropolitan)"] +
             [("France (metropolitan) + Guadeloupe + La Réunion + Martinique + French Guyana", "France")],
             columns=["GLOBOCAN", "GBD"]).to_csv(R + "TableS4_name_mappings.csv", index=False)
