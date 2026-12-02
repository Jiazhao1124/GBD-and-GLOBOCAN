"""Step 3b: add GBD 2023 Socio-demographic Index (2023) to the model frame (sdi; sdi10 = SDI per 0.1)."""
import pandas as pd
D = "data/"
X = pd.read_csv(D + "results/model_frame.csv").drop(columns=["sdi", "sdi10"], errors="ignore")
ids = pd.read_csv(D + "gbd2023_neo_cvd_1990_2023.csv", usecols=["location_id", "location_name"]).drop_duplicates()
s = pd.read_csv(D + "gbd2023_sdi_1990_2023.csv")
s = s[s.year == 2023][["location_id", "sdi"]].merge(ids, on="location_id")[["location_name", "sdi"]]
X = X.merge(s, on="location_name", how="left")
X["sdi10"] = X["sdi"] * 10
assert X.sdi.notna().all(), X.loc[X.sdi.isna(), "location_name"].tolist()
X.to_csv(D + "results/model_frame.csv", index=False)
print("SDI added for", len(X), "countries")
