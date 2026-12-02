# Stability and agreement of national cancer mortality estimates: GBD 2021, GBD 2023 and GLOBOCAN 2024

Code and derived data for the manuscript of the same title (Song J, et al.; submitted to the *International Journal of Cancer*).
GitHub: https://github.com/Jiazhao1124/GBD-and-GLOBOCAN · Zenodo DOI: [to be assigned]

## Contents

| Folder | Content |
|---|---|
| `code/` | Analysis (Python) and figure (Python, R) scripts |
| `data/results/` | Derived country-level data, tables and regression results used in the manuscript |
| `data/` | Place the raw input files here (not redistributed; see below) |
| `geo/` | Natural Earth country boundaries (public domain), 1:50m and 1:110m |
| `figures/` | Final figures as vector PDF (Arial embedded) |

## Raw inputs (download from the original sources)

Raw estimates are not redistributed; they are freely available from their producers under their own terms of use.

| File expected in `data/` | Source | Content |
|---|---|---|
| `gbd2023_neo_cvd_1990_2023.csv` | GBD 2023 Results Tool, https://vizhub.healthdata.org/gbd-results/ (accessed 30 Nov 2026) | Deaths; causes Neoplasms and Cardiovascular diseases; 204 countries and territories plus SDI groups; 1990–2023; both sexes; all ages, <70 years and 70+ years (counts) and age-standardised rates; with 95% UIs |
| `foresight_gbd2021_neo_cvd_1990_2050.csv` | GBD Foresight, GBD 2021 forecasting analysis (reference scenario) | Same causes and countries; deaths (counts) and age-standardised death rates with 95% UIs, 1990–2050 (1990–2021 = GBD 2021 estimates) |
| `gbd_location_hierarchy.tsv` | GBD 2023 Results Tool location hierarchy | location_id, super_region, region |
| `gbd2023_sdi_1990_2023.csv` | Global Health Data Exchange, IHME_GBD_2023_SDI_1950_2023 (accessed 2 Dec 2026) | location_id, year, sdi |
| `globocan2024_mortality_incidence.csv` | IARC Global Cancer Observatory API, `https://canapi.iarc.who.int/api/globocan/v3/2024/data/rate/{type}/{sex}/all/{cancer}/?ages_group={a_b}` (accessed 2 Dec 2026) | type 1 = mortality, 0 = incidence; cancer 39 = all cancers C00–C97, 40 = excluding NMSC, 17 = NMSC; age groups 0_17 (all), 0_13 (<70), 14_17 (70+) |
| `globocan2024_country_meta.csv` | Same API, `meta/populations/all/` | Country code, ISO3, incidence and mortality estimation methods, HDI |

## Run order (from the repository root)

```
python code/revision.py          # GBD 2023 vs GBD 2021 revisions; GBD 2021 forecast vs GBD 2023
python code/globocan_compare.py  # GBD vs GLOBOCAN 2024, 179 matched countries
python code/model.py             # model frame and descriptive models
python code/add_sdi.py           # adds GBD 2023 SDI (2023) to the model frame
python code/sensitivity.py       # Tables 1-2, regression results, sensitivity analyses
python code/supp_tables.py       # Supplementary Tables S1, S2, S4
python code/figures_py_lancet.py # Figures 1 and 3
Rscript code/figures_R_lancet.R  # Figures 2, 4 and S1 (run with LC_ALL=C.UTF-8)
```

Rerunning this sequence on the raw inputs reproduces every file in `data/results/` exactly (`revision_long.csv.gz` is gzip-compressed; pandas and readr read it directly).

## Software

Python 3.13 (pandas 3.0.5, numpy, statsmodels 0.15.0, SciPy 1.18.1, matplotlib 3.11.2); R 4.3.3 (ggplot2 3.4.4, sf 1.0.15, patchwork 1.2.0, dplyr, readr, ragg). Figures use Arial when installed and fall back to TeX Gyre Heros.

## Acknowledgement and licence

This work uses data from the Global Burden of Disease Study 2023 and the GBD 2021 forecasting analysis (Institute for Health Metrics and Evaluation) and from GLOBOCAN 2024 (International Agency for Research on Cancer). It is an independent analysis, not produced by or on behalf of the GBD Collaborator Network or IARC.
Code: MIT licence (`LICENSE`). Derived data: CC BY 4.0, subject to the terms of use of the original data producers.
