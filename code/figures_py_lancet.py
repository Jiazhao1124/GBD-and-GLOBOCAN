"""Lancet/GBD house-style figures (Python): Figure 1 (revisions by super-region), Figure 3 (GBD vs GLOBOCAN by VR)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

import glob
for f in font_manager.findSystemFonts() + glob.glob("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-*.otf"):
    if "Liberation" in f or "texgyreheros-" in f:
        font_manager.fontManager.addfont(f)
R = "data/results/"
FG = "figures/"
NAVY, RED, INK, GREY = "#00468B", "#ED0000", "#000000", "#4D4D4D"
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": ["Arial", "TeX Gyre Heros", "Liberation Sans"],  # IJC: Helvetica or Arial; TeX Gyre Heros = Helvetica clone
    "font.size": 7, "axes.linewidth": 0.4, "axes.edgecolor": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.4, "ytick.major.width": 0.4,
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 600, "axes.unicode_minus": True})
MINUS = "−"
lt = lambda p: np.log(1 + np.asarray(p, dtype=float) / 100)
fmt_pct = lambda p: "0" if p == 0 else (f"+{p}" if p > 0 else f"{MINUS}{abs(p)}")


def save(fig, name):
    fig.savefig(FG + name + ".pdf")
    fig.savefig(FG + name + ".png", dpi=600)
    fig.savefig(FG + name + ".tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def tag(ax, letter):
    ax.text(-0.02, 1.04, f"({letter})", transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")


# ------------------------------ Figure 1 ------------------------------
SR = ["High-income", "Central Europe, Eastern Europe, and Central Asia", "Latin America and Caribbean",
      "Southeast Asia, East Asia, and Oceania", "North Africa and Middle East", "South Asia", "Sub-Saharan Africa"]
SR_LAB = {"Central Europe, Eastern Europe, and Central Asia": "Central Europe, eastern Europe,\nand central Asia",
          "Southeast Asia, East Asia, and Oceania": "Southeast Asia, east Asia,\nand Oceania",
          "Latin America and Caribbean": "Latin America and Caribbean",
          "North Africa and Middle East": "North Africa and Middle East"}
rev = pd.read_csv(R + "revision_long.csv.gz")
r = rev[(rev.metric == "Deaths") & (rev.year == 2019)]
ticks = [-50, -25, 0, 50, 100]
fig, axes = plt.subplots(1, 2, figsize=(170 * MM, 82 * MM), sharey=True)
rng = np.random.default_rng(7)
for ax, (cause, lab, letter) in zip(axes, [("neo", "Cancer", "A"), ("cvd", "Cardiovascular diseases", "B")]):
    d = r[r.cause == cause]
    for i, s in enumerate(SR):
        x = lt(d[d.super_region == s].pct.clip(-58, 140))
        y = i + rng.uniform(-0.17, 0.17, len(x))
        ax.scatter(x, y, s=7, color=NAVY, alpha=0.55, linewidths=0, zorder=3)
        med = np.median(x)
        ax.plot([med, med], [i - 0.32, i + 0.32], color=INK, lw=1.1, zorder=4, solid_capstyle="butt")
    ax.axvline(0, color=GREY, lw=0.4, ls=(0, (3, 2)), zorder=1)
    ax.xaxis.set_major_locator(FixedLocator(lt(ticks)))
    ax.xaxis.set_major_formatter(FixedFormatter([fmt_pct(t) for t in ticks]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(lt(-60), lt(150))
    ax.set_title(lab, loc="left", fontsize=7, fontweight="bold", pad=3)
    ax.spines["left"].set_bounds(-0.5, len(SR) - 0.5)
    tag(ax, letter)
n_by = r[r.cause == "neo"].groupby("super_region").size()
axes[0].set_yticks(range(len(SR)))
axes[0].set_yticklabels([f"{SR_LAB.get(s, s)} (n={n_by[s]})" for s in SR])
axes[0].set_ylim(len(SR) - 0.5, -0.6)
axes[1].tick_params(axis="y", length=0)
fig.supxlabel("Change in 2019 death estimate, GBD 2023 vs GBD 2021 (%, log scale)", fontsize=7, y=0.03)
fig.tight_layout(w_pad=1.5, rect=(0, 0.03, 1, 1))
save(fig, "Figure1_revisions")

# ------------------------------ Figure 3 ------------------------------
X = pd.read_csv(R + "model_frame.csv")
fig, ax = plt.subplots(figsize=(170 * MM, 100 * MM))
ax.axhline(0, color=GREY, lw=0.4, ls=(0, (3, 2)), zorder=1)
for vr, lab, kw in [(1, f"Vital registration (GLOBOCAN methods 1–2; n={int((X.vr == 1).sum())})",
                     dict(marker="o", s=14, facecolor=NAVY, edgecolor="white", linewidth=0.3)),
                    (0, f"No vital registration (methods 3–4; n={int((X.vr == 0).sum())})",
                     dict(marker="^", s=16, facecolor="white", edgecolor=RED, linewidth=0.7))]:
    d = X[X.vr == vr]
    ax.scatter(d.glo_all, np.log(d.ratio_anch), label=lab, zorder=3, **kw)
ax.set_xscale("log")
ax.set_xlim(35, 4e6)
xt = [100, 1000, 10000, 100000, 1000000]
ax.xaxis.set_major_locator(FixedLocator(xt))
ax.xaxis.set_major_formatter(FixedFormatter(["100", "1000", "10 000", "100 000", "1 000 000"]))
ax.xaxis.set_minor_locator(NullLocator())
yt = [-50, -25, 0, 25, 50, 100, 200]
ax.yaxis.set_major_locator(FixedLocator(lt(yt)))
ax.yaxis.set_major_formatter(FixedFormatter([fmt_pct(t) for t in yt]))
ax.set_ylim(lt(-66), lt(330))
ax.set_xlabel("Cancer deaths in GLOBOCAN 2024 (log scale)")
ax.set_ylabel("Difference, GBD vs GLOBOCAN (%, log scale)")
lab_off = {"Ethiopia": (5, 2), "Eritrea": (5, -1), "Tunisia": (5, 2), "Uganda": (6, -5), "Qatar": (5, 0),
           "Lebanon": (5, -3), "Zimbabwe": (5, -6), "China": (5, -7), "United States of America": (5, -7),
           "India": (5, 3), "Japan": (-25, 4), "Madagascar": (-52, 4)}
for nm, off in lab_off.items():
    row = X[X.location_name == nm]
    if row.empty:
        continue
    row = row.iloc[0]
    ax.annotate({"United States of America": "USA"}.get(nm, nm), (row.glo_all, np.log(row.ratio_anch)),
                xytext=off, textcoords="offset points", fontsize=6, color=INK)
ax.legend(loc="upper right", fontsize=6.5, handletextpad=0.3, borderaxespad=0.2)
fig.tight_layout()
save(fig, "Figure3_gbd_vs_globocan")
print("ok")
