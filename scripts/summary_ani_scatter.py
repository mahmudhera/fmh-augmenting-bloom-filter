#!/usr/bin/env python3
"""True ANI against estimated ANI on the real-genome benchmark ("ours" = aif), from data already on disk.

Truth: data/real/sets/<set>/truth.tsv (MUMmer 4, nucmer --maxmatch + delta-filter -q).
Predictions: data/real/results/<cfg>/<set>.pred.tsv, as written by bench_real/run_tools.py.

Scored the way report 3 scores ANI: homologous contigs only (true AF >= 0.2), each tool on the contigs
it actually reports. No new measurement is made here.

Usage: /usr/bin/python3 -I scripts/summary_ani_scatter.py
"""
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "data", "real")
FIG = os.path.join(ROOT, "report_hgt", "figs")
os.makedirs(FIG, exist_ok=True)

SETS = ["bcereus", "ecoli", "mag2328", "paer", "saur"]   # the five within-species sets
HOM = 0.2                                                # report 3's homology threshold
LO, HI = 84.0, 100.35                                    # axis window; p1 of true ANI is 86.4

INK, INK2, GRID, SURFACE = "#2b2a28", "#52514e", "#d9d8d4", "#fcfcfb"
SEQ = ["#eef4fc", "#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0d366b"]
CMAP = LinearSegmentedColormap.from_list("seq", SEQ)
plt.rcParams.update({
    "font.family": "serif", "font.size": 8.5,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2,
    "legend.frameon": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
})


def pairs(cfg):
    """(true ANI, estimated ANI) in %, homologous contigs the config reports."""
    x, y = [], []
    for s in SETS:
        T = {r["contig"]: (float(r["true_af"]), float(r["true_ani"]))
             for r in csv.DictReader(open(os.path.join(R, "sets", s, "truth.tsv")), delimiter="\t")}
        P = {r["contig"]: (float(r["ani"]), int(r["reported"]))
             for r in csv.DictReader(open(os.path.join(R, "results", cfg, s + ".pred.tsv")), delimiter="\t")}
        for c, (taf, tani) in T.items():
            if taf >= HOM and P[c][1] and not math.isnan(P[c][0]):
                x.append(tani * 100)
                y.append(P[c][0] * 100)
    return x, y


def stats(x, y):
    e = [b - a for a, b in zip(x, y)]
    n = len(e)
    mae = sum(abs(v) for v in e) / n
    bias = sum(e) / n
    out = sum(1 for a, b in zip(x, y) if not (LO <= a <= HI and LO <= b <= HI))
    return n, mae, bias, out


CFGS = [("ours", "aif"), ("skani --slow", "skani_slow"), ("skani", "skani")]
fig, axes = plt.subplots(1, 3, figsize=(9.2, 3.5), sharex=True, sharey=True,
                         gridspec_kw={"wspace": 0.10, "left": 0.065, "right": 0.90,
                                      "top": 0.80, "bottom": 0.145})
hb = None
rows = []
for ax, (label, cfg) in zip(axes, CFGS):
    x, y = pairs(cfg)
    n, mae, bias, out = stats(x, y)
    rows.append((label, n, mae, bias, out))
    ax.plot([LO, HI], [LO, HI], "--", color=INK2, lw=1.0, zorder=1)
    hb = ax.hexbin(x, y, gridsize=58, extent=(LO, HI, LO, HI), cmap=CMAP,
                   norm=LogNorm(vmin=1, vmax=3000), linewidths=0, mincnt=1, zorder=2)
    ax.set_xlim(LO, HI)
    ax.set_ylim(LO, HI)
    ax.set_aspect("equal")
    ax.grid(True, color=GRID, lw=0.4, zorder=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_xlabel("true ANI, MUMmer (%)", fontsize=8.5)
    ax.set_title(label, color=INK, fontsize=9.5, loc="left", pad=9, fontweight="bold")
    ax.text(0.035, 0.955,
            f"n = {n:,}\nMAE {mae:.3f} pp\nbias {bias:+.3f} pp",
            transform=ax.transAxes, color=INK, fontsize=8.2, va="top", linespacing=1.45)
axes[0].set_ylabel("estimated ANI (%)", fontsize=8.5)
cax = fig.add_axes([0.915, 0.145, 0.016, 0.655])
cb = fig.colorbar(hb, cax=cax)
cb.set_label("contigs per cell", color=INK2, fontsize=8)
cb.outline.set_edgecolor(INK2)
cb.outline.set_linewidth(0.6)
fig.text(0.065, 0.955,
         "Homologous contigs (true AF ≥ 0.2) of the five within-species sets, each tool on the contigs "
         "it reports. Dashed line is y = x.",
         color=INK2, fontsize=8, va="top")
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"fig_ani_true_vs_est.{ext}"), dpi=220)
print("wrote", os.path.join(FIG, "fig_ani_true_vs_est.pdf/.png"))
print(f"{'config':<14}{'n':>8}{'MAE pp':>9}{'bias pp':>9}{'outside axes':>14}")
for label, n, mae, bias, out in rows:
    print(f"{label:<14}{n:>8,}{mae:>9.3f}{bias:>+9.3f}{out:>14,}")
