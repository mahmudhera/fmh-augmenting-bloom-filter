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


LB = [(500, 1000), (1000, 2000), (2000, 5000), (5000, 20000), (20000, 10 ** 12)]
LB_NAME = ["0.5–1 kb", "1–2 kb", "2–5 kb", "5–20 kb", "≥ 20 kb"]


def pairs(cfg, band=None):
    """(true ANI, estimated ANI) in %, homologous contigs the config reports.

    band is an index into LB, or None for all lengths pooled.
    """
    x, y = [], []
    for s in SETS:
        T = {r["contig"]: (int(r["length"]), float(r["true_af"]), float(r["true_ani"]))
             for r in csv.DictReader(open(os.path.join(R, "sets", s, "truth.tsv")), delimiter="\t")}
        P = {r["contig"]: (float(r["ani"]), int(r["reported"]))
             for r in csv.DictReader(open(os.path.join(R, "results", cfg, s + ".pred.tsv")), delimiter="\t")}
        for c, (ln, taf, tani) in T.items():
            if taf < HOM or not P[c][1] or math.isnan(P[c][0]):
                continue
            if band is not None and not (LB[band][0] <= ln < LB[band][1]):
                continue
            x.append(tani * 100)
            y.append(P[c][0] * 100)
    return x, y


def n_hom(band):
    """Homologous contigs in the band: the denominator every method is judged against."""
    n = 0
    for s in SETS:
        for r in csv.DictReader(open(os.path.join(R, "sets", s, "truth.tsv")), delimiter="\t"):
            if float(r["true_af"]) >= HOM and LB[band][0] <= int(r["length"]) < LB[band][1]:
                n += 1
    return n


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
            f"n = {n:,}\nMAE {mae:.3f} pp\nmean error {bias:+.3f} pp",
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
print(f"{'config':<14}{'n':>8}{'MAE pp':>9}{'mean err':>10}{'outside axes':>14}")
for label, n, mae, bias, out in rows:
    print(f"{label:<14}{n:>8,}{mae:>9.3f}{bias:>+10.3f}{out:>14,}")
plt.close(fig)


# -------------------------------------------------- faceted: length band x method

DATA = {(bi, cfg): pairs(cfg, bi) for bi in range(len(LB)) for _, cfg in CFGS}
NHOM = [n_hom(bi) for bi in range(len(LB))]
VMAX = max(1, max(len(v[0]) for v in DATA.values()) // 12)

fig, axes = plt.subplots(len(LB), 3, figsize=(7.9, 12.8), sharex=True, sharey=True,
                         gridspec_kw={"wspace": 0.09, "hspace": 0.11, "left": 0.125,
                                      "right": 0.885, "top": 0.900, "bottom": 0.053})
hb = None
frows = []
for bi in range(len(LB)):
    for ci, (label, cfg) in enumerate(CFGS):
        ax = axes[bi][ci]
        x, y = DATA[(bi, cfg)]
        n, mae, bias, out = stats(x, y)
        frows.append((LB_NAME[bi], label, NHOM[bi], n, mae, bias, out))
        ax.plot([LO, HI], [LO, HI], "--", color=INK2, lw=0.9, zorder=1)
        hb = ax.hexbin(x, y, gridsize=34, extent=(LO, HI, LO, HI), cmap=CMAP,
                       norm=LogNorm(vmin=1, vmax=VMAX), linewidths=0, mincnt=1, zorder=2)
        ax.set_xlim(LO, HI)
        ax.set_ylim(LO, HI)
        ax.set_aspect("equal")
        ax.set_xticks([85, 90, 95, 100])
        ax.set_yticks([85, 90, 95, 100])
        ax.tick_params(labelsize=7.5)
        ax.grid(True, color=GRID, lw=0.35, zorder=0)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.text(0.045, 0.95, f"{n / NHOM[bi] * 100:.1f}% reported\nMAE {mae:.2f} pp\nmean error {bias:+.2f} pp",
                transform=ax.transAxes, color=INK, fontsize=7.2, va="top", linespacing=1.4)
        if bi == 0:
            ax.set_title(label, color=INK, fontsize=10, pad=10, fontweight="bold")
        if bi == len(LB) - 1:
            ax.set_xlabel("true ANI, MUMmer (%)", fontsize=8)
        if ci == 0:
            ax.set_ylabel(f"{LB_NAME[bi]}\nn = {NHOM[bi]:,}", fontsize=8.5, color=INK,
                          fontweight="bold", labelpad=8)
cax = fig.add_axes([0.900, 0.053, 0.014, 0.847])
cb = fig.colorbar(hb, cax=cax)
cb.set_label("contigs per cell", color=INK2, fontsize=8)
cb.outline.set_edgecolor(INK2)
cb.outline.set_linewidth(0.6)
fig.text(0.125, 0.975, "Estimated ANI against MUMmer truth, by contig length",
         color=INK, fontsize=11, va="top", fontweight="bold")
fig.text(0.125, 0.950,
         "Homologous contigs (true AF ≥ 0.2) of the five within-species sets. n is the homologous contigs "
         "in the band; each panel\nshows the share that method reports, and its error on them. "
         "Dashed line is y = x. Vertical axis: estimated ANI (%).",
         color=INK2, fontsize=7.8, va="top", linespacing=1.5)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"fig_ani_by_length.{ext}"), dpi=220)
print("\nwrote", os.path.join(FIG, "fig_ani_by_length.pdf/.png"))
print(f"{'band':<10}{'method':<14}{'n hom':>8}{'reported':>10}{'%':>7}{'MAE pp':>9}{'mean err':>10}")
for b, m, nh, n, mae, bias, out in frows:
    print(f"{b:<10}{m:<14}{nh:>8,}{n:>10,}{n / nh * 100:>7.1f}{mae:>9.3f}{bias:>+10.3f}")
