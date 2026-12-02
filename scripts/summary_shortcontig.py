#!/usr/bin/env python3
"""Short-contig recall of aif ("ours") against skani, from results already measured.

Panel A: results_real/eval_main.json  -- reference genomes, 26,097 homologous contig-genome pairs.
Panel B: results_hgt/recruit/bench.json -- SPIRE metagenome contigs, 20,970 truth-positive contigs.

No new measurement is made here; this only re-plots the two evaluations.
Usage: /usr/bin/python3 -I scripts/summary_shortcontig.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "report_hgt", "figs")
os.makedirs(FIG, exist_ok=True)

# Validated categorical palette (validate_palette.js, light surface, --pairs all: all checks pass).
OURS, SKANI, KRAKEN = "#2a78d6", "#eb6834", "#2f9e8f"
INK, INK2, GRID, SURFACE = "#2b2a28", "#52514e", "#d9d8d4", "#fcfcfb"
plt.rcParams.update({
    "font.family": "serif", "font.size": 8.5,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2,
    "legend.frameon": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
})

A_BANDS = ["500-1000", "1000-2000", "2000-5000", "5000-20000", "20000-1000000000000"]
A_TICKS = ["0.5–1 kb", "1–2 kb", "2–5 kb", "5–20 kb", "≥ 20 kb"]
B_BANDS = ["500-1000|ALL", "1000-2000|ALL", "2000-5000|ALL"]
B_TICKS = ["0.5–1 kb", "1–2 kb", "2–5 kb"]


def panel_a():
    """Share of truly homologous pairs the tool reports at all, by contig length."""
    L = json.load(open(os.path.join(ROOT, "results_real", "eval_main.json")))["strata"]["length"]
    n = [L[b]["aif"]["n_hom"] for b in A_BANDS]
    series = [("ours", OURS, "-", "o", -10, [L[b]["aif"]["coverage"] * 100 for b in A_BANDS]),
              ("skani --slow", SKANI, "--", "s", -1, [L[b]["skani_slow"]["coverage"] * 100 for b in A_BANDS]),
              ("skani", SKANI, "-", "^", -1, [L[b]["skani"]["coverage"] * 100 for b in A_BANDS])]
    return n, series


def panel_b():
    """Share of contigs with a >= 95% ANI GTDB relative that the tool calls at all."""
    B = json.load(open(os.path.join(ROOT, "results_hgt", "recruit", "bench.json")))
    n = [B["aif"][b]["truth"] for b in B_BANDS]
    def pc(t):
        return [B[t][b]["tp_called"] / B[t][b]["truth"] * 100 for b in B_BANDS]
    return n, [("Kraken2", KRAKEN, "-", "D", 4, pc("kraken2")),
               ("ours", OURS, "-", "o", -10, pc("aif")),
               ("skani", SKANI, "-", "^", -1, pc("skani"))]


def draw(ax, ticks, n, series, title, sub, ylab):
    x = range(len(ticks))
    for name, col, ls, mk, dy, y in series:
        ax.plot(x, y, ls, color=col, lw=2.0, marker=mk, ms=5.5, mec=SURFACE, mew=1.2,
                label=name, clip_on=False, zorder=3)
    # Headline: label the shortest band, where the tools separate. Ink text, colour on the mark only.
    for name, col, ls, mk, dy, y in series:
        ax.annotate(f"{y[0]:.1f}%", (0, y[0]), textcoords="offset points", xytext=(7, dy),
                    color=INK, fontsize=8.5, va="center", zorder=4)
    ax.set_xticks(list(x))
    ax.set_xticklabels([f"{t}\nn={c:,}" for t, c in zip(ticks, n)], fontsize=7.5)
    ax.set_ylim(0, 103)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xlim(-0.3, len(ticks) - 0.7)
    ax.set_ylabel(ylab, fontsize=8.5)
    ax.grid(True, axis="y", color=GRID, lw=0.4, zorder=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title(title, color=INK, fontsize=9.5, loc="left", pad=12, fontweight="bold")
    ax.text(0, 1.015, sub, transform=ax.transAxes, color=INK2, fontsize=7.8, va="bottom")
    ax.legend(loc="lower right", fontsize=8, labelcolor=INK2,
              borderaxespad=0.6, labelspacing=0.38, handlelength=2.6)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.0, 3.4),
                               gridspec_kw={"width_ratios": [5, 3.6], "wspace": 0.30})
na, sa = panel_a()
nb, sb = panel_b()
draw(ax1, A_TICKS, na, sa, "Reference genomes",
     "contig–genome pairs that are truly homologous", "% of homologous pairs reported")
draw(ax2, B_TICKS, nb, sb, "Metagenome assemblies (SPIRE)",
     "contigs with a ≥ 95% ANI relative in GTDB", "% of such contigs called")
fig.subplots_adjust(left=0.080, right=0.990, top=0.80, bottom=0.17)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"fig_shortcontig.{ext}"), dpi=220)
print("wrote", os.path.join(FIG, "fig_shortcontig.pdf/.png"))
for ticks, n, s in ((A_TICKS, na, sa), (B_TICKS, nb, sb)):
    print("  " + "  ".join(f"{t}(n={c:,})" for t, c in zip(ticks, n)))
    for name, _, _, _, _, y in s:
        print(f"    {name:<14}" + "  ".join(f"{v:5.1f}%" for v in y))
