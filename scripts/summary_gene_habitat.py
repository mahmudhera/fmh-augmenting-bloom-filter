#!/usr/bin/env python3
"""What moves where: gene classes on cross-genus shared blocks, by habitat.

Two rows, same habitats and same classes in both:
  top    - enrichment of the class on shared DNA over background windows of the same genomes (Mantel-Haenszel,
           each genome its own stratum). This is the signature of transfer, measured separately in each habitat.
  bottom - whether that enrichment is stronger in this habitat than in all other labelled habitats, matched on
           GTDB family and scored the same way on shared and background genes (a ratio of two odds ratios).
           A point at 1 means the habitat moves the same kind of DNA as everywhere else.

Reads results_hgt/TAG/gene_habitat.json (bench_real/hgt_gene_habitat.py). No new measurement is made here.

Usage: /usr/bin/python3 -I scripts/summary_gene_habitat.py [TAG]
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAG = sys.argv[1] if len(sys.argv) > 1 else "all_flankcontig_reciprocal"
FIG = os.path.join(ROOT, "report_hgt", "figs")
os.makedirs(FIG, exist_ok=True)
D = json.load(open(os.path.join(ROOT, "results_hgt", TAG, "gene_habitat.json")))

HUMAN, NATURAL = D["human_group"], D["natural_group"]
INK, INK2, GRID, SURFACE = "#2b2a28", "#52514e", "#d9d8d4", "#fcfcfb"
C_HUMAN, C_NAT, C_OTHER = "#2a78d6", "#eb6834", "#8d8b86"
plt.rcParams.update({
    "font.family": "serif", "font.size": 10.5,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2,
    "legend.frameon": False, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
})

SHOW = ["transposase", "integrase/recombinase", "conjugation / T4SS", "antimicrobial resistance",
        "metal resistance", "ribosome / translation"]
TITLE = {"transposase": "transposases", "integrase/recombinase": "integrases,\nrecombinases",
         "conjugation / T4SS": "conjugation,\nT4SS", "antimicrobial resistance": "antimicrobial\nresistance",
         "metal resistance": "metal\nresistance", "ribosome / translation": "ribosome,\ntranslation"}
LAB = {"gut": "gut", "host_other": "host, other", "food": "food", "engineered": "engineered", "marine": "marine",
       "plant": "plant", "freshwater": "freshwater", "soil": "soil", "sediment": "sediment",
       "extreme": "extreme", "subsurface": "subsurface"}

P, Q = D["per_habitat"], D["contrast_per_habitat"]
ORDER = [h for h in HUMAN if h in P] + [h for h in NATURAL if h in P] + \
        [h for h in P if h not in HUMAN and h not in NATURAL]
COL = {h: (C_HUMAN if h in HUMAN else C_NAT if h in NATURAL else C_OTHER) for h in ORDER}
Y = {h: len(ORDER) - 1 - i for i, h in enumerate(ORDER)}

fig, axes = plt.subplots(2, len(SHOW), figsize=(8.8, 6.9), sharey=True,
                         gridspec_kw={"wspace": 0.16, "hspace": 0.30, "left": 0.118, "right": 0.995,
                                      "top": 0.800, "bottom": 0.078, "height_ratios": [1, 1]})


def panel(ax, cls, src, key, cikey="ci"):
    ax.axvline(1.0, color=INK2, lw=0.9, ls="--", zorder=1)
    span = []
    for h in ORDER:
        if h not in src:
            continue
        d = src[h]["classes"][cls]
        ax.plot(d[cikey], [Y[h], Y[h]], color=COL[h], lw=1.6, solid_capstyle="round", zorder=2)
        ax.plot([d[key]], [Y[h]], "o", color=COL[h], ms=5.0, mec=SURFACE, mew=1.0, zorder=3)
        span += [d[cikey][0], d[cikey][1], d[key]]
    ax.set_xscale("log")
    ax.grid(True, axis="x", color=GRID, lw=0.4, zorder=0)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", length=0)
    return span


ROWS = [(P, "mh_or", [0.1, 1, 10], None), (Q, "interaction", [0.5, 1, 2], (0.25, 4.2))]
for row, (src, key, ticks, fixed) in enumerate(ROWS):
    span = []
    for ax, cls in zip(axes[row], SHOW):
        span += panel(ax, cls, src, key)
        if row == 0:
            ax.set_title(TITLE[cls], color=INK, fontsize=10.2, pad=6, fontweight="bold")
    lo, hi = min(x for x in span if x > 0), max(span)
    for ax in axes[row]:
        ax.set_xlim(*(fixed or (lo * 0.72, hi * 1.40)))   # row 2 is fixed; one interval runs off the axis
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{t:g}" for t in ticks], fontsize=9.5)
        ax.minorticks_off()

axes[0][0].set_yticks([Y[h] for h in ORDER])
axes[0][0].set_yticklabels([LAB[h] for h in ORDER], fontsize=10)
axes[0][0].set_ylim(-0.7, len(ORDER) - 0.3)
for ax in (axes[0][0], axes[1][0]):
    for lbl, h in zip(ax.get_yticklabels(), ORDER):
        lbl.set_color(COL[h])

C = D["contrast"]["family"]
fig.text(0.118, 0.984, "What moves where: gene classes on shared DNA, by habitat",
         color=INK, fontsize=13.5, va="top", fontweight="bold")
fig.text(0.118, 0.952,
         f"{D['genes_shared']:,} shared genes on {D['regions']:,} regions against {D['genes_background']:,} "
         f"background genes, {D['genomes']:,} genomes.\n"
         f"Blue: host-associated and human-made. Orange: natural. Grey: neither. "
         f"Bars: 95% bootstrap intervals over genomes.",
         color=INK2, fontsize=9.3, va="top", linespacing=1.5)
fig.text(0.118, 0.886, "Enrichment on shared DNA over background of the same genomes (odds ratio)",
         color=INK, fontsize=9.8, va="top", style="italic")
fig.text(0.118, 0.448,
         "Habitat-specific? Same habitat against all others, matched on GTDB family (ratio of odds ratios)",
         color=INK, fontsize=9.8, va="top", style="italic")
for ext in ("pdf", "png", "eps"):                                   # eps is what report_hgt/main.ms includes
    fig.savefig(os.path.join(FIG, f"fig_gene_habitat.{ext}"), dpi=220)
print("wrote", os.path.join(FIG, "fig_gene_habitat.pdf/.png/.eps"))
plt.close(fig)

GEN = os.path.join(ROOT, "report_hgt", "gen")


def tbl(name, fmt_header, fmt_body, header_rows, rows):
    open(os.path.join(GEN, name), "w").write(
        "\n".join([".TS", "center box tab(@);"] + fmt_header + [fmt_body + "."] + header_rows + ["_"] + rows
                  + [".TE"]) + "\n")


HL = {"host_other": "host, other sites"}
rows = []
for h in ORDER:
    r = P[h]
    rows.append(f"{HL.get(h, h)}@{r['genomes']:,}@{r['genes_shared']:,}@"
                + "@".join(f"{r['classes'][c]['mh_or']:.1f}" for c in SHOW))
tbl("tab_gene_habitat.tbl", ["c c c c c c c c c", "c c c c c c c c c"], "l n n n n n n n n",
    ["habitat of the@genomes@genes on@transpo-@integrase,@conjug.,@antimicrob.@metal@ribosome,",
     "exchanging pair@@shared blocks@sase@recomb.@T4SS@resistance@resist.@transl."], rows)

rows = []
for cls in D["classes"]:
    d = C["classes"][cls]
    rows.append(f"{cls}@{d['or_shared']:.2f}@{d['or_background']:.2f}@{d['interaction']:.2f}@"
                f"{d['ci'][0]:.2f}\\(en{d['ci'][1]:.2f}@{d['q_bh']:.3f}")
tbl("tab_gene_habitat_contrast.tbl", ["c c c c c c", "c c c c c c"], "l n n n c n",
    ["gene class@odds ratio,@odds ratio,@inter-@95% interval@q",
     "@shared@background@action@@(BH)"], rows)
print("wrote", os.path.join(GEN, "tab_gene_habitat.tbl"), "and tab_gene_habitat_contrast.tbl")

print(f"\nhost-associated + engineered vs natural, matched on {C['stratum']} "
      f"({C['strata_shared']} strata, {C['genomes_human']:,} vs {C['genomes_natural']:,} genomes)")
print(f"{'class':<28}{'OR shared':>11}{'OR backgr':>11}{'interaction':>13}{'95% CI':>18}{'q (BH)':>9}")
for cls in D["classes"]:
    d = C["classes"][cls]
    ci = f"{d['ci'][0]:.2f}-{d['ci'][1]:.2f}"
    print(f"{cls:<28}{d['or_shared']:>11.2f}{d['or_background']:>11.2f}{d['interaction']:>13.2f}{ci:>18}"
          f"{d['q_bh']:>9.3f}")
