#!/usr/bin/env python3
"""Figures for the BacDive extension of the HGT atlas -> report_hgt/bacdive_results.pdf

Five panels, each contrasting the BacDive result with the frozen GTDB baseline:
  1  label coverage: what BacDive adds to the labelled isolate set
  2  the headline odds ratio under three label sets
  3  same-habitat / different-habitat ratio by taxonomic distance, three label sets
  4  marginal odds ratio per feature (forest)
  5  adjusted odds ratios from the joint conditional model (forest)
  6  concordance between the two labellings

Usage: /usr/bin/python3 -I bench_real/hgt_bacdive_figs.py
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                    # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages               # noqa: E402
import numpy as np                                                 # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results_hgt", "bacdive")
ECO = os.path.join(ROOT, "results_hgt", "all_flankcontig_reciprocal")
OUT = os.path.join(ROOT, "report_hgt", "bacdive_results.pdf")

# validated categorical slots (light mode), used in fixed order and never cycled
C1, C2, C3 = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED = "#0b0b0b", "#52514e", "#8b8a84"
SURF = "#fcfcfb"
GRID = "#e4e3de"

DIST = ["same genus", "same family", "same order", "same class", "same phylum", "same domain"]

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "font.size": 9, "axes.labelcolor": INK2, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": GRID, "axes.linewidth": 0.8,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlecolor": INK,
    "figure.dpi": 150,
})


def tidy(ax, grid_axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(True, axis=grid_axis, color=GRID, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)


def load(p):
    try:
        return json.load(open(p))
    except Exception:
        return None


def forest(ax, labels, est, lo, hi, colors=None, xlabel="odds ratio (log scale)", ref=1.0):
    y = np.arange(len(labels))[::-1]
    colors = colors or [C1] * len(labels)
    for i, (e, l, h, c) in enumerate(zip(est, lo, hi, colors)):
        if l is not None and h is not None and np.isfinite(l) and np.isfinite(h):
            ax.plot([l, h], [y[i], y[i]], color=c, linewidth=2.0, solid_capstyle="round", zorder=3)
        ax.plot([e], [y[i]], "o", color=c, markersize=8, zorder=4,
                markeredgecolor=SURF, markeredgewidth=1.5)
        ax.annotate(f"{e:.2f}", (e, y[i]), textcoords="offset points", xytext=(0, 10),
                    ha="center", fontsize=8, color=INK)
    ax.axvline(ref, color=MUTED, linewidth=1.0, linestyle="--", zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xscale("log")
    ticks = [0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8]
    finite = [v for v in list(est) + [v for v in lo if v] + [v for v in hi if v] if v and np.isfinite(v)]
    if finite:
        tmin, tmax = min(finite) * 0.8, max(finite) * 1.25
        keep = [t for t in ticks if tmin <= t <= tmax] or ticks
        ax.set_xticks(keep)
        ax.set_xticklabels([f"{t:g}" for t in keep])
        ax.set_xlim(min(tmin, 0.95), max(tmax, 1.05))
    ax.xaxis.set_minor_locator(plt.NullLocator())
    ax.set_xlabel(xlabel)
    ax.margins(y=0.14)
    tidy(ax)


def main():
    conc = load(os.path.join(RES, "concord.json"))
    marg = load(os.path.join(RES, "marginal.json"))
    joint = load(os.path.join(RES, "joint.json"))
    base = load(os.path.join(ECO, "ecology_isolate.json"))
    bd = load(os.path.join(ECO, "ecology_isolate_bacdive.json"))
    un = load(os.path.join(ECO, "ecology_isolate_union.json"))
    i_n = load(os.path.join(ECO, "ecology_isolate_isect_ncbi.json"))
    i_b = load(os.path.join(ECO, "ecology_isolate_isect_bacdive.json"))
    if base is None:
        sys.exit("missing the GTDB baseline ecology_isolate.json")

    with PdfPages(OUT) as pdf:
        # ---------------- page 1: coverage + headline odds ratio
        fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 4.6))
        fig.suptitle("BacDive extension of the HGT atlas — labels", fontsize=13, fontweight="bold",
                     color=INK, y=0.99)

        cats = ["NCBI keyword rules\n(baseline)", "BacDive curated\nvocabulary", "Union\n(BacDive first)"]
        vals = [base["genomes"], bd["genomes"] if bd else 0, un["genomes"] if un else 0]
        bars = axA.bar(cats, vals, color=[MUTED, C2, C1], width=0.6, zorder=3)
        for b, v in zip(bars, vals):
            axA.annotate(f"{v:,}", (b.get_x() + b.get_width() / 2, v), textcoords="offset points",
                         xytext=(0, 4), ha="center", fontsize=9, color=INK, fontweight="bold")
        axA.set_ylabel("habitat-labelled isolate representatives")
        axA.set_title("Labelled genomes", loc="left")
        axA.set_ylim(0, max(vals) * 1.15)
        tidy(axA, "y")

        names, est, lo, hi, cols = [], [], [], [], []
        for nm, d, c in (("NCBI (baseline)", base, MUTED), ("BacDive only", bd, C2), ("Union", un, C1)):
            if not d:
                continue
            ci = (d.get("mh_ci") or {}).get("cross_genus", [None, None])
            names.append(f"{nm}\nn = {d['genomes']:,}")
            est.append(d["mh_odds_cross_genus"])
            lo.append(ci[0]); hi.append(ci[1]); cols.append(c)
        forest(axB, names, est, lo, hi, cols)
        axB.set_title("Same-habitat odds ratio, cross-genus", loc="left")
        fig.tight_layout(rect=[0, 0.02, 1, 0.95])
        pdf.savefig(fig); plt.close(fig)

        # ---------------- page 2: ratio by taxonomic distance
        fig, ax = plt.subplots(figsize=(8.5, 5))
        x = np.arange(len(DIST))
        for nm, d, c in (("NCBI (baseline)", base, MUTED), ("BacDive only", bd, C2), ("Union", un, C1)):
            if not d:
                continue
            ys = [d["strata"].get(s, {}).get("ratio", np.nan) for s in DIST]
            ax.plot(x, ys, "-o", color=c, linewidth=2, markersize=7, label=nm,
                    markeredgecolor=SURF, markeredgewidth=1.2, zorder=3)
            ax.annotate(nm, (x[-1], ys[-1]), textcoords="offset points", xytext=(6, 0),
                        fontsize=8.5, color=c, va="center", fontweight="bold")
        ax.axhline(1.0, color=MUTED, linestyle="--", linewidth=1)
        ax.set_xticks(x); ax.set_xticklabels([s.replace("same ", "") for s in DIST])
        ax.set_xlabel("lowest common taxon of the pair")
        ax.set_ylabel("exchange rate ratio, same / different habitat")
        ax.set_title("The habitat effect holds at every taxonomic distance", loc="left")
        ax.set_xlim(-0.3, len(DIST) + 0.9)
        ax.legend(frameon=False, loc="upper left", fontsize=8.5)
        tidy(ax, "y")
        fig.tight_layout()
        pdf.savefig(fig); plt.close(fig)

        # ---------------- page 3: marginal forest
        if marg:
            order = ["habitat", "spore", "temp_class", "oxygen", "motility", "biosafety", "gram", "gc_bin"]
            pretty = {"habitat": "same habitat", "oxygen": "same oxygen tolerance",
                      "temp_class": "same temperature class", "gram": "same Gram stain (envelope)",
                      "motility": "same motility", "spore": "same sporulation",
                      "biosafety": "same risk group", "gc_bin": "same GC bin"}
            labs, est, lo, hi, cols = [], [], [], [], []
            for f in order:
                d = marg.get(f)
                if not d or "mh_cross_genus" not in d:
                    continue
                ci = d["mh_ci"]["cross_genus"]
                labs.append(f"{pretty[f]}\nn = {d['genomes']:,}")
                est.append(d["mh_cross_genus"]); lo.append(ci[0]); hi.append(ci[1])
                sig = ci[0] is not None and (ci[0] > 1 or ci[1] < 1)
                cols.append(C1 if f == "habitat" else (C2 if sig else MUTED))
            fig, ax = plt.subplots(figsize=(8.5, 5.6))
            forest(ax, labs, est, lo, hi, cols)
            ax.set_title("Marginal odds ratios: one feature at a time", loc="left")
            ax.annotate("grey = interval includes 1", (0.99, 0.02), xycoords="axes fraction",
                        ha="right", fontsize=8, color=MUTED)
            fig.tight_layout()
            pdf.savefig(fig); plt.close(fig)

        # ---------------- page 4: joint forest
        if joint and joint.get("terms"):
            terms = {k: v for k, v in joint["terms"].items() if not k.startswith("stratum:")}
            labs, est, lo, hi, cols = [], [], [], [], []
            for k, v in terms.items():
                labs.append(k.replace("same:", "same ").replace("_", " "))
                est.append(v["odds_ratio"])
                c = v.get("ci", [None, None])
                lo.append(c[0]); hi.append(c[1])
                sig = c[0] is not None and (c[0] > 1 or c[1] < 1)
                cols.append(C1 if "habitat" in k else (C2 if sig else MUTED))
            fig, ax = plt.subplots(figsize=(8.5, 4.6))
            forest(ax, labs, est, lo, hi, cols)
            ax.set_title(f"Adjusted odds ratios, one joint model (n = {joint['genomes']:,} complete cases)",
                         loc="left")
            ax.annotate("stratified by taxonomic distance; every term adjusted for the others",
                        (0.99, 0.02), xycoords="axes fraction", ha="right", fontsize=8, color=MUTED)
            fig.tight_layout()
            pdf.savefig(fig); plt.close(fig)

        # ---------------- page 5: concordance
        if conc and conc.get("matrix"):
            HABS = ["gut", "host_other", "food", "engineered", "marine", "sediment", "freshwater",
                    "soil", "plant", "extreme", "subsurface"]
            M = np.zeros((len(HABS), len(HABS)))
            for k, v in conc["matrix"].items():
                a, b = k.split("|")
                if a in HABS and b in HABS:
                    M[HABS.index(a), HABS.index(b)] = v
            rs = M.sum(axis=1, keepdims=True)
            Mn = np.divide(M, rs, out=np.zeros_like(M), where=rs > 0)
            fig, ax = plt.subplots(figsize=(7.4, 6.4))
            im = ax.imshow(Mn, cmap="Blues", vmin=0, vmax=1)
            ax.set_xticks(range(len(HABS))); ax.set_xticklabels(HABS, rotation=45, ha="right")
            ax.set_yticks(range(len(HABS))); ax.set_yticklabels(HABS)
            ax.set_xlabel("BacDive curated class"); ax.set_ylabel("NCBI keyword class")
            ax.set_title(f"Where the two labellings disagree ({conc['agreement_rate'] * 100:.0f}% agree, "
                         f"n = {conc['both_labelled']:,})", loc="left")
            for i in range(len(HABS)):
                for j in range(len(HABS)):
                    if M[i, j] >= 20:
                        ax.text(j, i, int(M[i, j]), ha="center", va="center", fontsize=7,
                                color="white" if Mn[i, j] > 0.5 else INK)
            fig.colorbar(im, ax=ax, shrink=0.8, label="share of the NCBI class's genomes")
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            fig.tight_layout()
            pdf.savefig(fig); plt.close(fig)

        # ---------------- page 5b: why the envelope test cannot be read at face value
        dec = load(os.path.join(RES, "decompose.json"))
        if dec and "gram" in dec:
            st = dec["gram"]["strata"]
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4))
            x = np.arange(len(DIST))
            rs = [100 * st[s]["same_exch"] / st[s]["same_pairs"] if st[s]["same_pairs"] else np.nan
                  for s in DIST]
            rd = [100 * st[s]["diff_exch"] / st[s]["diff_pairs"] if st[s]["diff_pairs"] else np.nan
                  for s in DIST]
            ax1.plot(x, rs, "-o", color=C1, linewidth=2, markersize=7, markeredgecolor=SURF,
                     markeredgewidth=1.2, label="same envelope")
            ax1.plot(x, rd, "-o", color=C2, linewidth=2, markersize=7, markeredgecolor=SURF,
                     markeredgewidth=1.2, label="different envelope")
            ax1.set_yscale("log")
            yt = [0.001, 0.01, 0.1, 1, 5]
            ax1.set_yticks(yt)
            ax1.set_yticklabels([f"{v:g}" for v in yt])
            ax1.yaxis.set_minor_locator(plt.NullLocator())
            ax1.set_xticks(x); ax1.set_xticklabels([s.replace("same ", "") for s in DIST], rotation=20)
            ax1.set_ylabel("exchanging pairs (%)")
            ax1.set_xlabel("lowest common taxon of the pair")
            ax1.set_title("Exchange rate by envelope match", loc="left", fontsize=10)
            ax1.legend(frameon=False, fontsize=8.5)
            tidy(ax1, "y")

            frac = [100 * st[s]["frac_same"] for s in DIST]
            ax2.bar(x, frac, color=C3, width=0.62, zorder=3)
            for xi, f in zip(x, frac):
                ax2.annotate(f"{f:.0f}%", (xi, f), textcoords="offset points", xytext=(0, 3),
                             ha="center", fontsize=8, color=INK)
            ax2.set_xticks(x); ax2.set_xticklabels([s.replace("same ", "") for s in DIST], rotation=20)
            ax2.set_ylabel("pairs sharing an envelope type (%)")
            ax2.set_xlabel("lowest common taxon of the pair")
            ax2.set_ylim(0, 108)
            ax2.set_title("Why the test is weak: envelope tracks phylum", loc="left", fontsize=10)
            tidy(ax2, "y")
            fig.suptitle("The envelope barrier cannot be tested cleanly on these data",
                         fontsize=12, fontweight="bold", color=INK, y=0.995)
            fig.tight_layout(rect=[0, 0, 1, 0.95])
            pdf.savefig(fig); plt.close(fig)

        # ---------------- page 6: same genomes, two labellings
        if i_n and i_b:
            fig, ax = plt.subplots(figsize=(8.0, 3.4))
            names, est, lo, hi, cols = [], [], [], [], []
            for nm, d, c in ((f"NCBI labels\nn = {i_n['genomes']:,}", i_n, MUTED),
                             (f"BacDive labels\nn = {i_b['genomes']:,}", i_b, C2)):
                ci = (d.get("mh_ci") or {}).get("cross_genus", [None, None])
                names.append(nm); est.append(d["mh_odds_cross_genus"])
                lo.append(ci[0]); hi.append(ci[1]); cols.append(c)
            forest(ax, names, est, lo, hi, cols)
            ax.set_title("Same genomes, two labellings: is the difference the labels or the sample?",
                         loc="left", fontsize=10)
            fig.tight_layout()
            pdf.savefig(fig); plt.close(fig)

    print(f"wrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
