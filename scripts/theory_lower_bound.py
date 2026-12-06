#!/usr/bin/env python3
"""Lower bound on the containment variance of any probe sketch (Theorem 5 and Proposition 16 of aif_theory.pdf).

Model (Section 11 of the report): reference and query are sets with independent memberships; the sketch has
beta bits per reference element; each query element is probed and its response depends only on its own
membership (ideal hashing). The per-element Fisher information about theta is then bounded by the KL budget,
pointwise in the likelihood ratio t = p1/p0:

    J*(theta) = 1 / (ln2 theta (1-theta)) * min_t phi(t) (1 - theta + theta t) / (t - 1)^2,   phi(t) = t ln t - t + 1

and, at a finite budget, by the least concave majorant of the binary-response frontier (joint range of two
f-divergences; Harremoes and Vajda 2011). Compared here with the ideal filter (members always hit, cost
log2(1/eps) bits), the best single Bloom tier and aif's two tiers (results_theory/numbers.json, Table 6).

Writes results_theory/lower_bound.json, report_theory/gen/tab_lower.tbl and report_theory/figs/fig_lower.{eps,png}.

Usage: /usr/bin/python3 -I scripts/theory_lower_bound.py   (after scripts/theory_numbers.py)
"""
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize_scalar

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theory_numbers as tn  # noqa: E402

LN2 = math.log(2)
BETA = tn.BUDGET
Q_GENOME = 1e-5          # a 5 Mbp reference among the 4^20/2 canonical 20-mers is q = 9e-6
RES, GEN = tn.RES, tn.GEN
FIG = os.path.join(tn.ROOT, "report_theory", "figs")


# ---------------------------------------------------------------- pointwise bound (Theorem 5)
def g_q(t, q):
    """normalised integrand of D(P1 || q P1 + (1-q) P0) in nats; q = 0 gives phi(t) = t ln t - t + 1"""
    if q == 0:
        return t * math.log(t) - t + 1
    return t * math.log(t / (q * t + 1 - q)) - (1 - q) * (t - 1)


def psi(t, th):
    """integrand of the Fisher information about theta: (t - 1)^2 / (1 - theta + theta t)"""
    return (t - 1) ** 2 / (1 - th + th * t)


def jstar(th, q=0.0):
    """J*(theta) and the minimising likelihood ratio t*"""
    def f(u):
        t = math.exp(u)
        return g_q(t, q) / psi(t, th)
    best = ((1 - q) / 2, 1.0)                      # the limit t -> 1
    for lo, hi in ((-60.0, -1e-5), (1e-5, 45.0)):
        us = np.linspace(lo, hi, 6001)
        v = np.array([f(u) for u in us])
        i = int(np.argmin(v))
        r = minimize_scalar(f, bounds=(us[max(i - 1, 0)], us[min(i + 1, len(us) - 1)]), method="bounded",
                            options={"xatol": 1e-11})
        if r.fun < best[0]:
            best = (float(r.fun), math.exp(r.x))
    return best[0] / (LN2 * th * (1 - th)), best[1]


# ---------------------------------------------------------------- binary responses (Proposition 16)
def d_bits(a, b, q=0.0):
    m1 = q * a + (1 - q) * b
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = np.where(a > 0, a * np.log2(np.where(a > 0, a, 1.0) / m1), 0.0)
        t0 = np.where(a < 1, (1 - a) * np.log2(np.where(a < 1, 1 - a, 1.0) / (1 - m1)), 0.0)
    return t1 + t0


def fisher(a, b, th):
    pi = th * a + (1 - th) * b
    return (a - b) ** 2 / (pi * (1 - pi))


def channel_grid(n=1400):
    x = np.concatenate([np.linspace(-28, -6, 400), np.linspace(-6, 6, n), np.linspace(6, 28, 400)])
    p = np.concatenate([1 / (1 + np.exp(-x)), [1.0]])
    A, B = np.meshgrid(p, p, indexing="ij")
    m = (A - B) > 1e-7                                # relabelling the two answers maps a < b to a > b
    return A[m], B[m]


GRID_A, GRID_B = channel_grid()


def envelope(th, beta, q=0.0):
    """least concave majorant of max{F : D <= d} over binary responses, at d = beta; and the hull vertices used"""
    D = d_bits(GRID_A, GRID_B, q)
    F = fisher(GRID_A, GRID_B, th)
    ok = np.isfinite(D) & np.isfinite(F) & (D < 30)
    D, F, a, b = D[ok], F[ok], GRID_A[ok], GRID_B[ok]
    o = np.lexsort((-F, D))
    D, F, a, b = D[o], F[o], a[o], b[o]
    hull = [(0.0, 0.0, None, None)]
    for x, y, aa, bb in zip(D, F, a, b):
        if y <= hull[-1][1]:
            continue                                   # dominated: more bits, no more information
        while len(hull) >= 2:
            (x1, y1, _, _), (x2, y2, _, _) = hull[-2], hull[-1]
            if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) >= 0:
                hull.pop()
            else:
                break
        hull.append((float(x), float(y), float(aa), float(bb)))
    xs = np.array([h[0] for h in hull])
    ys = np.array([h[1] for h in hull])
    j = int(np.searchsorted(xs, beta))
    lo, hi = hull[max(j - 1, 0)], hull[min(j, len(hull) - 1)]
    return float(np.interp(beta, xs, ys)), lo, hi


def j_lb(th, beta, q=0.0):
    phi, lo, hi = envelope(th, beta, q)
    return beta * (1 / (th * (1 - th) * phi) - 1), lo, hi


# ---------------------------------------------------------------- designs
def j_ideal_filter(th, beta=None):
    """members always hit, non-members with eps, log2(1/eps) bits per stored element; (11) with the ideal cost.
    beta=None: the limit of a small budget (s -> 0); otherwise the selection rate s = beta / c is at most 1."""
    best = (1e300, None)
    for le in np.linspace(math.log(1e-15), math.log(1 - 1e-9), 60000):
        e = math.exp(le)
        c = math.log2(1 / e)
        s = 0.0 if beta is None else beta / c
        if s > 1:
            continue
        J = c * (th * (1 - th) * (1 - s) + (1 - th) * e / (1 - e)) / (th * (1 - th))
        if J < best[0]:
            best = (J, e)
    return best


def j_bloom_best(th):
    """best single Bloom tier at BETA (as Table 6, spurious rate included)"""
    best = (1e300, None)
    for le in np.linspace(math.log(1e-5), math.log(0.95), 1200):
        e = math.exp(le)
        c = tn.c_bf(e)
        st = BETA / c
        if st >= 1:
            continue
        ep = e + tn.SIGMA - e * tn.SIGMA
        J = c * tn.v_tier(th, st, ep) / (th * (1 - th))
        if J < best[0]:
            best = (J, e)
    return best


def j_aif(th, s, epsp):
    vc = 1.0 / sum(st / tn.v_tier(th, st, e) for st, e in zip(s, epsp))
    return vc * BETA / (th * (1 - th))


def main():
    N = json.load(open(os.path.join(RES, "numbers.json")))
    lay = tn.layout()
    s = [t["s"] for t in lay]
    epsp = tn.tier_eps(lay)
    R = {"beta": BETA, "q_genome": Q_GENOME, "rows": [], "curve": [], "asymptotics": {}}

    for h in N["hedge"]:
        th = h["theta"]
        js, ts = jstar(th)
        jsq, _ = jstar(th, Q_GENOME)
        jl, lo, hi = j_lb(th, BETA)
        jf0, ef0 = j_ideal_filter(th)
        jf, ef = j_ideal_filter(th, BETA)
        R["rows"].append({"ani": h["ani"], "theta": th, "J_star": js, "t_star": ts, "J_star_q": jsq,
                          "J_lb": jl, "hull_lo": lo, "hull_hi": hi,
                          "J_filter0": jf0, "eps_filter0": ef0, "J_filter": jf, "eps_filter": ef,
                          "J_bloom": h["J_best"], "eps_bloom": h["eps_best"], "J_aif": h["J_hedge"],
                          "J_fmh": h["J_fmh"], "aif_over_lb": h["J_hedge"] / jl,
                          "filter_over_lb": jf / jl, "bloom_over_filter": h["J_best"] / jf,
                          "aif_over_bloom": h["J_hedge"] / h["J_best"]})
        r = R["rows"][-1]
        print(f"ANI {100 * th ** (1 / tn.K):5.1f}  J*={js:6.3f} (q {jsq:6.3f}) t*={ts:9.3g} | J_LB={jl:6.3f} "
              f"[{lo[2]},{lo[3]}]-[{hi[2]},{hi[3]}] | filter {jf0:6.3f}/{jf:6.3f}@{ef:.3g} | Bloom {h['J_best']:6.2f} "
              f"| aif {h['J_hedge']:6.2f} | aif/LB {r['aif_over_lb']:.2f}")

    # curves for the figure
    for a in np.linspace(0.80, 0.999, 120):
        th = a ** tn.K
        R["curve"].append({"ani": a, "J_star": jstar(th)[0], "J_lb": j_lb(th, BETA)[0],
                           "J_filter": j_ideal_filter(th, BETA)[0], "J_bloom": j_bloom_best(th)[0],
                           "J_aif": j_aif(th, s, epsp)})

    # asymptotics: theta -> 1 gives 1/(theta ln2); theta -> 0 gives log2(1/theta) + log2 ln(1/theta) + o(1)
    for th in (0.9, 0.99):
        R["asymptotics"][f"high_{th}"] = {"J_star": jstar(th)[0], "one_over_theta_ln2": 1 / (th * LN2)}
    for th in (1e-2, 1e-4, 1e-6, 1e-9):
        L = math.log(1 / th)
        R["asymptotics"][f"low_{th:g}"] = {"J_star": jstar(th)[0], "lead": math.log2(1 / th) + math.log2(L),
                                           "J_filter0": j_ideal_filter(th)[0]}
    print(json.dumps(R["asymptotics"], indent=1))

    # check of Theorem 5 on random responses with 2-6 outcomes: F theta (1-theta) J* / D must not exceed 1
    rng = np.random.default_rng(20261206)
    R["random_channels"] = []
    for th in (0.0115, 0.122, 0.358, 0.818, 0.98):
        js = jstar(th)[0]
        worst, ntested = 0.0, 0
        for _ in range(200000):
            m = int(rng.integers(2, 7))
            p1 = rng.dirichlet(np.ones(m) * rng.uniform(0.05, 2))
            p0 = rng.dirichlet(np.ones(m) * rng.uniform(0.05, 2))
            if rng.random() < 0.3:
                p1 = 0.999 * p0 + 0.001 * p1                 # weak responses
            with np.errstate(all="ignore"):
                F = float(np.sum((p1 - p0) ** 2 / (th * p1 + (1 - th) * p0)))
                D = float(np.sum(np.where(p1 > 0, p1 * np.log2(p1 / p0), 0.0)))
            if np.isfinite(D) and D > 1e-12:
                ntested += 1
                worst = max(worst, F * th * (1 - th) * js / D)
        R["random_channels"].append({"theta": th, "tested": ntested, "max_ratio": worst})
        print(f"random responses, theta={th}: {ntested} tested, max F th(1-th) J*/D = {worst:.6f}")
    assert all(r["max_ratio"] <= 1 + 1e-9 for r in R["random_channels"])

    json.dump(R, open(os.path.join(RES, "lower_bound.json"), "w"), indent=1)

    rows = [f"{100 * r['ani']:.1f}@{r['theta']:.3g}@{r['J_star']:.2f}@{r['J_filter0']:.2f}@{r['J_lb']:.2f}"
            f"@{r['J_filter']:.2f}@{r['J_bloom']:.2f}@{r['J_aif']:.1f}@{r['aif_over_lb']:.1f}" for r in R["rows"]]
    lines = [".TS", "center box tab(@);", "c c | c s | c s s s s", "c c | c c | c c c c c",
             "n n | n n | n n n n n.",
             "ANI@$theta = a sup k$@small budget ($beta -> 0$)@$beta$ = 0.88 bits per base",
             "(%)@@bound $J sup *$@ideal filter@bound@ideal filter@Bloom tier@aif@aif \\(di bound", "_"] + rows + [".TE"]
    open(os.path.join(GEN, "tab_lower.tbl"), "w").write("\n".join(lines) + "\n")

    # ---- figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    INK2, GRIDC = "#52514e", "#d9d8d4"
    plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.edgecolor": INK2, "axes.linewidth": 0.6,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK2,
                         "legend.frameon": False})
    C = R["curve"]
    x = [100 * c["ani"] for c in C]
    fig, ax = plt.subplots(figsize=(6.2, 2.9))
    series = [("J_aif", "aif, two tiers", "#eb6834", "-", 1.6),
              ("J_bloom", "best single Bloom tier", "#2a78d6", "-", 1.3),
              ("J_filter", "ideal filter, best FPR", "#86b6ef", "-", 1.3),
              ("J_lb", "lower bound (Proposition 16)", "#2b2a28", "-", 1.6)]
    for key, lab, col, ls, lw in series:
        ax.plot(x, [c[key] for c in C], color=col, ls=ls, lw=lw, label=lab)
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 5, 10, 20])
    ax.set_yticklabels(["1", "2", "5", "10", "20"])
    ax.minorticks_off()
    ax.set_xlim(80, 100)
    ax.set_xticks([80, 85, 90, 95, 100])
    ax.set_xlabel("ANI (%)")
    ax.set_ylabel("$J$ at 0.88 bits per base (lower is better)")
    ax.grid(True, color=GRIDC, lw=0.4)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(loc="lower left", fontsize=7.5)
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, "fig_lower.eps"))
    plt.close(fig)
    print("wrote", os.path.join(RES, "lower_bound.json"), os.path.join(GEN, "tab_lower.tbl"),
          os.path.join(FIG, "fig_lower.eps"))


if __name__ == "__main__":
    main()
