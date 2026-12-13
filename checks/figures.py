#!/usr/bin/env python3
"""Render the analytic figures of Chapters 6, 12 and A1 (no checks transcript needed).

    python3 checks/figures.py

Outputs: docs/figures/projected-local-problem.png      (Chapter 6, §3)
         docs/figures/nonabelian-rayleigh-range.png     (Chapter 12, §3)
         docs/figures/stability-functions.png           (Chapter A1, §1.2)
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.environ.get("FIG_DIR", os.path.join(ROOT, "docs", "figures"))
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 220})

GREY, BLUE, ORANGE, GREEN, RED = "#6b6b6b", "#2f6db5", "#d9822b", "#3a8a4a", "#b83a3a"


def pade_diag(s, z):
    """Diagonal Pade polynomial P_s(z) of Chapter A1, Eq. (7)."""
    from math import factorial

    return sum(factorial(2 * s - k) * factorial(s) / (factorial(2 * s) * factorial(s - k) * factorial(k)) * z**k
               for k in range(s + 1))


def stability_functions():
    z = np.logspace(-2, 3, 600)
    gl = {s: pade_diag(s, -z) / pade_diag(s, z) for s in (1, 2, 4)}
    # Chapter A1, §1.2 table: R_1(10) = -0.6667, R_2(100) = 0.8869, R_4(10) = 0.0220, R_4(100) = 0.6704.
    for s, zz, want in ((1, 10.0, -0.6667), (2, 100.0, 0.8869), (4, 10.0, 0.0220), (4, 100.0, 0.6704)):
        got = pade_diag(s, -zz) / pade_diag(s, zz)
        assert abs(got - want) < 6e-5, (s, zz, got, want)
    curves = [
        (r"exact $e^{-z}$", np.exp(-z), "k", "-"),
        (r"Heun $1-z+z^2/2$", np.abs(1 - z + z**2 / 2), RED, "--"),
        (r"GL $s=1$ (trapezoid), $[1/1]$", np.abs(gl[1]), BLUE, "-"),
        (r"GL $s=2$, $[2/2]$", np.abs(gl[2]), BLUE, "--"),
        (r"GL $s=4$, $[4/4]$", np.abs(gl[4]), BLUE, ":"),
        (r"Radau IIA $s=2$, $[1/2]$", np.abs((1 - z / 3) / (1 + 2 * z / 3 + z**2 / 6)), GREEN, "--"),
        (r"Radau IIA $s=3$, $[2/3]$", np.abs((1 - 2 * z / 5 + z**2 / 20) / (1 + 3 * z / 5 + 3 * z**2 / 20 + z**3 / 60)), GREEN, ":"),
    ]
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    for label, y, c, ls in curves:
        ax.loglog(z, np.maximum(y, 1e-14), color=c, ls=ls, lw=1.4, label=label)
    ax.axhline(1, color=GREY, lw=0.6)
    ax.set_ylim(1e-12, 1e3)
    ax.set_xlabel(r"$z=h(\lambda-s)$")
    ax.set_ylabel(r"$|R(z)|$ per step")
    ax.legend(frameon=False, fontsize=7, loc="lower left")
    ax.annotate("Gauss–Legendre: $|R|\\to 1$", xy=(500, 0.9), xytext=(15, 1e-1), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.annotate("Radau IIA: $|R|\\to 0$", xy=(500, 4e-3), xytext=(25, 1e-6), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "stability-functions.png"))
    plt.close(fig)


def projected_local_problem():
    fig, ax = plt.subplots(figsize=(6.0, 2.6))
    ax.set_axis_off()
    n, i = 7, 3
    xs = np.arange(n)
    for row, y in (("bra", 2.0), ("mpo", 1.0), ("ket", 0.0)):
        ax.plot([xs[0], xs[-1]], [y, y], color=GREY, lw=1, zorder=0)
    for k in xs:
        ax.plot([k, k], [0, 2], color=GREY, lw=0.6, zorder=0)
        ax.add_patch(FancyBboxPatch((k - 0.17, 0.83), 0.34, 0.34, boxstyle="round,pad=0.02", fc="white", ec="k", lw=0.8))
        for y in (0.0, 2.0):
            if k in (i, i + 1):
                continue
            fc = BLUE if k < i else ORANGE
            ax.add_patch(Circle((k, y), 0.16, fc=fc, ec="k", lw=0.6, alpha=0.85))
    ax.add_patch(FancyBboxPatch((i - 0.3, -0.25), 1.6, 0.5, boxstyle="round,pad=0.03", fc=GREEN, ec="k", lw=0.8, alpha=0.9))
    ax.text(i + 0.5, 0.0, r"$\theta$", ha="center", va="center", fontsize=10, color="white")
    ax.add_patch(FancyBboxPatch((i - 0.3, 1.75), 1.6, 0.5, boxstyle="round,pad=0.03", fc="white", ec=GREEN, lw=1.2, ls="--"))
    ax.text(i + 0.5, 2.0, r"$\delta\theta^*$", ha="center", va="center", fontsize=9, color=GREEN)
    ax.add_patch(FancyBboxPatch((-0.35, -0.4), i - 0.3 + 0.35 - 0.1, 2.8, boxstyle="round,pad=0.02", fc="none", ec=BLUE, lw=1.2))
    ax.add_patch(FancyBboxPatch((i + 1.45, -0.4), n - 1 + 0.35 - (i + 1.45), 2.8, boxstyle="round,pad=0.02", fc="none", ec=ORANGE, lw=1.2))
    ax.text((i - 1) / 2, 2.65, r"left environment $L_{i-1}$ (left-isometric)", ha="center", fontsize=7.5, color=BLUE)
    ax.text((i + 1.45 + n - 0.65) / 2, 2.65, r"right environment $R_{i+2}$ (right-isometric)", ha="center", fontsize=7.5, color=ORANGE)
    ax.text(n - 0.2, 1.0, r"MPO $\hat A$", va="center", fontsize=8)
    ax.text(n - 0.2, 0.0, "ket", va="center", fontsize=8)
    ax.text(n - 0.2, 2.0, "bra", va="center", fontsize=8)
    ax.text(i + 0.5, -0.75, r"$(P_i^*\hat A P_i)\,\theta = P_i^*|b\rangle$, dimension $\chi_{i-1}d^2\chi_{i+1}$", ha="center", fontsize=8)
    ax.set_xlim(-0.6, n + 0.6)
    ax.set_ylim(-1.0, 3.0)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "projected-local-problem.png"))
    plt.close(fig)


def nonabelian_rayleigh_range():
    Ht = np.array([[0.0, 0.75], [0.25, -0.5]])
    lam = np.sort(np.linalg.eigvals(Ht).real)
    sym = np.linalg.eigvalsh((Ht + Ht.T) / 2)
    c = lam.mean()
    a = (sym[1] - sym[0]) / 2
    b = np.sqrt(a**2 - ((lam[1] - lam[0]) / 2) ** 2)
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    ax.add_patch(Ellipse((c, 0), 2 * a, 2 * b, fc=RED, alpha=0.15, ec=RED, lw=1.0))
    ax.plot([lam[0], lam[1]], [0, 0], color=BLUE, lw=4, solid_capstyle="butt",
            label=r"Rayleigh quotients in the metric (3): $[-\frac{3}{4},\frac{1}{4}]$")
    ax.plot(lam, [0, 0], "o", color="k", ms=5, label=r"spectrum $\{-\frac{3}{4},\frac{1}{4}\}$")
    ax.plot([sym[0], sym[1]], [-0.33, -0.33], color=RED, lw=2,
            label=r"unweighted real range $[\frac{-1-\sqrt{5}}{4},\frac{-1+\sqrt{5}}{4}]$")
    ax.axvline(-0.75, color=GREY, lw=0.6, ls=":")
    ax.text(-0.76, 0.3, "true ground\nenergy", ha="right", fontsize=7, color=GREY)
    ax.text(c, b + 0.03, r"numerical range of $H_\theta$ (unweighted inner product)", ha="center", fontsize=7, color=RED)
    ax.set_xlim(-1.0, 0.5)
    ax.set_ylim(-0.45, 0.45)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("energy")
    ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "nonabelian-rayleigh-range.png"))
    plt.close(fig)


if __name__ == "__main__":
    stability_functions()
    projected_local_problem()
    nonabelian_rayleigh_range()
    print("wrote 3 figures to", FIG)
