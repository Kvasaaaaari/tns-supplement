#!/usr/bin/env python3
"""Render the nla-02 figures from the checks output.

    python3 checks/nla/02-figures.py

Inputs:  checks/output/nla/02-unit-ball.csv  (written by checks/nla/02-svd.jl)
Outputs: docs/figures/svd-unit-ball.png
         docs/figures/truncation-weight-vs-amplitude.png

The numbers in the second figure are the ones measured in section 5 of
checks/output/nla/02-svd.txt: a discarded weight w produces the amplitude error
sqrt(w).
"""

import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIG = os.path.join(ROOT, "docs", "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 220,
    }
)


def unit_ball():
    path = os.path.join(ROOT, "checks", "output", "nla", "02-unit-ball.csv")
    rows = list(csv.DictReader(open(path)))
    px = np.array([float(r["px"]) for r in rows])
    py = np.array([float(r["py"]) for r in rows])
    v1 = np.array([float(rows[0]["v1x"]), float(rows[0]["v1y"])])
    v2 = np.array([float(rows[0]["v2x"]), float(rows[0]["v2y"])])
    a1 = np.array([float(rows[0]["ax1x"]), float(rows[0]["ax1y"])])
    a2 = np.array([float(rows[0]["ax2x"]), float(rows[0]["ax2y"])])

    fig, ax = plt.subplots(figsize=(4.4, 4.0))
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), "--", color="0.55", lw=1.0, label="unit circle")
    ax.plot(px, py, color="#1f5fa8", lw=1.8, label=r"image $B(S^1)$")
    for a, lab, col, off in ((a1, r"$\sigma_1 u_1$", "#b8442e", (10, 4)),
                             (a2, r"$\sigma_2 u_2$", "#b8442e", (14, -14))):
        ax.annotate("", xy=a, xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.4))
        ax.annotate(lab, xy=a, xytext=off,
                    textcoords="offset points", color=col, fontsize=10)
    for v, lab in ((v1, r"$v_1$"), (v2, r"$v_2$")):
        ax.plot(*v, "o", ms=4, color="0.25")
        ax.annotate("", xy=v, xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color="0.25", lw=0.9, ls=":"))
        ax.annotate(lab, xy=v, xytext=(6, 10), textcoords="offset points",
                    color="0.25", fontsize=10)
    ax.set_aspect("equal")
    ax.set_xlim(-2.4, 2.6)
    ax.set_ylim(-2.2, 2.4)
    ax.axhline(0, color="0.85", lw=0.7, zorder=0)
    ax.axvline(0, color="0.85", lw=0.7, zorder=0)
    ax.set_xlabel(r"$x_1$")
    ax.set_ylabel(r"$x_2$")
    ax.legend(frameon=False, loc="lower left", fontsize=8)
    ax.set_title(r"$B$ (upper triangular): $\sigma_1=%.3f$, $\sigma_2=%.3f$"
                 % (np.linalg.norm(a1), np.linalg.norm(a2)), fontsize=9)
    fig.tight_layout()
    out = os.path.join(FIG, "svd-unit-ball.png")
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out)


def weight_amplitude():
    sigma = np.logspace(-1, -8, 200)
    weight = sigma**2
    cutoff = 1e-10
    root = np.sqrt(cutoff)

    fig, ax = plt.subplots(figsize=(5.4, 3.9))
    ax.loglog(sigma, weight, color="#1f5fa8", lw=1.8,
              label=r"discarded weight $\sigma^2$ (the code's cutoff)")
    ax.loglog(sigma, sigma, color="#b8442e", lw=1.8,
              label=r"amplitude error $\sigma$ (the state error)")
    ax.axhline(cutoff, color="0.3", lw=1.0, ls="--")
    ax.axvline(root, color="0.3", lw=1.0, ls=":")
    ax.annotate(r"cutoff $=10^{-10}$", xy=(1.3e-8, cutoff), xytext=(6, 4),
                textcoords="offset points", color="0.3", fontsize=8, ha="left")
    ax.annotate(r"$\sigma_{\min}$ kept $=\sqrt{\mathrm{cutoff}}=10^{-5}$",
                xy=(root, cutoff), xytext=(3e-4, 2e-12), fontsize=8, color="0.3",
                arrowprops=dict(arrowstyle="-|>", color="0.3", lw=0.8,
                                shrinkA=2, shrinkB=2))
    ax.fill_betweenx([1e-18, 1e0], 1e-8, root, color="0.93", zorder=0)
    ax.text(1.6e-8, 1e-17, "discarded", fontsize=8, color="0.40")
    ax.text(4e-5, 1e-17, "kept", fontsize=8, color="0.40")
    ax.set_xlim(1e-8, 1e-1)
    ax.set_ylim(1e-18, 1e0)
    ax.set_xlabel(r"singular value $\sigma$ (relative to the local scale)")
    ax.set_ylabel("weight / amplitude")
    ax.legend(frameon=False, loc="upper left", fontsize=7.5)
    ax.set_title("cutoff is a weight, so the amplitude threshold is its square root",
                 fontsize=9)
    fig.tight_layout()
    out = os.path.join(FIG, "truncation-weight-vs-amplitude.png")
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    unit_ball()
    weight_amplitude()
