#!/usr/bin/env python3
"""Generate publication-grade 300-DPI figures using 50-digit mpmath exact values."""

import os
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

mp.mp.dps = 50

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAPER_DIR = os.path.join(ROOT, "paper")
os.makedirs(PAPER_DIR, exist_ok=True)


def entropy_bits_mp(probs):
    ln2 = mp.log(2)
    s = mp.mpf("0")
    for p in probs:
        if p > 0:
            s -= p * mp.log(p) / ln2
    return float(s)


def make_fig1_atlas():
    fig, ax = plt.subplots(figsize=(8.6, 5.2), dpi=300)

    # Color map (colorblind-friendly, high contrast)
    colors = {
        "r0_dft": "#1f77b4",            # blue
        "conj_m": "#2ca02c",            # green
        "multiblock_proved": "#17becf", # teal
        "permitted_other": "#d9d0b8",   # warm sand/neutral (unresolved by presented criteria)
        "forbid_r1": "#ff7f0e",         # orange
        "forbid_top_band": "#d62728",   # red
        "forbid_intermediate": "#8c1d40", # deep crimson
    }

    for d in range(2, 13):
        for N in range(d, d * d + 1):
            q, r = divmod(N, d)
            gap = (d - q) * r - d if r >= 1 else 0
            if r == 0:
                cat = "r0_dft"
            elif gap < 0:
                if r == 1:
                    cat = "forbid_r1"
                elif q == d - 1:
                    cat = "forbid_top_band"
                else:
                    cat = "forbid_intermediate"
            else:
                if q == 1:
                    cat = "conj_m"
                elif (2 <= r <= d - 2 and q <= min(r - 1, d - r)) or (q == 2 and r == 2 and d >= 4):
                    cat = "multiblock_proved"
                else:
                    cat = "permitted_other"
            # Plot normalized coordinate x = (N - d) / (d^2 - d) or raw (q, r) -> plot (N/d, d)!
            # Actually plotting x = N/d in [1, d] and y = d gives crystal-clear alignment of bands!
            x = N / float(d)
            w = 0.86 / float(d)
            rect = mpatches.Rectangle(
                (x - w / 2.0, d - 0.38),
                w,
                0.76,
                facecolor=colors[cat],
                edgecolor="#333333",
                linewidth=0.35,
            )
            ax.add_patch(rect)

    # Mark Theorem 4 boundary-separation witnesses where lambda_0 = d/N holds despite Schur-min obstruction!
    sep_pts = [(3, 7), (4, 14), (6, 33), (8, 60), (10, 95), (12, 138)]
    for d, N in sep_pts:
        ax.plot(N / float(d), d, marker="*", markersize=7.5, color="#ffd700", markeredgecolor="#111111", markeredgewidth=0.6, zorder=5)

    ax.set_xlim(0.85, 12.25)
    ax.set_ylim(1.3, 12.8)
    ax.set_yticks(range(2, 13))
    ax.set_xlabel(r"Normalized message count $N / d$ (integer $N \in [d, d^2]$)", fontsize=10.5)
    ax.set_ylabel(r"Local Hilbert-space dimension $d$", fontsize=10.5)
    ax.set_title(r"Partial $(d, N)$ Classification Atlas of Schur-Minimal States $|\psi_{d, N}^{\mathrm{min}}\rangle$ ($2 \leq d \leq 12$)", fontsize=11.3, pad=10)
    ax.grid(axis="x", linestyle="--", alpha=0.35, linewidth=0.6)

    legend_handles = [
        mpatches.Patch(facecolor=colors["conj_m"], edgecolor="#333333", label=r"Conjecture M proved ($q=1, r \geq 2$; Thm. 2)"),
        mpatches.Patch(facecolor=colors["r0_dft"], edgecolor="#333333", label=r"Exact DFT multiples ($r=0$; Thm. 4(b))"),
        mpatches.Patch(facecolor=colors["multiblock_proved"], edgecolor="#333333", label=r"Multi-block proved ($q \geq 2$; Thm. 4(b))"),
        mpatches.Patch(facecolor=colors["permitted_other"], edgecolor="#333333", label=r"Unresolved by presented criteria; $(d-q)r \geq d$"),
        mpatches.Patch(facecolor=colors["forbid_r1"], edgecolor="#333333", label=r"Forbidden $r=1$ ($N=qd+1$; Thm. 3(b))"),
        mpatches.Patch(facecolor=colors["forbid_top_band"], edgecolor="#333333", label=r"Forbidden top band ($q=d-1, r \geq 2$; Thm. 3(b))"),
        mpatches.Patch(facecolor=colors["forbid_intermediate"], edgecolor="#333333", label=r"Intermediate forbidden ($r \geq 2, q \leq d-2$; Thm. 3(b))"),
        plt.Line2D([0], [0], marker="*", color="w", label=r"$\lambda_0 = d/N$ separation witness (Thm. 5)", markerfacecolor="#ffd700", markeredgecolor="#111111", markersize=9),
    ]
    ax.legend(handles=legend_handles, loc="lower right", fontsize=7.6, framealpha=0.95, edgecolor="#cccccc")
    fig.tight_layout()
    out = os.path.join(PAPER_DIR, "fig1_phase_diagram.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig2_entropy():
    fig, ax = plt.subplots(figsize=(7.8, 4.8), dpi=300)
    dims = [3, 4, 5, 6, 8, 12]
    palette = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]
    markers = ["o", "s", "^", "D", "v", "P"]

    # Continuous exact Conjecture M master curve h_2(1/x) for x = K/d in (1, 2]
    x_grid = np.linspace(1.08, 2.0, 200)
    y_master = [entropy_bits_mp([mp.mpf("1") / mp.mpf(str(x)), mp.mpf("1") - mp.mpf("1") / mp.mpf(str(x))]) for x in x_grid]
    y_cap = [float(mp.log(mp.mpf(str(x))) / mp.log(2)) for x in x_grid]

    ax.plot(x_grid, y_master, linestyle="-", linewidth=1.6, color="#222222", alpha=0.85, label=r"Exact master curve $h_2(d/K)$", zorder=2)
    ax.plot(x_grid, y_cap, linestyle=":", linewidth=1.6, color="#555555", label=r"Holevo lower bound $\log_2(K/d)$", zorder=2)
    ax.fill_between(x_grid, y_cap, y_master, color="#1f77b4", alpha=0.08, label=r"Deterministic coding gap")
    ax.axhline(1.0, color="#888888", linestyle="-.", linewidth=0.95, label=r"$1$ ebit threshold", zorder=1)

    for d, col, mk in zip(dims, palette, markers):
        xs = []
        ys = []
        for j in range(2, d + 1):
            K = d + j
            xs.append(K / float(d))
            ys.append(entropy_bits_mp([mp.mpf(d) / K, mp.mpf(j) / K]))
        ax.scatter(xs, ys, marker=mk, s=36, color=col, edgecolor="#111111", linewidths=0.45, label=rf"$d = {d}$", zorder=4)

    ax.set_xlim(1.05, 2.05)
    ax.set_ylim(0.15, 1.08)
    ax.set_xlabel(r"Normalized message count $K / d = 1 + j / d$ ($j \in \{2, \dots, d\}$)", fontsize=10.5)
    ax.set_ylabel(r"Minimal entanglement entropy $E(|\psi_{d, K}\rangle)$ (bits)", fontsize=10.5)
    ax.set_title(r"Conjecture M Minimal Entanglement Frontier (Theorem 2)", fontsize=11.5, pad=10)
    ax.grid(True, linestyle="--", alpha=0.35, linewidth=0.6)
    ax.legend(loc="lower right", fontsize=8.3, ncol=2, framealpha=0.95, edgecolor="#cccccc")
    fig.tight_layout()
    out = os.path.join(PAPER_DIR, "fig2_entropy_frontier.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    make_fig1_atlas()
    make_fig2_entropy()
