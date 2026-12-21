#!/usr/bin/env python3
"""Generate the parameter-plane criterion (Figure 2) and tornado chart (Figure 4)."""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from model import load_parameters, saturated_equation, stress_bound, thresholds  # noqa: E402


ROOT = HERE.parent
OUTDIR = ROOT / "manuscript" / "latex" / "figure"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.6,
})


def make_region_figure(p: dict[str, float]) -> None:
    T0 = p["sigma0"] / p["mu"]
    K_values = np.linspace(0.25, 0.70, 501)
    boundary = []
    for K in K_values:
        q = dict(p, K=float(K))
        TK = brentq(lambda T: saturated_equation(T, q), 0.0, stress_bound(q))
        boundary.append(float(K) / (TK - T0))
    boundary = np.asarray(boundary)

    fig, ax = plt.subplots(figsize=(6.3, 4.1))
    ymax = 28.0
    ax.fill_between(K_values, 0.0, boundary, color="tab:blue", alpha=0.13, zorder=0)
    ax.fill_between(K_values, boundary, ymax, color="0.90", alpha=0.55, zorder=0)
    ax.plot(K_values, boundary, color="tab:blue", lw=2.0, zorder=2)
    ax.axhline(0.0, color="none")

    q = dict(p)
    TK = brentq(lambda T: saturated_equation(T, q), 0.0, stress_bound(q))
    margin = p["K"] / (p["A1"] * (TK - T0))
    ax.plot([p["K"]], [p["A1"]], "o", ms=7.0, color="tab:red", mec="white", mew=1.2, zorder=5)
    ax.annotate(
        f"baseline $(K,A_1)=({p['K']:.2f},{p['A1']:.1f})$\n"
        f"$K/[A_1(T_K-T_0)]\\approx {margin:.1f}$",
        xy=(p["K"], p["A1"]),
        xytext=(0.295, 6.2),
        fontsize=8.3,
        arrowprops=dict(arrowstyle="->", color="tab:red", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="0.80", lw=0.7),
        zorder=6,
    )
    ax.text(0.475, 15.0, "bistable window", color="tab:blue", ha="center", fontsize=9.2)
    ax.text(0.475, 24.9, "no bistable window", color="0.35", ha="center", fontsize=9.2)
    ax.text(0.275, 23.0, r"$A_1=K/(T_K(K)-T_0)$", color="tab:blue", fontsize=9.0, rotation=-7, rotation_mode="anchor")
    ax.set_xlim(float(K_values[0]), float(K_values[-1]))
    ax.set_ylim(0.0, ymax)
    ax.set_xlabel(r"Saturation cover $K$")
    ax.set_ylabel(r"Threshold slope $A_1$")
    ax.set_title(r"Bistability criterion $K>A_1(T_K-T_0)$", fontsize=10)
    ax.grid(alpha=0.16, lw=0.55)
    fig.tight_layout()
    fig.savefig(OUTDIR / "Figure_2.pdf", bbox_inches="tight")
    plt.close(fig)


def make_tornado_figure() -> None:
    # Values from Table 3 (R_deg / R_rec under -10% and +10% changes).
    base = (36.0, 55.0)
    rows = {
        "rho": ((36.0, 55.0), (36.0, 55.0)),
        "A_0": ((44.6, 63.6), (27.4, 46.4)),
        "A_1": ((21.6, 40.9), (50.4, 69.1)),
        "A_2": ((40.0, 61.1), (32.7, 50.0)),
        "K": ((37.9, 55.0), (34.1, 55.0)),
        "sigma_0": ((19.8, 40.9), (52.0, 69.1)),
        "a": ((42.3, 55.0), (29.5, 55.0)),
        "gamma": ((34.0, 55.0), (37.9, 55.0)),
        "eta": ((29.3, 55.0), (42.6, 55.0)),
        "mu": ((54.4, 70.7), (21.2, 42.1)),
    }
    pretty = {
        "rho": r"$\rho$", "A_0": r"$A_0$", "A_1": r"$A_1$", "A_2": r"$A_2$",
        "K": r"$K$", "sigma_0": r"$\sigma_0$", "a": r"$a$",
        "gamma": r"$\gamma$", "eta": r"$\eta$", "mu": r"$\mu$",
    }
    order = sorted(
        rows,
        key=lambda key: max(
            abs(rows[key][0][0] - base[0]), abs(rows[key][0][1] - base[1]),
            abs(rows[key][1][0] - base[0]), abs(rows[key][1][1] - base[1]),
        ),
    )
    y = np.arange(len(order))

    fig, axes = plt.subplots(1, 2, figsize=(6.8, 4.25), sharey=True)
    for j, title in enumerate((r"(a) Degradation threshold $R_{\mathrm{deg}}$", r"(b) Recovery threshold $R_{\mathrm{rec}}$")):
        ax = axes[j]
        neg = np.array([rows[key][0][j] - base[j] for key in order])
        pos = np.array([rows[key][1][j] - base[j] for key in order])
        ax.barh(y, neg, height=0.62, color="#3b82c4", label=r"$-10\%$", zorder=2)
        ax.barh(y, pos, height=0.62, color="#e38b3a", label=r"$+10\%$", zorder=2)
        ax.axvline(0.0, color="0.28", lw=0.9, zorder=3)
        ax.set_title(title, fontsize=9.8)
        ax.set_xlabel(r"Change in threshold (mm yr$^{-1}$)")
        ax.set_xlim(-20.5, 20.5)
        ax.set_xticks([-20, -10, 0, 10, 20])
        ax.grid(axis="x", alpha=0.18, lw=0.55)
        ax.legend(loc="lower right", frameon=False, fontsize=7.8)
        ax.tick_params(axis="y", length=0)
        ax.set_yticks(y)
    axes[0].set_yticklabels([pretty[key] for key in order])
    axes[0].tick_params(axis="y", labelleft=True)
    fig.tight_layout()
    fig.savefig(OUTDIR / "Figure_4.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    p = load_parameters()
    print("Thresholds:", thresholds(p))
    make_region_figure(p)
    make_tornado_figure()
    print("Wrote", OUTDIR / "Figure_2.pdf")
    print("Wrote", OUTDIR / "Figure_4.pdf")


if __name__ == "__main__":
    main()
