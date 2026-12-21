#!/usr/bin/env python3
"""Equilibria, stability and closed-form thresholds for the AMC model."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parents[1]
PARAMETERS = ROOT / "data" / "parameters.json"


def load_parameters(path: str | Path | None = None) -> dict[str, float]:
    path = Path(path) if path is not None else PARAMETERS
    return {key: float(value) for key, value in json.loads(path.read_text(encoding="utf-8")).items()}


def threshold_A(T: float, R: float, p: dict[str, float]) -> float:
    """Affine Allee threshold A(T,R)."""
    return p["A0"] + p["A1"] * T - p["A2"] * R


def F(P: float, T: float, R: float, p: dict[str, float]) -> float:
    return p["rho"] * P * (P - threshold_A(T, R, p)) * (p["K"] - P)


def G(P: float, T: float, p: dict[str, float]) -> float:
    return p["sigma0"] - p["a"] * P / (1.0 + p["gamma"] * T) + p["eta"] * P - p["mu"] * T


def jacobian(P: float, T: float, R: float, p: dict[str, float]) -> np.ndarray:
    A = threshold_A(T, R, p)
    K = p["K"]
    j11 = p["rho"] * ((P - A) * (K - P) + P * (K - P) - P * (P - A))
    j12 = -p["rho"] * p["A1"] * P * (K - P)
    j21 = -p["a"] / (1.0 + p["gamma"] * T) + p["eta"]
    j22 = p["a"] * p["gamma"] * P / (1.0 + p["gamma"] * T) ** 2 - p["mu"]
    return np.array([[j11, j12], [j21, j22]], dtype=float)


def stress_bound(p: dict[str, float]) -> float:
    return (p["sigma0"] + p["eta"] * p["K"]) / p["mu"]


def saturated_equation(T: float, p: dict[str, float]) -> float:
    return p["sigma0"] - p["a"] * p["K"] / (1.0 + p["gamma"] * T) + p["eta"] * p["K"] - p["mu"] * T


def thresholds(p: dict[str, float]) -> dict[str, float]:
    """Closed-form thresholds of the affine specialization."""
    T0 = p["sigma0"] / p["mu"]
    TK = brentq(lambda T: saturated_equation(T, p), 0.0, stress_bound(p))
    R_rec = (p["A0"] + p["A1"] * T0) / p["A2"]
    R_deg = (p["A0"] + p["A1"] * TK - p["K"]) / p["A2"]
    return {
        "T0": T0,
        "TK": TK,
        "R_deg": R_deg,
        "R_rec": R_rec,
        "width": R_rec - R_deg,
        "criterion_margin": p["K"] / (p["A1"] * (TK - T0)),
    }


def equilibria(R: float, p: dict[str, float]) -> list[dict[str, object]]:
    """Boundary equilibria and, inside the window, the interior saddle."""
    th = thresholds(p)
    points: list[tuple[float, float]] = [
        (0.0, th["T0"]),
        (p["K"], th["TK"]),
    ]

    if th["R_deg"] < R < th["R_rec"]:
        Ta = (p["A2"] * R - p["A0"]) / p["A1"]
        Tb = Ta + p["K"] / p["A1"]
        H = lambda T: G(threshold_A(T, R, p), T, p)
        if H(Ta) * H(Tb) < 0.0:
            T_int = brentq(H, Ta, Tb)
            P_int = threshold_A(T_int, R, p)
            if 0.0 < P_int < p["K"]:
                points.append((P_int, T_int))

    result = []
    for P, T in points:
        eigs = np.linalg.eigvals(jacobian(P, T, R, p))
        result.append({
            "P": P,
            "T": T,
            "stable": bool(np.all(eigs.real < 0.0)),
            "eigenvalues": eigs,
        })
    return sorted(result, key=lambda item: item["P"])


def check_A4(p: dict[str, float], R_min: float = 30.0, R_max: float = 70.0) -> tuple[float, float]:
    """Range of the right-hand side of inequality (A4) on [R_min, R_max]."""
    values = []
    for R in np.linspace(R_min, R_max, 4001):
        Ta = (p["A2"] * R - p["A0"]) / p["A1"]
        Tb = Ta + p["K"] / p["A1"]
        M_R = p["A1"]
        rhs = p["a"] * p["gamma"] * p["K"] / (1.0 + p["gamma"] * Ta) ** 2
        rhs += M_R * max(p["eta"] - p["a"] / (1.0 + p["gamma"] * Tb), 0.0)
        values.append(rhs)
    return min(values), max(values)


def main() -> None:
    p = load_parameters()
    th = thresholds(p)
    rhs_min, rhs_max = check_A4(p)
    print("T0 = %.6f" % th["T0"])
    print("TK = %.6f" % th["TK"])
    print("R_deg = %.3f mm yr^-1" % th["R_deg"])
    print("R_rec = %.3f mm yr^-1" % th["R_rec"])
    print("width = %.3f mm yr^-1" % th["width"])
    print("criterion margin K/[A1(TK-T0)] = %.3f" % th["criterion_margin"])
    print("right-hand side of (A4) on R in [30,70]: %.6f to %.6f" % (rhs_min, rhs_max))
    print("mu = %.3f" % p["mu"])
    print("\nEquilibria at R = 46:")
    for eq in equilibria(46.0, p):
        print(
            "  P = %.6f, T = %.6f, %s"
            % (eq["P"], eq["T"], "stable" if eq["stable"] else "saddle")
        )


if __name__ == "__main__":
    main()
