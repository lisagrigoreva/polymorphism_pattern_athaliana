"""BGS-only composite likelihood.

Model: Murphy et al., eLife 12:e76065 (2023)."""

import json
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.optimize import minimize
from scipy.special import expit

GRID = np.array([1e-5, 3.16227766e-5, 1e-4, 3.16227766e-4, 1e-3,
                 3.16227766e-3, 1e-2, 3.16227766e-2, 1e-1])
U_REF = 7.4e-9
BS_SCALE = 100.0
EPSILON = 1e-12


def predict(params, data):
    """Return pairwise-difference probabilities and log B for all segments.

    params contains nine log10 class rates followed by log10(tau). Stored
    B-map codes are converted to log B with log(1 - 1 / bs_scale).
    """
    params = np.asarray(params, dtype=float)
    if params.shape != (10,) or not np.all(np.isfinite(params)):
        raise ValueError("Expected ten finite parameters: nine log10(u) and log10(tau).")
    # Reject overflowing parameter trials.
    if np.max(params[:9]) > 200 or abs(params[-1]) > 250:
        raise ValueError("Trial parameters exceed the supported numerical range.")
    weights = np.power(10.0, params[:9]) / float(data["u_ref"])
    log_maps = data.get("_log_maps")
    if log_maps is None:
        log_maps = np.asarray(data["b_codes"], float) * np.log1p(-1.0 / float(data["bs_scale"]))
    log_b = log_maps @ weights
    logits = np.log(data["nu"]) + log_b - np.log(10.0) * params[-1]
    return np.clip(expit(logits), EPSILON, 1.0 - EPSILON), log_b


def objective(params, data):
    """Return -1e5 times the composite log likelihood per pair."""
    try:
        probability, _ = predict(params, data)
    except (ValueError, FloatingPointError, OverflowError):
        return 1e100
    pairs = np.sum(data["hom"] + data["het"])
    value = -1e5 * np.sum(data["hom"] * np.log1p(-probability)
                           + data["het"] * np.log(probability)) / pairs
    return float(value) if np.isfinite(value) else 1e100


def summarize(params, grid=GRID):
    params = np.asarray(params, dtype=float)
    if params.shape != (10,):
        raise ValueError("A fit must contain exactly ten parameters.")
    rates = np.power(10.0, params[:9])
    total = float(rates.sum())
    if not np.isfinite(total) or total <= 0:
        raise ValueError("Fitted rates must have a positive finite sum.")
    shares = rates / total
    dominant = int(np.argmax(shares))
    return {
        "total_udel": total,
        "tau": float(10.0 ** params[9]),
        "dominant_s": float(grid[dominant]),
        "dominant_fraction": float(shares[dominant]),
        "weighted_mean_s": float(np.dot(grid, shares)),
        "rates": rates.tolist(), "fractions": shares.tolist(),
    }


def fit(data, initial=None, maxiter=12000, maxfev=20000, xatol=1e-5, fatol=0.001):
    use = data["neutral_sites"] > 0
    from .data import subset
    active = subset(data, use)
    active["_log_maps"] = np.asarray(active["b_codes"], float) * np.log1p(-1.0 / float(data["bs_scale"]))
    if not len(active["hom"]) or np.sum(active["het"]) <= 0:
        raise ValueError("Fitting requires retained neutral sites and at least one discordant pair.")
    if initial is None:
        pi = active["het"].sum() / (active["hom"].sum() + active["het"].sum())
        mean_nu = np.average(active["nu"], weights=active["neutral_sites"])
        initial = np.r_[np.full(9, np.log10(float(data["u_ref"]) / 9)), np.log10(mean_nu / pi)]
    initial = np.asarray(initial, float)
    result = minimize(objective, initial, args=(active,), method="Nelder-Mead",
                      options={"maxiter": maxiter, "maxfev": maxfev,
                               "xatol": xatol, "fatol": fatol, "adaptive": False})
    return {
        "format": "athaliana-bgs-fit-v1", "params": result.x.tolist(),
        "grid": data["grid"].tolist(), "u_ref": float(data["u_ref"]),
        "bs_scale": float(data["bs_scale"]), "sample_size": int(data["sample_size"]),
        "chromosomes": np.unique(active["chrom"]).tolist(),
        "used_segments": int(use.sum()), "neutral_sites": float(active["neutral_sites"].sum()),
        "total_pairs": float(np.sum(active["hom"] + active["het"])),
        "objective": float(result.fun), "initial_objective": objective(initial, active),
        "success": bool(result.success), "message": str(result.message),
        "iterations": int(result.nit), "evaluations": int(result.nfev),
        "method": "Nelder-Mead", "initial_params": initial.tolist(),
        "options": {"maxiter": maxiter, "maxfev": maxfev, "xatol": xatol, "fatol": fatol},
        "summary": summarize(result.x, data["grid"]),
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
    }


def write_fit(path, result):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
