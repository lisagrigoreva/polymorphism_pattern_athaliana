#!/usr/bin/env python3
"""Exact constrained fit of the BGS model, plus checks of the composite likelihood.

The model in bgs/model.py is, per segment i,
    logit(pi_i) = log(nu_i) - log(tau) + sum_g w_g * logB_ig ,   w_g = U_g / u_ref >= 0
i.e. a binomial GLM (logit link, offset log nu, intercept -log tau, covariates
the nine log B maps) with non-negative coefficients. Its negative log
likelihood is convex, so a bounded quasi-Newton fit (L-BFGS-B, exact gradient)
finds the single global optimum; classes can sit exactly at U = 0 instead of
the log-scale plateaus Nelder-Mead gets stuck on. The objective is on the same
scale as bgs/model.py (-1e5 * logL / pairs), so values are directly comparable
with fit_*.json.

Checks (all optional, on top of the fit):
  --sandwich        Godambe (sandwich) standard errors with block-summed scores:
                    composite likelihood treats linked sites as independent, so
                    naive (Hessian) SEs are too small; the ratio shows by how much.
  --bootstrap N     block bootstrap (blocks of --block-mb, resampled within the
                    scope): percentile CIs for U, tau, and the distribution of
                    the main selection class.
  --shift-null N    B maps rotated along each chromosome by random offsets
                    (diversity and mutation map stay in place): how much fit
                    improvement unrelated maps with the same autocorrelation get.
                    Answers "can the model over-fit diversity by chance?".
  --simulate N      parametric recovery: het counts simulated from the fitted
                    model (independent sites) and refitted.
  --cv              leave-one-chromosome-out: fit on four chromosomes, score the
                    held-out one. Out-of-sample comparison of models/annotations
                    that does not rely on composite-likelihood calibration.

Several --name values are fitted in turn and compared in one table at the end
(e.g. bsanno bsanno_flatmu cds_no4d).

Usage (from the project directory):
  python3 scripts/fit_glm.py --name bsanno bsanno_flatmu --sandwich --bootstrap 200 \\
      --shift-null 100 --simulate 20 --cv --out results/glm
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, log_expit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bgs.data import load, subset  # noqa: E402
from bgs.model import GRID  # noqa: E402

CHROMS = ["chr1", "chr2", "chr3", "chr4", "chr5"]
W_MAX = 1e5


class Problem:
    def __init__(self, d, weight=None):
        self.X = np.asarray(d["b_codes"], float) * np.log1p(-1.0 / float(d["bs_scale"]))
        self.off = np.log(np.asarray(d["nu"], float))
        self.het = np.asarray(d["het"], float)
        self.hom = np.asarray(d["hom"], float)
        if weight is not None:
            self.het, self.hom = self.het * weight, self.hom * weight
        self.pairs = self.het + self.hom
        self.scale = 1e5 / self.pairs.sum()
        self.u_ref = float(d["u_ref"])

    def eta(self, th):
        return self.off + self.X @ th[:9] + th[9]

    def nll(self, th):
        e = self.eta(th)
        ll = self.het * log_expit(e) + self.hom * log_expit(-e)
        return -self.scale * ll.sum()

    def fg(self, th):
        e = self.eta(th)
        p = expit(e)
        f = -self.scale * np.sum(self.het * log_expit(e) + self.hom * log_expit(-e))
        r = self.het - self.pairs * p
        g = -self.scale * np.r_[self.X.T @ r, r.sum()]
        return f, g


def start(pb):
    pi = pb.het.sum() / pb.pairs.sum()
    c0 = np.log(pi / (1 - pi)) - np.average(pb.off, weights=pb.pairs)
    return np.r_[np.zeros(9), c0]


def fit(pb, x0=None, n_starts=1, rng=None):
    best = None
    starts = [start(pb) if x0 is None else np.asarray(x0, float)]
    rng = rng or np.random.default_rng(1)
    for _ in range(n_starts - 1):
        s = start(pb)
        s[:9] = 10 ** rng.uniform(-2, 2.5, 9)
        starts.append(s)
    out = []
    for s in starts:
        r = minimize(pb.fg, s, jac=True, method="L-BFGS-B",
                     bounds=[(0, W_MAX)] * 9 + [(None, None)],
                     options={"maxiter": 5000, "ftol": 1e-15, "gtol": 1e-10})
        out.append(r)
        if best is None or r.fun < best.fun:
            best = r
    return best, out


def summary(th, u_ref):
    w = np.asarray(th[:9])
    U = w * u_ref
    tot = float(U.sum())
    frac = U / tot if tot > 0 else np.zeros(9)
    main = int(np.argmax(frac)) if tot > 0 else -1
    return {"total_U": tot, "tau": float(np.exp(-th[9])),
            "main_t": float(GRID[main]) if main >= 0 else None,
            "main_mass": float(frac[main]) if main >= 0 else 0.0,
            "mean_log10_t": float(np.dot(frac, np.log10(GRID))) if tot > 0 else None,
            "U": U.tolist(), "fractions": frac.tolist()}


def blocks(d, block_bp):
    keys = np.char.add(np.asarray(d["chrom"]).astype(str), "_")
    keys = np.char.add(keys, (np.asarray(d["start"]) // block_bp).astype(str))
    _, idx = np.unique(keys, return_inverse=True)
    return idx


def sandwich(pb, th, bidx):
    """Naive (Hessian) and Godambe SEs for total U and log10 tau, on the free parameters."""
    e = pb.eta(th)
    p = expit(e)
    free = np.r_[th[:9] > 1e-10 * max(th[:9].max(), 1e-300), True]
    Z = np.c_[pb.X, np.ones(len(p))][:, free]
    H = (Z * (pb.pairs * p * (1 - p))[:, None]).T @ Z
    S = Z * (pb.het - pb.pairs * p)[:, None]
    nb = bidx.max() + 1
    Sb = np.zeros((nb, Z.shape[1]))
    np.add.at(Sb, bidx, S)
    J = Sb.T @ Sb
    Hi = np.linalg.pinv(H)
    V_naive, V_god = Hi, Hi @ J @ Hi
    nfree_w = int(free[:9].sum())
    gU = np.r_[np.full(nfree_w, pb.u_ref), 0.0]              # d total_U / d (w_free, c)
    gT = np.r_[np.zeros(nfree_w), -1.0 / np.log(10)]          # d log10 tau / d c
    res = {"free_classes": [float(t) for t, f in zip(GRID, free[:9]) if f], "n_blocks": int(nb)}
    for lab, V in (("naive", V_naive), ("godambe", V_god)):
        res[f"se_total_U_{lab}"] = float(np.sqrt(max(gU @ V @ gU, 0)))
        res[f"se_log10_tau_{lab}"] = float(np.sqrt(max(gT @ V @ gT, 0)))
    res["se_inflation_U"] = res["se_total_U_godambe"] / res["se_total_U_naive"] if res["se_total_U_naive"] > 0 else None
    res["se_inflation_tau"] = res["se_log10_tau_godambe"] / res["se_log10_tau_naive"]
    return res


def rotate_maps(d, rng):
    d2 = dict(d)
    b = np.array(d["b_codes"])
    for c in np.unique(d["chrom"]):
        m = np.where(d["chrom"] == c)[0]
        k = rng.integers(len(m) // 10, len(m) - len(m) // 10)   # at least 10% away
        b[m] = np.roll(b[m], k, axis=0)
    d2["b_codes"] = b
    return d2


def nobgs(pb):
    th = start(pb)
    r = minimize(lambda c: pb.nll(np.r_[np.zeros(9), c]), [th[9]], method="Nelder-Mead",
                 options={"xatol": 1e-10, "fatol": 1e-12})
    return float(r.fun)


def pct(v, q):
    v = np.asarray([x for x in v if x is not None], float)
    return [float(x) for x in np.percentile(v, q)] if len(v) else None


def run_scope(name, d, scope, a, rng, nm_obj):
    pb = Problem(d)
    t0 = time.time()
    best, allr = fit(pb, n_starts=a.starts, rng=rng)
    th = best.x
    spread = float(max(r.fun for r in allr) - min(r.fun for r in allr))
    res = {"scope": scope, "objective": float(best.fun), "converged": bool(best.success),
           "multi_start_spread": spread, "nelder_mead_objective": nm_obj,
           "objective_no_bgs": nobgs(pb), "params_w": th[:9].tolist(), "c": float(th[9]),
           "summary": summary(th, pb.u_ref)}
    res["improvement_over_no_bgs"] = res["objective_no_bgs"] - res["objective"]
    bidx = blocks(d, int(a.block_mb * 1e6))
    res["n_blocks"] = int(bidx.max() + 1)
    if res["n_blocks"] < 10:
        print(f"  warning: {scope} has only {res['n_blocks']} blocks of {a.block_mb} Mb; "
              "sandwich/bootstrap skipped", flush=True)
    if a.sandwich and res["n_blocks"] >= 10:
        res["sandwich"] = sandwich(pb, th, bidx)
    if a.bootstrap and res["n_blocks"] >= 10:
        nb = bidx.max() + 1
        reps = []
        for _ in range(a.bootstrap):
            wts = np.bincount(rng.integers(0, nb, nb), minlength=nb)[bidx].astype(float)
            r, _ = fit(Problem(d, wts), x0=th)
            reps.append(summary(r.x, pb.u_ref))
        main = [r["main_t"] for r in reps]
        res["bootstrap"] = {
            "n": a.bootstrap, "block_mb": a.block_mb,
            "total_U_ci95": pct([r["total_U"] for r in reps], [2.5, 97.5]),
            "tau_ci95": pct([r["tau"] for r in reps], [2.5, 97.5]),
            "mean_log10_t_ci95": pct([r["mean_log10_t"] for r in reps], [2.5, 97.5]),
            "main_t_counts": {f"{t:.0e}": int(sum(1 for m in main if m == t)) for t in GRID},
            "main_t_none": int(sum(1 for m in main if m is None))}
    if a.shift_null:
        imp = []
        for _ in range(a.shift_null):
            ps = Problem(rotate_maps(d, rng))
            r, _ = fit(ps)
            imp.append(nobgs(ps) - float(r.fun))
        imp = np.array(imp)
        res["shift_null"] = {"n": a.shift_null, "improvement_real": res["improvement_over_no_bgs"],
                             "improvement_null_median": float(np.median(imp)),
                             "improvement_null_95pct": float(np.percentile(imp, 95)),
                             "improvement_null_max": float(imp.max()),
                             "p_value": float((1 + np.sum(imp >= res["improvement_over_no_bgs"])) / (1 + len(imp)))}
    if a.simulate:
        p = expit(pb.eta(th))
        n = np.round(pb.pairs).astype(np.int64)
        rec = []
        for _ in range(a.simulate):
            ds = dict(d)
            ds["het"] = rng.binomial(n, p).astype(float)
            ds["hom"] = n - ds["het"]
            r, _ = fit(Problem(ds))
            rec.append(summary(r.x, pb.u_ref))
        res["simulate"] = {"n": a.simulate, "true_total_U": res["summary"]["total_U"], "true_main_t": res["summary"]["main_t"],
                           "total_U_range": pct([r["total_U"] for r in rec], [0, 50, 100]),
                           "main_t_recovered": [r["main_t"] for r in rec]}
    res["seconds"] = round(time.time() - t0, 1)
    return res


def loco(d, a, rng):
    out = []
    for c in [x for x in CHROMS if x in set(d["chrom"])]:
        tr, te = subset(d, d["chrom"] != c), subset(d, d["chrom"] == c)
        r, _ = fit(Problem(tr))
        pte = Problem(te)
        # held-out score with the training tau, and with tau re-estimated on the held-out chromosome
        f_fixed = pte.nll(r.x)
        cc = minimize(lambda z: pte.nll(np.r_[r.x[:9], z]), [r.x[9]], method="Nelder-Mead",
                      options={"xatol": 1e-10, "fatol": 1e-12}).fun
        out.append({"held_out": c, "objective_fixed_tau": float(f_fixed), "objective_refit_tau": float(cc),
                    "objective_no_bgs_refit_tau": nobgs(pte), "train_summary": summary(r.x, pte.u_ref)})
        out[-1]["improvement"] = out[-1]["objective_no_bgs_refit_tau"] - out[-1]["objective_refit_tau"]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--name", nargs="+", required=True)
    ap.add_argument("--results", type=Path, default=ROOT / "results/annotations")
    ap.add_argument("--scope", nargs="+", default=["global"] + CHROMS)
    ap.add_argument("--starts", type=int, default=5, help="random starts (convexity check)")
    ap.add_argument("--block-mb", type=float, default=2.0)
    ap.add_argument("--sandwich", action="store_true")
    ap.add_argument("--bootstrap", type=int, default=0)
    ap.add_argument("--shift-null", type=int, default=0)
    ap.add_argument("--simulate", type=int, default=0)
    ap.add_argument("--cv", action="store_true")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    allres = {}
    for name in a.name:
        rng = np.random.default_rng(a.seed)
        D = load(a.results / name / "arrays.npz")
        D = subset(D, D["neutral_sites"] > 0)
        allres[name] = {"scopes": {}}
        for scope in a.scope:
            d = D if scope == "global" else subset(D, D["chrom"] == scope)
            if not len(d["start"]):
                continue
            f = a.results / name / f"fit_{scope}.json"
            nm = json.loads(f.read_text())["objective"] if f.exists() else None
            r = run_scope(name, d, scope, a, rng, nm)
            allres[name]["scopes"][scope] = r
            s = r["summary"]
            print(f"{name:14s} {scope:6s} obj {r['objective']:10.4f}  NM {nm if nm is None else round(nm, 4)}  "
                  f"no-BGS {r['objective_no_bgs']:10.4f}  U {s['total_U']:.2e}  tau {s['tau']:.3g}  "
                  f"main t {s['main_t']}  mass {s['main_mass']:.2f}  start-spread {r['multi_start_spread']:.1e}  "
                  f"({r['seconds']}s)", flush=True)
        if a.cv:
            allres[name]["cv"] = loco(D, a, rng)
        (a.out / f"glm_{name}.json").write_text(json.dumps(allres[name], indent=2) + "\n")

    lines = []
    P = lines.append
    P("== Fit: exact (L-BFGS-B) vs Nelder-Mead; lower objective is better ==")
    P(f"{'annotation':14s} {'scope':6s} {'objective':>10s} {'NM':>10s} {'NM-exact':>9s} {'gain/noBGS':>10s} "
      f"{'U':>9s} {'main t':>7s} {'mass':>5s} {'mean log10 t':>12s}")
    for n, R in allres.items():
        for sc, r in R["scopes"].items():
            s = r["summary"]
            nm = r["nelder_mead_objective"]
            P(f"{n:14s} {sc:6s} {r['objective']:10.4f} {nm if nm is not None else float('nan'):10.4f} "
              f"{(nm - r['objective']) if nm is not None else float('nan'):9.4f} {r['improvement_over_no_bgs']:10.4f} "
              f"{s['total_U']:9.2e} {s['main_t'] if s['main_t'] else 0:7.0e} {s['main_mass']:5.2f} "
              f"{s['mean_log10_t'] if s['mean_log10_t'] is not None else float('nan'):12.2f}")
    if a.sandwich:
        P("\n== Composite-likelihood SEs: naive vs Godambe (blocks of %.1f Mb) ==" % a.block_mb)
        P(f"{'annotation':14s} {'scope':6s} {'SE U naive':>11s} {'SE U godambe':>12s} {'inflation':>9s} {'free classes'}")
        for n, R in allres.items():
            for sc, r in R["scopes"].items():
                if "sandwich" not in r:
                    continue
                s = r["sandwich"]
                P(f"{n:14s} {sc:6s} {s['se_total_U_naive']:11.2e} {s['se_total_U_godambe']:12.2e} "
                  f"{s['se_inflation_U'] or float('nan'):9.1f} {s['free_classes']}")
    if a.bootstrap:
        P(f"\n== Block bootstrap ({a.bootstrap} reps, {a.block_mb} Mb blocks): 95% CI and main-class counts ==")
        for n, R in allres.items():
            for sc, r in R["scopes"].items():
                if "bootstrap" not in r:
                    continue
                b = r["bootstrap"]
                cnt = " ".join(f"{k}:{v}" for k, v in b["main_t_counts"].items() if v)
                ci = b["total_U_ci95"]
                mt = b["mean_log10_t_ci95"]
                P(f"{n:14s} {sc:6s} U [{ci[0]:.2e}, {ci[1]:.2e}]  mean log10 t "
                  f"[{mt[0]:.2f}, {mt[1]:.2f}]  main t: {cnt}" if mt else f"{n:14s} {sc:6s} no BGS in bootstrap")
    if a.shift_null:
        P(f"\n== Shifted-map null ({a.shift_null} rotations): improvement over no-BGS ==")
        for n, R in allres.items():
            for sc, r in R["scopes"].items():
                s = r["shift_null"]
                P(f"{n:14s} {sc:6s} real {s['improvement_real']:8.3f}  null median {s['improvement_null_median']:8.3f}  "
                  f"null 95% {s['improvement_null_95pct']:8.3f}  max {s['improvement_null_max']:8.3f}  p = {s['p_value']:.3f}")
    if a.simulate:
        P(f"\n== Parametric recovery ({a.simulate} simulations, independent sites) ==")
        for n, R in allres.items():
            for sc, r in R["scopes"].items():
                s = r["simulate"]
                rec = s["main_t_recovered"]
                frac = np.mean([m == s["true_main_t"] for m in rec])
                P(f"{n:14s} {sc:6s} true U {s['true_total_U']:.2e}  recovered U min/med/max "
                  + "/".join(f"{x:.2e}" for x in s["total_U_range"]) + f"  main t recovered {frac:.0%}")
    if a.cv:
        P("\n== Leave-one-chromosome-out: held-out improvement over no-BGS (larger = better prediction) ==")
        P(f"{'annotation':14s} " + " ".join(f"{c:>8s}" for c in CHROMS) + f" {'total':>8s}")
        for n, R in allres.items():
            v = {x["held_out"]: x["improvement"] for x in R["cv"]}
            P(f"{n:14s} " + " ".join(f"{v.get(c, float('nan')):8.3f}" for c in CHROMS) + f" {sum(v.values()):8.3f}")
    txt = "\n".join(lines)
    print("\n" + txt)
    (a.out / "glm_report.txt").write_text(txt + "\n")
    print("\nWritten:", a.out)


if __name__ == "__main__":
    main()
