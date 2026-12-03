#!/usr/bin/env python3
"""Compare model fits across target annotations.

Reads results/annotations/<name>/fit_{global,chr1..chr5}.json written by
scripts/run_annotation_fit.sbatch and reports, for every annotation and fit:
objective (lower is better), difference from the baseline, total deleterious
rate U, tau, class masses and the dominant selection class. If a target summary
(targets/<name>/<name>.summary.json) exists, its genome fraction is shown.

All annotations must be fitted to identical per-site data; this is checked by
requiring equal total pair counts for each fit label. Objective differences are
per 1e5 pairs and, as composite likelihoods, are not calibrated for significance.

Usage:  python3 scripts/compare_annotations.py --baseline bsanno
"""

import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LABELS = ["global", "chr1", "chr2", "chr3", "chr4", "chr5"]
GRID = [1e-5, 10 ** -4.5, 1e-4, 10 ** -3.5, 1e-3, 10 ** -2.5, 1e-2, 10 ** -1.5, 1e-1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=ROOT / "results/annotations")
    ap.add_argument("--targets", type=Path, default=ROOT / "targets")
    ap.add_argument("--baseline", default="bsanno")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    names = sorted(p.name for p in a.results.iterdir() if p.is_dir())
    if a.baseline not in names:
        raise SystemExit(f"Baseline '{a.baseline}' not found in {a.results}")
    names = [a.baseline] + [n for n in names if n != a.baseline]

    fits = {}
    for n in names:
        for lab in LABELS:
            f = a.results / n / f"fit_{lab}.json"
            if f.is_file():
                fits[(n, lab)] = json.loads(f.read_text())
    rows = []
    for lab in LABELS:
        pairs = {n: fits[(n, lab)]["total_pairs"] for n in names if (n, lab) in fits}
        if len(set(round(v) for v in pairs.values())) > 1:
            print(f"WARNING {lab}: total pairs differ between annotations {pairs}; objectives not comparable")
        base = fits.get((a.baseline, lab))
        for n in names:
            r = fits.get((n, lab))
            if r is None:
                continue
            s = r["summary"]
            frac = None
            tj = a.targets / n / f"{n}.summary.json"
            if tj.is_file():
                frac = json.loads(tj.read_text()).get("genome_fraction")
            rows.append({
                "fit": lab, "annotation": n,
                "target_fraction": frac,
                "objective": r["objective"],
                "delta_vs_baseline": r["objective"] - base["objective"] if base else float("nan"),
                "converged": r["success"],
                "total_U": s["total_udel"], "tau": s["tau"],
                "dominant_t": s["dominant_s"], "dominant_mass": s["dominant_fraction"],
                "masses": s["fractions"],
            })
    out = a.out or a.results / "comparison.tsv"
    with open(out, "w") as fh:
        fh.write("fit\tannotation\ttarget_fraction\tobjective\tdelta_vs_baseline\tconverged\ttotal_U\ttau\t"
                 "dominant_t\tdominant_mass\t" + "\t".join(f"mass_t{t:.2e}" for t in GRID) + "\n")
        for r in rows:
            fh.write("\t".join([r["fit"], r["annotation"], "" if r["target_fraction"] is None else f"{r['target_fraction']:.4f}",
                                f"{r['objective']:.6f}", f"{r['delta_vs_baseline']:+.6f}", str(r["converged"]),
                                f"{r['total_U']:.4e}", f"{r['tau']:.4g}", f"{r['dominant_t']:.2e}",
                                f"{r['dominant_mass']:.3f}"] + [f"{m:.4f}" for m in r["masses"]]) + "\n")
    print(f"{'fit':7s} {'annotation':22s} {'targets':>8s} {'objective':>12s} {'Δ vs base':>10s} {'U':>10s} {'main t':>8s} {'mass':>5s}")
    for r in rows:
        tf = "" if r["target_fraction"] is None else f"{r['target_fraction']:.1%}"
        print(f"{r['fit']:7s} {r['annotation']:22s} {tf:>8s} {r['objective']:12.4f} {r['delta_vs_baseline']:+10.4f} "
              f"{r['total_U']:10.3e} {r['dominant_t']:8.1e} {r['dominant_mass']:5.2f}" + ("" if r["converged"] else "  (not converged)"))
    print("Lower objective = better fit; Δ < 0 means better than the baseline. Written:", out)
    _ = np


if __name__ == "__main__":
    main()
