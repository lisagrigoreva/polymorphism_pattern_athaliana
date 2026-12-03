#!/usr/bin/env python3
"""Observed and predicted diversity as a function of genetic distance to focal sites.

A. thaliana version of Murphy et al. (2023), Figure 3: neutral sites are binned
by signed genetic distance (cM) to the nearest focal site; within each bin,
observed diversity is pooled (discordant pairs / all pairs) and predicted
diversity is the pair-weighted mean of the model's segment predictions. Both
are plotted relative to the genome-wide mean over all neutral sites.

Focal sites (choose one):
  --focal FILE          BED or TSV with chrom, start, end (0-based, end-exclusive),
                        e.g. positions of lineage-specific nonsynonymous substitutions
                        (use end = start + 1 for single positions).
  --focal-from-dnds FILE  gene-level proxy: intervals of genes whose expected number
                        of terminal-branch nonsynonymous substitutions,
                        dN x N_sites, is at least --min-ns (default 1).
                        Neutral sites inside such a gene get distance 0.

Models plotted. Either (recommended) the per-chromosome fits of the main pipeline:
  --full NAME       e.g. bsanno: BGS + mutation rate map  (results/annotations/NAME)
  --bgs-only NAME   e.g. bsanno_flatmu: BGS with a uniform mutation rate
or the older identifiability results (--ident DIR), which also give a
mutation-map-only curve (nu_only).

Within a segment, all neutral sites share one prediction; observed discordant
pairs are known only per segment and are spread evenly over its neutral sites.
Every neutral site has the same number of pairs (500 copies), so pairs are exact.

Usage (from the project directory, venv active):
  python3 scripts/diversity_around_sites.py --full bsanno --bgs-only bsanno_flatmu \\
      --focal results/substitutions/thaliana_NS_substitutions.bed \\
      --max-cm 0.4 --bin-cm 0.005 --out results/around_sites/NS_fine
  python3 scripts/diversity_around_sites.py --ident results/identifiability \\
      --focal-from-dnds data/archive/Athaliana_terminal_dN_dS_omega_with_positions.tsv \\
      --max-cm 5 --bin-cm 0.05 --out results/around_sites_broad
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bgs.data import load, load_legacy, subset  # noqa: E402
from bgs.model import predict  # noqa: E402

SELF_FACTOR = 1 - 0.99 / (2 - 0.99)  # 1 - F at 99% selfing = 0.0198


def norm_chrom(c):
    c = str(c).strip()
    return c if c.startswith("chr") else "chr" + c


def read_focal(args, chroms):
    out = {c: [] for c in chroms}
    if args.focal:
        for line in open(args.focal):
            if not line.strip() or line.startswith(("#", "track", "browser", "chrom")):
                continue
            f = line.split()
            c = norm_chrom(f[0])
            if c in out:
                a = int(f[1])
                b = int(f[2]) if len(f) > 2 else a + 1
                out[c].append((a, max(b, a + 1)))
    else:
        for r in csv.DictReader(open(args.focal_from_dnds), delimiter="\t"):
            c = norm_chrom(r["chromosome"])
            try:
                ns = float(r["dN"]) * float(r["N_sites"])
            except ValueError:
                continue
            if c in out and np.isfinite(ns) and ns >= args.min_ns:
                out[c].append((int(r["start"]) - 1, int(r["end"])))
    merged = {}
    for c, v in out.items():
        iv = []
        for s, e in sorted(v):  # merge overlapping/adjacent intervals (e.g. overlapping genes)
            if iv and s <= iv[-1][1]:
                iv[-1][1] = max(iv[-1][1], e)
            else:
                iv.append([s, e])
        merged[c] = np.array(iv, dtype=np.int64).reshape(-1, 2)
    return merged


def genetic_map(path):
    """Cumulative map in cM at bin ends; rectab rows: bin end (bp), rate (cM/Mb)."""
    rt = np.loadtxt(path, ndmin=2)
    ends = rt[:, 0].astype(np.int64)
    starts = np.r_[0, ends[:-1]]
    cm = np.r_[0.0, np.cumsum((ends - starts) * rt[:, 1] / 1e6)]
    return np.r_[0, ends], cm


def signed_distance_cm(pos, focal, edges, cm):
    """Signed genetic distance (cM) from each position to the nearest focal interval."""
    g = np.interp(pos, edges, cm)
    if len(focal) == 0:
        return np.full(len(pos), np.nan)
    a, b = focal[:, 0], focal[:, 1]
    ga, gb = np.interp(a, edges, cm), np.interp(b - 1, edges, cm)
    k = np.searchsorted(a, pos, side="right") - 1  # last interval starting at or before pos
    d = np.full(len(pos), np.inf)
    inside = np.zeros(len(pos), bool)
    left = k >= 0
    kk = np.clip(k, 0, len(a) - 1)
    inside[left] = pos[left] < b[kk[left]]
    # distance to the right end of the interval on the left (site is downstream: positive)
    dl = np.where(left, g - gb[kk], np.inf)
    # distance to the next interval on the right (site is upstream: negative)
    kr = np.clip(k + 1, 0, len(a) - 1)
    has_right = (k + 1) < len(a)
    dr = np.where(has_right, ga[kr] - g, np.inf)
    d = np.where(dl <= dr, dl, -dr)
    d[inside] = 0.0
    return d


def best_params(res):
    key = "all_alive_refit" if res["all_alive_refit"]["objective"] < res["saved"]["objective"] else "saved"
    return res[key]["params"], key


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, default=ROOT / "config/cluster.json")
    ap.add_argument("--ident", type=Path, help="older identifiability results folder (searched recursively)")
    ap.add_argument("--full", help="annotation name of the fit with the mutation rate map (e.g. bsanno)")
    ap.add_argument("--bgs-only", help="annotation name of the uniform-mutation-rate fit (e.g. bsanno_flatmu)")
    ap.add_argument("--results", type=Path, default=ROOT / "results/annotations")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--focal", type=Path)
    src.add_argument("--focal-from-dnds", type=Path)
    ap.add_argument("--min-ns", type=float, default=1.0)
    ap.add_argument("--chroms", nargs="+", default=["chr1", "chr2", "chr3", "chr4", "chr5"])
    ap.add_argument("--mask-dir", type=Path, default=ROOT / "data/inputs/neutral_masks")
    ap.add_argument("--map-dir", type=Path, default=ROOT / "data/inputs/recombination")
    ap.add_argument("--max-cm", type=float, default=0.4)
    ap.add_argument("--bin-cm", type=float, default=0.005)
    ap.add_argument("--effective", action="store_true",
                    help="measure distance on the selfing-scaled map (cM x 0.0198)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    new = a.full is not None
    if new == (a.ident is not None) or (new and not a.bgs_only):
        raise SystemExit("give either --full NAME --bgs-only NAME, or --ident DIR")
    a.out.mkdir(parents=True, exist_ok=True)
    cfg = json.loads(a.config.read_text()) if not new else None
    focal = read_focal(a, a.chroms)

    nb = int(round(2 * a.max_cm / a.bin_cm))
    acc = {k: np.zeros(nb) for k in ("sites", "pairs", "het", "full", "bgs_only", "nu_only", "B")}
    tot = {k: 0.0 for k in ("pairs", "het", "full", "bgs_only", "nu_only")}
    log = {"focal": str(a.focal or a.focal_from_dnds), "min_ns": a.min_ns, "effective_map": a.effective,
           "chromosomes": {}}

    for chrom in a.chroms:
        if new:
            def one(name):
                d = load(a.results / name / "arrays.npz")
                d = subset(d, (d["chrom"] == chrom) & (d["neutral_sites"] > 0))
                f = json.loads((a.results / name / f"fit_{chrom}.json").read_text())
                return d, f["params"]
            data, pf = one(a.full)
            flat, pb = one(a.bgs_only)
            if len(flat["start"]) != len(data["start"]) or not np.array_equal(flat["start"], data["start"]):
                raise SystemExit(f"{chrom}: {a.full} and {a.bgs_only} arrays have different segments")
            p_full, logb = predict(pf, data)
            p_bgs, _ = predict(pb, flat)
            p_nu = np.full(len(p_full), np.nan)
            key, found = f"{a.full} / {a.bgs_only}", [a.results / a.full]
            tol = 0.02  # prepare drops sites with fewer than the sampled copies (<1% of sites)
        else:
            found = sorted(a.ident.rglob(chrom + ".json"))
            if not found:
                raise SystemExit("No identifiability result for " + chrom)
            res = json.loads(found[-1].read_text())
            data = load_legacy(cfg["array_root"], [chrom])
            data = subset(data, data["neutral_sites"] > 0)
            flat = dict(data)
            flat["nu"] = np.full_like(data["nu"], np.average(data["nu"], weights=data["hom"] + data["het"]))
            p_best, key = best_params(res)
            p_full, logb = predict(p_best, data)
            p_bgs, _ = predict(res["B_only"]["params"], flat)
            p_nu, _ = predict(res["nu_only"]["params"], data)
            tol = 0.001

        mask = np.load(a.mask_dir / (chrom + ".npz"))["neutmask"].astype(bool)
        pos = np.flatnonzero(mask)
        seg = np.searchsorted(data["end"], pos, side="right")  # segment index of each neutral site
        inseg = (seg < len(data["end"])) & (pos >= data["start"][np.clip(seg, 0, len(seg) - 1)])
        pos, seg = pos[inseg], seg[inseg]
        n_mask = len(pos)
        n_arr = float(data["neutral_sites"].sum())
        if abs(n_mask - n_arr) > tol * n_arr:
            raise SystemExit(f"{chrom}: neutral mask ({n_mask}) and arrays ({n_arr:.0f}) disagree; "
                             "point --mask-dir to the mask used to build the arrays.")
        per_site_pairs = (data["hom"] + data["het"]) / data["neutral_sites"]
        per_site_het = data["het"] / data["neutral_sites"]

        edges, cm = genetic_map(a.map_dir / (chrom + ".rectab.txt"))
        d = signed_distance_cm(pos, focal[chrom], edges, cm)
        if a.effective:
            d = d * SELF_FACTOR
        b = np.floor((d + a.max_cm) / a.bin_cm).astype(np.int64)
        ok = np.isfinite(d) & (b >= 0) & (b < nb)

        w = per_site_pairs[seg]
        for name, val in (("full", p_full), ("bgs_only", p_bgs), ("nu_only", p_nu)):
            acc[name] += np.bincount(b[ok], weights=(w * val[seg])[ok], minlength=nb)
            tot[name] += float(np.sum(w * val[seg]))
        acc["B"] += np.bincount(b[ok], weights=(w * np.exp(logb)[seg])[ok], minlength=nb)
        acc["sites"] += np.bincount(b[ok], minlength=nb)
        acc["pairs"] += np.bincount(b[ok], weights=w[ok], minlength=nb)
        acc["het"] += np.bincount(b[ok], weights=per_site_het[seg][ok], minlength=nb)
        tot["pairs"] += float(w.sum())
        tot["het"] += float(per_site_het[seg].sum())
        log["chromosomes"][chrom] = {"fit": key, "source": str(found[-1]), "focal_intervals": int(len(focal[chrom])),
                                     "neutral_sites": int(n_mask), "sites_in_range": int(ok.sum())}
        print(f"{chrom}: {len(focal[chrom])} focal intervals, {ok.sum()} of {n_mask} neutral sites within "
              f"±{a.max_cm} cM (fit: {key})", flush=True)

    with np.errstate(invalid="ignore", divide="ignore"):
        pairs = acc["pairs"]
        obs = acc["het"] / pairs
        mean_obs = tot["het"] / tot["pairs"]
        rows = {"pi_obs": obs, "pi_obs_rel": obs / mean_obs}
        for name in ("full", "bgs_only", "nu_only"):
            pred = acc[name] / pairs
            rows["pi_" + name] = pred
            rows["pi_" + name + "_rel"] = pred / (tot[name] / tot["pairs"])
        rows["mean_B"] = acc["B"] / pairs
    centers = -a.max_cm + (np.arange(nb) + 0.5) * a.bin_cm
    cols = ["bin_center_cM", "neutral_sites", "pairs"] + list(rows)
    with open(a.out / "diversity_around_sites.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for i in range(nb):
            vals = [f"{centers[i]:.6g}", f"{acc['sites'][i]:.0f}", f"{pairs[i]:.6g}"] + [f"{rows[k][i]:.6g}" for k in rows]
            fh.write("\t".join(vals) + "\n")
    (a.out / "diversity_around_sites.json").write_text(json.dumps(log, indent=2) + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    good = acc["sites"] >= 100
    fig, ax = plt.subplots(figsize=(4.6, 3.2), layout="constrained")
    ax.plot(centers[good], rows["pi_obs_rel"][good], color="#2a78d6", lw=1.2, label="observed")
    ax.plot(centers[good], rows["pi_full_rel"][good], color="#eb6834", lw=1.6, label="predicted (BGS + mutation rate map)")
    ax.plot(centers[good], rows["pi_bgs_only_rel"][good], color="#1baf7a", lw=1.6, ls="--", label="predicted (BGS only)")
    unit = "effective cM (selfing-scaled)" if a.effective else "cM"
    label = "nearest focal site" if a.focal else f"nearest gene with ≥{a.min_ns:g} terminal NS substitution"
    ax.set_xlabel(f"distance to {label} ({unit})", fontsize=8)
    ax.set_ylabel("diversity level (π / π̄)", fontsize=8)
    ax.axhline(1, color="#c3c2b7", lw=0.6, zorder=0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=7)
    ax.legend(frameon=False, fontsize=7)
    for ext in ("png", "pdf"):
        fig.savefig(a.out / f"diversity_around_sites.{ext}", dpi=220)
    print("Wrote", a.out / "diversity_around_sites.tsv", "and plot")


if __name__ == "__main__":
    main()
