#!/usr/bin/env python3
"""Diversity corrected for mutation-rate variation: observed vs predicted along chromosomes.

For each window, observed pairwise diversity (discordant / all pairs, Murphy et
al. 2023 definition) and the model's predicted diversity are divided by the
window's mean relative mutation rate (nu, pair-weighted). Because
pi_pred = nu*B / (tau + nu*B) ~ nu*B/tau, the corrected prediction is essentially
the background-selection component B/tau; the corrected observation is the
diversity left once mutation-rate variation is removed (Murphy et al. 2023,
Fig. 3: "correct for relative mutation rate in each bin"). Both are shown
relative to their mean over retained windows.

Inputs: arrays and fits from scripts/run_annotation_fit.sbatch
  results/annotations/<name>/arrays.npz and fit_chrN.json (or fit_global.json with --global-fit)
Windows overlapping the centromere (data/inputs/centromeres.tsv) or within
1 Mb of a chromosome end are excluded from the statistics and drawn shaded.

Outputs in --out: mu_corrected_windows.tsv, mu_corrected_stats.tsv,
mu_corrected_profiles.{png,pdf}

Usage (from the project directory):
  python3 scripts/plot_mu_corrected.py --name bsanno --out results/mu_corrected/bsanno
"""

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bgs.data import load, subset  # noqa: E402
from bgs.model import predict  # noqa: E402
from bgs.outputs import read_fit  # noqa: E402


def centromeres():
    out = {}
    for line in (ROOT / "data/inputs/centromeres.tsv").read_text().splitlines()[1:]:
        if line.strip():
            c, a, b = line.split()[:3]
            out["chr" + c.replace("chr", "")] = (int(a), int(b))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--name", required=True)
    ap.add_argument("--results", type=Path, default=ROOT / "results/annotations")
    ap.add_argument("--global-fit", action="store_true", help="use fit_global.json for every chromosome")
    ap.add_argument("--window", type=int, default=100_000)
    ap.add_argument("--end-bp", type=int, default=1_000_000)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    d_all = load(a.results / a.name / "arrays.npz")
    cen = centromeres()
    rows, stats = [], []
    chroms = [c for c in ["chr1", "chr2", "chr3", "chr4", "chr5"] if c in set(d_all["chrom"])]
    for c in chroms:
        d = subset(d_all, (d_all["chrom"] == c) & (d_all["neutral_sites"] > 0))
        fit = read_fit(a.results / a.name / ("fit_global.json" if a.global_fit else f"fit_{c}.json"))
        p, _ = predict(fit["params"], d)
        pairs = d["hom"] + d["het"]
        length = int(d_all["end"][d_all["chrom"] == c].max())
        nb = (length + a.window - 1) // a.window
        # segments may cross window boundaries: split pairs in proportion to overlap
        acc = {k: np.zeros(nb) for k in ("pairs", "het", "pred", "nu")}
        for s, e, pr, h, pp, nu in zip(d["start"], d["end"], pairs, d["het"], p, d["nu"]):
            for w in range(int(s // a.window), int((e - 1) // a.window) + 1):
                f = (min(e, (w + 1) * a.window) - max(s, w * a.window)) / (e - s)
                acc["pairs"][w] += pr * f
                acc["het"][w] += h * f
                acc["pred"][w] += pr * pp * f
                acc["nu"][w] += pr * nu * f
        with np.errstate(invalid="ignore", divide="ignore"):
            obs = acc["het"] / acc["pairs"]
            pred = acc["pred"] / acc["pairs"]
            nu = acc["nu"] / acc["pairs"]
            obs_c, pred_c = obs / nu, pred / nu
        starts = np.arange(nb) * a.window
        excl = (starts < a.end_bp) | (starts + a.window > length - a.end_bp)
        if c in cen:
            excl |= (starts + a.window > cen[c][0]) & (starts < cen[c][1])
        ok = ~excl & (acc["pairs"] > 0) & np.isfinite(obs_c)
        for lab, o, q in (("mu_corrected", obs_c, pred_c), ("uncorrected", obs, pred)):
            orel, prel = o[ok] / o[ok].mean(), q[ok] / q[ok].mean()
            r = float(np.corrcoef(orel, prel)[0, 1])
            stats.append((c, lab, int(ok.sum()), r, r * r, float(np.polyfit(prel, orel, 1)[0])))
        m_o, m_p = obs_c[ok].mean(), pred_c[ok].mean()
        for i in range(nb):
            rows.append((c, starts[i], min(starts[i] + a.window, length), acc["pairs"][i], obs[i], pred[i], nu[i],
                         obs_c[i] / m_o, pred_c[i] / m_p, int(excl[i])))
    with open(a.out / "mu_corrected_windows.tsv", "w") as fh:
        fh.write("chrom\twin_start\twin_end\tpairs\tpi_obs\tpi_pred\tnu_mean\tpi_obs_mucorr_rel\tpi_pred_mucorr_rel\texcluded\n")
        for r in rows:
            fh.write("\t".join([r[0], str(r[1]), str(r[2])] + [f"{v:.6g}" for v in r[3:9]] + [str(r[9])]) + "\n")
    with open(a.out / "mu_corrected_stats.tsv", "w") as fh:
        fh.write("chrom\tversion\tn_windows\tr\tr2\tslope_obs_on_pred\n")
        for s in stats:
            fh.write(f"{s[0]}\t{s[1]}\t{s[2]}\t{s[3]:.3f}\t{s[4]:.3f}\t{s[5]:.3f}\n")
    print(f"{'chrom':6s} {'version':13s} {'n':>4s} {'r':>6s} {'r2':>6s} {'slope':>6s}")
    for s in stats:
        print(f"{s[0]:6s} {s[1]:13s} {s[2]:4d} {s[3]:6.3f} {s[4]:6.3f} {s[5]:6.2f}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(chroms), 1, figsize=(7.2, 1.8 * len(chroms)), layout="constrained", squeeze=False)
    for ax, c in zip(axes[:, 0], chroms):
        R = [r for r in rows if r[0] == c]
        x = np.array([(r[1] + r[2]) / 2e6 for r in R])
        o = np.array([r[7] for r in R])
        q = np.array([r[8] for r in R])
        ex = np.array([r[9] for r in R], bool)
        has = np.array([r[3] > 0 for r in R])
        o[~has] = np.nan
        q[~has] = np.nan
        if c in cen:
            ax.axvspan(cen[c][0] / 1e6, cen[c][1] / 1e6, color="#e9e7e1", lw=0, zorder=0)
        ax.plot(x, o, "o", ms=2.4, color="#2a78d6", mec="none", alpha=0.75, label="observed π / local mutation rate")
        ax.plot(x, q, "-", lw=1.6, color="#eb6834", label="predicted π / local mutation rate (≈ B/τ)")
        st = [s for s in stats if s[0] == c and s[1] == "mu_corrected"][0]
        ax.text(0.005, 0.96, f"{c}   r = {st[3]:.2f}", transform=ax.transAxes, va="top", fontsize=8)
        ax.set_ylabel("relative to mean", fontsize=7)
        ax.set_ylim(0, max(2.5, np.nanpercentile(o[~ex], 99) * 1.1))
        ax.set_xlim(0, x.max() + a.window / 2e6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(labelsize=7)
        _ = ex
    axes[-1, 0].set_xlabel("position (Mb)", fontsize=8)
    axes[0, 0].legend(frameon=False, fontsize=7, loc="upper right", ncol=2, bbox_to_anchor=(1, 1.35))
    for ext in ("png", "pdf"):
        fig.savefig(a.out / f"mu_corrected_profiles.{ext}", dpi=220)
    print("Written:", a.out)


if __name__ == "__main__":
    main()
