#!/usr/bin/env python3
"""Build a background-selection target annotation (calc_bkgd CONS_TABLE BEDs).

Combines any of these sources into one set of selected sites per chromosome:
  --gff FILE --features CDS [five_prime_UTR three_prime_UTR ...]
        features from a TAIR10/Araport11 GFF3 (CDS of transposable-element genes
        are skipped unless --keep-te-genes)
  --bed FILE                 intervals, e.g. conserved elements or CNSs (repeatable)
  --scores FILE --top-fraction F
        per-base conservation scores (bigWig via pyBigWig, bedGraph, or wig
        fixedStep/variableStep); keeps the top fraction F of scored bases on
        chromosomes 1-5 (threshold computed genome-wide)

Neutral sites (the neutral masks used for the fit) are removed from the targets
unless --keep-neutral, so the sites assumed neutral are never also selected.

Output (in --out): chrN.<name>.merged.bed for N = 1..5 (0-based, half-open,
sorted, merged), and <name>.summary.json with bp per chromosome, genome
fraction, neutral bp removed and overlap with CDS (if --gff given).

Examples (from the project directory):
  # coding sequence without the four-fold neutral sites
  python3 scripts/make_targets.py --name cds_no4d --gff $GFF --features CDS --out targets/cds_no4d
  # CDS + UTRs
  python3 scripts/make_targets.py --name cds_utr --gff $GFF \\
      --features CDS five_prime_UTR three_prime_UTR --out targets/cds_utr
  # CDS + Brassicaceae CNSs
  python3 scripts/make_targets.py --name cds_cns --gff $GFF --features CDS \\
      --bed haudry2013_cns_tair10.bed --out targets/cds_cns
  # top 15% of PhastCons scores
  python3 scripts/make_targets.py --name phastcons15 --scores Ath_PhastCons.bw \\
      --top-fraction 0.15 --gff $GFF --out targets/phastcons15
"""

import argparse
import gzip
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CHROMS = ["chr1", "chr2", "chr3", "chr4", "chr5"]


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def norm_chrom(c):
    m = re.search(r"(?i)^(?:ath_|at)?(?:chr(?:omosome)?)?_?0*([1-5])$", str(c).strip())
    return "chr" + m.group(1) if m else None


def read_lengths(path):
    out = {}
    for line in open(path):
        f = line.split()
        if len(f) >= 2 and norm_chrom(f[0]):
            out[norm_chrom(f[0])] = int(f[1])
    return out


def gff_features(path, features, keep_te):
    """Intervals (0-based half-open) of the requested GFF3 feature types."""
    te_genes, tx_gene, rows = set(), {}, []
    for line in open_text(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        if f[2] == "transposable_element_gene":
            te_genes.add(attrs.get("ID", ""))
        elif f[2] in ("mRNA", "transcript") and "ID" in attrs:
            tx_gene[attrs["ID"]] = attrs.get("Parent", "")
        if f[2] in features:
            c = norm_chrom(f[0])
            if c:
                parents = [p.strip() for p in attrs.get("Parent", "").split(",") if p.strip()]
                rows.append((c, int(f[3]) - 1, int(f[4]), parents))
    out = {c: [] for c in CHROMS}
    skipped = 0
    for c, a, b, parents in rows:
        genes = {tx_gene.get(p, p) for p in parents}
        if not keep_te and genes & te_genes:
            skipped += 1
            continue
        out[c].append((a, b))
    return out, skipped


def read_bed(path):
    out = {c: [] for c in CHROMS}
    for line in open_text(path):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.split()
        c = norm_chrom(f[0])
        if c and len(f) >= 3:
            out[c].append((int(f[1]), int(f[2])))
    return out


def read_scores(path, lengths):
    """Per-base score arrays (NaN = unscored) for chr1-5."""
    arr = {c: np.full(n, np.nan, dtype=np.float32) for c, n in lengths.items()}
    p = str(path).lower()
    if p.endswith((".bw", ".bigwig")):
        try:
            import pyBigWig
        except ImportError:
            raise SystemExit("bigWig input needs pyBigWig: python3 -m pip install --only-binary=:all: pyBigWig "
                             "(or convert with bigWigToBedGraph and pass the bedGraph)")
        bw = pyBigWig.open(str(path))
        for name, n in bw.chroms().items():
            c = norm_chrom(name)
            if c in arr:
                v = np.asarray(bw.values(name, 0, min(n, len(arr[c]))), dtype=np.float32)
                arr[c][:len(v)] = v
        return arr
    chrom, pos, step, span, mode = None, 0, 1, 1, None
    for line in open_text(path):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        if line.startswith(("fixedStep", "variableStep")):
            mode = line.split()[0]
            kv = dict(t.split("=") for t in line.split()[1:])
            chrom = norm_chrom(kv["chrom"])
            pos = int(kv.get("start", 1)) - 1
            step, span = int(kv.get("step", 1)), int(kv.get("span", 1))
            continue
        f = line.split()
        if mode == "fixedStep":
            if chrom in arr and pos < len(arr[chrom]):
                arr[chrom][pos:pos + span] = float(f[0])
            pos += step
        elif mode == "variableStep":
            if chrom in arr:
                s = int(f[0]) - 1
                arr[chrom][s:s + span] = float(f[1])
        elif len(f) >= 4:  # bedGraph
            c = norm_chrom(f[0])
            if c in arr:
                arr[c][int(f[1]):int(f[2])] = float(f[3])
        else:
            raise SystemExit("Unrecognised score line: " + line[:80])
    return arr


def to_mask(intervals, n):
    m = np.zeros(n, bool)
    for a, b in intervals:
        m[max(a, 0):min(b, n)] = True
    return m


def mask_to_bed(m):
    d = np.diff(np.r_[0, m.view(np.int8), 0])
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--name", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--lengths", type=Path, default=ROOT / "data/inputs/chromosomes.txt")
    ap.add_argument("--neutral-mask-dir", type=Path, default=ROOT / "data/inputs/neutral_masks")
    ap.add_argument("--keep-neutral", action="store_true")
    ap.add_argument("--gff", type=Path)
    ap.add_argument("--features", nargs="+", default=[])
    ap.add_argument("--keep-te-genes", action="store_true")
    ap.add_argument("--bed", type=Path, action="append", default=[])
    ap.add_argument("--scores", type=Path)
    ap.add_argument("--top-fraction", type=float)
    a = ap.parse_args()
    if not (a.features or a.bed or a.scores):
        raise SystemExit("Give at least one source: --gff/--features, --bed or --scores.")
    if a.features and not a.gff:
        raise SystemExit("--features needs --gff.")
    if a.scores and not a.top_fraction:
        raise SystemExit("--scores needs --top-fraction (e.g. 0.15).")
    a.out.mkdir(parents=True, exist_ok=True)
    lengths = {c: n for c, n in read_lengths(a.lengths).items() if c in CHROMS}
    sel = {c: np.zeros(n, bool) for c, n in lengths.items()}
    summary = {"name": a.name, "sources": [], "chromosomes": {}}

    cds = None
    if a.gff:
        cds, _ = gff_features(a.gff, {"CDS"}, a.keep_te_genes)
    if a.features:
        feats, skipped = gff_features(a.gff, set(a.features), a.keep_te_genes)
        for c in sel:
            sel[c] |= to_mask(feats[c], lengths[c])
        summary["sources"].append({"gff": str(a.gff), "features": a.features,
                                   "te_gene_features_skipped": skipped})
    for bed in a.bed:
        iv = read_bed(bed)
        for c in sel:
            sel[c] |= to_mask(iv[c], lengths[c])
        summary["sources"].append({"bed": str(bed), "intervals": sum(len(v) for v in iv.values())})
    if a.scores:
        sc = read_scores(a.scores, lengths)
        allv = np.concatenate([v[np.isfinite(v)] for v in sc.values()])
        if not len(allv):
            raise SystemExit("No scores read for chromosomes 1-5; check chromosome names in " + str(a.scores))
        thr = float(np.quantile(allv, 1 - a.top_fraction))
        for c in sel:
            sel[c] |= np.isfinite(sc[c]) & (sc[c] >= thr)
        summary["sources"].append({"scores": str(a.scores), "top_fraction": a.top_fraction, "threshold": thr,
                                   "scored_bp": int(len(allv))})
        del sc, allv

    total = 0
    for c in CHROMS:
        n = lengths[c]
        removed = 0
        if not a.keep_neutral:
            neut = np.load(a.neutral_mask_dir / (c + ".npz"))["neutmask"].astype(bool)
            if len(neut) != n:
                raise SystemExit(f"{c}: neutral mask length {len(neut)} != chromosome length {n}")
            removed = int((sel[c] & neut).sum())
            sel[c] &= ~neut
        s, e = mask_to_bed(sel[c])
        with open(a.out / f"{c}.{a.name}.merged.bed", "w") as fh:
            for x, y in zip(s, e):
                fh.write(f"{c}\t{x}\t{y}\n")
        bp = int(sel[c].sum())
        total += bp
        info = {"selected_bp": bp, "fraction_of_chromosome": round(bp / n, 4), "intervals": int(len(s)),
                "neutral_bp_removed": removed}
        if cds is not None:
            cm = to_mask(cds[c], n)
            info["fraction_in_cds"] = round(float((sel[c] & cm).sum()) / max(bp, 1), 4)
        summary["chromosomes"][c] = info
        print(f"{c}: {bp:,} bp selected ({bp / n:.1%} of chromosome), {len(s):,} intervals, "
              f"{removed:,} neutral bp removed" + (f", {info['fraction_in_cds']:.0%} in CDS" if cds is not None else ""))
    summary["genome_fraction"] = round(total / sum(lengths.values()), 4)
    (a.out / f"{a.name}.summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"total: {total:,} bp ({summary['genome_fraction']:.1%} of chromosomes 1-5) -> {a.out}")


if __name__ == "__main__":
    main()
