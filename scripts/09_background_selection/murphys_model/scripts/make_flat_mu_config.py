#!/usr/bin/env python3
"""Make an array-building config with a uniform (flat) mutation rate.

Copies an existing analysis config (e.g. config/analysis.json or
config/analysis_<name>.json) and replaces every chromosome's mutation map with a
uniform map (relative rate 1 everywhere). Neutral masks, allele counts, B maps
and the downsampling seed are unchanged, so the per-site data are identical and
objectives are directly comparable with the source annotation.

Usage (from the project directory):
  python3 scripts/make_flat_mu_config.py --source config/analysis.json --name bsanno_flatmu
  sbatch scripts/run_annotation_fit.sbatch bsanno_flatmu
"""

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--map-out", type=Path, default=ROOT / "data/inputs/flat_mutation_map.tsv")
    a = ap.parse_args()
    cfg = json.loads(a.source.read_text())
    coords = cfg.get("mutation_coordinates", "one-based-inclusive")
    with open(a.map_out, "w") as fh:
        fh.write("chrom\tstart\tend\trate\n")
        for c, spec in cfg["chromosomes"].items():
            n = int(spec["length"])
            start = 1 if coords == "one-based-inclusive" else 0
            fh.write(f"{c}\t{start}\t{n}\t1.0\n")
    for spec in cfg["chromosomes"].values():
        spec["mutation_map"] = str(a.map_out.resolve())
    cfg["mutation_map_note"] = f"uniform relative mutation rate (from {a.source.name})"
    out = ROOT / "config" / f"analysis_{a.name}.json"
    out.write_text(json.dumps(cfg, indent=2) + "\n")
    print(f"flat map: {a.map_out}\nconfig:   {out}\nrun:      sbatch scripts/run_annotation_fit.sbatch {a.name}")


if __name__ == "__main__":
    main()
