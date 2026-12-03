"""Command-line entry points; run with python -m bgs from the project folder."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import __version__
from .data import load, load_legacy, save, sha256, subset
from .model import fit, write_fit
from .outputs import prediction_tables, read_fit, reproduce, summary_tables
from .prepare import prepare

ROOT = Path(__file__).resolve().parent.parent


def main():
    parser = argparse.ArgumentParser(description="A. thaliana background-selection analysis.")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("check", help="Verify the bundled original data checksums.")
    p = commands.add_parser("reproduce", help="Summarize saved fits and plot the diversity table.")
    p.add_argument("--out", type=Path, default=Path("results/archived"))
    p = commands.add_parser("demo", help="Run the synthetic example.")
    p.add_argument("--out", type=Path, default=Path("results/demo"))
    p = commands.add_parser("prepare", help="Compress input data using a JSON configuration.")
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p = commands.add_parser("import-legacy", help="Import the original 25 compressed arrays.")
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--chrom", action="append")
    p.add_argument("--out", type=Path, required=True)
    p = commands.add_parser("fit", help="Fit nine deleterious rates and log10(tau).")
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--initial", type=Path, help="Optional JSON fit or archived RunStruct state.")
    p.add_argument("--chrom", action="append", help="Restrict to specified chromosomes; may be repeated.")
    p.add_argument("--maxiter", type=int, default=12000)
    p.add_argument("--maxfev", type=int, default=20000)
    p.add_argument("--out", type=Path, required=True)
    p = commands.add_parser("summarize", help="Summarize saved JSON fits or archived text states.")
    p.add_argument("files", nargs="+", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p = commands.add_parser("predict", help="Export model-consistent segment and optional window predictions.")
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--fit", type=Path, required=True)
    p.add_argument("--chrom", action="append")
    p.add_argument("--window-bp", type=int)
    p.add_argument("--allocation", choices=["exact", "proportional"], default="exact")
    p.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    if args.command == "check":
        manifest = json.loads((ROOT / "data/manifest.json").read_text())
        for entry in manifest:
            path = ROOT / entry["path"]
            if not path.is_file() or sha256(path) != entry["sha256"]:
                raise SystemExit("Checksum mismatch or missing file: " + entry["path"])
        print("Verified %d bundled original files." % len(manifest))
    elif args.command == "reproduce":
        reproduce(ROOT, args.out)
        print("Archived summaries and figures: " + str(args.out))
    elif args.command == "demo":
        from .demo import run_demo
        run_demo(args.out)
    elif args.command == "prepare":
        data = prepare(args.config, args.out)
        print("Prepared %d segments in %s" % (len(data["start"]), args.out))
    elif args.command == "import-legacy":
        data = load_legacy(args.root, args.chrom)
        save(args.out, data)
        print("Imported %d segments in %s" % (len(data["start"]), args.out))
    elif args.command in {"fit", "predict"}:
        data = load(args.data)
        if args.chrom:
            if not set(args.chrom).issubset(set(data["chrom"])):
                raise ValueError("Requested chromosome is absent from the data.")
            data = subset(data, np.isin(data["chrom"], args.chrom))
        if args.command == "fit":
            initial = read_fit(args.initial)["params"] if args.initial else None
            result = fit(data, initial, args.maxiter, args.maxfev)
            result["data_sha256"] = sha256(args.data)
            if args.initial:
                result["initial_source_sha256"] = sha256(args.initial)
            write_fit(args.out, result)
            print("Saved %s; objective=%.10f; converged=%s" % (args.out, result["objective"], result["success"]))
        else:
            prediction_tables(data, read_fit(args.fit), args.out, args.window_bp, args.allocation)
            provenance = {"data_sha256": sha256(args.data), "fit_sha256": sha256(args.fit),
                          "window_bp": args.window_bp, "requested_allocation": args.allocation,
                          "chromosomes": np.unique(data["chrom"]).tolist()}
            (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
            print("Predictions: " + str(args.out))
    elif args.command == "summarize":
        summary_tables(args.files, args.out)
        print("Summaries: " + str(args.out))


if __name__ == "__main__":
    main()
