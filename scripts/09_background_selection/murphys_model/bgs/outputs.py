"""Fit summaries, diversity predictions and plots."""

import csv
import gzip
import json
from pathlib import Path

import numpy as np

from .data import read_state, sha256
from .model import GRID, U_REF, BS_SCALE, predict, summarize


def write_table(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_fit(path):
    path = Path(path)
    if path.suffix == ".json":
        return json.loads(path.read_text())
    state = read_state(path)
    return {"params": state["params"], "grid": GRID.tolist(),
            "u_ref": float(state.get("fixed.u_fix", U_REF)),
            "bs_scale": float(state.get("bscl", BS_SCALE)),
            "sample_size": int(state.get("stat.indv", 500)),
            "objective": state.get("stat.best_lh"),
            "success": state.get("op1.success"),
            "used_segments": state.get("stat.used_segs"),
            "total_pairs": state.get("stat.pairs"),
            "source": str(path), "source_sha256": sha256(path)}


def summary_tables(paths, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    fits, classes = [], []
    for path in paths:
        record = read_fit(path)
        summary = summarize(record["params"], np.asarray(record.get("grid", GRID)))
        label = Path(path).name.replace(".final.txt", "").replace(".json", "")
        pairs = record.get("total_pairs")
        n = int(record.get("sample_size", 500))
        fits.append({"fit": label, **{k: v for k, v in summary.items() if k not in {"rates", "fractions"}},
                     "objective": record.get("objective"), "success": record.get("success"),
                     "used_segments": record.get("used_segments"),
                     "neutral_sites": pairs / (n * (n - 1) / 2) if pairs is not None else record.get("neutral_sites"),
                     "source_sha256": sha256(path)})
        for coefficient, rate, share in zip(record.get("grid", GRID), summary["rates"], summary["fractions"]):
            classes.append({"fit": label, "s": coefficient, "udel": rate,
                            "fraction": share, "percent": 100 * share, "udel_over_u_ref": rate / float(record["u_ref"])})
    write_table(output / "fit_summary.tsv", list(fits[0]), fits)
    write_table(output / "selection_classes.tsv", list(classes[0]), classes)
    return fits, classes


def prediction_tables(data, fit_record, output, window_bp=None, allocation="exact", *, include_segments=True):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    for key in ("u_ref", "bs_scale", "sample_size", "grid"):
        if not np.allclose(data[key], fit_record[key], rtol=1e-10, atol=0):
            raise ValueError("Fit and arrays disagree on " + key)
    probability, log_b = predict(fit_record["params"], data)
    pairs = data["hom"] + data["het"]
    if include_segments:
        pi_obs = np.divide(data["het"], pairs, out=np.full(len(pairs), np.nan), where=pairs > 0)
        columns = ["chrom", "start", "end", "neutral_sites", "pairs", "discordant_pairs",
                   "pi_observed", "pi_predicted", "log_B"]
        segment_rows = (dict(zip(columns, values)) for values in zip(
            data["chrom"], data["start"], data["end"], data["neutral_sites"],
            pairs, data["het"], pi_obs, probability, log_b))
        write_table(output / "segment_predictions.tsv.gz", columns, segment_rows)
    if window_bp is None:
        return
    if window_bp <= 0:
        raise ValueError("window_bp must be positive.")
    crossing = ((data["start"] // window_bp) != ((data["end"] - 1) // window_bp)) & (pairs > 0)
    if crossing.any() and allocation != "proportional":
        raise ValueError("Some segments cross window boundaries. Reprepare with matching window_bp, or explicitly use --allocation proportional for an approximate export.")
    rows = []
    for chrom in np.unique(data["chrom"]):
        indices = np.flatnonzero(data["chrom"] == chrom)
        length = int(data["end"][indices].max())
        bins = (length + window_bp - 1) // window_bp
        denominators, discordant, predicted = np.zeros((3, bins))
        for i in indices:
            left, right = int(data["start"][i]), int(data["end"][i])
            for b in range(left // window_bp, (right - 1) // window_bp + 1):
                fraction = (min(right, (b + 1) * window_bp) - max(left, b * window_bp)) / (right - left)
                denominators[b] += pairs[i] * fraction
                discordant[b] += data["het"][i] * fraction
                predicted[b] += pairs[i] * probability[i] * fraction
        obs = np.divide(discordant, denominators, out=np.full(bins, np.nan), where=denominators > 0)
        pred = np.divide(predicted, denominators, out=np.full(bins, np.nan), where=denominators > 0)
        mean_obs = discordant.sum() / denominators.sum() if denominators.sum() else np.nan
        mean_pred = predicted.sum() / denominators.sum() if denominators.sum() else np.nan
        for b in range(bins):
            rows.append({"chrom": chrom, "win_start": b * window_bp, "win_end": min((b + 1) * window_bp, length),
                         "pairs": denominators[b], "pi_observed": obs[b], "pi_predicted": pred[b],
                         "pi_obs_rel": obs[b] / mean_obs if mean_obs > 0 else np.nan,
                         "pi_pred_rel": pred[b] / mean_pred,
                         "allocation": "proportional" if crossing.any() else "exact"})
    write_table(output / "window_predictions.tsv", list(rows[0]), rows)


def plot_windows(table, output, title="Diversity", centromeres=None, *, relative=True):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    with open(table) as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if relative:
        observed, expected, ylabel = "pi_obs_rel", "pi_pred_rel", "Relative diversity"
    else:
        observed, expected, ylabel = "pi_observed", "pi_predicted", "Pairwise diversity (π)"
    chromosomes = sorted({r["chrom"] for r in rows})
    fig, axes = plt.subplots(len(chromosomes), 1, figsize=(9, 1.9 * len(chromosomes)), squeeze=False, layout="constrained")
    for chrom, ax in zip(chromosomes, axes[:, 0]):
        group = [r for r in rows if r["chrom"] == chrom]
        starts = np.array([float(r["win_start"]) for r in group]) / 1e6
        ends = np.array([float(r["win_end"]) for r in group]) / 1e6
        x = (starts + ends) / 2
        ax.plot(x, [float(r[observed]) for r in group], color="#304f75", lw=1,
                marker=".", markersize=2.5, label="Observed")
        ax.plot(x, [float(r[expected]) for r in group], color="#2b826e", lw=1,
                marker=".", markersize=2.5, label="Expected")
        if centromeres and chrom in centromeres:
            left, right = centromeres[chrom]
            ax.axvspan(left / 1e6, right / 1e6, color="#ddd6ca", alpha=0.55, zorder=-1)
        ax.set(title=chrom, ylabel=ylabel, xlabel="Position (Mb)", xlim=(starts.min(), ends.max()))
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e5e7eb", linewidth=0.5)
    axes[0, 0].legend(frameon=False, loc="upper right", fontsize=8)
    fig.suptitle(title)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(output / ("diversity_profiles." + extension), dpi=180)
    plt.close(fig)


def reproduce(package_root, output):
    package_root, output = Path(package_root), Path(output)
    paths = sorted((package_root / "data/archive/fits").glob("*.final.txt"))
    if len(paths) != 6:
        raise ValueError("Expected six archived final states.")
    summary_tables(paths, output)
    table = package_root / "data/archive/diversity_100kb.tsv"
    centers = {}
    with open(package_root / "data/inputs/centromeres.tsv") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            centers["chr" + row["chrom"].removeprefix("chr")] = (int(row["start"]), int(row["stop"]))
    plot_windows(table, output, centromeres=centers)
    (output / "diversity_100kb.tsv").write_bytes(table.read_bytes())
    provenance = {"fit_source": "saved final states",
                  "figure_source": "saved diversity table; original values",
                  "figure_table_sha256": sha256(table),
                  "note": "The command that generated the table predictions is unverified."}
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
