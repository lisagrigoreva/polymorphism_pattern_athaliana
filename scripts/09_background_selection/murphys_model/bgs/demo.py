"""Synthetic data for testing preprocessing and inference."""

import json
from pathlib import Path

import numpy as np

from .data import sha256
from .model import GRID, U_REF, BS_SCALE, fit, write_fit
from .outputs import prediction_tables, summary_tables, plot_windows
from .prepare import prepare


def run_demo(output):
    output = Path(output).resolve()
    inputs = output / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261104)
    length, segment_size = 20000, 100
    mask = np.zeros(length, bool)
    mask[::3] = True
    np.savez_compressed(inputs / "neutral.npz", neutmask=mask)
    codes = rng.integers(0, 60, size=(length // segment_size, 9))
    maps = []
    for j, coefficient in enumerate(GRID):
        name = "class_%d.bkgd" % j
        with open(inputs / name, "w") as stream:
            stream.write("#PARAM_T=%.12g\n#PARAM_U=%.12g\n#BKGD_SCALE=100\n" % (coefficient, U_REF))
            np.savetxt(stream, np.c_[codes[:, j], np.full(len(codes), segment_size)], fmt="%d")
        maps.append("inputs/" + name)
    nu = 0.8 + 0.4 * rng.random(length // segment_size)
    with open(inputs / "mutation.tsv", "w") as stream:
        stream.write("#chrom\tstart\tend\tsub_rate\n")
        for i, value in enumerate(nu):
            stream.write("chrDemo\t%d\t%d\t%.15g\n" % (i * segment_size + 1, (i + 1) * segment_size, value))
    log_b = (codes * np.log1p(-1 / BS_SCALE)) @ np.linspace(0.025, 0.065, 9)
    p = nu * np.exp(log_b) / (100 + nu * np.exp(log_b))
    positions = np.flatnonzero(mask)
    allele_frequency = (1 - np.sqrt(1 - 2 * p[positions // segment_size])) / 2
    alternate = rng.binomial(1000, allele_frequency)
    with open(inputs / "counts.tsv", "w") as stream:
        stream.write("#POS\tREF_COUNT\tALT_COUNT\n")
        for pos, alt in zip(positions, alternate):
            stream.write("%d\t%d\t%d\n" % (pos + 1, 1000 - alt, alt))
    config = {"sample_size": 500, "seed": 17, "window_bp": 1000,
              "mutation_coordinates": "one-based-inclusive",
              "chromosomes": {"chrDemo": {"length": length, "neutral_mask": "inputs/neutral.npz",
                              "counts": "inputs/counts.tsv", "mutation_map": "inputs/mutation.tsv", "b_maps": maps}}}
    config_path = output / "demo.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n")
    arrays_path = output / "arrays.npz"
    arrays = prepare(config_path, arrays_path)
    result = fit(arrays, maxiter=12000, maxfev=20000)
    result["data_sha256"] = sha256(arrays_path)
    write_fit(output / "fit.json", result)
    summary_tables([output / "fit.json"], output)
    prediction_tables(arrays, result, output, window_bp=1000)
    plot_windows(output / "window_predictions.tsv", output, title="Synthetic data")
    if result["objective"] > result["initial_objective"]:
        raise RuntimeError("Demo optimization failed to improve the objective.")
    print("Demo complete: %s" % output)
    print("Objective %.8f -> %.8f; converged=%s" % (result["initial_objective"], result["objective"], result["success"]))
    return result
