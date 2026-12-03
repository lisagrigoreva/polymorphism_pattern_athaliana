"""Chromosome arrays and saved model states."""

import ast
import hashlib
import re
from pathlib import Path

import numpy as np

from .model import GRID, U_REF, BS_SCALE

ROW_KEYS = ("chrom", "start", "end", "b_codes", "nu", "hom", "het", "neutral_sites")
META_KEYS = ("sample_size", "grid", "u_ref", "bs_scale")
LABEL = "athaliana_10kb_grid9_self99_ds_te.BS1.9.CS0.0"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024**2), b""):
            digest.update(block)
    return digest.hexdigest()


def validate(data):
    missing = set(ROW_KEYS + META_KEYS) - set(data)
    if missing:
        raise ValueError("Missing array fields: " + ", ".join(sorted(missing)))
    n = len(data["start"])
    if n == 0 or any(len(data[key]) != n for key in ROW_KEYS):
        raise ValueError("Every segment array must have the same positive row count.")
    if np.asarray(data["b_codes"]).shape != (n, 9):
        raise ValueError("b_codes must have shape (segments, 9).")
    if np.shape(data["grid"]) != (9,) or not np.allclose(data["grid"], GRID, rtol=1e-8, atol=0):
        raise ValueError("Expected the nine-class selection grid.")
    if int(data["sample_size"]) < 2 or int(data["sample_size"]) != float(data["sample_size"]):
        raise ValueError("sample_size must be an integer of at least two allele copies.")
    if not np.isfinite(float(data["u_ref"])) or float(data["u_ref"]) <= 0:
        raise ValueError("u_ref must be positive and finite.")
    if not np.isfinite(float(data["bs_scale"])) or float(data["bs_scale"]) <= 1:
        raise ValueError("bs_scale must be finite and greater than one.")
    for key in ("start", "end", "b_codes", "nu", "hom", "het", "neutral_sites"):
        if not np.all(np.isfinite(data[key])):
            raise ValueError(key + " contains nonfinite values.")
    for key in ("start", "end", "neutral_sites"):
        if np.any(data[key] != np.floor(data[key])):
            raise ValueError(key + " must contain integers.")
    if np.any(data["end"] <= data["start"]) or np.any(data["start"] < 0):
        raise ValueError("Segments must be zero-based half-open intervals of positive length.")
    if np.any(data["nu"] <= 0) or np.any(data["b_codes"] < 0):
        raise ValueError("nu must be positive and B-map codes must be nonnegative.")
    if np.any(data["b_codes"] != np.floor(data["b_codes"])):
        raise ValueError("b_codes must contain raw integer map codes, not decoded B values.")
    if np.any(data["neutral_sites"] < 0) or np.any(data["neutral_sites"] > data["end"] - data["start"]):
        raise ValueError("Neutral-site counts must lie between zero and segment length.")
    if np.any(data["hom"] < 0) or np.any(data["het"] < 0):
        raise ValueError("Pair counts cannot be negative.")
    pairs_per_site = int(data["sample_size"]) * (int(data["sample_size"]) - 1) / 2
    if not np.allclose(data["hom"] + data["het"], data["neutral_sites"] * pairs_per_site, rtol=1e-10, atol=1e-6):
        raise ValueError("Pair denominators disagree with neutral_sites and sample_size.")
    for chrom in np.unique(data["chrom"]):
        mask = data["chrom"] == chrom
        starts, ends = data["start"][mask], data["end"][mask]
        if np.any(starts[1:] < ends[:-1]):
            raise ValueError("Segments must be ordered and nonoverlapping within each chromosome.")
    return data


def load(path):
    with np.load(path, allow_pickle=False) as archive:
        data = {key: archive[key] for key in ROW_KEYS + META_KEYS}
    return validate(data)


def save(path, data):
    validate(data)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **data)


def subset(data, selection):
    return {key: value[selection] if key in ROW_KEYS else value for key, value in data.items()}


def concatenate(chunks):
    if not chunks:
        raise ValueError("No chromosome arrays were supplied.")
    for chunk in chunks:
        validate(chunk)
        for key in META_KEYS:
            if not np.array_equal(chunk[key], chunks[0][key]):
                raise ValueError("Cannot combine different " + key + " settings.")
    data = {key: np.concatenate([chunk[key] for chunk in chunks]) for key in ROW_KEYS}
    data.update({key: chunks[0][key] for key in META_KEYS})
    return validate(data)


def legacy_array_paths(root, chromosomes=None):
    root = Path(root)
    # Accept either athaliana/ itself or the compressed-array directory.
    if (root / "compress_grid9_self99_ds_te").is_dir():
        root = root / "compress_grid9_self99_ds_te"
    fields = {"sg": ("sarr", "sarr"), "bs": ("barr", "barr"),
              "nu": ("uarr", "NA.uarr"), "nt": ("narr", "POP1.narr"),
              "dv": ("darr", "NA.darr")}
    return {chrom: {key: root / folder / (chrom + "." + LABEL + "." + suffix + ".npz")
                    for key, (folder, suffix) in fields.items()}
            for chrom in chromosomes or ["chr1", "chr2", "chr3", "chr4", "chr5"]}


def load_legacy(root, chromosomes=None):
    chunks = []
    for chrom, paths in legacy_array_paths(root, chromosomes).items():
        def read(key):
            with np.load(paths[key], allow_pickle=False) as z:
                return z[key]
        lengths = read("sg").reshape(-1)
        ends = np.cumsum(lengths, dtype=np.int64)
        nt = read("nt")
        dv = read("dv")
        chunks.append({
            "chrom": np.full(len(lengths), chrom), "start": ends - lengths, "end": ends,
            "b_codes": read("bs"),
            "nu": read("nu").reshape(-1),
            "hom": nt[:, 0], "het": nt[:, 1], "neutral_sites": dv[:, 0],
            "sample_size": np.array(500), "grid": GRID.copy(),
            "u_ref": np.array(U_REF), "bs_scale": np.array(BS_SCALE),
        })
    return concatenate(chunks)


def read_state(path):
    """Read RunStruct fields."""
    fields = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("--") and "=" in line:
            key, raw = line[2:].split("=", 1)
            wrapped = re.fullmatch(r"(?:np\.)?(?:array|float64|float32|int64|int32)\((.*)\)", raw.strip())
            if wrapped:
                raw = wrapped.group(1)
            try:
                fields[key] = ast.literal_eval(raw)
            except (ValueError, SyntaxError):
                fields[key] = raw
    if "params" not in fields:
        raise ValueError("No parameter vector in " + str(path))
    return fields
