"""Compress neutral masks, allele counts and precomputed maps."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from .data import concatenate, save, sha256
from .model import GRID, U_REF, BS_SCALE


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_bmap(path, length, coefficient, scale=BS_SCALE, tail_tolerance=0):
    header = {}
    with open_text(path) as stream:
        for line in stream:
            if line.startswith("#") and "=" in line:
                key, value = line[1:].strip().split("=", 1)
                header[key] = value
    raw = np.loadtxt(path, comments="#", ndmin=2)
    if raw.shape[1] != 2:
        raise ValueError("B maps require two columns: integer code and segment length.")
    codes, spans = raw[:, 0], raw[:, 1]
    if np.any(codes < 0) or np.any(codes != np.floor(codes)):
        raise ValueError("B-map codes must be nonnegative integers.")
    if np.any(spans <= 0) or np.any(spans != np.floor(spans)):
        raise ValueError("B-map segment lengths must be positive integers.")
    spans = spans.astype(np.int64)
    gap = int(length - spans.sum())
    if gap and not (0 < gap <= tail_tolerance):
        raise ValueError("B-map coverage disagrees with chromosome length: " + str(path))
    spans[-1] += gap
    for key, expected in [("BKGD_SCALE", scale), ("PARAM_U", U_REF)]:
        if key in header and not np.isclose(float(header[key]), expected, rtol=1e-8, atol=0):
            raise ValueError("Incompatible " + key + " in " + str(path))
    if "RECOMB_RATE_SCALE" in header and not np.isclose(float(header["RECOMB_RATE_SCALE"]), 1.9801980198019821e-10, rtol=1e-8, atol=0):
        raise ValueError("The B-map header does not use the documented SELF99 recombination scaling: " + str(path))
    if "PARAM_T" in header and not np.isclose(float(header["PARAM_T"]), coefficient, rtol=1e-8, atol=5.1e-9):
        raise ValueError("B maps are in the wrong selection-class order: " + str(path))
    return np.cumsum(spans), codes, gap


def read_mutation_map(path, chrom, length, coordinates):
    rows = []
    with open_text(path) as stream:
        for line in stream:
            fields = line.split()
            if not fields or line.startswith("#") or fields[0] in {"chrom", "chromosome"}:
                continue
            if fields[0] != chrom:
                continue
            start, end = int(fields[1]), int(fields[2])
            if coordinates == "one-based-inclusive":
                start -= 1
            elif coordinates != "zero-based-half-open":
                raise ValueError("Unknown mutation-map coordinate convention.")
            rows.append((start, end, float(fields[3])))
    if not rows:
        raise ValueError("No mutation-map intervals for " + chrom)
    values = np.asarray(rows)
    starts, ends, rates = values.T
    if starts[0] != 0 or ends[-1] != length or np.any(starts[1:] != ends[:-1]) or np.any(ends <= starts):
        raise ValueError("Mutation-map intervals must be ordered and cover the entire chromosome without gaps.")
    if np.any(rates <= 0) or not np.all(np.isfinite(rates)):
        raise ValueError("Mutation-map values must be positive and finite.")
    return ends.astype(np.int64), rates


def read_counts(path, chrom, mask, sample_size, rng):
    """Read VCFtools-style counts or POS/REF_COUNT/ALT_COUNT TSV.

    Positions are one-based. Ineligible variant sites are removed from the
    neutral denominator, including sites with fewer than sample_size copies.
    The input neutral mask must already encode eligibility at absent sites.
    """
    positions, refs, alts = [], [], []
    removed = 0
    previous = -1
    with open_text(path) as stream:
        for line in stream:
            f = line.split()
            if not f or line.startswith("#") or f[0].lower() in {"pos", "position", "chrom"}:
                continue
            if len(f) >= 5 and ":" in f[4]:
                if f[0].lower().removeprefix("chr") != str(chrom).lower().removeprefix("chr"):
                    raise ValueError("Unexpected chromosome in " + str(path))
                position = int(f[1]) - 1
                alleles = [item.split(":", 1) for item in f[4:]]
                valid = len(alleles) == 2 and int(f[2]) == 2 and all(a in "ACGT" and len(a) == 1 for a, _ in alleles)
                if valid:
                    ref, alt = (int(item[1]) for item in alleles)
                    if ref + alt != int(f[3]):
                        raise ValueError("N_CHR disagrees with allele counts.")
                else:
                    ref, alt = 0, 0
            elif len(f) == 3:
                position, ref, alt = int(f[0]) - 1, int(f[1]), int(f[2])
                valid = True
            else:
                raise ValueError("Unrecognized allele-count row: " + line[:120])
            if position <= previous or position < 0 or position >= len(mask):
                raise ValueError("Allele-count positions must be unique, sorted and inside the chromosome.")
            previous = position
            if not mask[position]:
                continue
            if ref < 0 or alt < 0:
                raise ValueError("Allele counts cannot be negative.")
            if not valid or ref + alt < sample_size:
                mask[position] = False
                removed += 1
                continue
            positions.append(position)
            refs.append(ref)
            alts.append(alt)
    positions = np.asarray(positions, np.int64)
    refs, alts = np.asarray(refs, np.int64), np.asarray(alts, np.int64)
    ref_sample = rng.hypergeometric(refs, alts, sample_size)
    discordant = ref_sample.astype(float) * (sample_size - ref_sample)
    return positions, discordant, removed


def prepare(config_path, output_path):
    config_path = Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    n0 = int(config.get("sample_size", 500))
    if n0 < 2:
        raise ValueError("sample_size must be at least two.")
    seed = int(config.get("seed", 1))
    window_bp = int(config.get("window_bp", 100000))
    if window_bp <= 0:
        raise ValueError("window_bp must be positive.")
    coordinates = config.get("mutation_coordinates", "one-based-inclusive")
    provenance = {"source": "bgs.prepare", "configuration": config,
                  "coordinate_convention": "zero-based-half-open", "inputs": [], "chromosomes": {}}
    chunks = []
    for chrom, spec in config["chromosomes"].items():
        length = int(spec["length"])
        def resolve(value):
            path = (config_path.parent / value).resolve()
            if not path.is_file():
                raise FileNotFoundError(path)
            provenance["inputs"].append({"path": str(path), "sha256": sha256(path)})
            return path
        with np.load(resolve(spec["neutral_mask"]), allow_pickle=False) as z:
            mask = np.asarray(z["neutmask"], bool).copy()
        if mask.shape != (length,):
            raise ValueError(chrom + ": neutral-mask length disagrees with configuration.")
        if len(spec["b_maps"]) != 9:
            raise ValueError("Exactly nine ordered B-map files are required.")
        maps = [read_bmap(resolve(path), length, coefficient,
                          tail_tolerance=int(config.get("bmap_tail_tolerance_bp", 0)))
                for path, coefficient in zip(spec["b_maps"], GRID)]
        mutation_ends, mutation_rates = read_mutation_map(resolve(spec["mutation_map"]), chrom, length, coordinates)
        ends = np.unique(np.concatenate([np.asarray(mutation_ends)] + [np.asarray(m[0]) for m in maps]
                                        + [np.arange(window_bp, length, window_bp)]))
        starts = np.r_[0, ends[:-1]]
        codes = np.column_stack([values[np.searchsorted(map_ends, starts, side="right")]
                                 for map_ends, values, _ in maps])
        nu = mutation_rates[np.searchsorted(mutation_ends, starts, side="right")]
        chrom_seed = int.from_bytes(hashlib.sha256(chrom.encode()).digest()[:4], "little")
        rng = np.random.default_rng(np.random.SeedSequence([seed, chrom_seed]))
        positions, discordant, removed = read_counts(resolve(spec["counts"]), chrom, mask, n0, rng)
        neutral_positions = np.flatnonzero(mask)
        neutral = np.bincount(np.searchsorted(ends, neutral_positions, side="right"), minlength=len(ends))
        het = np.bincount(np.searchsorted(ends, positions, side="right"), weights=discordant, minlength=len(ends))
        pairs = neutral * (n0 * (n0 - 1) / 2)
        chunks.append({"chrom": np.full(len(ends), chrom), "start": starts, "end": ends,
                       "b_codes": codes, "nu": nu, "hom": pairs - het, "het": het,
                       "neutral_sites": neutral, "sample_size": np.array(n0), "grid": GRID.copy(),
                       "u_ref": np.array(U_REF), "bs_scale": np.array(BS_SCALE)})
        provenance["chromosomes"][chrom] = {"segments": len(ends), "neutral_sites": int(neutral.sum()),
                                             "removed_neutral_variants": removed,
                                             "bmap_tail_adjustments_bp": [m[2] for m in maps]}
    data = concatenate(chunks)
    save(output_path, data)
    Path(str(output_path) + ".provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    return data
