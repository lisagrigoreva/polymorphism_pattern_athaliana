#!/usr/bin/env python3
"""Call A. thaliana-lineage substitutions from 3-species codon alignments.

Alignments: one FASTA per orthogroup with sequences named
  >Athaliana <transcript id>   (e.g. AT1G10280.1; or just >Athaliana with --og-map)
  >Alyrata   <id>
  >Crubella  <id>
codon-aligned (length a multiple of 3, gaps as '---').

Parsimony on the tree ((A. thaliana, A. lyrata), C. rubella): a nucleotide is a
thaliana-lineage substitution when A. thaliana differs from A. lyrata and
A. lyrata equals C. rubella. Codons with gaps, ambiguous bases or a stop codon
in any species are skipped. Each substitution is classified by comparing the
A. thaliana codon with the ancestral codon (the thaliana codon with the derived
base(s) replaced by the A. lyrata base): nonsynonymous (NS) if the amino acid
changes, synonymous (S) otherwise.

Genome positions come from the CDS features of the transcript in a GFF3
(TAIR10/Araport11 style: CDS rows with Parent=<transcript id>). A transcript is
used only if its CDS length equals the ungapped A. thaliana sequence (or exceeds
it by exactly one terminal stop codon).

Optional --counts-dir: drop substitutions that are not fixed in the sample,
i.e. where the A. thaliana derived base has frequency below --min-derived-freq
among called copies in frqcount/chrN.POP1.all.frq.count.gz (sites absent from
the count file are kept: no variant called).

Outputs in --out:
  thaliana_NS_substitutions.bed   chrom, start, end, name (OG|transcript|codon|anc>der)
  thaliana_S_substitutions.bed
  substitutions_per_gene.tsv      per transcript: NS and S counts, codons used
  summary.json

Usage on clip:
  python3 scripts/call_thaliana_substitutions.py \\
      --alignments /groups/nordborg/projects/selfing/03.results/dna_orthofinderpc/Renamed_Alignments \\
      --gff <TAIR10 or Araport11 GFF3> \\
      --counts-dir /groups/nordborg/projects/selfing/bckg_sel/HumanLinkedSelectionMaps/athaliana/frqcount \\
      --out results/substitutions
"""

import argparse
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

BASES = set("ACGT")
CODE = dict(zip(
    [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
SPECIES = ("Athaliana", "Alyrata", "Crubella")


def open_text(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open_text(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].strip(), []
        else:
            buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def by_species(seqs):
    out = {}
    for header, s in seqs.items():
        parts = header.split(None, 1)
        if parts and parts[0] in SPECIES:
            if parts[0] in out:  # more than one sequence per species: not 1:1:1
                return None
            out[parts[0]] = (parts[1] if len(parts) > 1 else "", s)
    return out if len(out) == 3 else None


def read_gff_cds(path, wanted):
    """CDS segments per transcript id: {tid: (chrom, strand, [(start1, end1), ...])}."""
    cds = defaultdict(list)
    info = {}
    for line in open_text(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        for parent in re.findall(r"Parent=([^;]+)", f[8]):
            for tid in parent.split(","):
                tid = re.sub(r"^(transcript|mRNA|rna):", "", tid.strip())  # Ensembl-style IDs
                if tid in wanted:
                    cds[tid].append((int(f[3]), int(f[4])))
                    info[tid] = (f[0], f[6])
    return {t: (info[t][0], info[t][1], sorted(set(v))) for t, v in cds.items()}


def cds_positions(strand, segments):
    """0-based genome positions of CDS bases in transcript order."""
    pos = []
    for a, b in segments:
        pos.extend(range(a - 1, b))
    return pos[::-1] if strand == "-" else pos


def norm_chrom(c):
    m = re.match(r"(?i)^(?:chr)?([1-5])$", str(c))
    return "chr" + m.group(1) if m else None


def load_counts(counts_dir, chrom, positions):
    """Allele counts at the requested 0-based positions: {pos: {base: count}}."""
    want = set(positions)
    out = {}
    files = sorted(Path(counts_dir).glob(chrom + ".*frq.count*"))
    if not files:
        raise SystemExit(f"No frq.count file for {chrom} in {counts_dir}")
    for line in open_text(files[0]):
        f = line.split()
        if len(f) < 5 or not f[1].isdigit():  # header lines (CHROM / #CHROM) and malformed rows
            continue
        p = int(f[1]) - 1
        if p in want:
            d = {}
            for tok in f[4:]:
                if ":" in tok:
                    a, n = tok.rsplit(":", 1)
                    if a.upper() in BASES:
                        d[a.upper()] = d.get(a.upper(), 0) + int(float(n))
            out[p] = d
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignments", type=Path, required=True)
    ap.add_argument("--gff", type=Path, required=True)
    ap.add_argument("--og-map", type=Path,
                    help="TSV with columns orthogroup and gene_id (e.g. the dN/dS table); "
                         "used when alignment headers carry only the species name")
    ap.add_argument("--counts-dir", type=Path)
    ap.add_argument("--min-derived-freq", type=float, default=0.95)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    files = sorted(a.alignments.glob("*_aligned.fasta")) or sorted(a.alignments.glob("*.fa*"))
    stats = defaultdict(int)
    records = []  # (chrom, pos0, kind, name)
    per_gene = {}
    alns = []
    for fn in files:
        s = by_species(read_fasta(fn))
        if s is None:
            stats["alignment_not_1to1to1"] += 1
            continue
        lens = {len(v[1]) for v in s.values()}
        if len(lens) != 1 or lens.pop() % 3:
            stats["alignment_bad_length"] += 1
            continue
        alns.append((re.split(r"[._]", fn.name)[0], s))
    og_map = {}
    if a.og_map:
        import csv
        for r in csv.DictReader(open_text(a.og_map), delimiter="\t"):
            og_map[r["orthogroup"].strip()] = r["gene_id"].strip()
    resolved = []
    for og, s in alns:
        tid = s["Athaliana"][0].split()[0] if s["Athaliana"][0].split() else og_map.get(og)
        if not tid:
            stats["no_transcript_id"] += 1
            continue
        resolved.append((og, tid, s))
    if not resolved:
        raise SystemExit("No A. thaliana transcript IDs: headers carry only species names; pass --og-map.")
    alns = resolved
    wanted = {tid for _, tid, _ in alns}
    gff = read_gff_cds(a.gff, wanted)

    for og, tid, s in alns:
        th, ly, cr = s["Athaliana"][1], s["Alyrata"][1], s["Crubella"][1]
        if tid not in gff:
            stats["transcript_not_in_gff"] += 1
            continue
        chrom_raw, strand, segs = gff[tid]
        chrom = norm_chrom(chrom_raw)
        if chrom is None:
            stats["transcript_not_on_chr1_5"] += 1
            continue
        pos = cds_positions(strand, segs)
        ungapped = len(th.replace("-", ""))
        if len(pos) not in (ungapped, ungapped + 3):
            stats["cds_length_mismatch"] += 1
            continue
        stats["alignments_used"] += 1
        k = -1  # index into ungapped thaliana sequence
        n_ns = n_s = codons = 0
        for c in range(0, len(th), 3):
            tc, lc, rc = th[c:c + 3], ly[c:c + 3], cr[c:c + 3]
            idx = []
            for x in tc:
                if x != "-":
                    k += 1
                    idx.append(k)
            if not (set(tc) <= BASES and set(lc) <= BASES and set(rc) <= BASES):
                stats["codons_skipped_gap_or_N"] += 1
                continue
            if "*" in (CODE[tc], CODE[lc], CODE[rc]):
                stats["codons_skipped_stop"] += 1
                continue
            codons += 1
            derived = [i for i in range(3) if tc[i] != lc[i] and lc[i] == rc[i]]
            if not derived:
                continue
            anc = "".join(lc[i] if i in derived else tc[i] for i in range(3))
            if CODE[anc] == "*":
                stats["codons_skipped_stop"] += 1
                continue
            kind = "NS" if CODE[anc] != CODE[tc] else "S"
            for i in derived:
                name = f"{og}|{tid}|codon{c // 3 + 1}|{CODE[anc]}>{CODE[tc]}|{lc[i]}>{tc[i]}"
                records.append((chrom, pos[idx[i]], kind, name, tc[i], strand))
            if kind == "NS":
                n_ns += 1
            else:
                n_s += 1
        per_gene[tid] = (og, chrom, n_ns, n_s, codons)

    # complement for minus-strand genes when comparing with allele counts (counts are on + strand)
    comp = str.maketrans("ACGT", "TGCA")
    if a.counts_dir:
        by_chrom = defaultdict(list)
        for r in records:
            by_chrom[r[0]].append(r[1])
        counts = {}
        for chrom, ps in by_chrom.items():
            counts[chrom] = load_counts(a.counts_dir, chrom, ps)
            print(f"{chrom}: read allele counts at {len(counts[chrom])} of {len(set(ps))} substitution sites", flush=True)
        kept = []
        for r in records:
            chrom, p, kind, name, base, strand = r
            d = counts[chrom].get(p)
            if d:
                der = base if strand == "+" else base.translate(comp)
                tot = sum(d.values())
                if tot and d.get(der, 0) / tot < a.min_derived_freq:
                    stats["dropped_not_fixed_" + kind] += 1
                    continue
            kept.append(r)
        records = kept

    for kind in ("NS", "S"):
        rows = sorted((r for r in records if r[2] == kind), key=lambda r: (r[0], r[1]))
        with open(a.out / f"thaliana_{kind}_substitutions.bed", "w") as fh:
            for chrom, p, _, name, _, strand in rows:
                fh.write(f"{chrom}\t{p}\t{p + 1}\t{name}\t0\t{strand}\n")
        stats[kind + "_substitutions_written"] = len(rows)
    with open(a.out / "substitutions_per_gene.tsv", "w") as fh:
        fh.write("transcript\torthogroup\tchrom\tNS_codons\tS_codons\tcodons_compared\n")
        for tid, (og, chrom, n_ns, n_s, codons) in sorted(per_gene.items()):
            fh.write(f"{tid}\t{og}\t{chrom}\t{n_ns}\t{n_s}\t{codons}\n")
    stats["alignment_files"] = len(files)
    (a.out / "summary.json").write_text(json.dumps(dict(stats), indent=2) + "\n")
    for key in sorted(stats):
        print(f"{key}: {stats[key]}")


if __name__ == "__main__":
    main()
