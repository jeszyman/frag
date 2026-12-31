#!/usr/bin/env python3
"""frag_expected_motifs.py: how often each 4-mer occurs in the regions frag reads.

Counts every 4-mer that lies inside a region, on both strands, because a
fragment end can fall on either strand. frag_fprofiles.py divides the observed
end-motif fractions by these fractions, as in Zhou et al. 2023
(doi 10.1073/pnas.2220982120), so that a motif is not scored high for being
common in the genome. A 4-mer with a base other than A, C, G, or T is skipped.

Usage:
    frag_expected_motifs.py <reference.fa> <regions.bed> <out.tsv>

out.tsv: motif, count, fraction (256 rows).
"""

import argparse
import os
import sys
from itertools import product

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from frag_checks import check_nonempty  # noqa: E402

MOTIFS = ["".join(p) for p in product("ACGT", repeat=4)]
CODE = np.full(256, 255, dtype=np.uint8)
for i, base in enumerate("ACGT"):
    CODE[ord(base)] = CODE[ord(base.lower())] = i


def read_regions(path):
    """Region intervals per contig: {contig: [(start, end), ...]}."""
    bed = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], dtype={0: str})
    check_nonempty(bed, "regions")
    return {c: list(zip(d[1], d[2])) for c, d in bed.groupby(0)}


def read_contigs(path, wanted):
    """Yield (name, sequence bytes) for the wanted contigs of a FASTA."""
    name, parts = None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name in wanted:
                    yield name, b"".join(parts)
                name, parts = line[1:].split()[0].decode(), []
            elif name in wanted:
                parts.append(line.strip())
    if name in wanted:
        yield name, b"".join(parts)


def count_kmers(seq):
    """Counts of the 256 4-mers on the given strand of a sequence."""
    code = CODE[np.frombuffer(seq, dtype=np.uint8)]
    if len(code) < 4:
        return np.zeros(256, dtype=np.int64)
    known = code < 4
    known = known[:-3] & known[1:-2] & known[2:-1] & known[3:]
    kmer = (code[:-3] << 6) + (code[1:-2] << 4) + (code[2:-1] << 2) + code[3:]
    return np.bincount(kmer[known], minlength=256)


def both_strands(counts):
    """Add to each 4-mer the count of its reverse complement."""
    pair = str.maketrans("ACGT", "TGCA")
    other = [MOTIFS.index(m.translate(pair)[::-1]) for m in MOTIFS]
    return counts + counts[other]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("fasta", help="reference FASTA, uncompressed")
    p.add_argument("regions", help="regions the fragment ends come from (BED)")
    p.add_argument("out", help="motif, count, fraction (TSV)")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    regions = read_regions(args.regions)
    counts, seen = np.zeros(256, dtype=np.int64), set()
    for contig, seq in read_contigs(args.fasta, regions):
        seen.add(contig)
        for start, end in regions[contig]:
            counts += count_kmers(seq[start:end])
    if seen != set(regions):
        raise ValueError(
            f"[check] contigs not in the FASTA: {sorted(set(regions) - seen)}"
        )
    counts = both_strands(counts)
    if (counts == 0).any():
        raise ValueError("[check] a 4-mer never occurs in the regions")
    print(f"[check] 4-mers counted: {counts.sum()}", file=sys.stderr)
    out = pd.DataFrame(
        {"motif": MOTIFS, "count": counts, "fraction": counts / counts.sum()}
    )
    out.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
