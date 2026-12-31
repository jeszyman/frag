#!/usr/bin/env python3
"""frag_fprofiles.py: share of each end-motif profile (F-profile) in each library.

Both results come from the same end-motif frequencies: the observed fraction of
a 4-mer divided by its fraction in the genome regions, rescaled to sum to 1.

founder: the profiles in <founder.tsv>, the same for every run. The six profiles
         of Zhou et al. 2023 come from tools/get_founder_fprofiles.py.
learned: k profiles found by NMF in the libraries of this run. Their number and
         their meaning change with the libraries.

The fit is non-negative least squares (NNLS) of a library on the profiles, and
the weights are reported as percentages that sum to 100. The profiles are scaled
to sum to 1 before the fit, so a library mixed half and half from two profiles
is 50 and 50.

Usage:
    frag_fprofiles.py <fractions.tsv> <expected.tsv> <founder.tsv> <k> \\
        <founder_out.tsv> <learned_out.tsv> <learned_profiles_out.tsv>
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from sklearn.decomposition import NMF

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from frag_checks import check_nonempty, log_n  # noqa: E402


def read_table(path, label):
    """A motif-indexed table; stops when it is empty."""
    return check_nonempty(pd.read_csv(path, sep="\t", index_col=0), label)


def same_motifs(table, motifs, label):
    """The table in the order of motifs; stops when the motif sets differ."""
    if set(table.index) != set(motifs) or table.index.has_duplicates:
        raise ValueError(f"[check] {label}: motifs differ from the library table")
    return table.loc[motifs]


def normalize(observed, expected):
    """Observed over expected motif fractions, each library summing to 1."""
    ratio = observed.div(expected, axis=0)
    return ratio / ratio.sum()


def learn_profiles(freq, k):
    """k motif profiles (profile x motif) found by NMF, each summing to 1."""
    limit = min(freq.shape)
    if k > limit:
        print(
            f"[check] learned profiles: {limit}, not {k}, from {limit} libraries",
            file=sys.stderr,
        )
    nmf = NMF(
        n_components=min(k, limit), init="random", random_state=42, max_iter=100000
    )
    parts = nmf.fit(freq.T.values).components_
    parts = parts[parts.sum(axis=1) > 0]
    names = [f"fprof{i + 1}" for i in range(len(parts))]
    return pd.DataFrame(
        parts / parts.sum(axis=1, keepdims=True), index=names, columns=freq.index
    )


def shares(freq, profiles, label):
    """Percentage of each profile in each library (profile x library)."""
    out = {}
    for lib in freq:
        weight, _ = nnls(profiles.values.T, freq[lib].values)
        r = np.corrcoef(weight @ profiles.values, freq[lib].values)[0, 1]
        print(
            f"[check] {label} {lib}: correlation of fitted and observed {r:.3f}",
            file=sys.stderr,
        )
        out[lib] = 100 * weight / weight.sum()
    return pd.DataFrame(out, index=profiles.index)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("fractions", help="motif x library fraction matrix (TSV)")
    p.add_argument(
        "expected", help="motif, count, fraction in the genome regions (TSV)"
    )
    p.add_argument("founder", help="motif x published profile table (TSV)")
    p.add_argument("k", type=int, help="number of profiles to learn from the libraries")
    p.add_argument("founder_out", help="published profile x library percentages (TSV)")
    p.add_argument("learned_out", help="learned profile x library percentages (TSV)")
    p.add_argument("learned_profiles_out", help="learned profile x motif table (TSV)")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    observed = log_n(
        read_table(args.fractions, "motif fractions"), "motifs read"
    ).fillna(0)
    expected = same_motifs(
        read_table(args.expected, "expected"), observed.index, "expected"
    )
    founder = same_motifs(
        read_table(args.founder, "founder"), observed.index, "founder"
    )
    freq = normalize(observed, expected["fraction"])

    founder = (founder / founder.sum()).T
    shares(freq, founder, "founder").to_csv(args.founder_out, sep="\t")

    learned = learn_profiles(freq, args.k)
    shares(freq, learned, "learned").to_csv(args.learned_out, sep="\t")
    learned.to_csv(args.learned_profiles_out, sep="\t")


if __name__ == "__main__":
    main()
