#!/usr/bin/env python3
"""Net benefit of restricting cfDNA to a fragment-length window, per sample.

Inputs (read-only, on the lab-bucket mount):
  per_bam_fragment_frequencies.tsv  one row per sample, columns bp_50..bp_450,
                                    each row sums to 1
  sample_selection_metadata.tsv     sample, tf (ichorCNA tumor fraction),
                                    selected (cancer / healthy / other)

For a window w = [lo, hi] and each cancer sample i:
  r_i(w)  fraction of that sample's fragments inside the window
  e_i(w)  factor by which the window raises tumor fraction. The sample is
          treated as a two-part mixture, tumor fraction tf_i of tumor-derived
          fragments and (1 - tf_i) of fragments with the mean healthy length
          distribution, so the tumor fraction inside the window is
          1 - (1 - tf_i) * H(w) / r_i(w), where H(w) is the mean healthy
          fraction inside the window; e_i is that value divided by tf_i.
  B_i(w)  e_i(w) * sqrt(r_i(w)); the window gives a net gain in
          copy-number signal-to-noise when B > 1.

The window is read from window.json ({"lo": int, "hi": int}) beside this file.
The last line printed is the result of record: benefit_median=<value>.
"""

import csv
import json
import math
import os
import random
import statistics

DATA_DIR = "/mnt/gcs/lilli/ewing/analysis_bundle/permutation_bootstrap_jeff"
HERE = os.path.dirname(os.path.abspath(__file__))
N_BOOT = 2000


def read_tsv(name):
    with open(os.path.join(DATA_DIR, name), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def window_fraction(row, lo, hi):
    return sum(float(row[f"bp_{length}"]) for length in range(lo, hi + 1))


def main():
    with open(os.path.join(HERE, "window.json")) as fh:
        window = json.load(fh)
    lo, hi = int(window["lo"]), int(window["hi"])
    if not 50 <= lo <= hi <= 450:
        raise SystemExit("window must satisfy 50 <= lo <= hi <= 450")

    meta = {row["sample"]: row for row in read_tsv("sample_selection_metadata.tsv")}
    freqs = {row["sample"]: row for row in read_tsv("per_bam_fragment_frequencies.tsv")}

    cancer = sorted(s for s in freqs if meta.get(s, {}).get("selected") == "cancer")
    healthy = sorted(s for s in freqs if meta.get(s, {}).get("selected") == "healthy")

    healthy_fraction = statistics.mean(window_fraction(freqs[s], lo, hi) for s in healthy)

    benefit = []
    retained = []
    enrichment = []
    for sample in cancer:
        tf = float(meta[sample]["tf"])
        r = window_fraction(freqs[sample], lo, hi)
        e = (1 - (1 - tf) * healthy_fraction / r) / tf
        retained.append(r)
        enrichment.append(e)
        benefit.append(e * math.sqrt(r))

    rng = random.Random(1)
    n = len(benefit)
    boot = sorted(
        statistics.median(rng.choices(benefit, k=n)) for _ in range(N_BOOT)
    )
    ci_low = boot[int(0.025 * N_BOOT)]
    ci_high = boot[int(0.975 * N_BOOT) - 1]

    print(f"window={lo}-{hi}")
    print(f"n_cancer={n} n_healthy={len(healthy)}")
    print(f"healthy_fraction_in_window={healthy_fraction:.4f}")
    print(f"retained_median={statistics.median(retained):.4f}")
    print(f"enrichment_median={statistics.median(enrichment):.4f}")
    print(f"samples_with_benefit_above_1={sum(b > 1 + 1e-9 for b in benefit)}/{n}")
    print(f"benefit_ci95={ci_low:.4f},{ci_high:.4f}")
    print(f"benefit_median={statistics.median(benefit):.4f}")


if __name__ == "__main__":
    main()
