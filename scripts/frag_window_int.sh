#!/usr/bin/env bash
set -euo pipefail

# frag_window_int.sh
# Count the weighted fragments that lie whole inside each genomic bin. A
# fragment that crosses a bin edge is counted in no bin.
# Fragment columns: chr, start, end, len, gc_strata, weight. Bin columns: chr,
# start, end, gc. Output: the bin columns, the sum of the weights, and the
# number of fragments, one row per bin in the order of the bin file.
# Usage: frag_window_int.sh <fragments.bed> <bins.bed> <output.tmp>

input="$1"
keep_bed="$2"
output="$3"

# The fragments are the -a file, which bedtools streams; it holds only the bins
# in memory. awk reads the bins first, for the order and the empty bins.
bedtools intersect -f 1.0 -wa -wb -a "$input" -b "$keep_bed" \
  | awk -F'\t' '
      NR == FNR {bin[NR] = $0; key[NR] = $1 FS $2 FS $3; n_bins = NR; next}
      {k = $7 FS $8 FS $9; weight[k] += $6; count[k]++}
      END {
        for (i = 1; i <= n_bins; i++)
          printf "%s\t%.6f\t%d\n", bin[i], weight[key[i]], count[key[i]]
      }' "$keep_bed" - > "$output"
