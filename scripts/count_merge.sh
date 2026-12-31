#!/usr/bin/env bash
set -euo pipefail

# count_merge.sh
# Merge the named fragment count files into a single TSV. Other count files in
# the same folder are not read. Rows follow the file names in byte order, so
# the table does not depend on the order of the arguments.
# Expects filenames: {library_id}.{ref_name}.cnt_{length}.tmp
# Usage: count_merge.sh <output.tsv> <count_file>...

if [ "$#" -lt 2 ]; then
    echo "Usage: count_merge.sh <output.tsv> <count_file>..." >&2
    exit 2
fi

out_tsv="${1}"
shift

for file in "$@"; do
    if [ ! -f "$file" ]; then
        echo "[count_merge] ERROR: count file not found: $file" >&2
        exit 1
    fi
done

echo -e "library\tlen_class\tchr\tstart\tend\tgc\tcount\tcount_raw" > "$out_tsv"

while IFS= read -r file; do
    base=$(basename "$file" .tmp)
    # Parse library_id and len_class from filename: lib001.chr22.cnt_short
    library_id="${base%%.*}"
    len_class="${base##*.cnt_}"
    awk -v lib="$library_id" -v lc="$len_class" \
        'BEGIN{OFS="\t"} {print lib, lc, $0}' "$file" >> "$out_tsv"
done < <(printf '%s\n' "$@" | LC_ALL=C sort)
