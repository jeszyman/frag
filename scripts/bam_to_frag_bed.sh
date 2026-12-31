#!/usr/bin/env bash
set -euo pipefail

# bam_to_frag_bed.sh
# Convert a BAM of fixmated read pairs to a fragment-level BED with GC and length.
# bedtools bamtobed -bedpe pairs two records only when they are adjacent in the
# BAM, and the pipeline passes a coordinate-sorted BAM, so samtools collate
# first puts the two reads of each pair next to each other. A read whose mate
# is absent from the BAM is dropped before bedtools: as the last record it
# would give a false row built from the pair before it.
# A fragment runs from the smaller start to the larger end of its two reads,
# whichever read comes first, and a fragment longer than max_len is dropped.
# Output columns: chr, start, end, gc_fraction, fragment_length, sorted by
# chr, start, end so the rows do not depend on the order collate writes.
# Usage: bam_to_frag_bed.sh <in.bam> <ref.fa> <out.bed>

input_bam="$1"
params_fasta="$2"
output_frag_bed="$3"

# Longest fragment kept (bp). config.schema.yaml holds length_hist.end to it.
max_len=1000

# Precondition: input BAM must contain reads. A header-only BAM propagates
# silently through bedtools bamtobed and produces an empty frag.bed that
# breaks downstream R scripts with opaque "NULL data.table" errors.
in_reads=$(samtools idxstats "$input_bam" 2>/dev/null | awk '{s += $3} END {print s+0}')
if [[ "$in_reads" -eq 0 ]]; then
  echo "ERROR: bam_to_frag_bed: $input_bam contains zero reads" >&2
  exit 1
fi

# Precondition: BAM @SQ names must overlap FASTA index chromosomes. bedtools
# nuc silently emits bogus rows when a read's chrom is not in the FASTA.
if [[ -f "${params_fasta}.fai" ]]; then
  bam_sn=$(samtools view -H "$input_bam" | awk '$1=="@SQ" {sub("SN:","",$2); print $2}' | sort -u)
  fai_chroms=$(cut -f1 "${params_fasta}.fai" | sort -u)
  if [[ -z "$(comm -12 <(echo "$bam_sn") <(echo "$fai_chroms"))" ]]; then
    echo "ERROR: bam_to_frag_bed: $input_bam @SQ and ${params_fasta}.fai share zero overlap" >&2
    echo "  BAM sample:   $(echo "$bam_sn"     | head -3 | tr '\n' ' ')" >&2
    echo "  FASTA sample: $(echo "$fai_chroms" | head -3 | tr '\n' ' ')" >&2
    echo "  Likely cause: 'chr' prefix mismatch between BAM header and reference FASTA." >&2
    exit 1
  fi
fi

# Temp files of samtools collate and sort go to a scratch dir, as in
# filter_alignments.sh, and are removed on exit.
tmp_base="${TMPDIR_SAMTOOLS:-${TMPDIR:-/tmp}}"
mkdir -p "$tmp_base"
tmp_dir=$(mktemp -d "$tmp_base/bam_to_frag_bed.XXXXXX")
trap 'rm -rf "$tmp_dir"' EXIT

samtools collate -O -u "$input_bam" "$tmp_dir/collate" \
  | samtools view -h - \
  | awk -F'\t' '
      /^@/ {print; next}
      $1 == held_name {print held; print; held_name = ""; next}
      {held = $0; held_name = $1}' \
  | samtools view -u - \
  | bedtools bamtobed -bedpe -i stdin \
  | awk -F'\t' -v OFS='\t' -v max_len="$max_len" '
      $1 == $4 {
        start = ($2 < $5) ? $2 : $5
        end = ($3 > $6) ? $3 : $6
        if (end - start <= max_len) print $1, start, end
      }' \
  | bedtools nuc -fi "$params_fasta" -bed stdin \
  | awk -v OFS='\t' '{print $1,$2,$3,$5,$12}' \
  | sed '1d' \
  | LC_ALL=C sort -T "$tmp_dir" -k1,1 -k2,2n -k3,3n > "$output_frag_bed"

# Postcondition: output BED must be non-empty.
lines=$(wc -l < "$output_frag_bed")
if [[ "$lines" -eq 0 ]]; then
  echo "ERROR: bam_to_frag_bed: $output_frag_bed is empty" >&2
  echo "  Input BAM read count: $in_reads" >&2
  echo "  Likely cause: no intra-chromosome paired reads, or bedtools nuc dropped rows due to identifier mismatch." >&2
  exit 1
fi
echo "[bam_to_frag_bed] OK: $lines fragments in $output_frag_bed" >&2
