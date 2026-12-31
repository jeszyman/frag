#!/usr/bin/env bash
set -euo pipefail

# bwa_mem_markdup_stream.sh
# Align paired FASTQs with BWA MEM, add mate tags (fixmate -m), coordinate
# sort, mark duplicates (samtools markdup), and index. Duplicates are flagged
# (0x400), not removed; the filtered BAM drops them. Every read carries one
# read group whose ID, SM, and LB are the library id. The batch size of BWA MEM
# is fixed (-K), because its default grows with the thread count and the insert
# size is estimated per batch.
# Usage: bwa_mem_markdup_stream.sh <ref.fa> <r1.fq.gz> <r2.fq.gz> <out.bam> <threads> <library_id>

if [[ $# -ne 6 ]]; then
  echo "Usage: bwa_mem_markdup_stream.sh <ref.fa> <r1.fq.gz> <r2.fq.gz> <out.bam> <threads> <library_id>" >&2
  exit 2
fi

ref="$1"
r1="$2"
r2="$3"
out_bam="$4"
threads="$5"
library_id="$6"
read_group="@RG\tID:${library_id}\tSM:${library_id}\tLB:${library_id}"

# Sort temp files go next to the output, not to the working directory.
tmp_prefix="${out_bam%.bam}.tmp.$$"

# One fifth of the threads (at least one per program) go to fixmate, sort, and
# markdup, and the rest to BWA MEM. Below four threads each program has one.
helpers=$(( threads / 5 ))
if (( helpers < 3 )); then helpers=3; fi
bwa_threads=$(( threads - helpers ))
if (( bwa_threads < 1 )); then bwa_threads=1; fi
sort_threads=$(( (helpers - 1) / 2 ))
markdup_threads=$(( helpers - 1 - sort_threads ))

# samtools -@ counts the threads beyond the main one.
bwa mem -M -K 100000000 -t "$bwa_threads" -R "$read_group" "$ref" "$r1" "$r2" \
  | samtools fixmate -@ 0 -m -u - - \
  | samtools sort -@ $(( sort_threads - 1 )) -u -T "${tmp_prefix}.sort" - \
  | samtools markdup -@ $(( markdup_threads - 1 )) -T "${tmp_prefix}.markdup" - "$out_bam"

samtools index -@ $(( threads - 1 )) "$out_bam"

dups=$(samtools view -c -f 1024 "$out_bam")
echo "[bwa_mem_markdup_stream] OK: $out_bam holds $dups reads marked duplicate" >&2
samtools flagstat "$out_bam" >&2
