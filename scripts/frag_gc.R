#!/usr/bin/env Rscript
## frag_gc.R: the fragments and GC strata of the GC correction, sourced by
## gc_distro.R and weight_frags_by_gc.R (after frag_checks.R) so that both take
## the same ones. Limits as in LUCAS 02-gc_counts.r.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1)  # the rules reserve one thread

GC_LEN    <- c(100L, 220L)  # fragment length (bp)
GC_STRATA <- c(0.20, 0.80)  # GC fraction, rounded to 0.01

#' Read a fragment BED (chr, start, end, gc_raw, len).
read_frag_bed <- function(path) {
  bed <- fread(path, sep = "\t", header = FALSE)
  check_nonempty(bed, "fragment BED")
  setnames(bed, c("chr", "start", "end", "gc_raw", "len"))
  log_n(bed, "frags read")
}

#' Keep the fragments of the GC correction and add their stratum.
#' gc_pct is the stratum as a whole percent, an exact key for joins.
keep_gc_frags <- function(bed) {
  bed <- bed[len >= GC_LEN[1] & len <= GC_LEN[2]]
  bed[, gc_strata := round(gc_raw, 2)]
  bed <- bed[gc_strata >= GC_STRATA[1] & gc_strata <= GC_STRATA[2]]
  bed[, gc_pct := as.integer(round(gc_strata * 100))]
  bed[]
}
