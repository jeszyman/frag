#!/usr/bin/env Rscript

# -----------------------------------------------------------------------------
# gc_distro.R — per-library fragment GC-strata distribution.
# Input : bed_file    — fragment BED (chr, start, end, gc_raw, len)
# Output: distro_file — library_id, chr, gc_strata, fract_frags
# -----------------------------------------------------------------------------

# =============================================================================
# SECTION: PACKAGES
# =============================================================================

# The helpers sit beside this script; interactive sessions (no --file=) run from the repo root.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else "scripts"
source(file.path(script_dir, "frag_checks.R"))
source(file.path(script_dir, "frag_gc.R"))

# =============================================================================
# SECTION: ARGUMENT PARSING
# =============================================================================

# Positional args (repo convention): Snakemake passes input then output.
args <- commandArgs(trailingOnly = TRUE)
bed_file <- args[1]
distro_file <- args[2]

# =============================================================================
# SECTION: WORK FUNCTIONS
# =============================================================================

#' Fraction of a library's fragments per chromosome and GC stratum.
#'
#' @param frags data.table from keep_gc_frags().
#' @param bed_file Path of the BED (library_id parsed from its basename).
#' @return data.table (library_id, chr, gc_strata, fract_frags).
compute_gc_distro <- function(frags, bed_file) {
  distro <- frags[, .N, keyby = .(chr, gc_strata)]
  distro[, .(library_id = sub("\\.[^.]+\\.frag\\.bed$", "", basename(bed_file)),
             chr, gc_strata, fract_frags = N / sum(N))]
}

# =============================================================================
# SECTION: BODY
# =============================================================================

frags <- keep_gc_frags(read_frag_bed(bed_file))
check_nonempty(frags, "fragments of 100-220 bp and GC 0.20-0.80")
log_n(frags, "frags in the GC strata")

distro <- compute_gc_distro(frags, bed_file)
log_n(distro, "gc distro")

write.csv(distro, file = distro_file, row.names = FALSE)
