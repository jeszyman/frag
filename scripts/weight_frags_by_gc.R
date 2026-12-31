#!/usr/bin/env Rscript

# -----------------------------------------------------------------------------
# weight_frags_by_gc.R: GC weight per fragment toward the healthy libraries.
# weight = healthy fraction / library fraction of the fragment's chromosome and
# GC stratum (gcCorrectTarget in the LUCAS code, Mathios et al. 2021).
# Input : healthy_med: RDS of healthy fractions (chr, gc_strata, med_frag_fract)
#         distro: CSV of the library's fractions, from gc_distro.R
#         frag_bed: fragment BED (chr, start, end, gc_raw, len)
# Output: weighted: BED (chr, start, end, len, gc_strata, weight), in the order
#         of the input; fragments with no healthy target are left out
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

# Positional args (repo convention): Snakemake passes inputs then output.
args <- commandArgs(trailingOnly = TRUE)
healthy_med_file <- args[1]
distro_file      <- args[2]
bed_file         <- args[3]
weighted_file    <- args[4]

# =============================================================================
# SECTION: WORK FUNCTIONS
# =============================================================================

#' Weight per chromosome and GC stratum.
#'
#' @param healthy data.table (chr, gc_strata, med_frag_fract).
#' @param own data.table (chr, gc_strata, fract_frags).
#' @return data.table (chr, gc_pct, weight), strata in both tables only.
stratum_weights <- function(healthy, own) {
  healthy[, gc_pct := as.integer(round(gc_strata * 100))]
  own[, gc_pct := as.integer(round(gc_strata * 100))]
  merge(healthy, own, by = c("chr", "gc_pct"))[
    , .(chr, gc_pct, weight = signif(med_frag_fract / fract_frags, 8))]
}

# =============================================================================
# SECTION: BODY
# =============================================================================

healthy <- as.data.table(readRDS(healthy_med_file))
assert_cols(healthy, c("chr", "gc_strata", "med_frag_fract"), "healthy_med")
own <- fread(distro_file)
assert_cols(own, c("chr", "gc_strata", "fract_frags"), "gc distro")
weights <- stratum_weights(healthy, own)

frags <- keep_gc_frags(read_frag_bed(bed_file))
n_in <- nrow(frags)
frags[weights, on = .(chr, gc_pct), weight := i.weight]
weighted <- frags[!is.na(weight), .(chr, start, end, len, gc_strata, weight)]
check_nonempty(weighted, "weighted fragments")
log_n(weighted, "frags weighted")
message(sprintf("[gc_weight] %d of %d fragments in the GC strata have no healthy target; mean weight %.4f",
                n_in - nrow(weighted), n_in, mean(weighted$weight)))

fwrite(weighted, weighted_file, sep = "\t", col.names = FALSE, quote = FALSE, scipen = 20)
