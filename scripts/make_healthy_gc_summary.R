#!/usr/bin/env Rscript

# -----------------------------------------------------------------------------
# make_healthy_gc_summary.R — median GC-strata fragment fraction across healthy libs.
# Input : healthy_libs_str — space-separated paths to per-library gc_distro CSVs
# Output: healthy_med_file — RDS of (chr, gc_strata, med_frag_fract)
# -----------------------------------------------------------------------------

# =============================================================================
# SECTION: PACKAGES
# =============================================================================

packages <- c("tidyverse")
suppressPackageStartupMessages(
  invisible(lapply(packages, require, character.only = TRUE))
)
# The helpers sit beside this script; interactive sessions (no --file=) run from the repo root.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else "scripts"
source(file.path(script_dir, "frag_checks.R"))

# =============================================================================
# SECTION: ARGUMENT PARSING
# =============================================================================

# Positional args: the output, then one GC distribution CSV per healthy library.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: make_healthy_gc_summary.R <healthy_med.rds> <gc_distro.csv>...")
}
healthy_med_file     <- args[1]
healthy_libs_distros <- args[-1]

# =============================================================================
# SECTION: WORK FUNCTIONS
# =============================================================================

#' Read one per-library GC distro CSV.
#'
#' @param gc_csv Path to a gc_distro CSV.
#' @return Data frame (library_id, chr, gc_strata, fract_frags).
read_in_gc <- function(gc_csv) {
  read.csv(gc_csv, header = TRUE)
}

#' Median fragment fraction per chromosome and GC stratum across libraries.
#'
#' @param healthy_all Combined per-library GC distro rows.
#' @return Tibble (chr, gc_strata, med_frag_fract).
summarize_healthy_gc <- function(healthy_all) {
  healthy_all %>%
    group_by(chr, gc_strata) %>%
    summarise(med_frag_fract = median(fract_frags), .groups = "drop")
}

# =============================================================================
# SECTION: BODY
# =============================================================================

healthy_list <- lapply(healthy_libs_distros, read_in_gc)
healthy_all  <- do.call(rbind, healthy_list)
check_nonempty(healthy_all, "healthy_all")
assert_cols(healthy_all, c("chr", "gc_strata", "fract_frags"), "healthy_all")
log_n(healthy_all, "healthy gc rows")

healthy_med <- summarize_healthy_gc(healthy_all)
log_n(healthy_med, "healthy med")

saveRDS(healthy_med, file = healthy_med_file)
