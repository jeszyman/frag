#!/usr/bin/env Rscript

# -----------------------------------------------------------------------------
# frag_length_freq_matrix.R — library x length count and frequency matrices.
# Input : hist_files — space-separated per-library length_hist TSVs
# Output: out_counts — library x length count matrix (CSV)
#         out_freqs  — row-normalized frequency matrix (CSV)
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

# Positional args: the two outputs, then one length histogram per library.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: frag_length_freq_matrix.R <counts.csv> <freqs.csv> <length_hist.tsv>...")
}
out_counts <- args[1]
out_freqs  <- args[2]
files      <- args[-(1:2)]

# =============================================================================
# SECTION: WORK FUNCTIONS
# =============================================================================

#' Read and stack per-library length histograms, tagging each with its library.
#'
#' @param files Character vector of length_hist TSV paths.
#' @return Tibble (length, count, library).
read_all_hists <- function(files) {
  map_dfr(files, function(f) {
    lib_id <- str_extract(basename(f), "^[^.]+")
    read_tsv(f, col_types = "ii") %>%
      mutate(library = lib_id)
  })
}

#' Pivot stacked histograms to a library x length count matrix.
#'
#' @param all_hists Tibble (length, count, library).
#' @return Data frame with library rownames, one column per length.
build_count_mat <- function(all_hists) {
  all_hists %>%
    pivot_wider(names_from = length, values_from = count, values_fill = 0L) %>%
    column_to_rownames("library")
}

# =============================================================================
# SECTION: BODY
# =============================================================================

all_hists <- read_all_hists(files)
check_nonempty(all_hists, "all_hists")
assert_cols(all_hists, c("length", "count", "library"), "all_hists")
log_n(all_hists, "histograms stacked")

count_mat <- build_count_mat(all_hists)
write.csv(count_mat, out_counts)

freq_mat <- count_mat / rowSums(count_mat)
write.csv(freq_mat, out_freqs)
