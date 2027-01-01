Fragmentomics pipeline for cell-free DNA whole-genome sequencing analysis. Extracts fragment length features, DELFI ratios, end-motif profiles, and NMF signatures from paired-end WGS data.  

[`frag.org`](frag.org) is the source of truth: the workflows, scripts, configs, tests and tools in this repository are tangled from it. The tangled files are committed complete, so the pipeline is runnable as committed without Emacs; edit `frag.org` and re-tangle rather than editing a tangled file.  

![img](resources/figures/frag.dag.png)  


# Continuous Integration

[![test-data](https://img.shields.io/github/actions/workflow/status/jeszyman/frag/test-data.yaml?branch=master&label=test-data)](https://github.com/jeszyman/frag/actions/workflows/test-data.yaml)

[![smk-dry](https://img.shields.io/github/actions/workflow/status/jeszyman/frag/smk-dry.yaml?branch=master&label=smk-dry)](https://github.com/jeszyman/frag/actions/workflows/smk-dry.yaml)

[![smk-run](https://img.shields.io/github/actions/workflow/status/jeszyman/frag/smk-run.yaml?branch=master&label=smk-run)](https://github.com/jeszyman/frag/actions/workflows/smk-run.yaml)


# Table of Contents

-   [Key files](#key-files)
-   [Including from your wrapper](#including-from-your-wrapper)
-   [Configuration](#configuration)
-   [Testing](#testing)
-   [Directory structure](#directory-structure)
-   [Change log](#change-log)
-   [Working in this repo](#working-in-this-repo)


<a id="key-files"></a>

# Key files

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<thead>
<tr>
<th scope="col" class="org-left">Path</th>
<th scope="col" class="org-left">Holds</th>
</tr>
</thead>
<tbody>
<tr>
<td class="org-left"><a href="frag.org"><code>frag.org</code></a></td>
<td class="org-left">literate source; tangles every file below</td>
</tr>

<tr>
<td class="org-left"><a href="workflows/frag.smk"><code>workflows/frag.smk</code></a></td>
<td class="org-left">the module: rules only, reads no config; its preamble lists the variables a wrapper binds</td>
</tr>

<tr>
<td class="org-left"><a href="workflows/test.smk"><code>workflows/test.smk</code></a></td>
<td class="org-left">example wrapper and the CI target; binds every module variable</td>
</tr>

<tr>
<td class="org-left"><a href="Snakefile"><code>Snakefile</code></a></td>
<td class="org-left">entry point that includes the example wrapper, so <code>snakemake -n</code> works from the root</td>
</tr>

<tr>
<td class="org-left"><a href="config/common.yaml"><code>config/common.yaml</code></a></td>
<td class="org-left">configuration template for a project</td>
</tr>

<tr>
<td class="org-left"><a href="config/test.yaml"><code>config/test.yaml</code></a>, <a href="config/samples_test.tsv"><code>config/samples_test.tsv</code></a></td>
<td class="org-left">fixture configuration and sample sheet</td>
</tr>

<tr>
<td class="org-left"><a href="config/config.schema.yaml"><code>config/config.schema.yaml</code></a></td>
<td class="org-left">JSON schema of every config key; the wrapper checks the config against it and lists every problem</td>
</tr>

<tr>
<td class="org-left"><a href="envs/frag-conda-env.yaml"><code>envs/frag-conda-env.yaml</code></a></td>
<td class="org-left">the one pinned conda environment (Snakemake and every tool)</td>
</tr>

<tr>
<td class="org-left"><a href="scripts"><code>scripts/</code></a></td>
<td class="org-left">per-step R, Python and shell scripts called by the rules</td>
</tr>

<tr>
<td class="org-left"><a href="resources/data/delfi_bins_hg38.tsv"><code>resources/data/delfi_bins_hg38.tsv</code></a></td>
<td class="org-left">DELFI 5 Mb bins on hg38, built by <a href="tools/make_delfi_bins.py"><code>tools/make_delfi_bins.py</code></a></td>
</tr>

<tr>
<td class="org-left"><a href="tools"><code>tools/</code></a></td>
<td class="org-left">fixture fetch, pinned-output check, DELFI bin builder, F-profile table download, end-motif summary, org update</td>
</tr>

<tr>
<td class="org-left"><a href="tests/unit"><code>tests/unit/</code></a></td>
<td class="org-left">known-answer and contract tests (pytest)</td>
</tr>

<tr>
<td class="org-left"><a href="tests/expected_outputs.md5"><code>tests/expected_outputs.md5</code></a>, <a href="tests/expected"><code>tests/expected/</code></a></td>
<td class="org-left">pinned fixture outputs</td>
</tr>

<tr>
<td class="org-left"><a href="resources/figures/frag.dag.png"><code>resources/figures/frag.dag.png</code></a></td>
<td class="org-left">rule graph</td>
</tr>

<tr>
<td class="org-left"><a href="LICENSE"><code>LICENSE</code></a>, <a href="CITATION.cff"><code>CITATION.cff</code></a></td>
<td class="org-left">MIT license; citation metadata</td>
</tr>
</tbody>
</table>


<a id="including-from-your-wrapper"></a>

# Including from your wrapper

[`workflows/frag.smk`](workflows/frag.smk) contains rules only and reads no config. Every path and parameter is a Python variable the including wrapper defines before its `include:` line; the list, one line per variable, is the comment at the top of `workflows/frag.smk`. [`workflows/test.smk`](workflows/test.smk) is the complete example: copy it, keep its variable block, and replace `rule all` with the outputs your project needs.  


<a id="configuration"></a>

# Configuration

A run takes one YAML config passed with `--configfile`. [`config/common.yaml`](config/common.yaml) is the template for a new project (every key, with placeholder paths); [`config/test.yaml`](config/test.yaml) configures the committed chr22 fixture. [`config/config.schema.yaml`](config/config.schema.yaml) declares every key the wrappers read, and the wrapper validates the loaded config against it before building the DAG, printing every violation and every undeclared key together. The sample sheet ([`sample-tsv-path`](config/config.schema.yaml)) is a TSV with columns `r1_basename`, `r2_basename` (relative to [`directories.inputs`](config/config.schema.yaml)), `library_id` and `cohort`; [`config/samples.tsv`](config/samples.tsv) is the template and [`config/samples_test.tsv`](config/samples_test.tsv) the fixture sheet. [`repo-dir`](config/config.schema.yaml) is the frag repository root the rules run scripts from, [`available-concurrency`](config/config.schema.yaml) the concurrency budget, and [`frag_ref_assemblies`](config/config.schema.yaml) holds exactly one reference. [`delfi_bins`](config/config.schema.yaml) is the DELFI 5 Mb bin table ([`resources/data/delfi_bins_hg38.tsv`](resources/data/delfi_bins_hg38.tsv) for hg38) and `blklist` the blacklist removed from the read regions.  

Reads are kept on chr1 to chr22 outside blacklisted bases, with MAPQ ≥ 30, and without duplicates (marked at alignment), secondary or supplementary alignments. End motifs are the 4 reference bases at the 5′ end of every paired, primary, mapped, non-duplicate read with MAPQ ≥ 30, strand-aware (see [End motifs](frag.org#end-motifs) in [`frag.org`](frag.org)). [`end_motif.max_ends`](config/config.schema.yaml) caps the ends counted per library by read-name-hash subsampling, which keeps mates together and samples the whole genome; `null` (the default) counts every end. [`end_motif.seed`](config/config.schema.yaml) sets the subsample seed.  

The short/long ratios are computed per 5 Mb bin from fragment counts that are weighted toward the GC distribution of the healthy libraries (chromosome by chromosome, as in the LUCAS code of [Mathios et al. (2021)](https://doi.org/10.1038/s41467-021-24994-w)). The arm z-scores are computed from the unweighted counts, with a LOESS GC correction per bin. A library that is the only healthy one is its own reference, so its counts stay as they are and its z-scores are missing.  

The F-profile step reports two results for each library: the shares of the six F-profiles that [Zhou et al. (2023)](https://doi.org/10.1073/pnas.2220982120) derived from nuclease-knockout mice, which mean the same in every run, and the shares of profiles learned from the libraries of the run, which change with the libraries. The published profiles are Table S1 of the paper, which is licensed CC BY-NC-ND, so the repository does not hold them. Run `python tools/get_founder_fprofiles.py <out.tsv>` once (it needs `pdftotext`) and give the path as [`fprofiles.founder_tsv`](config/config.schema.yaml).  

The conda environment is [`envs/frag-conda-env.yaml`](envs/frag-conda-env.yaml) (every package pinned, Snakemake included). Run Snakemake from inside it, or from any Snakemake with `--use-conda`. The lock file [`envs/frag-conda-env.linux-64.lock`](envs/frag-conda-env.linux-64.lock) lists the build of each package that the environment resolves to on 64-bit Linux, and `conda create -p <prefix> --file envs/frag-conda-env.linux-64.lock` installs the listed builds. After a change to the environment file, `conda list -p <prefix> --explicit --md5` on an environment built from it writes the new lock file.  


<a id="testing"></a>

# Testing

-   Fixture run: [`tests/full/inputs/`](tests/full/inputs) holds a chr22 reference subset and 60,000 read pairs from each of four cfDNA WGS libraries of BioProject [PRJNA326698](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA326698), rebuilt by `tools/get_test_data.sh`. From the repository root, `snakemake --cores 4` runs it inside an environment built from [`envs/frag-conda-env.yaml`](envs/frag-conda-env.yaml) (or add `--use-conda`; the root [`Snakefile`](Snakefile) includes [`workflows/test.smk`](workflows/test.smk)); add `--dry-run` to plan only.
-   Pinned outputs: `tools/check_expected_outputs.sh tests/full` compares 38 byte-stable fixture outputs to the md5 pins in [`tests/expected_outputs.md5`](tests/expected_outputs.md5) and 6 floating-point tables numerically (relative tolerance 1e-6) to copies in [`tests/expected/`](tests/expected).
-   Unit tests: `python -m pytest -q tests/unit` (known-answer tests of the end-motif extractor, the motif matrix, the read regions, the DELFI bins, the fragment BED, the bin counts, the length histograms, the ratios, the motif diversity score and the GC steps, and tests of the config schema and of the module's wrapper contract). Tests that need samtools, bedtools or Rscript skip when they are not on PATH; `FRAG_REQUIRE_TOOLS=1` makes that an error.
-   Continuous integration (GitHub Actions, on push to master and on pull requests): smk-dry (DAG dry run and unit tests), smk-run (full fixture run and pinned-output check), test-data (fixture rebuild).


<a id="directory-structure"></a>

# Directory structure

    frag/
    ├── frag.org                literate source; tangles everything below
    ├── README.md               exported from the README section
    ├── LICENSE, CITATION.cff   MIT; citation metadata
    ├── Snakefile               entry point: includes workflows/test.smk
    ├── config/                 common.yaml (template), test.yaml, samples.tsv (template), samples_test.tsv, config.schema.yaml, cfdna-test.yaml (kh_01 validation)
    ├── envs/                   the one conda environment YAML
    ├── workflows/              frag.smk (module), test.smk (example wrapper), cfdna-test.smk (kh_01 validation)
    ├── scripts/                per-step scripts called by the rules
    ├── tools/                  fixture fetch, pinned-output check, DELFI bin builder, F-profile table download, end-motif summary, org update
    ├── resources/
    │   ├── data/               DELFI bins, blacklists, Mathios 2021 bin table
    │   └── figures/            rule graph
    └── tests/
        ├── unit/               pytest tests of scripts/ and of the module contract
        ├── expected/           expected copies of the floating-point fixture outputs
        └── full/inputs/        committed fixtures; the rest of tests/full/ is the run's output, git-ignored


<a id="change-log"></a>

# Change log

-   Development since last tag  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The links `resources/inline_html.py` and `resources/org.css` are no longer in git. They held absolute paths into another repository, so they were broken in any other clone. No rule or test reads them.
-   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> v4.0.0. GC weights in place of GC resampling, and five other changes to the fragments, counts, and alignment. Bin counts, ratios, and arm z-scores of earlier versions cannot be compared with those of v4.0.0.  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The bin counts are corrected for GC by weights, as in the LUCAS code of Mathios et al. (2021). The weight of a fragment is the healthy fraction of its chromosome and GC stratum divided by the library's own fraction, and a bin sums the weights of its fragments. The earlier step drew fragments at random with the healthy fraction as the probability, which moved a library away from the healthy distribution: kh\_01, used as its own healthy reference, had 14.2% of its fragments moved to another GC stratum, and now has a weight of 1 for all of them. The strata are 0.01 wide from 0.20 to 0.80 and hold the fragments of 100 to 220 bp. Rule `frag_gc_weight` and `scripts/weight_frags_by_gc.R` replace `frag_gc_sample` and `scripts/sample_frags_by_gc.R`, `lib.ref.weighted_frag.bed` replaces `lib.ref.sampled_frag.bed`, and the GC distribution and healthy summary gain a `chr` column.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The count table holds two counts: `count` is the GC-corrected one, and `count_raw` is the number of fragments. The ratios use `count`. The arm z-scores use `count_raw`, as in the LUCAS code, because they correct for GC with their own LOESS step and were corrected twice.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> A fragment is counted in a bin only when the bin holds it whole. A fragment across a bin edge was counted in both bins (7,530 of 115.6 million counts in kh\_01 came from such fragments).
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> A fragment ends at the larger end of its two reads. It ended with the read that starts second, which can lie inside its mate (0.33% of the kh\_01 pairs on chr21, 24 bp short on average).
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> A fragment longer than 1,000 bp is dropped from the fragment BED (6,747 of 144 million in kh\_01, up to 245 Mb), and the config rejects a length histogram that ends above 1,000 bp.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> BWA MEM reads its input in batches of a fixed 100 million bases (`-K`), so the alignment does not depend on the thread count. On 600,000 kh\_01 read pairs this changes 4 of 980,212 usable reads. The rule's 25 threads are divided among BWA MEM (20) and the `samtools` programs (5), which ran beyond them. Verified for v4.0.0: 19 new or changed tests failed before the change; 116 unit tests pass; fixture run completes from empty outputs (52 steps); 32 of the 44 pinned fixture outputs are regenerated and the end-motif and reference pins are unchanged.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> A bin that holds no long fragment (151 to 220 bp) of a library gets no ratio (NA), and the other bins of that library are centered on their own mean. Such a bin gave Inf or NaN, which spread to every centered ratio of the library. This can occur at very low depth. The outputs are unchanged where all bins hold long fragments. Verified: the new test failed before the change; 105 unit tests pass; the kh\_01 ratio table is byte-identical, with at least 88,550 long fragments per bin.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The F-profile step reports the shares of the six published F-profiles (Zhou et al. 2023) in `features/ref.founder_fprofiles.tsv`, beside the profiles learned from the libraries of the run, and every F-profile number changes. Three corrections: (1) observed end-motif fractions are divided by the fraction of each 4-mer in the autosome regions that the reads come from (new rule [`frag_expected_motifs`](workflows/frag.smk)), as in the paper; (2) learned profiles are scaled to sum to 1 before the fit, so a library mixed half and half from two profiles is 50% and 50%, where it was 32% and 68%; (3) a run with fewer libraries than learned profiles says so in the log. A single library still gives one learned profile at 100%, and its published profile shares are complete. The config needs the new key [`fprofiles.founder_tsv`](config/config.schema.yaml), made by `tools/get_founder_fprofiles.py`, and a wrapper of the module defines `FRAG_FOUNDER_PROFILES`. The motif counts, fractions, and diversity scores are unchanged. Verified: 104 unit tests pass; fixture run completes; pins ok; on kh\_01, a healthy library, F-profile I is 43.3% (healthy plasma in the paper: median 42.9%, range 33.2 to 48.7%, 18 samples).
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> Known-answer unit tests for the alignment filter, the contig-name check, the arm z-scores, the length-profile and end-motif decompositions, and the fragment-length and ratio plots, which had none. No script changes. One test is marked as an expected failure: a library mixed half and half from two end-motif profiles is reported as about 32% and 68%, because the percentages follow the scale of the fitted components.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> Six corrections that change no output. The healthy GC summary and the length matrix scripts take each input file as its own argument, where the rule joined the paths into one argument that broke on a path with a space. The length histogram script stops on a range whose start is above its end. The arm z-score rule removes its temporary file when the shell exits. The arm z-score heatmap uses the scale -1 to 1 when no z-score is present, where it took -Inf as its limit. The wrappers read the required key `healthy_libraries` without a default, and their symlink rule writes a log. Verified: 79 unit tests pass; fixture run completes; pins ok.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The conda environment lists what the repository uses and a lock file fixes its builds. FastQC, which no rule ran, is removed. `wget` and `file`, which the test-data script and the index rule call, are added. Python, R, numpy, and dplyr are pinned at the versions the environment already resolved to, so no package of the earlier environment changes version. The lock file lists the 345 package builds on 64-bit Linux. Verified: 73 unit tests pass and the fixture run from empty outputs completes with pins ok in an environment built from the lock file.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The aligned BAM carries one read group per library (ID, SM, and LB are the library ID), where it carried none. The reads marked duplicate and the fragment tables are unchanged. The index rule reserves 1 thread where it reserved 50, since `bwa index` and `samtools faidx` each run on one thread and the 50 kept the other jobs of a run waiting until the index was built. Log and benchmark files are named for their rule, with the suffix `.tsv` for a benchmark, which renames the two files of the index rule and three `.benchmark.txt` files. Verified: 70 unit tests pass; fixture run completes; pins ok; the three fixture libraries hold 2,578, 3,161, and 2,335 reads marked duplicate before and after.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The fixture run processes three libraries: lib001 and lib002 as the healthy reference and lib003, a cancer library. With two libraries that were both the reference, the arm z-scores were +0.7071 and -0.7071 whatever the data, and the GC step never ran on a library outside the reference. The outputs of lib001 and lib002 are unchanged, lib003 adds 9 pinned files (37 in all), and the tables that hold one row or column per library are pinned again with three. Verified: 64 unit tests pass; fixture run completes (44 steps); pins ok.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The three plot scripts carry their figure sizes and theme and no longer load `~/repos/science/R/figure_schema.R` when that file exists, so a machine with the file and a machine without it draw the same PDFs. The three fixture PDFs are the same, pixel for pixel, as those drawn with the file. Verified: 64 unit tests pass; fixture run completes; pins ok.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> Each of the 25 rules that run a script lists the script among its inputs, with the shared check helper the script loads, so a changed script reruns its rule and the rules after it. A script named only in `shell:` was not seen by Snakemake, and a run in an existing output folder kept the outputs of the old script. The first run with this version in an existing output folder reruns the rules that run a script (35 of the fixture's 40 steps). The outputs are unchanged. Verified: 63 unit tests pass; fixture run completes; pins ok; on the fixture a touched script reruns no step and a changed fragment BED script reruns 23 steps.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> A run stops at startup on a sample sheet that lacks the `r1_basename`, `r2_basename`, or `library_id` column, on a selected library listed on two rows, and on a library ID with a dot. The wrapper checks the columns and the rows, and the module checks the IDs and constrains the `library_id` wildcard to names without a dot. A library ID with a dot was cut at the dot by the count merge and the length frequency matrix and kept whole by the other steps, and of two rows for one library the reads of the later row were used. The outputs of a valid sample sheet are unchanged. Verified: 62 unit tests pass; fixture run completes; pins ok.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The count merge reads the count files of the libraries in the run, which the rule passes to the script by name. A count file left in the counts folder by an earlier run with other libraries no longer enters the count table. The outputs are unchanged where the folder holds no such file. Verified: 57 unit tests pass; fixture run completes; pins ok; with a count file of a third library placed in the fixture's counts folder, the count table is byte-identical to the pinned table.
-   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> v3.0.0. The fragment BED holds every read pair of the filtered BAM.  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The fragment BED has one row for each read pair in the filtered BAM. `bedtools bamtobed -bedpe` joins two records only when they are next to each other in the BAM, and since commit 02c06ec (2026-03-12) the filtered BAM has been coordinate-sorted, so a pair with another read between its two reads gave no row. The loss grew with sequencing depth and with fragment length. The BAM-to-fragment-BED script now places the two reads of each pair next to each other with `samtools collate`, drops a read whose mate is absent from the BAM, and sorts the rows by chromosome, start, and end. On the chr22 fixture lib001 gives 2,297 rows for its 2,297 pairs (1,839 rows before) and lib002 gives 2,089 rows for its 2,089 pairs (1,650 before). The outputs computed from the fragment BED change (length histograms, GC steps, bin counts, ratios, arm z-scores, and NMF length features), and the end-motif outputs do not. Fragment BEDs written by v1.0.0, v2.0.0, and any commit from 02c06ec on hold a subset of the read pairs. Verified: 54 unit tests pass; fixture run completes; pins ok.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> Unit tests added for the fragment BED, the bin counts, the length histograms, the ratios, the motif diversity score, the GC steps and the config schema (7 files, 31 tests). The schema rejects a healthy library listed twice.
-   <span class="timestamp-wrapper"><span class="timestamp">[2026-09-25 Fri] </span></span> v2.0.0. Strand-aware end motifs, read regions on the autosomes outside the blacklist, hg38 DELFI bins, duplicate marking, and the biopipe standard.  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-09-24 Thu] </span></span> Read regions, duplicates and bins (round 2 of v2). Every motif, motif-diversity, F-profile, fragment-length, ratio and arm z-score output changes. The filtered BAM keeps reads on chr1 to chr22 outside blacklisted bases (new rule [`frag_read_regions`](workflows/frag.smk), `bedtools subtract` of the blacklist, restoring the 2022 logic) instead of reads inside whole blacklist-free GC-filtered 5 Mb windows, which kept 1,573 Mb on kh\_01 and no chrX; it also drops unmapped, secondary, duplicate and supplementary reads (`samtools view -q 30 -F 3332`). The alignment step marks duplicates (`samtools fixmate -m`, sort, `samtools markdup`). Fragment counts use DELFI 5 Mb bins rebuilt on hg38 by the Mathios 2021 rule (GC ≥ 0.3, Umap k100 mappability ≥ 0.9; 487 bins, 2.435 Gb; [`resources/data/delfi_bins_hg38.tsv`](resources/data/delfi_bins_hg38.tsv), built by [`tools/make_delfi_bins.py`](tools/make_delfi_bins.py)); config key [`delfi_bins`](config/config.schema.yaml) replaces `gc5mb`. On kh\_01 (Validation) 11.9 % of primary reads are duplicates, the read regions keep 2.69 Gb of the 2.88 Gb of autosomes, 290,002,628 ends are counted (CC-end share 0.159, r = 0.9996 against round 1), and all 487 bins hold fragments. Verified: fixture run completes; kh\_01 rerun exits 0.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-09-24 Thu] </span></span> Module contract and structure. Wrappers bind `R_FRAG` from the new key [`repo-dir`](config/config.schema.yaml) and rules run `R_FRAG/scripts/...`, so the module works when included from another directory; every rule declares a concurrency cost and the new key [`available-concurrency`](config/config.schema.yaml) sets the budget; the schema allows one reference and requires at least one healthy library, which must be among the selected libraries. The root [`Snakefile`](Snakefile) sets the fixture as its default target. Fixture pins hold across BLAS kernels (5 floating-point tables compared numerically) and fail when the pin file is truncated. New unit tests cover the read regions, the DELFI bins, the module contract and the subsampling, MAPQ, soft-clip and soft-mask cases of the end-motif extractor; `FRAG_REQUIRE_TOOLS=1` (set in CI) makes a missing tool an error. CI runs the fixture inside the env it builds, on node24 action versions. [`frag.org`](frag.org) follows the biopipe notebook skeleton (README, Repository setup with test-data tool, GitHub tests, LICENSE and CITATION blocks, processing Overview, Reference preparation, Reference, one Ideas). Snakemake is pinned to 9.21.0. Verified: unit tests pass; fixture run completes; pins ok.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-09-24 Thu] </span></span> End motifs are counted strand-aware from the reference at the 5′ end of every paired, primary, mapped, non-duplicate read with MAPQ ≥ 30 (`samtools view -q 30 -f 1 -F 3340`, both mates). The previous extraction keyed the end on read number (read 1's leftmost 4 bases, read 2's rightmost 4 bases reverse-complemented), so for every pair whose read 1 maps to the minus strand it returned the read's 3′ end, interior to the fragment whenever the fragment is longer than the read (about 40 % of motifs in Axel Hidalgo's measurement on one EM-seq library); its subsample was truncated in coordinate order, and it used MAPQ 60 and kept duplicates. [`scripts/frag_end_motifs.sh`](scripts/frag_end_motifs.sh) and [`scripts/frag_motif_matrix.py`](scripts/frag_motif_matrix.py) are adapted from the extractor by Axel Hidalgo, commit 7a5767ab1 (2026-09-18); rule `frag_sample_motifs` is now [`frag_end_motifs`](workflows/frag.smk), per-library outputs are `motifs/{library_id}.{ref_name}.motif_counts.tsv` (256 motifs plus `OTHER`), and a motif x library count matrix is written beside `all_motifs.tsv`. Config [`end_motif.max_ends`](config/config.schema.yaml) (null counts every end) and [`end_motif.seed`](config/config.schema.yaml) replace `n_motif` and `n_reads`. This changes every motif, motif-diversity and F-profile output, and changes the module interface, so v2.0.0 is the intended next tag. On the chr22 fixture lib001 counts 3,068 ends (CC-end share 0.121) and lib002 2,979 (0.105). On the full-genome healthy library kh\_01 (Validation) every one of 192,998,342 qualifying reads is counted, CCCA, CCTG and CCAG lead the table (the old extraction had AAAA second), the CC-end share is 0.157 against 0.112 for the old extraction, and a 10 M `max_ends` subsample reproduces the all-ends fractions (r = 0.99998) with every chromosome sampled in proportion, where the old extraction sampled only chr1 to chr11. Verified: 10 known-answer unit tests pass; fixture run completes; kh\_01 runs exit 0.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-09-24 Thu] </span></span> Repository brought to the current biopipe standard. The conda env moves to [`envs/frag-conda-env.yaml`](envs/frag-conda-env.yaml) with every package pinned (snakemake 9.14.5, samtools 1.24, bedtools 2.31.1, plus jsonschema and pytest). [`workflows/frag.smk`](workflows/frag.smk) reads no config: the wrappers bind every value as a variable, listed in the module preamble. [`config/config.schema.yaml`](config/config.schema.yaml) and `check_config()` validate the config at startup. [`config/common.yaml`](config/common.yaml) and [`config/samples.tsv`](config/samples.tsv) are templates; the fixture sheet is [`config/samples_test.tsv`](config/samples_test.tsv); a one-line root `Snakefile` includes the test wrapper; fixture logs and benchmarks go under [`tests/full/`](tests/full). Reference data files move to [`resources/data/`](resources/data), the DAG to [`resources/figures/frag.dag.png`](resources/figures/frag.dag.png); tracked [`docs/`](docs) files are untracked; [`LICENSE`](LICENSE) (MIT) and [`CITATION.cff`](CITATION.cff) are added; `config/int_test.yaml` (read by nothing) and the copied reference implementation folder are removed. The full-genome kh\_01 wrapper and config get org blocks under Validation, which also records the kh\_01 end-motif comparison. 32 deterministic fixture outputs are pinned in [`tests/expected_outputs.md5`](tests/expected_outputs.md5) and checked by [`tools/check_expected_outputs.sh`](tools/check_expected_outputs.sh). CI triggers on push to master and pull requests, and runs the unit tests and the pin check. This change log replaces `CHANGELOG.md`. Verified: unit tests pass; fixture run completes; every pin ok on a clean run.
-   <span class="timestamp-wrapper"><span class="timestamp">[2026-06-11 Thu] </span></span> v1.0.0. First tagged release: a biopipe-standard-conformant cfDNA fragmentomics pipeline.  
    -   Restructured to the biopipe module pattern; migrated the fragment-length (GC normalization chain) and end-motif pipelines from the archived `cfdna` repo into `workflows/frag.smk`.
    -   Migrated feature extraction from `nf1_fragmentomics`: fragment-length histograms, DELFI arm z-scores, ratio row-normalization, and QC plots (all R).
    -   Migrated from `candetect/delfi`: NMF fragment-length features, F-profiles (NMF + NNLS on motifs), motif-diversity score (Shannon entropy).
    -   Added GitHub Actions CI (test-data, smk-dry, smk-run) and the [`frag_check_ids`](workflows/frag.smk) identifier-compatibility gate.
    -   Brought the repo structure in line with the biopipe standard: CLAUDE.md / AGENTS.md / CHANGELOG.md, test sample sheet at `config/samples.tsv`, DAG figure at [`docs/frag.dag.png`](docs/frag.dag.png); removed legacy `test/`, the org LaTeX-preview cache, the `frag.md` stub, the orphaned `count_scale.R`, and the tangle preamble headers.
    -   Added the `frag_checks.{R,py}` data-integrity library and conformed all 13 R analysis scripts plus the 2 Python scripts to the code style guide, guarding read inputs.
    -   Seeded `sample_frags_by_gc` (`set.seed(42)`) for reproducibility; made `figure_schema.R` optional for CI with relative test-config paths.
    -   Full-genome validation: 6-sample run (3 healthy, 3 cancer) on ncbi\_hg38; all steps pass.
    -   Added the test data set (WGS cfDNA, PRJNA326698, chr22).


<a id="working-in-this-repo"></a>

# Working in this repo

-   The tangled files under [`workflows/`](workflows), [`scripts/`](scripts), [`config/`](config), [`envs/`](envs), [`tools/`](tools), [`tests/`](tests) and `.github/` are complete and runnable as committed: clone, create the environment from [`envs/frag-conda-env.yaml`](envs/frag-conda-env.yaml), and run `snakemake -n` from the repository root to plan the fixture run. Emacs is not needed to run or to read the pipeline.
-   [`frag.org`](frag.org) is the source of truth. Code changes are made there and tangled out; a change made directly to a tangled file is overwritten by the next tangle, so a contributor without Emacs sends the change as a patch naming the file, and the maintainer applies it in the org.
-   [`tools/shell/org_update.sh`](tools/shell/org_update.sh) tangles, exports README.md and runs the git workflow; it depends on the maintainer's Emacs setup.
-   `python -m pytest -q tests/unit` runs the unit tests; `FRAG_REQUIRE_TOOLS=1` makes a missing samtools, bedtools or Rscript an error instead of a skip.
-   `tools/check_expected_outputs.sh tests/full` compares a fixture run with the pinned outputs; `--write` regenerates them after an intended output change.

