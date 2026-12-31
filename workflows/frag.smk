#########1#########2#########3#########4#########5#########6#########7#########8
#
# This is a modular snakefile, intended to be incorporated into a larger
# workflow using the "include:" directive. (See
# https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html)
#
# Pure rules only: the module reads no config. The including wrapper must
# define:
#   R_FRAG                   absolute path of the frag repository root (scripts run from R_FRAG/scripts)
#   D_FRAG                   output root (fastqs/, ref/, bams/, frags/, motifs/, ...)
#   D_LOGS                   per-rule log directory
#   D_BENCHMARK              per-rule benchmark directory
#   CONDA_FRAG               path of the frag conda env yaml
#   FRAG_LIBRARY_IDS         library ids to process
#   FRAG_HEALTHY_LIBRARIES   library ids used as the healthy reference
#   FRAG_REF_INPUTS          dict ref_name -> path of the reference FASTA (.fa or .fa.gz)
#   FRAG_FASTP_EXTRA         extra fastp arguments (string, may be empty)
#   FRAG_DELFI_BINS          DELFI 5 Mb bin table (chr start end arm gc map blacklisted_bases)
#   FRAG_BLKLIST             blacklist BED (.bed or .bed.gz)
#   FRAG_CYTOBAND            UCSC cytoBand table for chromosome arms
#   FRAG_END_MOTIF_MAX_ENDS  end-motif cap per library (0 = every end)
#   FRAG_END_MOTIF_SEED      end-motif subsample seed
#   FRAG_LENGTH_HIST_START   shortest fragment length in the histograms (bp)
#   FRAG_LENGTH_HIST_END     longest fragment length in the histograms (bp)
#   FRAG_FPROFILES_K         number of F-profiles learned from the libraries
#   FRAG_FOUNDER_PROFILES    motif x profile table of the published F-profiles
#
# The wrapper must also:
# - provide the raw reads of every library as
#   {D_FRAG}/fastqs/{library_id}.raw_R1.fastq.gz and .raw_R2.fastq.gz (a rule
#   or existing files; test.smk symlinks them from the sample sheet);
# - give CONDA_FRAG as an absolute path or a path relative to this file's
#   directory (workflows/), which is how Snakemake resolves conda: paths;
# - use reference names without dots (the {ref_name} wildcard is matched
#   inside dotted file names);
# - use library ids without dots (the {library_id} wildcard is matched the
#   same way; an id with a dot stops the run when this file is included).
#
#########1#########2#########3#########4#########5#########6#########7#########8

_frag_dotted_ids = sorted(str(i) for i in FRAG_LIBRARY_IDS if "." in str(i))
if _frag_dotted_ids:
    raise ValueError(f"library ids contain a dot, which the output file names do not allow: {_frag_dotted_ids}")

wildcard_constraints:
    library_id = r"[^.]+",
rule frag_fastp:
    message:
        "Fragmentomics fastp FASTQ processing"
    conda:
        CONDA_FRAG
    input:
        r1 = f"{D_FRAG}/fastqs/{{library_id}}.raw_R1.fastq.gz",
        r2 = f"{D_FRAG}/fastqs/{{library_id}}.raw_R2.fastq.gz",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_frag_fastp.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_frag_fastp.tsv"
    params:
        extra = FRAG_FASTP_EXTRA,
    resources:
        concurrency = 50,
    threads:
        8
    output:
        failed = f"{D_FRAG}/fastqs/{{library_id}}.failed.fastq.gz",
        html = f"{D_FRAG}/qc/{{library_id}}_frag_fastp.html",
        json = f"{D_FRAG}/qc/{{library_id}}_frag_fastp.json",
        r1 = f"{D_FRAG}/fastqs/{{library_id}}.processed_R1.fastq.gz",
        r2 = f"{D_FRAG}/fastqs/{{library_id}}.processed_R2.fastq.gz",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[fastp] $(date) lib={wildcards.library_id} threads={threads}"

        fastp \
          --detect_adapter_for_pe \
          --disable_quality_filtering \
          --in1 "{input.r1}" --in2 "{input.r2}" \
          --out1 "{output.r1}" --out2 "{output.r2}" \
          --failed_out "{output.failed}" \
          --json "{output.json}" --html "{output.html}" \
          --thread {threads} \
          {params.extra}
        """
rule frag_bwa_index:
    message:
        "Index reference FASTA for BWA alignment"
    conda:
        CONDA_FRAG
    input:
        lambda wc: FRAG_REF_INPUTS[wc.ref_name]
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_bwa_index.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_bwa_index.tsv"
    params:
        out_dir = lambda wc: f"{D_FRAG}/ref/bwa/{wc.ref_name}",
        fasta_target = lambda wc: f"{D_FRAG}/ref/bwa/{wc.ref_name}/{wc.ref_name}.fa",
    resources:
        concurrency = 100,
    threads:
        1
    output:
        fa  = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa",
        fai = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.fai",
        amb = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.amb",
        ann = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.ann",
        bwt = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.bwt",
        pac = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.pac",
        sa  = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.sa",
    shell:
        """
        set -euo pipefail
        exec &>> "{log.cmd}"
        echo "[bwa index] $(date) ref_name={wildcards.ref_name} threads={threads}"

        mkdir -p "{params.out_dir}"

        if file -b "{input}" | grep -qi gzip; then
            zcat "{input}" > "{params.fasta_target}"
        else
            cat "{input}" > "{params.fasta_target}"
        fi

        samtools faidx "{params.fasta_target}"

        bwa index "{params.fasta_target}"
        """
rule frag_align:
    message:
        "Fragmentomics alignment with BWA MEM and streaming markdup"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/bwa_mem_markdup_stream.sh",
        r1  = f"{D_FRAG}/fastqs/{{library_id}}.processed_R1.fastq.gz",
        r2  = f"{D_FRAG}/fastqs/{{library_id}}.processed_R2.fastq.gz",
        ref = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_align.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_align.tsv"
    resources:
        concurrency = 100,
    threads:
        25
    output:
        bam = f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.coorsort.bam",
        bai = f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.coorsort.bam.bai",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[bwa mem] $(date) lib={wildcards.library_id} ref={wildcards.ref_name} threads={threads}"

        bash {input.script} \
          "{input.ref}" "{input.r1}" "{input.r2}" \
          "{output.bam}" {threads} "{wildcards.library_id}"
        """
rule frag_check_ids:
    message:
        "Verify all inputs share chromosome-naming convention with the reference"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/check_ids.sh",
        fasta    = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa",
        regions  = FRAG_DELFI_BINS,
        blklist  = FRAG_BLKLIST,
        cytoband = FRAG_CYTOBAND,
        bams     = expand(
            f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.coorsort.bam",
            library_id=FRAG_LIBRARY_IDS, allow_missing=True,
        ),
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_check_ids.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_check_ids.tsv"
    resources:
        concurrency = 10,
    output:
        sentinel = f"{D_FRAG}/ref/{{ref_name}}.ids_verified.ok",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[check_ids] $(date) ref={wildcards.ref_name}"

        bash {input.script} \
          "{input.fasta}" "{input.regions}" "{input.blklist}" "{input.cytoband}" \
          "{output.sentinel}" {input.bams}
        """
rule frag_read_regions:
    message:
        "Autosome regions minus blacklisted bases for the filtered BAM"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_read_regions.sh",
        fai     = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.fai",
        blklist = FRAG_BLKLIST,
        ids_ok  = f"{D_FRAG}/ref/{{ref_name}}.ids_verified.ok",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_read_regions.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_read_regions.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        bed = f"{D_FRAG}/ref/{{ref_name}}.read_regions.bed",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[read_regions] $(date) ref={wildcards.ref_name}"

        bash {input.script} \
          "{input.fai}" "{input.blklist}" "{output.bed}"
        """
rule frag_filter_alignments:
    message:
        "Filter alignments by MAPQ, flags and read regions"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/filter_alignments.sh",
        bam       = f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.coorsort.bam",
        keep_bed  = f"{D_FRAG}/ref/{{ref_name}}.read_regions.bed",
        ids_ok    = f"{D_FRAG}/ref/{{ref_name}}.ids_verified.ok",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_filter_alignments.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_filter_alignments.tsv"
    resources:
        concurrency = 25,
    threads:
        4
    output:
        bam = f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.filt.bam",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[filter] $(date) lib={wildcards.library_id} ref={wildcards.ref_name} threads={threads}"

        bash {input.script} \
          "{input.bam}" "{input.keep_bed}" {threads} "{output.bam}"
        """
rule frag_bam_to_frag_bed:
    message:
        "Convert filtered BAM to fragment BED with GC and length annotations"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/bam_to_frag_bed.sh",
        bam   = f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.filt.bam",
        fasta = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_bam_to_frag_bed.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_bam_to_frag_bed.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        bed = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.frag.bed",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[bam2bed] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        bash {input.script} \
          "{input.bam}" "{input.fasta}" "{output.bed}"
        """
rule frag_delfi_bins:
    message:
        "DELFI 5 Mb bins on the reference contigs"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_delfi_bins.sh",
        bins   = FRAG_DELFI_BINS,
        fai    = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.fai",
        ids_ok = f"{D_FRAG}/ref/{{ref_name}}.ids_verified.ok",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_delfi_bins.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_delfi_bins.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        bed = f"{D_FRAG}/ref/{{ref_name}}.delfi_bins.bed",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[delfi_bins] $(date) ref={wildcards.ref_name}"

        bash {input.script} \
          "{input.bins}" "{input.fai}" "{output.bed}"
        """
rule frag_gc_distro:
    message:
        "Compute per-library GC distribution from fragment BED"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/gc_distro.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        gc = f"{R_FRAG}/scripts/frag_gc.R",
        bed = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.frag.bed",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_gc_distro.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_gc_distro.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        csv = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.gc_distro.csv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[gc_distro] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        Rscript {input.script} \
          "{input.bed}" "{output.csv}"
        """
rule frag_healthy_gc:
    message:
        "Compute median GC distribution from healthy libraries"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/make_healthy_gc_summary.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        csvs = lambda wc: expand(
            f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.gc_distro.csv",
            library_id=FRAG_HEALTHY_LIBRARIES,
            ref_name=wc.ref_name,
        ),
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_healthy_gc.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_healthy_gc.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        rds = f"{D_FRAG}/frags/{{ref_name}}.healthy_med.rds",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[healthy_gc] $(date) ref={wildcards.ref_name}"

        Rscript {input.script} \
          "{output.rds}" {input.csvs:q}
        """
rule frag_gc_weight:
    message:
        "Weight fragments toward the healthy GC distribution"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/weight_frags_by_gc.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        gc = f"{R_FRAG}/scripts/frag_gc.R",
        frag_bed    = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.frag.bed",
        distro      = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.gc_distro.csv",
        healthy_med = f"{D_FRAG}/frags/{{ref_name}}.healthy_med.rds",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_gc_weight.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_gc_weight.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        bed = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.weighted_frag.bed",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[gc_weight] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        Rscript {input.script} \
          "{input.healthy_med}" "{input.distro}" "{input.frag_bed}" "{output.bed}"
        """
rule frag_window_sum:
    message:
        "Partition fragments into short (100-150bp) and long (151-220bp) groups"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_window_sum.sh",
        bed = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.weighted_frag.bed",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_window_sum.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_window_sum.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        short = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.norm_short.bed",
        long  = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.norm_long.bed",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[window_sum] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        bash {input.script} \
          "{input.bed}" "{output.short}" "{output.long}"
        """
rule frag_window_count:
    message:
        "Count short and long fragments per 5Mb genomic bin"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_window_int.sh",
        short  = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.norm_short.bed",
        long   = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.norm_long.bed",
        matbed = f"{D_FRAG}/ref/{{ref_name}}.delfi_bins.bed",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_window_count.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_window_count.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        short = f"{D_FRAG}/counts/{{library_id}}.{{ref_name}}.cnt_short.tmp",
        long  = f"{D_FRAG}/counts/{{library_id}}.{{ref_name}}.cnt_long.tmp",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[window_count] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        bash {input.script} \
          "{input.short}" "{input.matbed}" "{output.short}"
        bash {input.script} \
          "{input.long}" "{input.matbed}" "{output.long}"
        """
rule frag_count_merge:
    message:
        "Merge short and long fragment counts across libraries"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/count_merge.sh",
        counts = lambda wc: expand(
            f"{D_FRAG}/counts/{{library_id}}.{{ref_name}}.cnt_{{length}}.tmp",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=wc.ref_name,
            length=["short", "long"],
        ),
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_count_merge.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_count_merge.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        tsv = f"{D_FRAG}/frags/{{ref_name}}.frag_counts.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[count_merge] $(date) ref={wildcards.ref_name}"

        bash {input.script} \
          "{output.tsv}" {input.counts:q}
        """
rule frag_ratio_normalize:
    message:
        "Compute zero-centered fragment length ratios per library"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/make_ratios.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        tsv = f"{D_FRAG}/frags/{{ref_name}}.frag_counts.tsv",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_ratio_normalize.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_ratio_normalize.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        tsv = f"{D_FRAG}/frags/{{ref_name}}.ratios.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[ratios] $(date) ref={wildcards.ref_name}"

        Rscript {input.script} \
          "{input.tsv}" "{output.tsv}"
        """
rule frag_end_motifs:
    message:
        "Count strand-aware 5-prime fragment-end 4-mers from filtered BAM"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_end_motifs.sh",
        bam   = f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.filt.bam",
        fasta = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_end_motifs.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_end_motifs.tsv"
    params:
        max_ends = FRAG_END_MOTIF_MAX_ENDS,
        seed     = FRAG_END_MOTIF_SEED,
    resources:
        concurrency = 25,
    threads:
        4
    output:
        tsv = f"{D_FRAG}/motifs/{{library_id}}.{{ref_name}}.motif_counts.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[end_motifs] $(date) lib={wildcards.library_id} ref={wildcards.ref_name} max_ends={params.max_ends}"

        bash {input.script} \
          "{input.bam}" "{input.fasta}" "{output.tsv}" \
          {threads} {params.max_ends} {params.seed}
        """
rule frag_motif_matrix:
    message:
        "Build motif count and fraction matrices across libraries"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_motif_matrix.py",
        checks = f"{R_FRAG}/scripts/frag_checks.py",
        counts = lambda wc: expand(
            f"{D_FRAG}/motifs/{{library_id}}.{{ref_name}}.motif_counts.tsv",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=wc.ref_name,
        ),
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_motif_matrix.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_motif_matrix.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    wildcard_constraints:
        # keeps {ref_name}.motif_counts.tsv from matching per-library count files
        ref_name = r"[^.]+",
    output:
        counts = f"{D_FRAG}/motifs/{{ref_name}}.motif_counts.tsv",
        tsv    = f"{D_FRAG}/motifs/{{ref_name}}.all_motifs.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[motif_matrix] $(date) ref={wildcards.ref_name}"

        python3 {input.script} \
          "{output.counts}" "{output.tsv}" {input.counts}
        """
rule frag_length_hist:
    message:
        "Compute fragment length histogram from frag BED"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_length_hist.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        bed = f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.frag.bed",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_{{ref_name}}_frag_length_hist.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_{{ref_name}}_frag_length_hist.tsv"
    params:
        start_bp = FRAG_LENGTH_HIST_START,
        end_bp   = FRAG_LENGTH_HIST_END,
    resources:
        concurrency = 10,
    threads:
        1
    output:
        tsv = f"{D_FRAG}/histograms/{{library_id}}.{{ref_name}}.length_hist.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[length_hist] $(date) lib={wildcards.library_id} ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.tsv})"
        Rscript {input.script} \
          "{input.bed}" "{output.tsv}" {params.start_bp} {params.end_bp}
        """
rule frag_length_freq_matrix:
    message:
        "Aggregate fragment length histograms into frequency matrix"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_length_freq_matrix.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        hists = lambda wc: expand(
            f"{D_FRAG}/histograms/{{library_id}}.{{ref_name}}.length_hist.tsv",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=wc.ref_name,
        ),
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_length_freq_matrix.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_length_freq_matrix.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        counts = f"{D_FRAG}/histograms/{{ref_name}}.count_histogram.csv",
        freqs  = f"{D_FRAG}/histograms/{{ref_name}}.freq_histogram.csv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[freq_matrix] $(date) ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.counts})"
        Rscript {input.script} \
          "{output.counts}" "{output.freqs}" {input.hists:q}
        """
rule frag_arm_zscores:
    message:
        "Compute DELFI arm-level z-scores (Mathios method)"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/delfi_arm_zscores.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        counts   = f"{D_FRAG}/frags/{{ref_name}}.frag_counts.tsv",
        cytoband = FRAG_CYTOBAND,
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_arm_zscores.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_arm_zscores.tsv"
    params:
        healthy_libs = " ".join(FRAG_HEALTHY_LIBRARIES),
    resources:
        concurrency = 10,
    threads:
        1
    output:
        csv = f"{D_FRAG}/features/{{ref_name}}.arm_zscores.csv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[arm_zscores] $(date) ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.csv})"

        healthy_file=$(mktemp)
        trap 'rm -f "$healthy_file"' EXIT
        for lib in {params.healthy_libs}; do echo "$lib" >> "$healthy_file"; done

        Rscript {input.script} \
          "{input.counts}" "{input.cytoband}" "$healthy_file" "{output.csv}"
        """
rule frag_ratio_row_normalize:
    message:
        "Row-normalize DELFI ratios (z-score per library)"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/ratio_row_normalize.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        tsv = f"{D_FRAG}/frags/{{ref_name}}.ratios.tsv",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_ratio_row_normalize.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_ratio_row_normalize.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        csv = f"{D_FRAG}/features/{{ref_name}}.ratios_normalized.csv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[ratio_row_norm] $(date) ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.csv})"
        Rscript {input.script} \
          "{input.tsv}" "{output.csv}"
        """
rule frag_plot_length_overlay:
    message:
        "Plot fragment length distribution overlay"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/plot_frag_length_overlay.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        freq = f"{D_FRAG}/histograms/{{ref_name}}.freq_histogram.csv",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_plot_length_overlay.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_plot_length_overlay.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        pdf = f"{D_FRAG}/qc/{{ref_name}}.frag_length_overlay.pdf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[plot_length_overlay] $(date) ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.pdf})"
        Rscript {input.script} \
          "{input.freq}" "{output.pdf}"
        """
rule frag_plot_ratio_profile:
    message:
        "Plot genome-wide DELFI ratio profile"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/plot_ratio_profile.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        tsv = f"{D_FRAG}/frags/{{ref_name}}.ratios.tsv",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_plot_ratio_profile.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_plot_ratio_profile.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        pdf = f"{D_FRAG}/qc/{{ref_name}}.ratio_profile.pdf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[plot_ratio_profile] $(date) ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.pdf})"
        Rscript {input.script} \
          "{input.tsv}" "{output.pdf}"
        """
rule frag_plot_arm_zscore_heatmap:
    message:
        "Plot arm z-score heatmap"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/plot_arm_zscore_heatmap.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        csv = f"{D_FRAG}/features/{{ref_name}}.arm_zscores.csv",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_plot_arm_zscore_heatmap.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_plot_arm_zscore_heatmap.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        pdf = f"{D_FRAG}/qc/{{ref_name}}.arm_zscore_heatmap.pdf",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[plot_arm_zscore_heatmap] $(date) ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.pdf})"
        Rscript {input.script} \
          "{input.csv}" "{output.pdf}"
        """
rule frag_nmf_length_features:
    message:
        "NMF decomposition of fragment length frequency matrix"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_nmf_length_features.py",
        checks = f"{R_FRAG}/scripts/frag_checks.py",
        freq = f"{D_FRAG}/histograms/{{ref_name}}.freq_histogram.csv",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_nmf_{{n_components}}_frag_nmf_length_features.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_nmf_{{n_components}}_frag_nmf_length_features.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        w = f"{D_FRAG}/features/{{ref_name}}.nmf_{{n_components}}.W.csv",
        h = f"{D_FRAG}/features/{{ref_name}}.nmf_{{n_components}}.H.csv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[nmf_length] $(date) ref={wildcards.ref_name} k={wildcards.n_components}"

        mkdir -p "$(dirname {output.w})"
        python3 {input.script} \
          "{input.freq}" {wildcards.n_components} "{output.w}" "{output.h}"
        """
rule frag_motif_diversity:
    message:
        "Compute motif diversity score (Shannon entropy)"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_motif_diversity.R",
        checks = f"{R_FRAG}/scripts/frag_checks.R",
        tsv = f"{D_FRAG}/motifs/{{ref_name}}.all_motifs.tsv",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_motif_diversity.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_motif_diversity.tsv"
    resources:
        concurrency = 10,
    threads:
        1
    output:
        csv = f"{D_FRAG}/features/{{ref_name}}.motif_diversity.csv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[motif_diversity] $(date) ref={wildcards.ref_name}"

        mkdir -p "$(dirname {output.csv})"
        Rscript {input.script} \
          "{input.tsv}" "{output.csv}"
        """
rule frag_expected_motifs:
    message:
        "Count the 4-mers of the read regions, the expected end-motif frequencies"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_expected_motifs.py",
        checks = f"{R_FRAG}/scripts/frag_checks.py",
        # the index rule makes the FASTA as a side file of the index it declares
        fai = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.fai",
        bed = f"{D_FRAG}/ref/{{ref_name}}.read_regions.bed",
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_expected_motifs.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_expected_motifs.tsv"
    params:
        fasta = f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa",
    resources:
        concurrency = 10,
    threads:
        1
    output:
        tsv = f"{D_FRAG}/motifs/{{ref_name}}.expected_motifs.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[expected_motifs] $(date) ref={wildcards.ref_name}"

        python3 {input.script} "{params.fasta}" "{input.bed}" "{output.tsv}"
        """
rule frag_fprofiles:
    message:
        "F-profile shares of each library: published profiles and profiles learned by NMF"
    conda:
        CONDA_FRAG
    input:
        script = f"{R_FRAG}/scripts/frag_fprofiles.py",
        checks = f"{R_FRAG}/scripts/frag_checks.py",
        tsv = f"{D_FRAG}/motifs/{{ref_name}}.all_motifs.tsv",
        expected = f"{D_FRAG}/motifs/{{ref_name}}.expected_motifs.tsv",
        founder = FRAG_FOUNDER_PROFILES,
    log:
        cmd = f"{D_LOGS}/{{ref_name}}_frag_fprofiles.log",
    benchmark:
        f"{D_BENCHMARK}/{{ref_name}}_frag_fprofiles.tsv"
    params:
        n_components = FRAG_FPROFILES_K,
    resources:
        concurrency = 10,
    threads:
        1
    output:
        founder = f"{D_FRAG}/features/{{ref_name}}.founder_fprofiles.tsv",
        fprof = f"{D_FRAG}/features/{{ref_name}}.fprofiles.tsv",
        motif_per_fprof = f"{D_FRAG}/features/{{ref_name}}.motif_per_fprofile.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[fprofiles] $(date) ref={wildcards.ref_name} k={params.n_components}"

        python3 {input.script} \
          "{input.tsv}" "{input.expected}" "{input.founder}" {params.n_components} \
          "{output.founder}" "{output.fprof}" "{output.motif_per_fprof}"
        """
