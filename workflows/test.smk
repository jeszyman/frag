# ==============================================================================
# CFDNA FRAGMENTOMICS FULL PIPELINE TEST WRAPPER SNAKEFILE
# ==============================================================================

# ------------------------------------------------------------------------------
# Setup
# ------------------------------------------------------------------------------

import os
import pandas as pd

# ------------------------------------------------------------------------------
# Load YAML Configuration
# ------------------------------------------------------------------------------

configfile: "config/test.yaml"

def resolve_config_paths(config_dict):
    for k, v in config_dict.items():
        if isinstance(v, str):
            config_dict[k] = os.path.expandvars(os.path.expanduser(v))
        elif isinstance(v, dict):
            resolve_config_paths(v)
        elif isinstance(v, list):
            config_dict[k] = [os.path.expandvars(os.path.expanduser(i)) if isinstance(i, str) else i for i in v]

resolve_config_paths(config)

def check_config(cfg, schema_path):
    # Report every schema violation and every undeclared top-level key in one
    # pass, then stop on violations, so a config is fixed in one round rather
    # than one missing key per run.
    import sys
    import yaml
    import jsonschema
    from snakemake.exceptions import WorkflowError
    with open(schema_path) as fh:
        schema = yaml.safe_load(fh)
    errors = sorted(jsonschema.Draft202012Validator(schema).iter_errors(cfg),
                    key=lambda e: [str(p) for p in e.absolute_path])
    for e in errors:
        where = "/".join(str(p) for p in e.absolute_path) or "<root>"
        print(f"config error at {where}: {e.message}", file=sys.stderr)
    for k in sorted(set(cfg) - set(schema.get("properties", {}))):
        print(f"config warning: key '{k}' is not declared in {schema_path}; the workflow does not read it", file=sys.stderr)
    if errors:
        raise WorkflowError(f"{len(errors)} config error(s) listed above")

# workflow.current_basedir is this file's directory, whichever Snakefile included it.
check_config(config, os.path.join(workflow.current_basedir, "..", "config", "config.schema.yaml"))

# Concurrency budget: each rule declares a cost (resources: concurrency=N);
# the budget comes from available-concurrency unless --resources concurrency=N
# is given on the command line.
if "concurrency" not in workflow.global_resources:
    workflow.global_resources["concurrency"] = int(config["available-concurrency"])

# ------------------------------------------------------------------------------
# Constants
# ------------------------------------------------------------------------------

R_FRAG      = os.path.abspath(config["repo-dir"])
D_INPUTS    = config["directories"]["inputs"]
D_FRAG      = config["directories"]["frag"]
D_LOGS      = config["directories"]["logs"]
D_BENCHMARK = config["directories"]["benchmark"]

CONDA_FRAG = config["conda"]["frag"]

frag_ref_names = list(config["frag_ref_assemblies"])

FRAG_HEALTHY_LIBRARIES = config["healthy_libraries"]

NMF_N_COMPONENTS = config.get("nmf", {}).get("n_components", 2)

# Module inputs (workflows/frag.smk reads no config; see its preamble).
FRAG_FASTP_EXTRA        = config.get("fastp", {}).get("extra", "")
FRAG_REF_INPUTS         = {name: f"{D_INPUTS}/{a['input']}" for name, a in config["frag_ref_assemblies"].items()}
FRAG_DELFI_BINS         = config["delfi_bins"]
FRAG_BLKLIST            = config["blklist"]
FRAG_CYTOBAND           = config["cytoband"]
FRAG_END_MOTIF_MAX_ENDS = int(config.get("end_motif", {}).get("max_ends") or 0)   # null in YAML -> 0 = every end; 10000000.0 -> 10000000
FRAG_END_MOTIF_SEED     = config.get("end_motif", {}).get("seed", 42)
FRAG_LENGTH_HIST_START  = config.get("length_hist", {}).get("start", 30)
FRAG_LENGTH_HIST_END    = config.get("length_hist", {}).get("end", 700)
FRAG_FPROFILES_K        = config["fprofiles"].get("n_components", 6)
FRAG_FOUNDER_PROFILES   = config["fprofiles"]["founder_tsv"]

# ------------------------------------------------------------------------------
# Load Tabular Configuration
# ------------------------------------------------------------------------------

class SampleTable:
    def __init__(self, tsv_path, selected_ids):
        df = pd.read_csv(tsv_path, sep="\t")

        absent = [c for c in ("r1_basename", "r2_basename", "library_id") if c not in df.columns]
        if absent:
            raise ValueError(f"sample sheet {tsv_path} lacks the column(s) {absent}")

        missing = sorted(set(selected_ids) - set(df["library_id"]))
        if missing:
            raise ValueError(f"library_id values not found in TSV: {missing}")

        df = df[df["library_id"].isin(selected_ids)].copy()

        # One row per library: with two rows, the read maps below would keep the last.
        repeated = sorted(df.loc[df["library_id"].duplicated(), "library_id"].unique())
        if repeated:
            raise ValueError(f"sample sheet {tsv_path} lists a library_id on more than one row: {repeated}")
        self.df = df

    @property
    def frag_library_ids(self):
        return sorted(self.df["library_id"].unique())

    @property
    def r1_map(self):
        return dict(zip(self.df["library_id"], self.df["r1_basename"]))

    @property
    def r2_map(self):
        return dict(zip(self.df["library_id"], self.df["r2_basename"]))

samples = SampleTable(
    tsv_path=config["sample-tsv-path"],
    selected_ids=["lib001", "lib002", "lib003"],
)

FRAG_LIBRARY_IDS = samples.frag_library_ids

_not_selected = sorted(set(FRAG_HEALTHY_LIBRARIES) - set(FRAG_LIBRARY_IDS))
if _not_selected:
    raise ValueError(f"healthy_libraries not among the selected library ids {FRAG_LIBRARY_IDS}: {_not_selected}")

# ------------------------------------------------------------------------------
# Rule all
# ------------------------------------------------------------------------------

rule all:
    input:
        # FASTQs (raw + processed)
        expand(
            f"{D_FRAG}/fastqs/{{library_id}}.{{processing}}_{{read}}.fastq.gz",
            library_id=FRAG_LIBRARY_IDS,
            processing=["raw", "processed"],
            read=["R1", "R2"],
        ),
        # BWA index
        expand(
            f"{D_FRAG}/ref/bwa/{{ref_name}}/{{ref_name}}.fa.sa",
            ref_name=frag_ref_names,
        ),
        # Alignments
        expand(
            f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.coorsort.bam",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
        ),
        # DELFI bins on the reference
        expand(
            f"{D_FRAG}/ref/{{ref_name}}.delfi_bins.bed",
            ref_name=frag_ref_names,
        ),
        # Read regions (autosomes minus blacklisted bases)
        expand(
            f"{D_FRAG}/ref/{{ref_name}}.read_regions.bed",
            ref_name=frag_ref_names,
        ),
        # Filtered BAMs
        expand(
            f"{D_FRAG}/bams/{{library_id}}.bwa.{{ref_name}}.filt.bam",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
        ),
        # Fragment BEDs
        expand(
            f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.frag.bed",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
        ),
        # GC distributions
        expand(
            f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.gc_distro.csv",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
        ),
        # Healthy GC summary
        expand(
            f"{D_FRAG}/frags/{{ref_name}}.healthy_med.rds",
            ref_name=frag_ref_names,
        ),
        # GC-weighted fragment BEDs
        expand(
            f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.weighted_frag.bed",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
        ),
        # Short/long BEDs
        expand(
            f"{D_FRAG}/frags/{{library_id}}.{{ref_name}}.norm_{{length}}.bed",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
            length=["short", "long"],
        ),
        # Fragment counts per bin
        expand(
            f"{D_FRAG}/counts/{{library_id}}.{{ref_name}}.cnt_{{length}}.tmp",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
            length=["short", "long"],
        ),
        # Merged counts
        expand(
            f"{D_FRAG}/frags/{{ref_name}}.frag_counts.tsv",
            ref_name=frag_ref_names,
        ),
        # Ratios
        expand(
            f"{D_FRAG}/frags/{{ref_name}}.ratios.tsv",
            ref_name=frag_ref_names,
        ),
        # End motifs per library
        expand(
            f"{D_FRAG}/motifs/{{library_id}}.{{ref_name}}.motif_counts.tsv",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
        ),
        # Motif count and fraction matrices
        expand(
            f"{D_FRAG}/motifs/{{ref_name}}.motif_counts.tsv",
            ref_name=frag_ref_names,
        ),
        expand(
            f"{D_FRAG}/motifs/{{ref_name}}.all_motifs.tsv",
            ref_name=frag_ref_names,
        ),
        # Fragment length histograms
        expand(
            f"{D_FRAG}/histograms/{{library_id}}.{{ref_name}}.length_hist.tsv",
            library_id=FRAG_LIBRARY_IDS,
            ref_name=frag_ref_names,
        ),
        # Frequency matrix
        expand(
            f"{D_FRAG}/histograms/{{ref_name}}.count_histogram.csv",
            ref_name=frag_ref_names,
        ),
        expand(
            f"{D_FRAG}/histograms/{{ref_name}}.freq_histogram.csv",
            ref_name=frag_ref_names,
        ),
        # Arm z-scores
        expand(
            f"{D_FRAG}/features/{{ref_name}}.arm_zscores.csv",
            ref_name=frag_ref_names,
        ),
        # Normalized ratios
        expand(
            f"{D_FRAG}/features/{{ref_name}}.ratios_normalized.csv",
            ref_name=frag_ref_names,
        ),
        # QC plots
        expand(
            f"{D_FRAG}/qc/{{ref_name}}.frag_length_overlay.pdf",
            ref_name=frag_ref_names,
        ),
        expand(
            f"{D_FRAG}/qc/{{ref_name}}.ratio_profile.pdf",
            ref_name=frag_ref_names,
        ),
        expand(
            f"{D_FRAG}/qc/{{ref_name}}.arm_zscore_heatmap.pdf",
            ref_name=frag_ref_names,
        ),
        # NMF fragment length features
        expand(
            f"{D_FRAG}/features/{{ref_name}}.nmf_{NMF_N_COMPONENTS}.W.csv",
            ref_name=frag_ref_names,
        ),
        # Motif diversity score
        expand(
            f"{D_FRAG}/features/{{ref_name}}.motif_diversity.csv",
            ref_name=frag_ref_names,
        ),
        # F-profiles
        expand(
            f"{D_FRAG}/features/{{ref_name}}.fprofiles.tsv",
            ref_name=frag_ref_names,
        ),
        expand(
            f"{D_FRAG}/features/{{ref_name}}.founder_fprofiles.tsv",
            ref_name=frag_ref_names,
        ),

# ------------------------------------------------------------------------------
# Symlink input FASTQs
# ------------------------------------------------------------------------------

rule symlink_input_fastqs:
    message:
        "Create symlinks for raw input FASTQs"
    input:
        r1 = lambda wc: f"{D_INPUTS}/{samples.r1_map[wc.library_id]}",
        r2 = lambda wc: f"{D_INPUTS}/{samples.r2_map[wc.library_id]}",
    output:
        r1 = f"{D_FRAG}/fastqs/{{library_id}}.raw_R1.fastq.gz",
        r2 = f"{D_FRAG}/fastqs/{{library_id}}.raw_R2.fastq.gz",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_symlink_input_fastqs.log",
    resources:
        concurrency = 1,
    params:
        out_dir = f"{D_FRAG}/fastqs",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[symlink_input_fastqs] $(date) lib={wildcards.library_id}"

        mkdir -p "{params.out_dir}"
        ln -sfr "{input.r1}" "{output.r1}"
        ln -sfr "{input.r2}" "{output.r2}"
        """

# ------------------------------------------------------------------------------
# Include module
# ------------------------------------------------------------------------------

include: "frag.smk"
