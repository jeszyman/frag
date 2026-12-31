"""The sample sheet and the library ids are checked when a run starts:
workflows/test.smk stops on a sample sheet that lacks a column or lists a
library on two rows, and workflows/frag.smk stops on a library id with a dot."""

import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SHEET = (REPO / "config" / "samples_test.tsv").read_text().splitlines(keepends=True)

pytestmark = pytest.mark.skipif(
    not shutil.which("snakemake"), reason="snakemake must be on PATH"
)


def dry_run_fixture(tmp_path, sheet_lines):
    """Dry-run the fixture wrapper from the repository root on a sample sheet."""
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("".join(sheet_lines))
    return subprocess.run(
        [
            "snakemake",
            "-n",
            "-s",
            "workflows/test.smk",
            "--configfile",
            "config/test.yaml",
            "--config",
            f"sample-tsv-path={sheet}",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
    )


def test_committed_sample_sheet_passes(tmp_path):
    res = dry_run_fixture(tmp_path, SHEET)
    assert res.returncode == 0, res.stdout + res.stderr


def test_sample_sheet_without_a_read_column_stops_the_run(tmp_path):
    no_r2 = []
    for line in SHEET:
        r1, _, library_id, cohort = line.rstrip("\n").split("\t")
        no_r2.append(f"{r1}\t{library_id}\t{cohort}\n")
    res = dry_run_fixture(tmp_path, no_r2)
    assert res.returncode != 0
    assert "lacks the column(s) ['r2_basename']" in res.stdout + res.stderr


def test_library_on_two_rows_stops_the_run(tmp_path):
    # lib001 a second time, with the reads of lib003.
    second = SHEET[3].replace("lib003", "lib001")
    res = dry_run_fixture(tmp_path, SHEET + [second])
    assert res.returncode != 0
    assert "library_id on more than one row: ['lib001']" in res.stdout + res.stderr


# A wrapper that defines the names listed in the preamble of workflows/frag.smk
# and includes the module from another directory.
WRAPPER = """
R_FRAG = {repo!r}
D_FRAG = {out!r}
D_LOGS = {out!r} + "/logs"
D_BENCHMARK = {out!r} + "/benchmark"
CONDA_FRAG = {repo!r} + "/envs/frag-conda-env.yaml"
FRAG_LIBRARY_IDS = {ids!r}
FRAG_HEALTHY_LIBRARIES = {ids!r}
FRAG_REF_INPUTS = {{"chrT": {out!r} + "/chrT.fa"}}
FRAG_FASTP_EXTRA = ""
FRAG_DELFI_BINS = {out!r} + "/bins.tsv"
FRAG_BLKLIST = {out!r} + "/blacklist.bed"
FRAG_CYTOBAND = {out!r} + "/cytoBand.txt"
FRAG_END_MOTIF_MAX_ENDS = 0
FRAG_END_MOTIF_SEED = 42
FRAG_LENGTH_HIST_START = 30
FRAG_LENGTH_HIST_END = 700
FRAG_FPROFILES_K = 6
FRAG_FOUNDER_PROFILES = {out!r} + "/founder.tsv"

rule all:
    input: []

include: {repo!r} + "/workflows/frag.smk"
"""


def dry_run_module(tmp_path, ids):
    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        WRAPPER.format(repo=str(REPO), out=str(tmp_path / "out"), ids=ids)
    )
    return subprocess.run(
        ["snakemake", "-n", "-s", str(snakefile)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )


def test_module_includes_with_library_ids_that_have_no_dot(tmp_path):
    res = dry_run_module(tmp_path, ["libA", "lib_B-2"])
    assert res.returncode == 0, res.stdout + res.stderr


def test_library_id_with_a_dot_stops_the_run(tmp_path):
    res = dry_run_module(tmp_path, ["libA", "lib.B"])
    assert res.returncode != 0
    assert "library ids contain a dot" in res.stdout + res.stderr
    assert "['lib.B']" in res.stdout + res.stderr
