"""Tests for scripts/check_ids.sh, the check that each input names its contigs
as the reference does."""

import gzip
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "check_ids.sh"

pytestmark = pytest.mark.skipif(
    not shutil.which("samtools"), reason="samtools must be on PATH"
)


def run(tmp_path, bins="chr1", blacklist="chr1", cytoband="chr1", bam="chr1"):
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGTACGTAC\n>chr2\nACGTACGTAC\n")
    bins_tsv = tmp_path / "bins.tsv"
    bins_tsv.write_text(f"chr\tstart\tend\tgc\n{bins}\t0\t10\t0.5\n")
    blacklist_bed = tmp_path / "blacklist.bed.gz"
    with gzip.open(blacklist_bed, "wt") as fh:
        fh.write(f"{blacklist}\t0\t5\n")
    cytoband_txt = tmp_path / "cytoband.txt"
    cytoband_txt.write_text(f"{cytoband}\t0\t10\tp11\tgneg\n")
    sam = tmp_path / "lib.sam"
    sam.write_text(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{bam}\tLN:10\n")
    bam_file = tmp_path / "lib.bam"
    subprocess.run(
        ["samtools", "view", "-b", "-o", str(bam_file), str(sam)], check=True
    )
    sentinel = tmp_path / "checks" / "ids.ok"
    res = subprocess.run(
        [
            "bash",
            str(SCRIPT),
            str(ref),
            str(bins_tsv),
            str(blacklist_bed),
            str(cytoband_txt),
            str(sentinel),
            str(bam_file),
        ],
        capture_output=True,
        text=True,
    )
    return res, sentinel


def test_inputs_that_name_a_subset_of_the_reference_contigs_pass(tmp_path):
    res, sentinel = run(tmp_path)
    assert res.returncode == 0, res.stderr
    assert sentinel.is_file()


@pytest.mark.parametrize(
    "which, label",
    [
        ("bins", "delfi bins"),
        ("blacklist", "blacklist"),
        ("cytoband", "cytoband"),
        ("bam", "lib.bam"),
    ],
)
def test_an_input_with_no_reference_contig_stops_the_check(tmp_path, which, label):
    res, sentinel = run(tmp_path, **{which: "1"})
    assert res.returncode == 1
    assert f"ERROR: check_ids: {label} has zero chrom overlap" in res.stderr
    assert not sentinel.exists()
