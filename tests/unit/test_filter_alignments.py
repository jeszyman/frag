"""Known-answer tests for scripts/filter_alignments.sh.

Hand-written SAM records on a 1 kb contig cover each reason a read is dropped:
outside the keep regions, mapping quality below 30, unmapped, secondary,
supplementary, and marked duplicate. A read whose mate is dropped stays in the
filtered BAM; scripts/bam_to_frag_bed.sh leaves such a read out.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "filter_alignments.sh"

pytestmark = pytest.mark.skipif(
    not shutil.which("samtools"), reason="samtools must be on PATH"
)


def rec(name, flag, pos, mapq, mate_pos):
    return f"{name}\t{flag}\tchrT\t{pos}\t{mapq}\t30M\t=\t{mate_pos}\t0\t*\t*"


RECORDS = [
    rec("kept", 99, 100, 60, 250),
    rec("kept", 147, 250, 60, 100),
    rec("duplicate", 99 + 1024, 110, 60, 260),
    rec("duplicate", 147 + 1024, 260, 60, 110),
    rec("low_mapq", 99, 120, 10, 270),
    rec("low_mapq", 147, 270, 10, 120),
    rec("outside", 99, 700, 60, 850),
    rec("outside", 147, 850, 60, 700),
    rec("secondary", 99 + 256, 130, 60, 280),
    rec("supplementary", 99 + 2048, 140, 60, 290),
    rec("one_mate", 99, 150, 60, 300),
    rec("one_mate", 147, 300, 5, 150),
    "unmapped\t77\t*\t0\t0\t*\t*\t0\t0\t*\t*",
    "unmapped\t141\t*\t0\t0\t*\t*\t0\t0\t*\t*",
]


def run(tmp_path, keep_bed="chrT\t0\t600\n"):
    sam = tmp_path / "in.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrT\tLN:1000\n"
        + "".join(line + "\n" for line in RECORDS)
    )
    bam = tmp_path / "in.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    bed = tmp_path / "keep.bed"
    bed.write_text(keep_bed)
    out = tmp_path / "out.bam"
    res = subprocess.run(
        ["bash", str(SCRIPT), str(bam), str(bed), "1", str(out)],
        capture_output=True,
        text=True,
        env={**os.environ, "TMPDIR": str(tmp_path)},
    )
    return res, out


def test_filter_keeps_the_reads_that_pass_and_sorts_them_by_coordinate(tmp_path):
    res, out = run(tmp_path)
    assert res.returncode == 0, res.stderr
    lines = subprocess.run(
        ["samtools", "view", str(out)], check=True, capture_output=True, text=True
    ).stdout.splitlines()
    kept = [(line.split("\t")[0], int(line.split("\t")[3])) for line in lines]
    assert kept == [("kept", 100), ("one_mate", 150), ("kept", 250)]
    assert Path(str(out) + ".bai").is_file()


def test_keep_regions_named_for_another_reference_fail(tmp_path):
    res, _ = run(tmp_path, keep_bed="T\t0\t600\n")
    assert res.returncode == 1
    assert "share zero overlap" in res.stderr


def test_a_filter_that_leaves_no_read_fails(tmp_path):
    res, _ = run(tmp_path, keep_bed="chrT\t950\t1000\n")
    assert res.returncode == 1
    assert "contains zero reads after filtering" in res.stderr
