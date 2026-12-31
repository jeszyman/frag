"""Known-answer tests for scripts/bam_to_frag_bed.sh.

A 2.4 kb synthetic contig and hand-written SAM records give the expected
fragment rows: chr, start, end (0-based, half-open), GC fraction and length.
The expected GC fraction is counted here from the contig slice, independent of
the script's bedtools route. The BAM is coordinate-sorted and indexed, as
scripts/filter_alignments.sh writes the filtered BAM.
"""

import random
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "bam_to_frag_bed.sh"
READ_LEN = 30
_RNG = random.Random(11)
REF = "".join(_RNG.choice("ACGT") for _ in range(2400))

pytestmark = pytest.mark.skipif(
    not (shutil.which("samtools") and shutil.which("bedtools")),
    reason="samtools and bedtools must be on PATH",
)


def pair(name, left, right):
    """Read 1 on the plus strand at 1-based left, read 2 on the minus strand at right."""
    return [
        f"{name}\t99\tchrT\t{left}\t60\t{READ_LEN}M\t=\t{right}\t0\t*\t*",
        f"{name}\t147\tchrT\t{right}\t60\t{READ_LEN}M\t=\t{left}\t0\t*\t*",
    ]


def fragment(left, right):
    """Expected row of a pair: read 1's first base to read 2's last base."""
    start, end = left - 1, right - 1 + READ_LEN
    seq = REF[start:end]
    gc = (seq.count("G") + seq.count("C")) / len(seq)
    return ("chrT", start, end, gc, end - start)


def run(tmp_path, sam_lines):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chrT\n" + REF + "\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    sam = tmp_path / "in.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrT\tLN:2400\n"
        + "".join(line + "\n" for line in sam_lines)
    )
    bam = tmp_path / "in.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    out = tmp_path / "frag.bed"
    res = subprocess.run(
        ["bash", str(SCRIPT), str(bam), str(fa), str(out)],
        capture_output=True,
        text=True,
    )
    rows = []
    if out.exists():
        for line in out.read_text().splitlines():
            chrom, start, end, gc, length = line.split("\t")
            rows.append((chrom, int(start), int(end), float(gc), int(length)))
    return res, sorted(rows)


def assert_rows(rows, expected):
    expected = sorted(expected)
    assert [r[:3] + r[4:] for r in rows] == [e[:3] + e[4:] for e in expected]
    for got, want in zip(rows, expected):
        assert got[3] == pytest.approx(want[3], abs=1e-6)


def test_one_row_per_pair_when_mates_are_adjacent(tmp_path):
    res, rows = run(tmp_path, pair("a", 11, 121) + pair("b", 201, 331))
    assert res.returncode == 0, res.stderr
    assert_rows(rows, [fragment(11, 121), fragment(201, 331)])


def test_one_row_per_pair_when_another_read_lies_between_the_mates(tmp_path):
    # Read 1 of pair b starts between the two reads of pair a.
    res, rows = run(tmp_path, pair("a", 11, 121) + pair("b", 41, 151))
    assert res.returncode == 0, res.stderr
    assert_rows(rows, [fragment(11, 121), fragment(41, 151)])


def test_no_row_for_a_read_whose_mate_is_absent(tmp_path):
    # The filter can remove one read of a pair (MAPQ, read regions). With such
    # a read as the last record, bedtools bamtobed -bedpe writes a row built
    # from the pair before it, so several lone reads are placed around the pairs.
    lone = [
        f"lone{i}\t97\tchrT\t{pos}\t60\t{READ_LEN}M\t=\t{pos + 100}\t0\t*\t*"
        for i, pos in enumerate((5, 61, 150, 171, 240, 300, 345, 361))
    ]
    res, rows = run(tmp_path, pair("a", 11, 121) + pair("b", 201, 331) + lone)
    assert res.returncode == 0, res.stderr
    assert_rows(rows, [fragment(11, 121), fragment(201, 331)])


@pytest.mark.parametrize("right", [11, 21])
@pytest.mark.parametrize("short_first", [True, False])
def test_the_fragment_ends_at_the_outer_end_of_the_pair(tmp_path, right, short_first):
    # The read that starts second (or at the same base) is soft-clipped to 5
    # bases and ends inside its mate, which ends at base 40.
    long_flag, short_flag = (163, 83) if short_first else (99, 147)
    sam = [
        f"a\t{long_flag}\tchrT\t11\t60\t{READ_LEN}M\t=\t{right}\t0\t*\t*",
        f"a\t{short_flag}\tchrT\t{right}\t60\t5M25S\t=\t11\t0\t*\t*",
    ]
    res, rows = run(tmp_path, sam[::-1] if short_first else sam)
    assert res.returncode == 0, res.stderr
    assert_rows(rows, [fragment(11, 11)])


def test_a_fragment_longer_than_1000_bp_is_dropped(tmp_path):
    # From base 11, the second read starts at 981 (1,000 bp) or 982 (1,001 bp).
    res, rows = run(tmp_path, pair("a", 11, 981) + pair("b", 11, 982))
    assert res.returncode == 0, res.stderr
    assert_rows(rows, [fragment(11, 981)])


def test_bam_without_reads_fails(tmp_path):
    res, _ = run(tmp_path, [])
    assert res.returncode != 0
    assert "zero reads" in res.stderr
