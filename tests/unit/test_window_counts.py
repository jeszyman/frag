"""Known-answer tests for the DELFI count scripts: scripts/frag_window_sum.sh,
scripts/frag_window_int.sh and scripts/count_merge.sh."""

import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"


def row(length, gc="0.41"):
    """One sampled-fragment row: chr, start, end, length, GC stratum."""
    return f"chrT\t0\t{length}\t{length}\t{gc}\n"


def test_short_is_100_to_150_and_long_is_151_to_220(tmp_path):
    frags = tmp_path / "sampled.bed"
    frags.write_text("".join(row(n) for n in (99, 100, 150, 151, 220, 221)))
    short, long_ = tmp_path / "short.bed", tmp_path / "long.bed"
    subprocess.run(
        ["bash", str(SCRIPTS / "frag_window_sum.sh"), str(frags), str(short), str(long_)],
        check=True,
    )
    assert short.read_text() == row(100) + row(150)
    assert long_.read_text() == row(151) + row(220)


@pytest.mark.skipif(not shutil.which("bedtools"), reason="bedtools must be on PATH")
def test_fragments_are_counted_in_their_bin(tmp_path):
    bins = tmp_path / "bins.bed"
    bins.write_text(
        "chrT\t0\t1000\t0.41\nchrT\t1000\t2000\t0.45\nchrT\t2000\t3000\t0.50\n"
    )
    frags = tmp_path / "short.bed"
    frags.write_text(
        "chrT\t100\t250\t150\t0.40\n"
        "chrT\t300\t440\t140\t0.41\n"
        "chrT\t1200\t1330\t130\t0.40\n"
    )
    out = tmp_path / "counts.tmp"
    subprocess.run(
        ["bash", str(SCRIPTS / "frag_window_int.sh"), str(frags), str(bins), str(out)],
        check=True,
    )
    assert out.read_text() == (
        "chrT\t0\t1000\t0.41\t2\nchrT\t1000\t2000\t0.45\t1\nchrT\t2000\t3000\t0.50\t0\n"
    )


def test_merge_labels_each_row_with_library_and_length_class(tmp_path):
    counts = tmp_path / "counts"
    counts.mkdir()
    (counts / "libA.chrT.cnt_short.tmp").write_text("chrT\t0\t1000\t0.41\t3\n")
    (counts / "libA.chrT.cnt_long.tmp").write_text("chrT\t0\t1000\t0.41\t7\n")
    (counts / "libB.chrT.cnt_short.tmp").write_text("chrT\t0\t1000\t0.41\t4\n")
    (counts / "libB.chrT.cnt_long.tmp").write_text("chrT\t0\t1000\t0.41\t8\n")
    out = tmp_path / "frag_counts.tsv"
    subprocess.run(
        ["bash", str(SCRIPTS / "count_merge.sh"), str(counts), str(out)], check=True
    )
    lines = out.read_text().splitlines()
    assert lines[0] == "library\tlen_class\tchr\tstart\tend\tgc\tcount"
    assert sorted(lines[1:]) == [
        "libA\tlong\tchrT\t0\t1000\t0.41\t7",
        "libA\tshort\tchrT\t0\t1000\t0.41\t3",
        "libB\tlong\tchrT\t0\t1000\t0.41\t8",
        "libB\tshort\tchrT\t0\t1000\t0.41\t4",
    ]
