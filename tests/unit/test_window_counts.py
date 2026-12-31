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
        [
            "bash",
            str(SCRIPTS / "frag_window_sum.sh"),
            str(frags),
            str(short),
            str(long_),
        ],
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


MERGE_HEADER = "library\tlen_class\tchr\tstart\tend\tgc\tcount"
MERGED_ROWS = [
    "libA\tlong\tchrT\t0\t1000\t0.41\t7",
    "libA\tshort\tchrT\t0\t1000\t0.41\t3",
    "libB\tlong\tchrT\t0\t1000\t0.41\t8",
    "libB\tshort\tchrT\t0\t1000\t0.41\t4",
]


def write_counts(tmp_path):
    """The count files of libraries libA and libB, in one folder."""
    counts = tmp_path / "counts"
    counts.mkdir()
    values = {
        ("libA", "short"): 3,
        ("libA", "long"): 7,
        ("libB", "short"): 4,
        ("libB", "long"): 8,
    }
    files = []
    for (lib, length), n in values.items():
        path = counts / f"{lib}.chrT.cnt_{length}.tmp"
        path.write_text(f"chrT\t0\t1000\t0.41\t{n}\n")
        files.append(path)
    return counts, files


def merge(out, files):
    return subprocess.run(
        ["bash", str(SCRIPTS / "count_merge.sh"), str(out), *map(str, files)],
        capture_output=True,
        text=True,
    )


def test_merge_labels_each_row_with_library_and_length_class(tmp_path):
    _, files = write_counts(tmp_path)
    out = tmp_path / "frag_counts.tsv"
    res = merge(out, files)
    assert res.returncode == 0, res.stderr
    assert out.read_text().splitlines() == [MERGE_HEADER] + MERGED_ROWS


def test_merge_rows_do_not_depend_on_the_order_of_the_files(tmp_path):
    _, files = write_counts(tmp_path)
    out = tmp_path / "frag_counts.tsv"
    res = merge(out, files[::-1])
    assert res.returncode == 0, res.stderr
    assert out.read_text().splitlines() == [MERGE_HEADER] + MERGED_ROWS


def test_merge_leaves_out_a_count_file_that_was_not_named(tmp_path):
    # A count file of a library from an earlier run, in the same folder.
    counts, files = write_counts(tmp_path)
    (counts / "libC.chrT.cnt_short.tmp").write_text("chrT\t0\t1000\t0.41\t99\n")
    out = tmp_path / "frag_counts.tsv"
    res = merge(out, files)
    assert res.returncode == 0, res.stderr
    assert out.read_text().splitlines() == [MERGE_HEADER] + MERGED_ROWS


def test_merge_fails_on_a_named_count_file_that_is_absent(tmp_path):
    counts, files = write_counts(tmp_path)
    res = merge(
        tmp_path / "frag_counts.tsv", files + [counts / "libD.chrT.cnt_short.tmp"]
    )
    assert res.returncode != 0
    assert "libD.chrT.cnt_short.tmp" in res.stderr
