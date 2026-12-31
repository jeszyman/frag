"""Known-answer tests for scripts/frag_length_hist.R and
scripts/frag_length_freq_matrix.R."""

import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"

pytestmark = pytest.mark.skipif(
    not shutil.which("Rscript"), reason="Rscript must be on PATH"
)


def rscript(name, *args):
    subprocess.run(["Rscript", str(SCRIPTS / name), *map(str, args)], check=True)


def test_histogram_counts_each_length_in_range_and_fills_zeros(tmp_path):
    bed = tmp_path / "libA.chrT.frag.bed"
    # Lengths 29 and 36 lie outside the range 30 to 35.
    bed.write_text(
        "".join(f"chrT\t0\t{n}\t0.41\t{n}\n" for n in (29, 30, 30, 32, 35, 36))
    )
    out = tmp_path / "libA.chrT.length_hist.tsv"
    rscript("frag_length_hist.R", bed, out, 30, 35)
    assert (
        out.read_text() == "length\tcount\n30\t2\n31\t0\n32\t1\n33\t0\n34\t0\n35\t1\n"
    )


def test_matrices_hold_one_row_per_library_and_frequencies_sum_to_one(tmp_path):
    # The folder name holds a space: each input is its own argument.
    (tmp_path / "length hists").mkdir()
    a = tmp_path / "length hists" / "libA.chrT.length_hist.tsv"
    b = tmp_path / "length hists" / "libB.chrT.length_hist.tsv"
    a.write_text("length\tcount\n30\t2\n31\t0\n32\t2\n")
    b.write_text("length\tcount\n30\t1\n31\t1\n32\t2\n")
    counts_csv, freqs_csv = tmp_path / "counts.csv", tmp_path / "freqs.csv"
    rscript("frag_length_freq_matrix.R", counts_csv, freqs_csv, a, b)
    counts = pd.read_csv(counts_csv, index_col=0)
    freqs = pd.read_csv(freqs_csv, index_col=0)
    for df in (counts, freqs):
        assert list(df.index) == ["libA", "libB"]
        assert list(df.columns) == ["30", "31", "32"]
    assert counts.loc["libA"].tolist() == [2, 0, 2]
    assert counts.loc["libB"].tolist() == [1, 1, 2]
    assert freqs.loc["libA"].tolist() == [0.5, 0.0, 0.5]
    assert freqs.loc["libB"].tolist() == [0.25, 0.25, 0.5]


def test_a_range_whose_start_is_above_its_end_fails(tmp_path):
    bed = tmp_path / "libA.chrT.frag.bed"
    bed.write_text("chrT\t0\t30\t0.41\t30\n")
    out = tmp_path / "libA.chrT.length_hist.tsv"
    res = subprocess.run(
        [
            "Rscript",
            str(SCRIPTS / "frag_length_hist.R"),
            str(bed),
            str(out),
            "35",
            "30",
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "1 <= start <= end" in res.stderr
    assert not out.exists()
