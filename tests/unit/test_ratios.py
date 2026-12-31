"""Known-answer tests for scripts/make_ratios.R and
scripts/ratio_row_normalize.R."""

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


def test_ratio_is_short_over_long_centered_within_each_library(tmp_path):
    counts = tmp_path / "chrT.frag_counts.tsv"
    counts.write_text(
        "library\tlen_class\tchr\tstart\tend\tgc\tcount\tcount_raw\n"
        "libA\tshort\tchr1\t0\t100\t0.41\t10\t99\n"
        "libA\tlong\tchr1\t0\t100\t0.41\t20\t99\n"
        "libA\tshort\tchr1\t100\t200\t0.45\t30\t99\n"
        "libA\tlong\tchr1\t100\t200\t0.45\t20\t99\n"
        "libB\tshort\tchr1\t0\t100\t0.41\t5\t99\n"
        "libB\tlong\tchr1\t0\t100\t0.41\t10\t99\n"
        "libB\tshort\tchr1\t100\t200\t0.45\t5\t99\n"
        "libB\tlong\tchr1\t100\t200\t0.45\t20\t99\n"
    )
    out = tmp_path / "chrT.ratios.tsv"
    rscript("make_ratios.R", counts, out)
    got = pd.read_csv(out, sep="\t")
    assert list(got.columns) == [
        "library",
        "chr",
        "start",
        "end",
        "fract",
        "ratio.centered",
    ]
    got = got.set_index(["library", "start"])
    # libA: 10/20 and 30/20, mean 1.0. libB: 5/10 and 5/20, mean 0.375.
    assert got.loc[("libA", 0), "fract"] == pytest.approx(0.5)
    assert got.loc[("libA", 100), "fract"] == pytest.approx(1.5)
    assert got.loc[("libA", 0), "ratio.centered"] == pytest.approx(-0.5)
    assert got.loc[("libA", 100), "ratio.centered"] == pytest.approx(0.5)
    assert got.loc[("libB", 0), "ratio.centered"] == pytest.approx(0.125)
    assert got.loc[("libB", 100), "ratio.centered"] == pytest.approx(-0.125)


def test_a_bin_without_long_fragments_has_no_ratio_and_spares_the_others(tmp_path):
    rows = ["library\tlen_class\tchr\tstart\tend\tgc\tcount\tcount_raw"]
    # Short and long counts per bin; bin 3 has 0/0 and bin 4 has 5/0.
    for i, (short, long) in enumerate(((10, 20), (30, 20), (0, 0), (5, 0))):
        for len_class, n in (("short", short), ("long", long)):
            rows.append(
                f"libA\t{len_class}\tchr1\t{i * 100}\t{i * 100 + 100}\t0.4\t{n}\t{n}"
            )
    counts = tmp_path / "chrT.frag_counts.tsv"
    counts.write_text("\n".join(rows) + "\n")
    out = tmp_path / "chrT.ratios.tsv"
    rscript("make_ratios.R", counts, out)
    got = pd.read_csv(out, sep="\t").set_index("start")
    assert got.loc[[200, 300], ["fract", "ratio.centered"]].isna().all().all()
    # The center is the mean of the two bins that have a ratio.
    assert got.loc[0, "ratio.centered"] == pytest.approx(-0.5)
    assert got.loc[100, "ratio.centered"] == pytest.approx(0.5)


def test_row_normalization_gives_each_library_mean_zero_and_sd_one(tmp_path):
    rows = ["library\tchr\tstart\tend\tfract"]
    for lib, scale in (("libA", 1), ("libB", 2)):
        for i, start in enumerate((0, 100, 200)):
            rows.append(f"{lib}\tchr1\t{start}\t{start + 100}\t{scale * (i + 1)}")
        rows.append(f"{lib}\tchrX\t0\t100\t9")  # not an autosome: dropped
    rows.append("libA\tchr2\t0\t100\t5")  # no value for libB: dropped
    ratios = tmp_path / "chrT.ratios.tsv"
    ratios.write_text("\n".join(rows) + "\n")
    out = tmp_path / "chrT.ratios_normalized.csv"
    rscript("ratio_row_normalize.R", ratios, out)
    got = pd.read_csv(out, index_col=0)
    assert list(got.index) == ["libA", "libB"]
    assert list(got.columns) == ["chr1_0_100", "chr1_100_200", "chr1_200_300"]
    # 1, 2, 3 and 2, 4, 6 both z-score to -1, 0, 1.
    for lib in ("libA", "libB"):
        assert got.loc[lib].tolist() == pytest.approx([-1.0, 0.0, 1.0])
