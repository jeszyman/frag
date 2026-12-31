"""Tests for the fragment GC steps: scripts/gc_distro.R,
scripts/make_healthy_gc_summary.R and scripts/sample_frags_by_gc.R."""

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


def write_frag_bed(path, gcs):
    """One fragment row per GC value: chr, start, end, GC fraction, length."""
    path.write_text(
        "".join(
            f"chrT\t{i * 10}\t{i * 10 + 150}\t{gc}\t150\n" for i, gc in enumerate(gcs)
        )
    )


def test_gc_distribution_is_the_fraction_of_fragments_per_two_decimal_stratum(tmp_path):
    # The library id is the file name without .{ref_name}.frag.bed; it may hold a dot.
    bed = tmp_path / "kh_01.rep2.chrT.frag.bed"
    write_frag_bed(bed, ["0.400000", "0.404000", "0.410000", "0.500000"])
    out = tmp_path / "gc_distro.csv"
    rscript("gc_distro.R", bed, out)
    got = pd.read_csv(out)
    assert list(got.columns) == ["library_id", "gc_strata", "fract_frags"]
    assert got["library_id"].tolist() == ["kh_01.rep2"] * 3
    assert got["gc_strata"].tolist() == pytest.approx([0.40, 0.41, 0.50])
    assert got["fract_frags"].tolist() == pytest.approx([0.5, 0.25, 0.25])


def test_healthy_summary_is_the_median_fraction_per_stratum(tmp_path):
    # The folder name holds a space: each input is its own argument.
    (tmp_path / "gc distros").mkdir()
    a, b = tmp_path / "gc distros" / "libA.csv", tmp_path / "gc distros" / "libB.csv"
    a.write_text(
        "library_id,gc_strata,fract_frags\nlibA,0.4,0.5\nlibA,0.41,0.25\nlibA,0.5,0.25\n"
    )
    b.write_text(
        "library_id,gc_strata,fract_frags\nlibB,0.4,0.3\nlibB,0.41,0.6\nlibB,0.5,0.1\n"
    )
    rds, csv = tmp_path / "healthy_med.rds", tmp_path / "healthy_med.csv"
    rscript("make_healthy_gc_summary.R", rds, a, b)
    subprocess.run(
        ["Rscript", "-e", f'write.csv(readRDS("{rds}"), "{csv}", row.names = FALSE)'],
        check=True,
    )
    got = pd.read_csv(csv)
    assert list(got.columns) == ["gc_strata", "med_frag_fract"]
    assert got["gc_strata"].tolist() == pytest.approx([0.40, 0.41, 0.50])
    assert got["med_frag_fract"].tolist() == pytest.approx([0.4, 0.425, 0.175])


def test_resample_keeps_the_row_count_drops_unknown_strata_and_is_seeded(tmp_path):
    rds = tmp_path / "healthy_med.rds"
    subprocess.run(
        [
            "Rscript",
            "-e",
            "saveRDS(data.frame(gc_strata = c(0.4, 0.5), "
            f'med_frag_fract = c(0.75, 0.25)), "{rds}")',
        ],
        check=True,
    )
    bed = tmp_path / "libA.chrT.frag.bed"
    # 20 fragments at GC 0.40, 10 at 0.50, and 10 at 0.60, a stratum the
    # healthy table does not hold.
    write_frag_bed(bed, ["0.400000"] * 20 + ["0.500000"] * 10 + ["0.600000"] * 10)
    out1, out2 = tmp_path / "sampled1.bed", tmp_path / "sampled2.bed"
    rscript("sample_frags_by_gc.R", rds, bed, out1)
    rscript("sample_frags_by_gc.R", rds, bed, out2)
    assert out1.read_text() == out2.read_text()
    got = pd.read_csv(out1, sep="\t", header=None)
    got.columns = ["chr", "start", "end", "len", "gc_strata"]
    assert len(got) == 30
    assert set(got["gc_strata"].round(2)) <= {0.4, 0.5}
    # Each sampled row is one of the 30 input fragments of a known stratum.
    assert set(got["start"]) <= set(range(0, 300, 10))
    assert (got["end"] - got["start"]).eq(150).all() and got["len"].eq(150).all()
