"""Tests for the fragment GC steps: scripts/gc_distro.R,
scripts/make_healthy_gc_summary.R and scripts/weight_frags_by_gc.R."""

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


def write_frag_bed(path, frags):
    """One row per (chr, GC fraction, length): chr, start, end, GC fraction, length."""
    path.write_text(
        "".join(
            f"{chrom}\t{i * 10}\t{i * 10 + length}\t{gc:.6f}\t{length}\n"
            for i, (chrom, gc, length) in enumerate(frags)
        )
    )


def test_gc_distribution_is_the_fraction_per_chromosome_and_stratum(tmp_path):
    # The library id is the file name without .{ref_name}.frag.bed; it may hold a dot.
    bed = tmp_path / "kh_01.rep2.chrT.frag.bed"
    write_frag_bed(
        bed,
        [
            ("chrT", 0.40, 100),
            ("chrT", 0.404, 220),
            ("chrT", 0.41, 150),
            ("chrU", 0.40, 150),
        ]
        # Not counted: too short, too long, and GC strata below 0.20 and above 0.80.
        + [
            ("chrT", 0.40, 99),
            ("chrT", 0.40, 221),
            ("chrT", 0.194, 150),
            ("chrT", 0.806, 150),
        ],
    )
    out = tmp_path / "gc_distro.csv"
    rscript("gc_distro.R", bed, out)
    got = pd.read_csv(out)
    assert list(got.columns) == ["library_id", "chr", "gc_strata", "fract_frags"]
    assert got["library_id"].tolist() == ["kh_01.rep2"] * 3
    assert got["chr"].tolist() == ["chrT", "chrT", "chrU"]
    assert got["gc_strata"].tolist() == pytest.approx([0.40, 0.41, 0.40])
    assert got["fract_frags"].tolist() == pytest.approx([0.5, 0.25, 0.25])


def write_distro(path, rows):
    pd.DataFrame(
        rows, columns=["library_id", "chr", "gc_strata", "fract_frags"]
    ).to_csv(path, index=False)


def test_healthy_summary_is_the_median_fraction_per_chromosome_and_stratum(tmp_path):
    # The folder name holds a space: each input is its own argument.
    (tmp_path / "gc distros").mkdir()
    a, b = tmp_path / "gc distros" / "libA.csv", tmp_path / "gc distros" / "libB.csv"
    write_distro(
        a,
        [
            ("libA", "chrT", 0.4, 0.5),
            ("libA", "chrT", 0.5, 0.25),
            ("libA", "chrU", 0.4, 0.25),
        ],
    )
    write_distro(
        b,
        [
            ("libB", "chrT", 0.4, 0.3),
            ("libB", "chrT", 0.5, 0.6),
            ("libB", "chrU", 0.4, 0.1),
        ],
    )
    rds, csv = tmp_path / "healthy_med.rds", tmp_path / "healthy_med.csv"
    rscript("make_healthy_gc_summary.R", rds, a, b)
    subprocess.run(
        ["Rscript", "-e", f'write.csv(readRDS("{rds}"), "{csv}", row.names = FALSE)'],
        check=True,
    )
    got = pd.read_csv(csv)
    assert list(got.columns) == ["chr", "gc_strata", "med_frag_fract"]
    assert got["chr"].tolist() == ["chrT", "chrT", "chrU"]
    assert got["gc_strata"].tolist() == pytest.approx([0.4, 0.5, 0.4])
    assert got["med_frag_fract"].tolist() == pytest.approx([0.4, 0.425, 0.175])


def weight(tmp_path, frags, healthy_frags):
    """Weighted fragments of libA against one healthy library, by the three GC scripts."""
    distros = {}
    for lib, rows in (("libA", frags), ("healthy", healthy_frags)):
        bed = tmp_path / f"{lib}.chrT.frag.bed"
        write_frag_bed(bed, rows)
        distros[lib] = tmp_path / f"{lib}.csv"
        rscript("gc_distro.R", bed, distros[lib])
    rds = tmp_path / "healthy_med.rds"
    rscript("make_healthy_gc_summary.R", rds, distros["healthy"])
    out = tmp_path / "weighted.bed"
    rscript(
        "weight_frags_by_gc.R",
        rds,
        distros["libA"],
        tmp_path / "libA.chrT.frag.bed",
        out,
    )
    got = pd.read_csv(out, sep="\t", header=None)
    got.columns = ["chr", "start", "end", "len", "gc_strata", "weight"]
    return got


# 20, 10, and 10 fragments at GC 0.40, 0.50, and 0.60.
LIB_A = [
    ("chrT", gc, 150)
    for gc, n in ((0.40, 20), (0.50, 10), (0.60, 10))
    for _ in range(n)
]


def test_weight_is_the_healthy_fraction_over_the_library_fraction(tmp_path):
    # The healthy library has fractions 0.3 and 0.7 at GC 0.40 and 0.50, and no
    # fragment at 0.60, so those 10 fragments of libA have no target.
    healthy = [("chrT", 0.40, 150)] * 3 + [("chrT", 0.50, 150)] * 7
    too_long = [("chrT", 0.40, 221)]
    got = weight(tmp_path, LIB_A + too_long, healthy)
    # In the order of the fragment BED, each fragment once.
    assert got["start"].tolist() == [i * 10 for i in range(30)]
    assert (got["end"] - got["start"]).eq(got["len"]).all()
    assert got["weight"].tolist() == pytest.approx([0.3 / 0.5] * 20 + [0.7 / 0.25] * 10)
    # The weighted GC distribution is the healthy one.
    share = got.groupby(got["gc_strata"].round(2))["weight"].sum() / got["weight"].sum()
    assert share.to_dict() == pytest.approx({0.4: 0.3, 0.5: 0.7})


def test_weights_are_set_within_each_chromosome(tmp_path):
    # Same GC in both chromosomes, but the healthy library has 3 of 4 fragments
    # on chrT and libA has 1 of 2.
    healthy = [("chrT", 0.40, 150)] * 3 + [("chrU", 0.40, 150)]
    got = weight(tmp_path, [("chrT", 0.40, 150), ("chrU", 0.40, 150)], healthy)
    assert got["weight"].tolist() == pytest.approx([1.5, 0.5])


def test_a_library_that_is_its_own_healthy_reference_is_unchanged(tmp_path):
    got = weight(tmp_path, LIB_A, LIB_A)
    assert len(got) == len(LIB_A)
    assert got["weight"].tolist() == pytest.approx([1.0] * len(LIB_A))
