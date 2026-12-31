"""Known-answer tests for scripts/delfi_arm_zscores.R.

Each library has three bins on one chromosome: one on the p arm and two on the
q arm. With fewer than four bins the script skips its LOESS GC correction, so
the expected z-scores follow from the definition, computed here in Python:
a bin's value is log2(count + 1) minus the library's median, an arm's value is
the mean of its bins, and the z-score of an arm is its value minus the mean of
the healthy libraries, divided by their sample SD. The script also subtracts
one grand mean from all arm values, which cancels in the z-score.
"""

import math
import shutil
import statistics
import subprocess
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "delfi_arm_zscores.R"
# Total fragments per bin: (p arm, q arm, q arm).
COUNTS = {
    "H1": (40, 90, 150),
    "H2": (120, 100, 60),
    "H3": (75, 30, 200),
    "T1": (300, 80, 45),
}
BINS = [(0, 50, "p"), (100, 150, "q"), (150, 200, "q")]
HEALTHY = ["H1", "H2", "H3"]

pytestmark = pytest.mark.skipif(
    not shutil.which("Rscript"), reason="Rscript must be on PATH"
)


def expected_z():
    arm_value = {}
    for lib, counts in COUNTS.items():
        logs = [math.log2(c + 1) for c in counts]
        centered = [x - statistics.median(logs) for x in logs]
        arm_value[lib] = {"p": centered[0], "q": (centered[1] + centered[2]) / 2}
    z = {}
    for arm in ("p", "q"):
        healthy = [arm_value[lib][arm] for lib in HEALTHY]
        mean, sd = statistics.mean(healthy), statistics.stdev(healthy)
        for lib in COUNTS:
            z[(lib, arm)] = (arm_value[lib][arm] - mean) / sd
    return z


def run(tmp_path, healthy, chrom="chr1"):
    counts = tmp_path / "frag_counts.tsv"
    rows = ["library\tlen_class\tchr\tstart\tend\tgc\tcount\tcount_raw"]
    for lib, totals in COUNTS.items():
        for (start, end, _arm), total in zip(BINS, totals):
            # The script sums the short and long numbers of fragments of a bin
            # (count_raw). The GC-weighted counts (count) must not be read.
            rows.append(f"{lib}\tshort\t{chrom}\t{start}\t{end}\t0.4\t{start + 7}\t10")
            rows.append(
                f"{lib}\tlong\t{chrom}\t{start}\t{end}\t0.4\t{end + 3}\t{total - 10}"
            )
    counts.write_text("\n".join(rows) + "\n")
    cytoband = tmp_path / "cytoband.txt"
    cytoband.write_text(f"{chrom}\t0\t100\tp11\tgneg\n{chrom}\t100\t300\tq11\tgneg\n")
    healthy_list = tmp_path / "healthy.txt"
    healthy_list.write_text("".join(lib + "\n" for lib in healthy))
    out = tmp_path / "arm_zscores.csv"
    res = subprocess.run(
        [
            "Rscript",
            str(SCRIPT),
            str(counts),
            str(cytoband),
            str(healthy_list),
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr
    return pd.read_csv(out, index_col=0)


def test_z_scores_against_three_healthy_libraries(tmp_path):
    z = run(tmp_path, healthy=HEALTHY)
    assert sorted(z.columns) == ["chr1_p", "chr1_q"]
    assert sorted(z.index) == sorted(COUNTS)
    for (lib, arm), value in expected_z().items():
        assert z.loc[lib, f"chr1_{arm}"] == pytest.approx(value, abs=1e-9)


def test_one_healthy_library_gives_missing_z_scores(tmp_path):
    # The SD of one value is undefined, so no z-score can be computed.
    z = run(tmp_path, healthy=["H1"])
    assert z.isna().all().all()


def test_the_p_arm_of_an_acrocentric_chromosome_is_left_out(tmp_path):
    z = run(tmp_path, healthy=HEALTHY, chrom="chr13")
    assert list(z.columns) == ["chr13_q"]
