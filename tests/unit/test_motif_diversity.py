"""Known-answer test for scripts/frag_motif_diversity.R: the motif diversity
score is the Shannon entropy of the 256 motif fractions divided by log(256)."""

import shutil
import subprocess
from itertools import product
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "frag_motif_diversity.R"
MOTIFS = ["".join(p) for p in product("ACGT", repeat=4)]

pytestmark = pytest.mark.skipif(
    not shutil.which("Rscript"), reason="Rscript must be on PATH"
)


def test_uniform_is_one_single_motif_is_zero_two_equal_motifs_is_one_eighth(tmp_path):
    fractions = pd.DataFrame(
        {
            "motif": MOTIFS,
            "uniform": [1 / 256] * 256,
            "single": [1.0 if m == "CCCA" else 0.0 for m in MOTIFS],
            # Two motifs at 0.5 each: entropy log(2), and log(2) / log(256) = 1/8.
            "two": [0.5 if m in ("CCCA", "AAAA") else 0.0 for m in MOTIFS],
        }
    )
    tsv = tmp_path / "chrT.all_motifs.tsv"
    fractions.to_csv(tsv, sep="\t", index=False)
    out = tmp_path / "chrT.motif_diversity.csv"
    subprocess.run(["Rscript", str(SCRIPT), str(tsv), str(out)], check=True)
    got = pd.read_csv(out).set_index("library")["mds"]
    assert list(got.index) == ["uniform", "single", "two"]
    assert got["uniform"] == pytest.approx(1.0, abs=1e-9)
    # The script replaces a zero fraction with 1e-10, which adds about 1e-7.
    assert got["single"] == pytest.approx(0.0, abs=1e-6)
    assert got["two"] == pytest.approx(0.125, abs=1e-6)
