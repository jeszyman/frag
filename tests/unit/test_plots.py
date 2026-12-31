"""Tests for scripts/plot_arm_zscore_heatmap.R."""

import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"

pytestmark = pytest.mark.skipif(
    not shutil.which("Rscript"), reason="Rscript must be on PATH"
)


def heatmap(tmp_path, table):
    csv, pdf = tmp_path / "arm_zscores.csv", tmp_path / "heatmap.pdf"
    csv.write_text(table)
    res = subprocess.run(
        ["Rscript", str(SCRIPTS / "plot_arm_zscore_heatmap.R"), str(csv), str(pdf)],
        capture_output=True,
        text=True,
    )
    return res, pdf


def test_heatmap_is_drawn_from_z_scores(tmp_path):
    res, pdf = heatmap(
        tmp_path,
        '"","chr1_p","chr1_q","chr2_p"\n"libA",0.5,-1.5,2\n"libB",-0.5,1.5,-2\n',
    )
    assert res.returncode == 0, res.stderr
    assert pdf.read_bytes().startswith(b"%PDF")
    assert "Warning" not in res.stderr


def test_heatmap_is_drawn_when_every_z_score_is_missing(tmp_path):
    res, pdf = heatmap(tmp_path, '"","chr1_p","chr1_q","chr2_p"\n"kh_01",NA,NA,NA\n')
    assert res.returncode == 0, res.stderr
    assert pdf.read_bytes().startswith(b"%PDF")
    assert "Warning" not in res.stderr
