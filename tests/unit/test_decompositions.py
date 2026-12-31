"""Known-answer tests for scripts/frag_nmf_length_features.py.

Four libraries are mixtures of two profiles that share no length:
libA is profile 1, libB is profile 2, libC is half of each, and libD is a
quarter of profile 1 and three quarters of profile 2. A two-component
decomposition of such data has one solution up to the order and the scale of
the components.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
MIX = {"libA": (1, 0), "libB": (0, 1), "libC": (0.5, 0.5), "libD": (0.25, 0.75)}
LENGTHS = [str(n) for n in (100, 101, 102, 103, 104, 160, 161, 162, 163, 164)]
LENGTH_1 = np.array([0.1, 0.2, 0.4, 0.2, 0.1, 0, 0, 0, 0, 0])
LENGTH_2 = np.array([0, 0, 0, 0, 0, 0.3, 0.3, 0.2, 0.1, 0.1])


def nmf(tmp_path):
    freq = pd.DataFrame(
        {lib: a * LENGTH_1 + b * LENGTH_2 for lib, (a, b) in MIX.items()}
    ).T
    freq.columns = LENGTHS
    freq_csv = tmp_path / "freq.csv"
    freq.to_csv(freq_csv)
    w_csv, h_csv = tmp_path / "W.csv", tmp_path / "H.csv"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "frag_nmf_length_features.py"),
            str(freq_csv),
            "2",
            str(w_csv),
            str(h_csv),
        ],
        check=True,
    )
    return freq, pd.read_csv(w_csv, index_col=0), pd.read_csv(h_csv, index_col=0)


def test_nmf_components_are_the_two_length_profiles(tmp_path):
    freq, w, h = nmf(tmp_path)
    assert list(w.index) == list(MIX) and list(w.columns) == ["nmf_1", "nmf_2"]
    assert list(h.index) == ["nmf_1", "nmf_2"] and list(h.columns) == LENGTHS
    assert np.abs(w.values @ h.values - freq.values).max() < 1e-6
    shapes = h.div(h.sum(axis=1), axis=0).values
    first = 0 if shapes[0, :5].sum() > 0.5 else 1
    assert shapes[first] == pytest.approx(LENGTH_1, abs=1e-6)
    assert shapes[1 - first] == pytest.approx(LENGTH_2, abs=1e-6)


def test_nmf_loads_a_one_profile_library_on_one_component(tmp_path):
    _, w, _ = nmf(tmp_path)
    for lib in ("libA", "libB"):
        assert w.loc[lib].min() == pytest.approx(0, abs=1e-6)
        assert w.loc[lib].max() > 0.1
