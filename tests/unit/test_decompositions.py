"""Known-answer tests for scripts/frag_nmf_length_features.py and
scripts/frag_fprofiles.py.

Four libraries are mixtures of two profiles that share no length (or motif):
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
MOTIFS = ["AAAA", "AAAC", "AAAG", "CCCA", "CCCC", "CCCG"]
MOTIF_1 = np.array([50, 30, 20, 0, 0, 0.0])
MOTIF_2 = np.array([0, 0, 0, 10, 30, 60.0])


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


def fprofiles(tmp_path, n_components=2):
    table = pd.DataFrame({"motif": MOTIFS})
    for lib, (a, b) in MIX.items():
        table[lib] = a * MOTIF_1 + b * MOTIF_2
    motif_tsv = tmp_path / "motifs.tsv"
    table.to_csv(motif_tsv, sep="\t", index=False)
    fprof_tsv, per_tsv = tmp_path / "fprofiles.tsv", tmp_path / "motif_per_fprofile.tsv"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "frag_fprofiles.py"),
            str(motif_tsv),
            str(n_components),
            str(fprof_tsv),
            str(per_tsv),
        ],
        check=True,
    )
    return (
        pd.read_csv(fprof_tsv, sep="\t", index_col=0),
        pd.read_csv(per_tsv, sep="\t", index_col=0),
    )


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


def test_fprofiles_are_the_two_motif_profiles(tmp_path):
    fprof, per = fprofiles(tmp_path)
    assert list(fprof.index) == ["fprof1", "fprof2"] and list(fprof.columns) == list(
        MIX
    )
    assert list(per.columns) == MOTIFS
    assert per.sum(axis=1).tolist() == pytest.approx([1, 1])
    first = 0 if per.iloc[0, :3].sum() > 0.5 else 1
    assert per.iloc[first].values == pytest.approx(MOTIF_1 / 100, abs=1e-4)
    assert per.iloc[1 - first].values == pytest.approx(MOTIF_2 / 100, abs=1e-4)


def test_fprofile_percentages_sum_to_100_and_a_one_profile_library_is_100(tmp_path):
    fprof, _ = fprofiles(tmp_path)
    assert fprof.sum(axis=0).tolist() == pytest.approx([100] * 4)
    assert sorted(fprof["libA"].round(3)) == [0, 100]
    assert sorted(fprof["libB"].round(3)) == [0, 100]


def test_more_components_than_libraries_are_reduced_to_the_library_count(tmp_path):
    fprof, per = fprofiles(tmp_path, n_components=6)
    assert len(fprof) == len(per) == 4


@pytest.mark.xfail(
    strict=True,
    reason="The percentages follow the scale of the NMF components. The half-and-half "
    "library reports about 32% and 68%. Whether each profile is scaled to sum to 1 "
    "before the per-library fit is an open method decision.",
)
def test_a_half_and_half_library_reports_half_for_each_profile(tmp_path):
    fprof, _ = fprofiles(tmp_path)
    assert fprof["libC"].tolist() == pytest.approx([50, 50], abs=0.5)
