"""Known-answer tests for scripts/frag_expected_motifs.py,
scripts/frag_fprofiles.py, and tools/get_founder_fprofiles.py.

The genome is made so that no 4-mer has the same expected fraction as another,
and the libraries are mixtures of two profiles that share no motif. The profile
script therefore gives the right shares only when it divides by the expected
fractions and scales the profiles.
"""

import subprocess
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "scripts"
sys.path.insert(0, str(REPO / "tools"))
from get_founder_fprofiles import parse_table  # noqa: E402

MOTIFS = ["".join(p) for p in product("ACGT", repeat=4)]
MIX = {"libA": (1, 0), "libB": (0, 1), "libC": (0.5, 0.5), "libD": (0.25, 0.75)}


def script(name, *args):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / name), *map(str, args)],
        capture_output=True,
        text=True,
    )


def scaled(values):
    return np.array(values, dtype=float) / np.sum(values)


# Profile 1 has A and C ends, profile 2 has G and T ends. Within a profile the
# motifs differ, so the two are not flat.
PROFILE_1 = scaled([1 + i % 5 if m[0] in "AC" else 0 for i, m in enumerate(MOTIFS)])
PROFILE_2 = scaled([1 + i % 3 if m[0] in "GT" else 0 for i, m in enumerate(MOTIFS)])
EXPECTED = scaled([10 + i for i in range(256)])


def expected_motifs(tmp_path, fasta, bed):
    (tmp_path / "ref.fa").write_text(fasta)
    (tmp_path / "regions.bed").write_text(bed)
    out = tmp_path / "expected.tsv"
    res = script(
        "frag_expected_motifs.py", tmp_path / "ref.fa", tmp_path / "regions.bed", out
    )
    return res, out


def fprofiles(tmp_path, k=2, founder=None, libraries=MIX):
    # What a sequencer sees: the profile times how often the genome offers the motif.
    observed = pd.DataFrame(
        {
            lib: scaled((a * PROFILE_1 + b * PROFILE_2) * EXPECTED)
            for lib, (a, b) in libraries.items()
        },
        index=pd.Index(MOTIFS, name="motif"),
    )
    if founder is None:
        # Sums of 1 and 3: the shares must not follow the scale of the table.
        founder = pd.DataFrame(
            {"one": PROFILE_1, "two": 3 * PROFILE_2}, index=observed.index
        )
    expected = pd.DataFrame({"count": 1, "fraction": EXPECTED}, index=observed.index)
    paths = [
        tmp_path / f"{n}.tsv"
        for n in ("observed", "expected", "founder", "f", "l", "p")
    ]
    for table, path in zip((observed, expected, founder), paths):
        table.sample(frac=1, random_state=1).to_csv(path, sep="\t")
    res = script("frag_fprofiles.py", *paths[:3], k, *paths[3:])
    if res.returncode:
        return res
    return [pd.read_csv(p, sep="\t", index_col=0) for p in paths[3:]] + [res.stderr]


# ---- expected 4-mer fractions --------------------------------------------------


def all_kmers():
    """A 259-base sequence that holds each 4-mer once."""
    seq, seen = "AAAA", {"AAAA"}
    while len(seen) < 256:
        # Prefer-largest rule: append the last base that makes a new 4-mer.
        seq += next(b for b in "TGCA" if seq[-3:] + b not in seen)
        seen.add(seq[-4:])
    return seq


def test_both_strands_of_each_4mer_in_the_regions_are_counted(tmp_path):
    # Each 4-mer once, plus AAAC twice inside the regions of a second contig.
    # AAAC outside the regions, on chrX, or with an N is not counted, nor is a
    # 4-mer that crosses the end of a region.
    fasta = f">chr1 x\n{all_kmers()}\n>chr2\nAAACNaaac\nAAACC\n>chrX\nAAAC\n"
    res, out = expected_motifs(
        tmp_path, fasta, "chr1\t0\t259\nchr2\t0\t9\nchr2\t9\t12\n"
    )
    assert res.returncode == 0, res.stderr
    table = pd.read_csv(out, sep="\t", index_col=0)
    assert list(table.index) == MOTIFS
    assert table.loc[["AAAC", "GTTT"], "count"].tolist() == [4, 4]
    assert (table["count"].drop(["AAAC", "GTTT"]) == 2).all()
    assert table["fraction"].tolist() == pytest.approx((table["count"] / 516).tolist())


def test_a_region_on_a_contig_the_reference_lacks_stops_the_script(tmp_path):
    res, _ = expected_motifs(
        tmp_path, f">chr1\n{all_kmers()}\n", "chr1\t0\t259\nchr2\t0\t9\n"
    )
    assert res.returncode != 0 and "['chr2']" in res.stderr


def test_a_4mer_that_never_occurs_stops_the_script(tmp_path):
    res, _ = expected_motifs(tmp_path, ">chr1\nAAAAAAAA\n", "chr1\t0\t8\n")
    assert res.returncode != 0 and "never occurs" in res.stderr


# ---- profile shares ------------------------------------------------------------


def test_published_profile_shares_are_the_mixing_fractions(tmp_path):
    founder, _, _, _ = fprofiles(tmp_path)
    assert list(founder.index) == ["one", "two"] and list(founder.columns) == list(MIX)
    for lib, (a, b) in MIX.items():
        assert founder[lib].tolist() == pytest.approx([100 * a, 100 * b], abs=1e-6)


def test_published_profile_shares_of_a_library_do_not_depend_on_the_others(tmp_path):
    together, *_ = fprofiles(tmp_path)
    alone, *_ = fprofiles(tmp_path, libraries={"libD": MIX["libD"]})
    assert alone["libD"].tolist() == pytest.approx(together["libD"].tolist(), abs=1e-9)


def test_learned_profiles_and_shares_are_the_mixture(tmp_path):
    _, learned, profiles, _ = fprofiles(tmp_path)
    assert list(learned.index) == list(profiles.index) == ["fprof1", "fprof2"]
    assert profiles.sum(axis=1).tolist() == pytest.approx([1, 1])
    profiles = profiles[MOTIFS]
    first = "fprof1" if profiles.loc["fprof1", MOTIFS[:128]].sum() > 0.5 else "fprof2"
    second = "fprof2" if first == "fprof1" else "fprof1"
    assert profiles.loc[first].values == pytest.approx(PROFILE_1, abs=1e-4)
    assert profiles.loc[second].values == pytest.approx(PROFILE_2, abs=1e-4)
    for lib, (a, b) in MIX.items():
        assert learned.loc[[first, second], lib].tolist() == pytest.approx(
            [100 * a, 100 * b], abs=0.5
        )


def test_more_learned_profiles_than_libraries_are_reduced_with_a_message(tmp_path):
    _, learned, profiles, log = fprofiles(tmp_path, k=6)
    assert len(learned) == len(profiles) <= 4
    assert "learned profiles: 4, not 6, from 4 libraries" in log


def test_a_profile_table_that_lacks_a_motif_stops_the_script(tmp_path):
    founder = pd.DataFrame(
        {"one": PROFILE_1}, index=pd.Index(MOTIFS, name="motif")
    ).iloc[1:]
    res = fprofiles(tmp_path, founder=founder)
    assert res.returncode != 0 and "founder: motifs differ" in res.stderr


# ---- published table -----------------------------------------------------------


def table_text(value="0.0039", skip=None):
    rows = [f"  {m}   " + "  ".join([value] * 6) for m in MOTIFS if m != skip]
    return (
        "Table S1. 256 4-mer end motif frequencies\n F-profile\n I II\n"
        + "\n".join(rows)
        + "\n12\n"
    )


def test_table_s1_is_read_from_the_text_of_the_supplement():
    table = parse_table(table_text())
    assert list(table.index) == MOTIFS
    assert list(table.columns) == ["I", "II", "III", "IV", "V", "VI"]
    assert (table == 0.0039).all(axis=None)


def test_table_s1_with_a_missing_row_or_a_wrong_sum_is_refused():
    with pytest.raises(ValueError, match="got 255 rows"):
        parse_table(table_text(skip="ACGT"))
    with pytest.raises(ValueError, match="profile sums"):
        parse_table(table_text(value="0.0050"))
