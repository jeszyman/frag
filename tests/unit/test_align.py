"""Known-answer tests for scripts/bwa_mem_markdup_stream.sh.

Read pairs are cut from a 3 kb synthetic contig at known positions, so each
pair aligns to one place. One pair is written twice under two names: the two
copies are duplicates of one molecule, and samtools markdup must flag exactly
one copy (both of its reads).
"""

import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "bwa_mem_markdup_stream.sh"
READ_LEN = 50
_RNG = random.Random(7)
REF = "".join(_RNG.choice("ACGT") for _ in range(3000))
COMPLEMENT = str.maketrans("ACGT", "TGCA")
# (name, 0-based fragment start, fragment length)
PAIRS = [(f"pair{i:02d}", 100 + 130 * i, 150 + i) for i in range(20)]
DUPLICATES = [("dup_a", 2750, 170), ("dup_b", 2750, 170)]

pytestmark = pytest.mark.skipif(
    not (shutil.which("samtools") and shutil.which("bwa")),
    reason="samtools and bwa must be on PATH",
)


def fastq(name, seq):
    return f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n"


def align(tmp_path, library_id="libA", threads=2):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chrT\n" + REF + "\n")
    subprocess.run(["bwa", "index", str(fa)], check=True, capture_output=True)
    r1, r2 = tmp_path / "r1.fastq", tmp_path / "r2.fastq"
    with open(r1, "w") as f1, open(r2, "w") as f2:
        for name, start, length in PAIRS + DUPLICATES:
            frag = REF[start : start + length]
            f1.write(fastq(name, frag[:READ_LEN]))
            f2.write(fastq(name, frag[-READ_LEN:].translate(COMPLEMENT)[::-1]))
    bam = tmp_path / "out.bam"
    res = subprocess.run(
        [
            "bash",
            str(SCRIPT),
            str(fa),
            str(r1),
            str(r2),
            str(bam),
            str(threads),
            library_id,
        ],
        capture_output=True,
        text=True,
    )
    return res, bam


def records(bam):
    out = subprocess.run(
        ["samtools", "view", str(bam)], check=True, capture_output=True, text=True
    ).stdout
    return [line.split("\t") for line in out.splitlines()]


def test_every_pair_aligns_where_it_was_cut(tmp_path):
    res, bam = align(tmp_path)
    assert res.returncode == 0, res.stderr
    assert Path(str(bam) + ".bai").is_file()
    starts = {}
    for rec in records(bam):
        starts.setdefault(rec[0], []).append(int(rec[3]) - 1)
    expected = {
        name: sorted([start, start + length - READ_LEN])
        for name, start, length in PAIRS + DUPLICATES
    }
    assert {name: sorted(pos) for name, pos in starts.items()} == expected


def test_one_copy_of_a_duplicated_pair_is_marked(tmp_path):
    res, bam = align(tmp_path)
    assert res.returncode == 0, res.stderr
    marked = [rec[0] for rec in records(bam) if int(rec[1]) & 1024]
    assert len(marked) == 2
    assert len(set(marked)) == 1
    assert marked[0] in ("dup_a", "dup_b")


def test_every_read_carries_the_read_group_of_its_library(tmp_path):
    res, bam = align(tmp_path, library_id="libA")
    assert res.returncode == 0, res.stderr
    header = subprocess.run(
        ["samtools", "view", "-H", str(bam)], check=True, capture_output=True, text=True
    ).stdout
    read_groups = [line for line in header.splitlines() if line.startswith("@RG")]
    assert read_groups == ["@RG\tID:libA\tSM:libA\tLB:libA"]
    recs = records(bam)
    assert len(recs) == 2 * (len(PAIRS) + len(DUPLICATES))
    assert all("RG:Z:libA" in rec[11:] for rec in recs)


def logged_calls(tmp_path, monkeypatch, threads):
    """Command lines of bwa and samtools in one alignment with a thread budget."""
    shims = tmp_path / "shims"
    shims.mkdir()
    log = tmp_path / "calls.log"
    for tool in ("bwa", "samtools"):
        shim = shims / tool
        shim.write_text(
            f'#!/usr/bin/env bash\necho "{tool} $*" >> "{log}"\n'
            f'exec "{shutil.which(tool)}" "$@"\n'
        )
        shim.chmod(0o755)
    monkeypatch.setenv("PATH", f"{shims}:{os.environ['PATH']}")
    res, _ = align(tmp_path, threads=threads)
    assert res.returncode == 0, res.stderr
    return [line.split() for line in log.read_text().splitlines()]


def option(call, flag):
    return int(call[call.index(flag) + 1])


@pytest.mark.parametrize("threads", [8, 25])
def test_batch_size_is_fixed_and_the_pipe_stays_within_its_threads(
    tmp_path, monkeypatch, threads
):
    calls = logged_calls(tmp_path, monkeypatch, threads)
    mem = next(c for c in calls if c[:2] == ["bwa", "mem"])
    # Without -K the batch grows with -t, and so can the insert size estimate.
    assert option(mem, "-K") == 100_000_000
    stages = [c for c in calls if c[1] in ("fixmate", "sort", "markdup")]
    assert len(stages) == 3
    # samtools -@ counts the threads beyond the main one.
    used = option(mem, "-t") + sum(1 + option(c, "-@") for c in stages)
    assert used == threads


def test_a_call_without_the_library_id_fails(tmp_path):
    res = subprocess.run(
        ["bash", str(SCRIPT), "ref.fa", "r1.fq", "r2.fq", str(tmp_path / "o.bam"), "2"],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 2
    assert "Usage" in res.stderr
