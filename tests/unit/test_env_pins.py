"""Checks on envs/frag-conda-env.yaml and its lock file.

USES maps each package of the environment to a pattern that one of the
repository's workflows, scripts, tools or tests matches when it uses the
package. A package added to the environment needs a line here, and a package
nothing uses fails the test.
"""

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ENV = REPO / "envs" / "frag-conda-env.yaml"
LOCK = REPO / "envs" / "frag-conda-env.linux-64.lock"
USES = {
    "bedtools": r"\bbedtools \w",
    "bwa": r"\bbwa (mem|index)\b",
    "fastp": r"\bfastp ",
    "file": r"\bfile -b ",
    "jsonschema": r"\bjsonschema\b",
    "numpy": r"import numpy",
    "pandas": r"import pandas",
    "pybigwig": r"import pyBigWig",
    "pytest": r"import pytest",
    "python": r"\bpython3? ",
    "r-base": r"\bRscript ",
    "r-data.table": r"data\.table",
    "r-dplyr": r"tidyverse|dplyr",
    "r-tidyverse": r"tidyverse",
    "samtools": r"\bsamtools \w",
    "scikit-learn": r"from sklearn",
    "scipy": r"from scipy",
    "snakemake": r"\bsnakemake\b",
    "sra-tools": r"\bfastq-dump ",
    "wget": r"\bwget ",
}


def dependencies():
    """The environment's dependency lines as written, e.g. 'samtools=1.24'."""
    return re.findall(r"(?m)^  - (\S+)$", ENV.read_text().split("dependencies:")[1])


def sources():
    files = [REPO / "Snakefile"]
    for folder in ("workflows", "scripts", "tools", "tests/unit"):
        files += [
            p for p in (REPO / folder).rglob("*") if p.is_file() and p.suffix != ".pyc"
        ]
    return "\n".join(p.read_text() for p in files if p.name != "test_env_pins.py")


def test_every_package_is_pinned_to_a_version():
    assert [
        d for d in dependencies() if not re.fullmatch(r"[a-z0-9.\-]+=[0-9][\w.]*", d)
    ] == []


def test_every_package_is_used():
    names = [d.split("=")[0] for d in dependencies()]
    assert sorted(names) == sorted(USES)
    text = sources()
    assert [name for name in names if not re.search(USES[name], text)] == []


def test_lock_file_holds_each_pinned_package_at_its_version():
    urls = [
        line for line in LOCK.read_text().splitlines() if line.startswith("https://")
    ]
    locked = {}
    for url in urls:
        name, version, _build = url.rsplit("/", 1)[1].rsplit("-", 2)
        locked.setdefault(name, set()).add(version)
    pinned = dict(d.split("=") for d in dependencies())
    assert {name: locked.get(name) for name in pinned} == {
        name: {version} for name, version in pinned.items()
    }
