"""config/config.schema.yaml: the committed configs pass, wrong configs fail,
and the schema declares exactly the top-level keys workflows/test.smk reads."""

import copy
import re
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")
jsonschema = pytest.importorskip("jsonschema")

REPO = Path(__file__).resolve().parents[2]
SCHEMA = yaml.safe_load((REPO / "config" / "config.schema.yaml").read_text())
VALIDATOR = jsonschema.Draft202012Validator(SCHEMA)


def load(name):
    return yaml.safe_load((REPO / "config" / name).read_text())


def errors(cfg):
    return [e.message for e in VALIDATOR.iter_errors(cfg)]


def test_schema_is_a_valid_schema():
    jsonschema.Draft202012Validator.check_schema(SCHEMA)


@pytest.mark.parametrize("name", ["test.yaml", "common.yaml"])
def test_committed_config_passes(name):
    assert errors(load(name)) == []


def test_template_sets_every_declared_key():
    assert sorted(set(SCHEMA["properties"]) - set(load("common.yaml"))) == []


def drop(key):
    def change(cfg):
        del cfg[key]

    return change


def put(path, value):
    def change(cfg):
        node = cfg
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value

    return change


def two_references(cfg):
    cfg["frag_ref_assemblies"]["second"] = {"input": "second.fa.gz"}


def dotted_reference_name(cfg):
    cfg["frag_ref_assemblies"] = {"hg38.p14": {"input": "hg38.fa.gz"}}


WRONG = {
    "missing required key": drop("delfi_bins"),
    "no healthy library": put(["healthy_libraries"], []),
    "healthy library listed twice": put(["healthy_libraries"], ["lib001", "lib001"]),
    "zero concurrency": put(["available-concurrency"], 0),
    "two references": two_references,
    "reference name with a dot": dotted_reference_name,
    "max_ends of zero": put(["end_motif", "max_ends"], 0),
    "max_ends as text": put(["end_motif", "max_ends"], "1e7"),
    "unknown key under directories": put(["directories", "tmp"], "/tmp"),
    "unknown key under end_motif": put(["end_motif", "n_motif"], 4),
    "non-integer component count": put(["nmf", "n_components"], 2.5),
    "histogram beyond the longest fragment": put(["length_hist"], {"end": 1001}),
}


@pytest.mark.parametrize("case", sorted(WRONG))
def test_wrong_config_fails(case):
    cfg = copy.deepcopy(load("test.yaml"))
    WRONG[case](cfg)
    assert errors(cfg), case


def test_schema_declares_exactly_the_keys_the_wrapper_reads():
    wrapper = (REPO / "workflows" / "test.smk").read_text()
    read = set(re.findall(r'config(?:\.get\(|\[)"([^"]+)"', wrapper))
    assert read, "no config reads found"
    assert sorted(read ^ set(SCHEMA["properties"])) == []
