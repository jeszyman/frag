"""workflows/frag.smk: the preamble lists exactly the wrapper variables the
module uses, and every script runs through the repository root R_FRAG, so the
module works when included from another directory."""

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SMK = REPO / "workflows" / "frag.smk"
NAME = re.compile(
    r"\b(R_[A-Z_]+|D_[A-Z_]+|FRAG_[A-Z_]+|CONDA_[A-Z_]+|NMF_[A-Z_]+|frag_ref_names)\b"
)
LINES = SMK.read_text().splitlines()
HEADER = "\n".join(line for line in LINES if line.startswith("#"))
BODY = "\n".join(line for line in LINES if not line.lstrip().startswith("#"))
LISTED = set(re.findall(r"^#\s+([A-Za-z_]+)\s{2,}", HEADER, flags=re.M))


def test_preamble_lists_every_wrapper_variable():
    used = set(NAME.findall(BODY))
    assert used, "no wrapper variables found"
    assert sorted(used - LISTED) == []


def test_preamble_lists_no_unused_variable():
    used = set(NAME.findall(BODY))
    assert sorted(LISTED - used) == []


RULES = re.split(r"(?m)^(?=rule )", BODY)[1:]
CALL = re.compile(r"\b(?:bash|Rscript|python3?)\s+(\S+)")
SCRIPT_INPUT = re.compile(
    r'^        script = f"\{R_FRAG\}/scripts/(\S+)",$', flags=re.M
)


def rule_name(rule):
    return rule.split(":", 1)[0].removeprefix("rule ").strip()


def input_block(rule):
    found = re.search(r"(?ms)^    input:\n(.*?)^    [a-z_]+:\n", rule)
    return found.group(1) if found else ""


def test_each_script_is_an_input_of_the_rule_that_runs_it():
    # Snakemake does not see a script that is named only in shell:, so a
    # changed script would leave the rule's outputs in place. The input is a
    # path under the repository root R_FRAG, so the module also works when it
    # is included from another directory.
    n_calls = 0
    bad = []
    for rule in RULES:
        calls = CALL.findall(rule)
        if not calls:
            continue
        n_calls += len(calls)
        declared = SCRIPT_INPUT.findall(input_block(rule))
        if (
            set(calls) != {"{input.script}"}
            or len(declared) != 1
            or not (REPO / "scripts" / declared[0]).is_file()
        ):
            bad.append(rule_name(rule))
    assert n_calls >= 25, "script calls not found"
    assert bad == []


def test_a_shared_helper_is_an_input_beside_the_script_that_loads_it():
    bad = []
    for rule in RULES:
        for script in SCRIPT_INPUT.findall(input_block(rule)):
            if "frag_checks" not in (REPO / "scripts" / script).read_text():
                continue
            helper = "frag_checks.R" if script.endswith(".R") else "frag_checks.py"
            if f'        checks = f"{{R_FRAG}}/scripts/{helper}",' not in input_block(
                rule
            ):
                bad.append(rule_name(rule))
    assert bad == []


def test_r_scripts_source_helpers_from_their_own_directory():
    bad = [
        p.name
        for p in (REPO / "scripts").glob("*.R")
        if 'source("scripts/' in p.read_text()
    ]
    assert bad == []


def test_log_and_benchmark_files_are_named_for_their_rule():
    bad = []
    for rule in RULES:
        name = rule_name(rule)
        log = re.search(r'(?m)^    log:\n\s+(?:cmd = )?f?"([^"]+)"', rule)
        benchmark = re.search(r'(?m)^    benchmark:\n\s+f?"([^"]+)"', rule)
        if not (
            log
            and log.group(1).endswith(f"_{name}.log")
            and benchmark
            and benchmark.group(1).endswith(f"_{name}.tsv")
        ):
            bad.append(name)
    assert bad == []


def test_the_index_rule_reserves_one_thread():
    # bwa index and samtools faidx each run on one thread. A larger number
    # keeps the other jobs of a run waiting until the index is built.
    (index,) = [r for r in RULES if rule_name(r) == "frag_bwa_index"]
    assert re.search(r"(?m)^    threads:\n        1$", index)


def test_a_rule_that_makes_a_temp_file_removes_it_on_exit():
    bad = [
        rule_name(rule)
        for rule in RULES
        if "$(mktemp" in rule and not re.search(r"trap 'rm -r?f [^']+' EXIT", rule)
    ]
    assert bad == []


def test_a_list_of_inputs_is_passed_one_argument_per_file():
    # "{input.x}" in quotes joins the files of a list with spaces into one
    # argument, which breaks on a path with a space.
    bad = []
    for rule in RULES:
        listed = re.findall(
            r"(?m)^        (\w+) = (?:lambda wc: )?expand\(", input_block(rule)
        )
        for name in listed:
            if re.search(r'"\{input\.%s\}"' % name, rule):
                bad.append(f"{rule_name(rule)}:{name}")
    assert bad == []


def test_wrappers_read_a_required_config_key_without_a_default():
    schema = (REPO / "config" / "config.schema.yaml").read_text()
    required = re.search(r"(?m)^required: \[([^\]]+)\]$", schema).group(1).split(", ")
    assert "healthy_libraries" in required
    bad = []
    for wrapper in ("test.smk", "cfdna-test.smk"):
        text = (REPO / "workflows" / wrapper).read_text()
        bad += [f"{wrapper}:{key}" for key in required if f'config.get("{key}"' in text]
    assert bad == []


def test_scripts_read_no_file_under_the_home_directory():
    # A script that loads a file from the home directory gives different
    # output on a machine that has the file and on one that does not.
    home = re.compile(r'path\.expand\(|"~/|\$HOME|Sys\.getenv\("HOME"\)|expanduser')
    bad = [
        p.name
        for p in sorted((REPO / "scripts").iterdir())
        if p.is_file() and home.search(p.read_text())
    ]
    assert bad == []
