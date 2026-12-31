#!/usr/bin/env python3
"""get_founder_fprofiles.py: the six F-profiles of Zhou et al. 2023 as a table.

Downloads the supplement of "Fragmentation landscape of cell-free DNA revealed
by deconvolutional analysis of end motifs" (PNAS 120:e2220982120, doi
10.1073/pnas.2220982120) from the PubMed Central open-access archive, reads
Table S1, and writes motif and one column per profile (I to VI). The article is
CC BY-NC-ND, so the repository holds this script and not the table. Needs
pdftotext (poppler-utils) on PATH.

The script stops unless the PDF has the expected md5, the table has all 256
motifs, and the profiles sum to 1 within the rounding of the printed values.

Usage:
    get_founder_fprofiles.py <out.tsv> [--pdf <supplement.pdf>]
"""

import argparse
import hashlib
import re
import subprocess
import sys
import urllib.request
from itertools import product
from pathlib import Path

import pandas as pd

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10151549.1/pnas.2220982120.sapp.pdf"
MD5 = "7c57352b4e1bd04288d5a87bb719d515"
PROFILES = ["I", "II", "III", "IV", "V", "VI"]
MOTIFS = ["".join(p) for p in product("ACGT", repeat=4)]
ROW = re.compile(r"^\s*([ACGT]{4})((?:\s+\d\.\d+){6})\s*$")


def read_pdf(path):
    """The supplement as bytes, from a local file or from the archive."""
    if path:
        data = Path(path).read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=120) as response:
            data = response.read()
    if hashlib.md5(data).hexdigest() != MD5:
        raise ValueError(
            "[check] the PDF is not the supplement this script was written for"
        )
    return data


def pdf_text(data):
    """Text of a PDF with its column layout kept."""
    run = subprocess.run(
        ["pdftotext", "-layout", "-", "-"],
        input=data,
        stdout=subprocess.PIPE,
        check=True,
    )
    return run.stdout.decode()


def parse_table(text):
    """Table S1 as a motif x profile data frame, checked for completeness."""
    rows = [m.groups() for m in map(ROW.match, text.splitlines()) if m]
    table = pd.DataFrame(
        [[float(v) for v in values.split()] for _, values in rows],
        index=pd.Index([motif for motif, _ in rows], name="motif"),
        columns=PROFILES,
    )
    if sorted(table.index) != MOTIFS:
        raise ValueError(
            f"[check] Table S1: expected the 256 motifs once each, got {len(table)} rows"
        )
    # 256 values printed to 4 decimals.
    if ((table.sum() - 1).abs() > 0.002).any():
        raise ValueError(
            f"[check] Table S1: profile sums are {table.sum().round(4).tolist()}"
        )
    return table.loc[MOTIFS]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("out", help="motif x profile table (TSV)")
    p.add_argument("--pdf", help="read this copy of the supplement and do not download")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    table = parse_table(pdf_text(read_pdf(args.pdf)))
    table.to_csv(args.out, sep="\t")
    print(
        f"[get_founder_fprofiles] {len(table)} motifs, {len(PROFILES)} profiles",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
