# CONTEXT.md lists, under each term, the words to avoid for it (_Avoid_:).
# These tests keep a curated set of them out of the code and the user-facing
# text. The set is the unambiguous jargon only: many avoided words ("depth",
# "site", "threshold") are ordinary English the code may use in other senses.

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]

# Avoided terms enforced here; each must appear in an _Avoid_ line of CONTEXT.md
ENFORCED = [
    "CPU",
    "worst-case contamination",
    "conservative c_s",
    "strict null",
    "calibrated null",
    "ambient rate",
    "silenced target",
    "dead target",
    "caller version",
    "per-target mode",
    "sensitive mode",
    "lenient mode",
    "guaranteed mode",
    "conservative mode",
    "calibrated mode",
    "unvalidated default",
    "temporary setting",
]

# Code, parameter help and docs a pipeline user reads
SCANNED = ["bin", "subworkflows", "main.nf", "nextflow.config", "nextflow_schema.json", "README.md"]


def _avoid_lines():
    return [
        line for line in (REPO / "CONTEXT.md").read_text().splitlines()
        if line.startswith("_Avoid_:")
    ]


def _files():
    for path in SCANNED:
        root = REPO / path
        if root.is_file():
            yield root
        elif root.is_dir():
            yield from (
                f for f in sorted(root.rglob("*"))
                if f.is_file() and "__pycache__" not in f.parts
            )


def _pattern(term):
    return re.compile(rf"(?<![\w-]){re.escape(term)}(?![\w-])", re.IGNORECASE)


@pytest.mark.parametrize("term", ENFORCED)
def test_enforced_term_is_avoided_in_the_glossary(term):
    assert any(_pattern(term).search(line) for line in _avoid_lines()), \
        f"{term!r} is not in an _Avoid_ line of CONTEXT.md"


@pytest.mark.parametrize("term", ENFORCED)
def test_avoided_term_is_absent_from_code_and_docs(term):
    hits = [
        f"{f.relative_to(REPO)}:{n}"
        for f in _files()
        for n, line in enumerate(f.read_text(errors="ignore").splitlines(), 1)
        if _pattern(term).search(line)
    ]
    assert not hits, f"{term!r} is avoided in CONTEXT.md; use the glossary term. Found at: {hits}"
