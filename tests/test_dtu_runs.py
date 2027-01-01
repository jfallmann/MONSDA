"""DTU, and DE, DEU and DAS without a mapping step: what a user's config runs, in both engines."""

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
ANALYSIS = REPO / "scripts" / "Analysis"


def _lib_paths():
    """(script, its library directory) of the scripts that look for one relative to themselves"""
    for script in sorted(ANALYSIS.rglob("*.py")):
        for lib in re.findall(r'"((?:\.\./)+lib)"', script.read_text()):
            yield pytest.param(script, lib, id=str(script.relative_to(ANALYSIS)))


@pytest.mark.parametrize("script,lib", _lib_paths())
def test_script_finds_its_library(script, lib):
    assert (script.parent / lib / "Logger.py").is_file()
