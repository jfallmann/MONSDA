"""The option --part of conftest.py: the CI divides the engine tests over several jobs with it."""

import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
FILES = ["test_nf_sample_key.py", "test_nf_sort_memory.py"]


def _collected(*args):
    """the exit code, the selected tests and the output of pytest --collect-only"""
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider", *args, *FILES],
        cwd=HERE, capture_output=True, text=True,
    )
    out = result.stdout + result.stderr
    return result.returncode, [x for x in out.splitlines() if "::" in x], out


def test_the_parts_run_every_engine_test_once():
    code, every, out = _collected("-m", "engine")
    assert code == 0 and len(every) > 6, out
    parts = [_collected("-m", "engine", "--part", f"{k}/3")[1] for k in (1, 2, 3)]
    assert parts == [every[0::3], every[1::3], every[2::3]]


def test_a_part_leaves_the_engine_tests_out_without_the_marker():
    _, engine, _ = _collected("-m", "engine")
    code, part, out = _collected("--part", "1/1")
    assert code == 0 and part and not set(part) & set(engine), out


@pytest.mark.parametrize("part", ["0/3", "4/3", "1", "a/b", "1/0"])
def test_a_part_that_does_not_exist_is_an_error(part):
    code, tests, out = _collected("--part", part)
    assert code != 0 and not tests and "is not K/N" in out, out
