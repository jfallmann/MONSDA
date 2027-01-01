import os
import sys
from pathlib import Path

import pytest

# Ensure repository root is importable during local pytest runs
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# A test that starts a workflow engine for a real run carries the marker "engine": today every
# test that calls "nextflow run". They take seconds each, most of the run time of the suite, and
# are left out unless --engine is given or -m names the marker. tests/run_installed_tests.sh,
# the release gate, passes --engine.
ENGINE = "engine"


def pytest_addoption(parser):
    parser.addoption(
        "--engine",
        action="store_true",
        default=False,
        help="also run the tests marked 'engine' (they start Nextflow for real)",
    )


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "engine: starts a workflow engine for a real run (every test that calls 'nextflow run'); "
        "left out unless --engine is given or -m names the marker",
    )


def pytest_collection_modifyitems(config, items):
    if config.getoption("--engine") or ENGINE in (config.getoption("markexpr") or ""):
        return
    left_out = [item for item in items if item.get_closest_marker(ENGINE)]
    if left_out:
        items[:] = [item for item in items if not item.get_closest_marker(ENGINE)]
        config.hook.pytest_deselected(items=left_out)
    config._monsda_engine_left_out = len(left_out)


def pytest_report_collectionfinish(config):
    left_out = getattr(config, "_monsda_engine_left_out", 0)
    if left_out:
        return f"{left_out} tests marked 'engine' are left out, --engine runs them"


@pytest.fixture(autouse=True, scope="session")
def _one_version_lookup():
    """The version of MONSDA is looked up once per test session.

    In a git checkout versioneer starts git for every call of ``get_versions()``, and the
    generators ask for the version once per template line (``normalize_container_version``):
    a generated workflow then costs seconds, most of the run time of the suite in a checkout.
    Against the installed wheel the version is a constant and nothing changes.
    """
    from MONSDA import _version

    lookup = _version.get_versions
    found = lookup()
    _version.get_versions = lambda: dict(found)
    yield
    _version.get_versions = lookup


@pytest.fixture
def tree_paths(monkeypatch):
    """Templates, envs and scripts next to ``tests/`` instead of those of an installed package.

    ``MONSDA.Workflows`` derives ``workflowpath``, ``envpath`` and ``binpath`` from the place of
    an installed package (``<prefix>/share/MONSDA/...``), which a checkout does not have. A test
    that generates a workflow or reads a file below one of the three asks for this fixture and
    then runs in a checkout as well as against the installed wheel.
    """
    import MONSDA.Workflows as mw

    monkeypatch.setattr(mw, "workflowpath", str(ROOT / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(ROOT / "envs") + os.sep)
    monkeypatch.setattr(mw, "binpath", str(ROOT / "scripts"))


# The fixtures the DEMUX test files (test_demux_*.py) share; their helpers are in demux_helpers.py.


@pytest.fixture
def raw(tmp_path, monkeypatch):
    d = tmp_path / "RAW"
    d.mkdir()
    for n in (
        "p_R1.fastq.gz",
        "p_R2.fastq.gz",
        "p_I1.fastq.gz",
        "q_R1.fastq.gz",
        "pool.bam",
        "single.fastq.gz",
        "single_I1.fastq.gz",
    ):
        (d / n).write_bytes(b"x")
    monkeypatch.chdir(tmp_path)
    yield tmp_path


@pytest.fixture
def mw(monkeypatch):
    """MONSDA.Workflows reading the templates and envs of this tree."""
    pytest.importorskip("snakemake")
    os.makedirs("LOGS", exist_ok=True)  # the import opens LOGS/MONSDA.log
    import MONSDA.Workflows as workflows

    monkeypatch.setattr(workflows, "workflowpath", str(ROOT / "workflows"))
    monkeypatch.setattr(workflows, "envpath", str(ROOT / "envs") + os.sep)
    return workflows
