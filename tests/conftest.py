import os
import sys
from pathlib import Path

import pytest

# Ensure repository root is importable during local pytest runs
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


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
