import functools
import re

from MONSDA import _version


@functools.lru_cache(maxsize=1)
def _own_version():
    """The version of this MONSDA, looked up once per run.

    In a git checkout versioneer starts git for every call of ``get_versions()``, and the
    generators ask for the tag of the containers once per template line.
    """
    return _version.get_versions()["version"]


def normalize_container_version(version=None):
    version = version or _own_version()
    version = re.sub(r"^v(?=\d)", "", version)
    version = re.sub(r"(?:[.+-]dirty)$", "", version)
    version = re.sub(r"[^A-Za-z0-9_.-]+", "-", version).strip(".-")
    if not version:
        raise ValueError("MONSDA version cannot be converted to an OCI tag")
    return version
