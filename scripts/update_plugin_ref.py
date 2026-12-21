#!/usr/bin/env python
"""Pin the plugin entry of .claude-plugin/marketplace.json to a release tag.

The marketplace entry of the MONSDA skill points to a git tag of this
repository, so users get the skill of a release and not of an arbitrary commit,
like the container images. Run after a release was tagged (the release workflow
does), or with --check to verify that the entry names the latest tag.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MARKETPLACE = ROOT / ".claude-plugin" / "marketplace.json"


def latest_tag():
    out = subprocess.check_output(["git", "describe", "--tags", "--abbrev=0"], cwd=ROOT)
    return out.decode().strip()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ref", default=None, help="Tag to pin (default: latest tag reachable from HEAD)")
    parser.add_argument("--plugin", default="monsda", help="Name of the plugin entry")
    parser.add_argument("--file", default=str(MARKETPLACE), help="marketplace.json to update")
    parser.add_argument("--check", action="store_true", help="Do not modify; exit non-zero if out of sync")
    args = parser.parse_args(argv)

    ref = args.ref or latest_tag()
    path = Path(args.file)
    data = json.loads(path.read_text())
    entries = [p for p in data.get("plugins", []) if p.get("name") == args.plugin]
    if len(entries) != 1:
        print(f"expected one plugin entry named {args.plugin} in {path}", file=sys.stderr)
        return 2
    source = entries[0].get("source")
    if not isinstance(source, dict) or "ref" not in source:
        print(f"plugin entry {args.plugin} has no source with a ref in {path}", file=sys.stderr)
        return 2
    if source["ref"] == ref:
        return 0
    if args.check:
        print(f"out of sync: {path} pins {source['ref']}, expected {ref}", file=sys.stderr)
        return 1
    old = source["ref"]
    source["ref"] = ref
    # a sha of the old tag would win over the new ref
    source.pop("sha", None)
    path.write_text(json.dumps(data, indent=2) + "\n")
    print(f"updated {path}: {old} -> {ref}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
