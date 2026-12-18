"""
Print the lowest versions of Swiftest's dependencies as pip constraints, for testing that those versions still work.

Each dependency in pyproject.toml must give a lower bound (``name>=X``); this prints ``name==X`` for each, for the core
dependencies and the extras named. A dependency without a lower bound is an error, so the bounds stay tested.

Usage::

    python tools/min_versions.py horizons plot legacy > min-constraints.txt
    uv pip install --constraint min-constraints.txt "swiftest[horizons,plot,legacy] @ file://..."
"""

from __future__ import annotations

import re
import sys
import tomllib
from pathlib import Path

PYPROJECT = Path(__file__).resolve().parent.parent / "pyproject.toml"
_REQUIREMENT = re.compile(r"^\s*([A-Za-z0-9][A-Za-z0-9._-]*)\s*(\[[^\]]*\])?\s*([^;]*?)\s*(;.*)?$")
_LOWER = re.compile(r">=\s*([0-9][^,\s]*)")


def requirements(extras: list[str], pyproject: Path = PYPROJECT) -> list[str]:
    """The core requirements and those of the extras named, without the extras that only name other extras."""
    project = tomllib.loads(pyproject.read_text())["project"]
    optional = project.get("optional-dependencies", {})
    unknown = [e for e in extras if e not in optional]
    if unknown:
        raise ValueError(f"Unknown extras: {', '.join(unknown)}")
    reqs = list(project["dependencies"])
    for extra in extras:
        reqs += [r for r in optional[extra] if not r.startswith(project["name"])]
    return reqs


def lowest_versions(reqs: list[str]) -> dict[str, str]:
    """Map each requirement's name to its lower bound. Raises ValueError for a requirement without one."""
    pins: dict[str, str] = {}
    missing = []
    for req in reqs:
        match = _REQUIREMENT.match(req)
        if match is None:
            raise ValueError(f"Cannot read the requirement {req!r}")
        name, _, spec, marker = match.groups()
        lower = _LOWER.search(spec)
        if lower is None:
            missing.append(req)
            continue
        pins[name.lower()] = lower.group(1) + (f" {marker}" if marker else "")
    if missing:
        raise ValueError(f"These dependencies have no lower bound (name>=X): {', '.join(missing)}")
    return pins


def main(argv: list[str]) -> int:
    for name, version in sorted(lowest_versions(requirements(argv)).items()):
        print(f"{name}=={version}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
