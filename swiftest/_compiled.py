"""
Lazy access to the compiled extension ``swiftest.core``, so that ``import swiftest`` works where the extension is
missing (a documentation build, a browser build without the Fortran core) and fails with a clear message only when a
run or an element conversion needs it.
"""

from __future__ import annotations

import importlib
from types import ModuleType
from typing import Any


def load() -> ModuleType:
    """
    Import and return ``swiftest.core``.

    Raises
    ------
    ImportError
        If the compiled extension is not installed, with a message saying what needs it and how to get it.
    """
    try:
        # importlib, not "from . import core", which would consult swiftest.__getattr__ and recurse
        core = importlib.import_module("swiftest.core")
    except ImportError as exc:
        raise ImportError(
            "Swiftest's compiled core (swiftest.core) is not available, so this operation (a run, or a conversion "
            "between orbital elements and state vectors) cannot be done. Install a Swiftest wheel for your platform, "
            "or build Swiftest from source."
        ) from exc
    return core


class _LazyCore:
    """Forwards attribute access to ``swiftest.core``, importing it on first use."""

    def __getattr__(self, name: str) -> Any:
        return getattr(load(), name)


core = _LazyCore()
