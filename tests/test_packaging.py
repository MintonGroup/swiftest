"""
Tests for what ``import swiftest`` loads, and for the messages when an optional dependency or the compiled core is
missing.
"""

from __future__ import annotations

import subprocess
import sys

import pytest

import swiftest
from swiftest import init_cond, visualize


def test_import_loads_no_optional_or_compiled_modules() -> None:
    code = (
        "import sys, swiftest; "
        "print(sorted(m for m in ('swiftest.core', 'matplotlib', 'astroquery', 'requests', 'astropy') if m in sys.modules))"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.strip()
    assert out == "[]"


def test_core_is_available_on_demand() -> None:
    assert swiftest.core.__name__ == "swiftest.core"


def test_constants_do_not_leak_modules() -> None:
    for name in ("datetime", "typing", "np"):
        assert not hasattr(swiftest, name)
    assert swiftest.MINTON_BCL == swiftest.constants.MINTON_BCL


def test_missing_astroquery_message(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "astroquery.jplhorizons", None)
    with pytest.raises(ImportError, match=r"swiftest\[horizons\]"):
        init_cond._horizons_class()


def test_missing_matplotlib_message(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "matplotlib.pyplot", None)
    with pytest.raises(ImportError, match=r"swiftest\[plot\]"):
        visualize._pyplot()


def test_missing_pyvista_message(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "pyvista", None)
    with pytest.raises(ImportError, match=r"swiftest\[plot\]"):
        visualize._pyvista()


def test_missing_core_message(monkeypatch: pytest.MonkeyPatch) -> None:
    from swiftest import _compiled

    monkeypatch.setitem(sys.modules, "swiftest.core", None)
    with pytest.raises(ImportError, match="compiled core"):
        _compiled.load()


def test_every_dependency_has_a_tested_lower_bound() -> None:
    """The minimum-versions CI job installs each dependency's lower bound, so every dependency needs one."""
    from pathlib import Path

    tool = Path(__file__).resolve().parent.parent / "tools" / "min_versions.py"
    if not tool.exists():
        pytest.skip("needs the source tree's tools/min_versions.py")
    out = subprocess.run(
        [sys.executable, str(tool), "horizons", "plot", "legacy", "pyshtools", "hep", "analytics"],
        capture_output=True,
        text=True,
    )
    assert out.returncode == 0, out.stderr
    assert "numpy==" in out.stdout
