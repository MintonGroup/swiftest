"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Choosing between the generic and x86-64-v3 solver executables.
"""

import importlib.machinery
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

from swiftest import _cpu, cli

EXT = ".exe" if os.name == "nt" else ""


@pytest.fixture
def fake_bin(tmp_path, monkeypatch):
    """A directory holding fake generic and x86-64-v3 executables, standing in for the installed package."""
    monkeypatch.setattr(cli, "_binary_dir", lambda: tmp_path)
    monkeypatch.delenv(_cpu.CPU_TARGET_ENV, raising=False)
    (tmp_path / f"swiftest{EXT}").write_text("generic")
    (tmp_path / f"swiftest_x86_64_v3{EXT}").write_text("v3")
    return tmp_path


def test_cpuinfo_flags(tmp_path):
    cpuinfo = tmp_path / "cpuinfo"
    cpuinfo.write_text("processor\t: 0\nflags\t\t: fpu sse2 avx2 fma\nbugs\t\t: none\n\nprocessor\t: 1\nflags\t: fpu\n")
    assert _cpu._cpuinfo_flags(str(cpuinfo)) == {"fpu", "sse2", "avx2", "fma"}
    assert _cpu._cpuinfo_flags(str(tmp_path / "missing")) == set()


@pytest.mark.parametrize(
    "env, supported, expected",
    [
        (None, True, "x86-64-v3"),
        (None, False, "generic"),
        ("auto", True, "x86-64-v3"),
        ("generic", True, "generic"),
        ("GENERIC", True, "generic"),
        ("x86-64-v3", False, "x86-64-v3"),
        ("x86_64_v3", False, "x86-64-v3"),
    ],
)
def test_cpu_target(monkeypatch, env, supported, expected):
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: supported)
    if env is None:
        monkeypatch.delenv(_cpu.CPU_TARGET_ENV, raising=False)
    else:
        monkeypatch.setenv(_cpu.CPU_TARGET_ENV, env)
    assert _cpu.cpu_target() == expected


def test_cpu_target_unknown_value_warns(monkeypatch):
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: False)
    monkeypatch.setenv(_cpu.CPU_TARGET_ENV, "avx512")
    with pytest.warns(UserWarning, match="SWIFTEST_CPU_TARGET"):
        assert _cpu.cpu_target() == "generic"


def test_v3_binary_chosen_when_supported(fake_bin, monkeypatch):
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: True)
    assert cli._resolve_binary_path("swiftest") == fake_bin / f"swiftest_x86_64_v3{EXT}"


def test_generic_binary_chosen_when_unsupported(fake_bin, monkeypatch):
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: False)
    assert cli._resolve_binary_path("swiftest") == fake_bin / f"swiftest{EXT}"


def test_generic_binary_chosen_when_forced(fake_bin, monkeypatch):
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: True)
    monkeypatch.setenv(_cpu.CPU_TARGET_ENV, "generic")
    assert cli._resolve_binary_path("swiftest") == fake_bin / f"swiftest{EXT}"


def test_generic_binary_when_no_v3_copy(fake_bin, monkeypatch):
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: True)
    (fake_bin / f"swiftest_x86_64_v3{EXT}").unlink()
    assert cli._resolve_binary_path("swiftest") == fake_bin / f"swiftest{EXT}"
    # A binary without an x86-64-v3 copy, such as the coarray one, is unaffected
    (fake_bin / f"swiftest_caf{EXT}").write_text("caf")
    assert cli._resolve_binary_path("swiftest_caf") == fake_bin / f"swiftest_caf{EXT}"


@pytest.mark.parametrize("target", ["generic", "x86-64-v3"])
def test_installed_binary_runs(monkeypatch, target):
    """The installed solver executable for each CPU target starts and reports its version."""
    from swiftest._solver import environment

    if target == "x86-64-v3" and not _cpu.supports_x86_64_v3():
        pytest.skip("this CPU does not support x86-64-v3")
    monkeypatch.setenv(_cpu.CPU_TARGET_ENV, target)
    path = cli._resolve_binary_path("swiftest")
    if not path.is_file():
        pytest.skip("no solver executable is installed")
    if target == "x86-64-v3" and not path.stem.endswith(_cpu.V3_SUFFIX):
        pytest.skip("no x86-64-v3 copy of the solver was built")
    res = subprocess.run([str(path), "--version"], env=environment(path), capture_output=True, text=True, timeout=60)
    assert res.returncode == 0 and "Swiftest: Version" in res.stdout, f"{path} did not run: {res.stdout}{res.stderr}"


class _FixedFinder:
    """Stands in for the import system's own finders: finds swiftest.core at a given file."""

    def __init__(self, origin):
        self.origin = origin

    def find_spec(self, fullname, path=None, target=None):
        if fullname != _cpu.CORE_MODULE:
            return None
        return importlib.util.spec_from_file_location(fullname, str(self.origin))


@pytest.fixture
def fake_core(tmp_path, monkeypatch):
    """A directory holding fake generic and x86-64-v3 copies of the extension, found by a stand-in finder."""
    suffix = importlib.machinery.EXTENSION_SUFFIXES[0]
    generic = tmp_path / f"core{suffix}"
    v3 = tmp_path / f"core_x86_64_v3{suffix}"
    generic.write_text("generic")
    v3.write_text("v3")
    finder = _cpu._CoreFinder()
    monkeypatch.setattr(sys, "meta_path", [finder, _FixedFinder(generic)])
    monkeypatch.delenv(_cpu.CPU_TARGET_ENV, raising=False)
    return finder, generic, v3


def test_core_finder_picks_v3_copy(fake_core, monkeypatch):
    finder, generic, v3 = fake_core
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: True)
    spec = finder.find_spec(_cpu.CORE_MODULE)
    assert spec.name == _cpu.CORE_MODULE
    assert spec.origin == str(v3)
    assert isinstance(spec.loader, importlib.machinery.ExtensionFileLoader)


def test_core_finder_generic(fake_core, monkeypatch):
    finder, generic, v3 = fake_core
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: True)
    monkeypatch.setenv(_cpu.CPU_TARGET_ENV, "generic")
    assert finder.find_spec(_cpu.CORE_MODULE) is None
    monkeypatch.delenv(_cpu.CPU_TARGET_ENV)
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: False)
    assert finder.find_spec(_cpu.CORE_MODULE) is None


def test_core_finder_without_v3_copy(fake_core, monkeypatch):
    finder, generic, v3 = fake_core
    v3.unlink()
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: True)
    assert finder.find_spec(_cpu.CORE_MODULE).origin == str(generic)


def test_core_finder_ignores_other_modules(fake_core, monkeypatch):
    finder, generic, v3 = fake_core
    monkeypatch.setattr(_cpu, "supports_x86_64_v3", lambda: True)
    assert finder.find_spec("swiftest.data") is None


def test_core_finder_installed_once():
    _cpu.install_core_finder()
    assert sum(isinstance(f, _cpu._CoreFinder) for f in sys.meta_path) == 1


def test_core_and_executable_agree():
    """The loaded extension is the copy that matches the executable Simulation.run starts."""
    import swiftest

    core_file = Path(swiftest.core.__file__).name
    exe = cli._resolve_binary_path("swiftest").name
    assert ("x86_64_v3" in core_file) == ("x86_64_v3" in exe)
