"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Choice of the solver executable that matches the CPU.

The x86-64 Linux and Windows wheels carry two builds of the ``swiftest`` executable and its library: one for any x86-64
CPU and one for the x86-64-v3 level (AVX2, FMA, BMI1/2 and the like; Intel Haswell from 2013 and AMD Zen and newer).
The x86-64-v3 copy is installed as ``swiftest_x86_64_v3`` beside ``swiftest``, and is run when this CPU supports it.
Set the environment variable ``SWIFTEST_CPU_TARGET`` to ``generic`` to always run the generic copy, to ``x86-64-v3`` to
always run the x86-64-v3 copy (if it was built), or to ``auto`` (the default) to choose by the CPU.
"""

from __future__ import annotations

import functools
import os
import platform
import sys
import warnings
from pathlib import Path

CPU_TARGET_ENV = "SWIFTEST_CPU_TARGET"
V3_SUFFIX = "_x86_64_v3"

# The CPU features the x86-64-v3 level adds to x86-64, as /proc/cpuinfo names them. "abm" is how Linux reports LZCNT.
_V3_CPUINFO_FLAGS = frozenset(
    {
        "cx16",
        "lahf_lm",
        "popcnt",
        "sse4_1",
        "sse4_2",
        "ssse3",
        "avx",
        "avx2",
        "bmi1",
        "bmi2",
        "f16c",
        "fma",
        "abm",
        "movbe",
        "xsave",
    }
)

# IsProcessorFeaturePresent feature codes (winnt.h)
_PF_SSSE3_INSTRUCTIONS_AVAILABLE = 36
_PF_SSE4_1_INSTRUCTIONS_AVAILABLE = 37
_PF_SSE4_2_INSTRUCTIONS_AVAILABLE = 38
_PF_AVX_INSTRUCTIONS_AVAILABLE = 39
_PF_AVX2_INSTRUCTIONS_AVAILABLE = 40


def _is_x86_64() -> bool:
    return platform.machine().lower() in ("x86_64", "amd64")


def _cpuinfo_flags(path: str = "/proc/cpuinfo") -> set[str]:
    """The feature flags of the first processor listed in /proc/cpuinfo (empty if it cannot be read)."""
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as f:
            for line in f:
                key, sep, value = line.partition(":")
                if sep and key.strip() == "flags":
                    return set(value.split())
    except OSError:
        pass
    return set()


def _windows_has_v3() -> bool:
    """
    Whether Windows reports the x86-64-v3 vector extensions.

    Windows reports AVX2 but none of FMA, BMI1/2, F16C, LZCNT or MOVBE. Every x86-64 CPU that has AVX2 has those too
    (Intel since Haswell, AMD since Excavator), so AVX2 stands for the whole level.
    """
    try:
        import ctypes

        present = ctypes.windll.kernel32.IsProcessorFeaturePresent  # type: ignore[attr-defined]
        return all(
            present(code)
            for code in (
                _PF_SSSE3_INSTRUCTIONS_AVAILABLE,
                _PF_SSE4_1_INSTRUCTIONS_AVAILABLE,
                _PF_SSE4_2_INSTRUCTIONS_AVAILABLE,
                _PF_AVX_INSTRUCTIONS_AVAILABLE,
                _PF_AVX2_INSTRUCTIONS_AVAILABLE,
            )
        )
    except Exception:
        return False


@functools.lru_cache(maxsize=1)
def supports_x86_64_v3() -> bool:
    """
    Whether this computer can run code built for the x86-64-v3 level.

    Only x86-64 Linux and Windows are checked; anything else (macOS, ARM) answers False, as no x86-64-v3 copy is built
    for it.
    """
    if not _is_x86_64():
        return False
    if sys.platform.startswith("linux"):
        return _cpuinfo_flags() >= _V3_CPUINFO_FLAGS
    if os.name == "nt":
        return _windows_has_v3()
    return False


def cpu_target() -> str:
    """
    The CPU target to run: ``"x86-64-v3"`` or ``"generic"``, from ``SWIFTEST_CPU_TARGET`` and the CPU.
    """
    choice = os.environ.get(CPU_TARGET_ENV, "auto").strip().lower().replace("_", "-")
    if choice in ("", "auto"):
        return "x86-64-v3" if supports_x86_64_v3() else "generic"
    if choice in ("generic", "x86-64"):
        return "generic"
    if choice == "x86-64-v3":
        return "x86-64-v3"
    warnings.warn(
        f"{CPU_TARGET_ENV}={os.environ[CPU_TARGET_ENV]!r} is not one of auto, generic or x86-64-v3; choosing by the CPU",
        stacklevel=2,
    )
    return "x86-64-v3" if supports_x86_64_v3() else "generic"
