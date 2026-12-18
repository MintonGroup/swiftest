"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Runs the compiled solver as a separate process.

A solver that stops on an error ends its own process, not the Python session that started it; it runs in the simulation
directory without changing the working directory of that session; its progress reaches the notebook or terminal that
started it; and several simulations can run at once.
"""

from __future__ import annotations

import codecs
import collections
import contextlib
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

from ._warn import warn
from .cli import _resolve_binary_path

LOG_FILE = "swiftest.log"
_TAIL_LINES = 15
_BACKTRACE = re.compile(r"^(#\d+\s+0x[0-9a-fA-F]+|Error termination\. Backtrace:)")  # gfortran's, no use to readers
_WARNING = re.compile(r"^\s?(SWIFTEST )?Warning:")
_INTERRUPT_GRACE = 10.0  # seconds the solver has to stop after an interrupt before it is killed


class SolverWarning(UserWarning):
    """A warning the solver wrote to its output or to ``swiftest.log``, raised again in Python when the run ends."""


class _WarningCollector:
    """
    Picks the solver's warnings out of its output, line by line: a line that starts with "Warning:" (after the leading
    space of Fortran's list-directed output), with the lines indented under it.
    """

    def __init__(self) -> None:
        self.blocks: list[list[str]] = []
        self._open = False

    def feed(self, line: str) -> None:
        text = line.rstrip()
        if _WARNING.match(text):
            self.blocks.append([text.strip()])
            self._open = True
        elif self._open and text.startswith("  ") and text.strip():
            self.blocks[-1].append(text.strip())
        else:
            self._open = False

    def messages(self) -> list[str]:
        return [" ".join(block) for block in self.blocks]


class SolverError(RuntimeError):
    """
    The solver stopped with an error.

    Attributes
    ----------
    returncode : int
        The solver's exit code: negative for the signal that ended it, as in :mod:`subprocess`.
    log_tail : str
        The last lines the solver wrote to the simulation's ``swiftest.log`` and to its own output.
    log_file : Path or None
        The simulation's ``swiftest.log``, when the solver wrote one.
    """

    def __init__(self, returncode: int, log_tail: str, log_file: Path | None = None):
        self.returncode = returncode
        self.log_tail = log_tail
        self.log_file = log_file
        if returncode < 0:
            try:
                how = f"was ended by signal {signal.Signals(-returncode).name}"
            except ValueError:
                how = f"was ended by signal {-returncode}"
        else:
            how = f"stopped with exit code {returncode}"
        message = f"The Swiftest solver {how}."
        if log_file is not None:
            message += f" Its log is {log_file}."
        if log_tail:
            message += f" Its last output:\n{log_tail}"
        super().__init__(message)


def executable(binary_name: str = "swiftest") -> Path:
    """The solver executable installed with the package; ``FileNotFoundError`` when it is missing."""
    path = _resolve_binary_path(binary_name)
    if not path.is_file():
        raise FileNotFoundError(
            f"The Swiftest solver executable was not found at {path}. Reinstall swiftest, or run in-process with "
            "Simulation.run(in_process=True)."
        )
    return path


def environment(binary_path: Path) -> dict[str, str]:
    """The environment to start the solver in."""
    env = os.environ.copy()
    # gfortran buffers standard output that is not a terminal: the progress bar would arrive only at the end
    env.setdefault("GFORTRAN_UNBUFFERED_PRECONNECTED", "y")
    if os.name == "nt":
        # Windows' CreateProcess loader must find the DLLs vendored by delvewheel into swiftest.libs/, as well as
        # swiftest.dll next to swiftest.exe
        dll_dirs = [str(binary_path.parent)]
        libs_dir = binary_path.parent.parent / "swiftest.libs"
        if libs_dir.is_dir():
            dll_dirs.insert(0, str(libs_dir))
        env["PATH"] = os.pathsep.join([*dll_dirs, env.get("PATH", "")])
    return env


def run(integrator: str, param_file: Path, simdir: Path, display_style: str) -> None:
    """
    Run the solver on ``param_file`` in ``simdir`` and wait for it.

    The solver's output is copied to ``sys.stdout`` as it arrives, unless ``display_style`` is "quiet"; its last
    lines go into the :class:`SolverError` if it fails. The warnings it wrote, to its output or to ``swiftest.log``, are
    raised again as :class:`SolverWarning` when it ends, since a quiet or progress-bar run shows them nowhere else. An interrupt (Ctrl-C, or a notebook's stop button)
    is passed on to the solver, which is killed if it has not stopped within a few seconds; the interrupt is then
    raised again.

    Raises
    ------
    FileNotFoundError
        The solver executable is missing.
    SolverError
        The solver stopped with an error.
    """
    simdir = Path(simdir).resolve()
    param_file = Path(param_file).resolve()  # relative to the caller's directory, not the solver's
    # The solver runs in simdir, so a parameter file there is passed by its relative path. That keeps the path on the
    # command line short and free of the directory's name, which on Windows may not survive the conversion to the
    # solver's code page if it is not ASCII.
    with contextlib.suppress(ValueError):
        param_file = param_file.relative_to(simdir)
    binary = executable()
    args = [str(binary), integrator, str(param_file), display_style]
    # On Windows the solver gets its own process group, so that an interrupt can be passed on to it alone
    creationflags = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
    proc = subprocess.Popen(
        args,
        cwd=simdir,
        env=environment(binary),
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        bufsize=0,
        creationflags=creationflags,
    )
    started = time.time()
    log_path = simdir / LOG_FILE
    log_offset = log_path.stat().st_size if log_path.is_file() else 0
    tail: collections.deque[str] = collections.deque(maxlen=_TAIL_LINES)
    collector = _WarningCollector()
    try:
        _stream(proc, tail, echo=display_style.lower() != "quiet", collector=collector)
        returncode = proc.wait()
    except KeyboardInterrupt:
        _interrupt(proc)
        raise
    except BaseException:
        proc.kill()
        proc.wait()
        raise

    if returncode != 0:
        output = "".join(tail).strip()
        log = _log_tail(simdir / LOG_FILE, since=started)
        lines = "\n".join(part for part in (log, output) if part).splitlines()[-_TAIL_LINES:]
        raise SolverError(returncode, "\n".join(lines), simdir / LOG_FILE if log else None)
    _raise_warnings(collector, log_path, log_offset)


def _raise_warnings(collector: _WarningCollector, log_path: Path, log_offset: int) -> None:
    """Raise again, as :class:`SolverWarning`, each warning the solver wrote to its output or to the log after ``log_offset``."""
    try:
        with log_path.open("rb") as f:
            if log_path.stat().st_size >= log_offset:
                f.seek(log_offset)
            text = f.read().decode("utf-8", errors="replace")
    except OSError:
        text = ""
    for line in text.splitlines():
        collector.feed(_last_redraw(line))
    for message in dict.fromkeys(collector.messages()):  # once each, in order
        warn(f"Swiftest solver: {message}", SolverWarning)


def _stream(
    proc: subprocess.Popen, tail: collections.deque[str], echo: bool = True, collector: _WarningCollector | None = None
) -> None:
    """
    Read the solver's output until it closes, keeping its last lines in ``tail`` and its warnings in ``collector``; copy
    it to ``sys.stdout`` if ``echo``.
    """
    if proc.stdout is None:
        return
    decoder = codecs.getincrementaldecoder("utf-8")(errors="replace")
    line = ""
    fd = proc.stdout.fileno()
    while True:
        chunk = os.read(fd, 4096)
        text = decoder.decode(chunk, final=not chunk)
        if text:
            if echo:
                sys.stdout.write(text)
                sys.stdout.flush()
            *done, line = (line + text).split("\n")
            if collector is not None:
                for d in done:
                    collector.feed(_last_redraw(d))
            tail.extend(_last_redraw(d) + "\n" for d in done if not _BACKTRACE.match(_last_redraw(d)))
        if not chunk:
            break
    if line and not _BACKTRACE.match(_last_redraw(line)):
        tail.append(_last_redraw(line))
        if collector is not None:
            collector.feed(_last_redraw(line))
    proc.stdout.close()


def _last_redraw(line: str) -> str:
    """
    What a terminal shows of an output line: a progress bar redraws its line after a carriage return. A carriage return
    that ends the line is part of the Windows line ending (Intel Fortran writes one), not a redraw.
    """
    return line.rstrip("\r").rsplit("\r", 1)[-1]


def _interrupt(proc: subprocess.Popen) -> None:
    """Pass an interrupt on to the solver; kill it if it has not stopped within the grace period."""
    if proc.poll() is None:
        try:
            proc.send_signal(getattr(signal, "CTRL_BREAK_EVENT", signal.SIGINT))
            proc.wait(timeout=_INTERRUPT_GRACE)
        except (OSError, subprocess.TimeoutExpired):
            proc.kill()
            proc.wait()
    if proc.stdout is not None:
        proc.stdout.close()


def _log_tail(path: Path, since: float, lines: int = _TAIL_LINES) -> str:
    """The last ``lines`` lines of a log file written to at ``since`` or later, or "" when there is none."""
    try:
        if path.stat().st_mtime < since - 1.0:  # left by an earlier run
            return ""
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""
    return "\n".join(text.rstrip().splitlines()[-lines:])
