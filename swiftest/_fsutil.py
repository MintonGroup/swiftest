"""
File-system helpers shared by the writers and cleaners: atomic writes, directory swaps, and the checks that keep
Swiftest from writing or deleting outside the files it owns.
"""

from __future__ import annotations

import contextlib
import os
import shutil
import tempfile
import uuid
from collections.abc import Iterator
from pathlib import Path, PurePath
from typing import IO

__all__ = [
    "atomic_open",
    "atomic_write_text",
    "check_removable_dir",
    "replace_dir",
    "staging_dir_for",
    "validate_relative_name",
]


@contextlib.contextmanager
def atomic_open(path: os.PathLike | str, encoding: str = "utf-8") -> Iterator[IO[str]]:
    """
    Open ``path`` for writing text so that it is replaced in one step.

    The text goes to a temporary file in the same directory, which is renamed over ``path`` only when the ``with`` block
    finishes without an error. An interruption or exception leaves the previous file untouched.

    Parameters
    ----------
    path : PathLike or str
        The file to write.
    encoding : str, default "utf-8"
        Text encoding.

    Yields
    ------
    file object
        A text file open for writing.
    """
    path = Path(path)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding=encoding) as f:
            yield f
            f.flush()
            os.fsync(f.fileno())
        if path.exists():
            shutil.copymode(path, tmp)
        else:
            tmp.chmod(0o666 & ~_umask())
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def atomic_write_text(path: os.PathLike | str, text: str, encoding: str = "utf-8") -> None:
    """
    Write ``text`` to ``path`` atomically (see :func:`atomic_open`).

    Parameters
    ----------
    path : PathLike or str
        The file to write.
    text : str
        The full contents of the file.
    encoding : str, default "utf-8"
        Text encoding.
    """
    with atomic_open(path, encoding=encoding) as f:
        f.write(text)


def _umask() -> int:
    mask = os.umask(0)
    os.umask(mask)
    return mask


def staging_dir_for(target: os.PathLike | str) -> Path:
    """
    Return a new, empty, hidden directory beside ``target`` in which to build its replacement.

    Parameters
    ----------
    target : PathLike or str
        The directory that will be replaced.

    Returns
    -------
    Path
        The staging directory. It is on the same file system as ``target``, so :func:`replace_dir` can rename it.
    """
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(dir=target.parent, prefix=f".{target.name}.", suffix=".staging"))


def replace_dir(staging: os.PathLike | str, target: os.PathLike | str) -> None:
    """
    Put the directory ``staging`` in place of ``target``, keeping ``target`` until the new one is in place.

    The old ``target`` is first renamed aside, then ``staging`` is renamed to ``target``, and only then is the old copy
    deleted. If the second rename fails, the old copy is renamed back. At no point is there neither copy on disk.

    Parameters
    ----------
    staging : PathLike or str
        The new directory, on the same file system as ``target`` (see :func:`staging_dir_for`).
    target : PathLike or str
        The directory to replace. It need not exist.
    """
    staging = Path(staging)
    target = Path(target)
    old = None
    if target.exists() or target.is_symlink():
        old = target.with_name(f".{target.name}.old-{uuid.uuid4().hex[:8]}")
        target.rename(old)
    try:
        staging.rename(target)
    except BaseException:
        if old is not None:
            old.rename(target)
        raise
    if old is not None:
        if old.is_dir() and not old.is_symlink():
            shutil.rmtree(old)
        else:
            old.unlink()


def validate_relative_name(name: os.PathLike | str, what: str) -> str:
    """
    Check that ``name`` is a relative path that stays inside the directory it is joined to.

    Parameters
    ----------
    name : PathLike or str
        The name to check, such as an initial-conditions or output file name relative to the simulation directory.
    what : str
        What the name is for, used in the error message.

    Returns
    -------
    str
        ``name`` as a string.

    Raises
    ------
    ValueError
        If ``name`` is empty, absolute, ``.``, or contains a ``..`` component.
    """
    s = os.fspath(name)
    p = PurePath(s)
    if not s.strip() or p.is_absolute() or p.drive or p.anchor or not p.parts or ".." in p.parts:
        raise ValueError(
            f"{what} must be a relative name inside the simulation directory (such as 'init_cond.swiftest'), not {s!r}"
        )
    return s


def check_removable_dir(path: os.PathLike | str) -> Path:
    """
    Refuse to delete a directory that is clearly not a simulation directory.

    A directory is refused if it is a file-system root, the home directory, the current working directory, or a
    directory that contains either of the last two.

    Parameters
    ----------
    path : PathLike or str
        The directory that is about to be deleted.

    Returns
    -------
    Path
        The resolved path.

    Raises
    ------
    ValueError
        If the directory must not be deleted.
    """
    p = Path(path).expanduser().resolve()
    protected = {"the current working directory": Path.cwd().resolve()}
    with contextlib.suppress(RuntimeError, KeyError):
        protected["the home directory"] = Path.home().resolve()
    if p == Path(p.anchor):
        raise ValueError(f"Refusing to delete {p}: it is the root of a file system")
    for label, q in protected.items():
        if p == q or p in q.parents:
            what = label if p == q else f"a directory containing {label} ({q})"
            raise ValueError(f"Refusing to delete {p}: it is {what}. Point simdir at a directory of its own.")
    return p
