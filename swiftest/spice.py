"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

States and orientations of Solar System bodies from SPICE kernels, the source behind
``add_solar_system_body(..., source="spice")``.

A kernel is named by a local path, a URL, or the bare file name of one of NAIF's generic kernels (such as
``"de421.bsp"``, ``"moon_pa_de421_1900-2050.bpc"`` or ``"moon_080317.tf"``). Files that are not local are downloaded
once into astropy's download cache. Reading them needs spiceypy, installed with ``pip install swiftest[spice]``.

The kernels are loaded only while a state is read and are unloaded afterward, so the SPICE kernel pool of the session
is left as it was found. Positions and velocities are geometric (no aberration correction), in the J2000 ecliptic frame
of Swiftest and JPL Horizons (``ECLIPJ2000``).
"""

from __future__ import annotations

import contextlib
import os
import urllib.error
from collections.abc import Iterator, Sequence
from pathlib import Path
from types import ModuleType

import numpy as np

__all__ = ["INERTIAL_FRAME", "NAIF_GENERIC_KERNELS", "body_orientation", "body_state", "kernel_path", "loaded"]

NAIF_GENERIC_KERNELS = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/"
"""The root of NAIF's generic kernels, where a kernel given by its bare file name is looked for."""

# The folders of the generic kernels where each kind of file is kept, in the order they are searched.
_NAIF_FOLDERS = {
    ".bsp": (
        "spk/planets",
        "spk/planets/a_old_versions",
        "spk/satellites",
        "spk/satellites/a_old_versions",
        "spk/asteroids",
        "spk/comets",
        "spk/lagrange_point",
    ),
    ".bpc": ("pck", "pck/a_old_versions"),
    ".tpc": ("pck", "pck/a_old_versions"),
    ".tf": ("fk/satellites", "fk/satellites/a_old_versions", "fk/planets", "fk/stations"),
    ".tls": ("lsk",),
}

INERTIAL_FRAME = "ECLIPJ2000"
"""The SPICE frame of Swiftest's coordinates: the ecliptic and equinox of J2000, as JPL Horizons gives them."""


def _spiceypy() -> ModuleType:
    """Return spiceypy, or raise ``ImportError`` saying how to install it."""
    try:
        import spiceypy
    except ImportError:
        raise ImportError(
            "Reading SPICE kernels needs spiceypy, which is not installed. Install it with "
            "`pip install swiftest[spice]` (or `pip install spiceypy`)."
        ) from None
    return spiceypy


def kernel_path(kernel: str | os.PathLike) -> Path:
    """
    The local path of a SPICE kernel, downloading it into astropy's cache first if it is not local.

    Parameters
    ----------
    kernel : str or path-like
        A path to an existing file, a URL (``http://``, ``https://`` or ``ftp://``), or the bare file name of a NAIF
        generic kernel, which is looked for in the folders of :data:`NAIF_GENERIC_KERNELS` that keep its kind of file.

    Returns
    -------
    pathlib.Path
        The file to load.

    Raises
    ------
    FileNotFoundError
        If ``kernel`` is neither a file, a URL nor a NAIF generic kernel.
    """
    from astropy.utils.data import download_file

    text = os.fspath(kernel)
    if Path(text).expanduser().is_file():
        return Path(text).expanduser()
    if text.startswith(("http://", "https://", "ftp://")):
        return Path(download_file(text, cache=True, show_progress=False))
    if os.sep in text or "/" in text:
        raise FileNotFoundError(f"The SPICE kernel {text} does not exist")
    folders = _NAIF_FOLDERS.get(Path(text).suffix.lower(), ())
    for folder in folders:
        try:
            return Path(download_file(f"{NAIF_GENERIC_KERNELS}{folder}/{text}", cache=True, show_progress=False))
        except urllib.error.HTTPError as err:
            if err.code != 404:
                raise
    searched = ", ".join(f"{NAIF_GENERIC_KERNELS}{folder}/" for folder in folders) or "nowhere (unknown kind of kernel)"
    raise FileNotFoundError(
        f"The SPICE kernel {text} is not a local file and is not among NAIF's generic kernels (searched {searched}). "
        "Give its path or URL."
    )


# The kernels loaded by the innermost open loaded() block, so that the calls inside it do not load them again.
_active: list[tuple[str, ...]] = []


@contextlib.contextmanager
def loaded(kernels: str | os.PathLike | Sequence[str | os.PathLike]) -> Iterator[ModuleType]:
    """
    Load SPICE kernels for the duration of a ``with`` block, then unload them, and yield spiceypy.

    The functions of this module load their kernels the same way, unless the same kernels are already loaded by an
    enclosing block: wrap several calls in one block to load the kernels once.
    """
    if isinstance(kernels, (str, os.PathLike)):
        kernels = [kernels]
    if not kernels:
        raise ValueError("source='spice' needs kernels: the SPICE kernels to read the ephemerides from")
    spice = _spiceypy()
    paths = tuple(str(kernel_path(kernel)) for kernel in kernels)
    if _active and _active[-1] == paths:
        yield spice
        return
    for path in paths:
        spice.furnsh(path)
    _active.append(paths)
    try:
        yield spice
    finally:
        _active.pop()
        for path in reversed(paths):
            spice.unload(path)


def _ephemeris_time(jd_tdb: float) -> float:
    """SPICE ephemeris time (TDB seconds past J2000) of a TDB Julian date."""
    from .constants import JD2S

    return (jd_tdb - 2451545.0) * JD2S


def _target(target: str | int) -> str:
    """A SPICE body name or NAIF ID as SPICE wants it: integers as their decimal strings."""
    return str(target)


def body_state(
    target: str | int, jd_tdb: float, kernels: Sequence[str | os.PathLike], observer: str | int = "SUN"
) -> tuple[np.ndarray, np.ndarray] | None:
    """
    The geometric state of a body relative to an observer, from SPICE kernels.

    Parameters
    ----------
    target : str or int
        A SPICE body name or NAIF ID (such as ``"MOON"``, ``301`` or ``"MARS BARYCENTER"``).
    jd_tdb : float
        The epoch, a Julian date in TDB.
    kernels : sequence of str or path-like
        The kernels to read (see :func:`kernel_path`).
    observer : str or int, default "SUN"
        The body the state is relative to.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray) or None
        Position in m and velocity in m/s in the J2000 ecliptic frame, or None if SPICE does not know the target.

    Raises
    ------
    ValueError
        If the kernels have no ephemeris for the target or observer at the epoch.
    """
    with loaded(kernels) as spice:
        if not str(target).lstrip("-").isdigit():
            try:
                spice.bods2c(_target(target))
            except spice.utils.exceptions.NotFoundError:
                return None
        try:
            state, _ = spice.spkezr(_target(target), _ephemeris_time(jd_tdb), INERTIAL_FRAME, "NONE", _target(observer))
        except spice.utils.exceptions.SpiceyError as err:
            raise ValueError(
                f"The SPICE kernels have no ephemeris of {target} relative to {observer} at JD {jd_tdb} TDB: "
                f"{err.short or err}"
            ) from None
    state = np.asarray(state, dtype=np.float64) * 1e3  # km and km/s
    return state[:3], state[3:]


def body_orientation(frame: str, jd_tdb: float, kernels: Sequence[str | os.PathLike]) -> tuple[np.ndarray, np.ndarray]:
    """
    The attitude and spin of a body whose axes are a SPICE frame, such as ``"MOON_PA"`` or ``"IAU_EARTH"``.

    Parameters
    ----------
    frame : str
        The SPICE frame fixed to the body. Its axes become the body's principal axes, so it should be a principal-axes
        frame where the body has one (the lunar ``MOON_PA``, for instance, in which GRAIL gravity fields are given).
    jd_tdb : float
        The epoch, a Julian date in TDB.
    kernels : sequence of str or path-like
        The kernels to read (see :func:`kernel_path`): the frame kernel and the orientation data the frame needs.

    Returns
    -------
    (numpy.ndarray, numpy.ndarray)
        The Swiftest attitude quaternion (q0, q1, q2, q3), scalar first, taking the body frame to the J2000 ecliptic
        frame, and the instantaneous spin vector in deg/s in the J2000 ecliptic frame, librations included.

    Raises
    ------
    ValueError
        If the kernels cannot orient the frame at the epoch.
    """
    from scipy.spatial.transform import Rotation

    from .orientation import attitude_from_rotation

    with loaded(kernels) as spice:
        try:
            xform = np.asarray(spice.sxform(frame, INERTIAL_FRAME, _ephemeris_time(jd_tdb)), dtype=np.float64)
        except spice.utils.exceptions.SpiceyError as err:
            raise ValueError(f"The SPICE kernels cannot orient the frame {frame} at JD {jd_tdb} TDB: {err.short or err}") from None
    rotation, derivative = xform[:3, :3], xform[3:, :3]
    # The angular velocity in inertial axes is the axial vector of the skew matrix dR/dt R^T.
    omega = derivative @ rotation.T
    spin = np.degrees(0.5 * np.array([omega[2, 1] - omega[1, 2], omega[0, 2] - omega[2, 0], omega[1, 0] - omega[0, 1]]))
    return attitude_from_rotation(Rotation.from_matrix(rotation)), spin
