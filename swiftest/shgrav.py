"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Spherical harmonic gravity coefficients for a central body, computed with pyshtools (https://shtools.github.io/SHTOOLS/).

pyshtools is optional: install it with ``pip install swiftest[pyshtools]``.
"""

import warnings
from typing import Any

from .constants import GC

# Above this degree the coefficients of a body's own shape change little (the characteristic wavelength is then shorter
# than the body's radius), while the cost of the gravity calculation grows.
LMAX_ADVISED = 6


def _pyshtools() -> Any:
    try:
        import pyshtools
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError(
            "Spherical harmonic coefficients need pyshtools: pip install swiftest[pyshtools]", name="pyshtools"
        ) from exc
    return pyshtools


def _check_lmax(lmax: int) -> None:
    if lmax > LMAX_ADVISED:
        warnings.warn(
            f"lmax={lmax} is above {LMAX_ADVISED}: higher degrees add little for a body's own shape and slow the run",
            UserWarning,
            stacklevel=3,
        )


def _finish(clm_class: Any, shape_SH: Any, lref_radius: bool, ref_radius: float | None) -> Any:
    clm = clm_class.to_array(normalization="4pi")  # 4pi normalization, not scaled by 4*pi
    if not lref_radius:
        return clm
    if ref_radius is None:
        ref_radius = shape_SH.expand(normalization="4pi").coeffs[0, 0, 0]
        return clm, ref_radius
    clm = clm_class.change_ref(r0=ref_radius).to_array(normalization="4pi")
    return clm, ref_radius


def clm_from_ellipsoid(mass, density, a, b=None, c=None, lmax=6, lref_radius=False, ref_radius=None):
    """
    Creates and returns the gravity coefficients for an ellipsoid with principal axes a, b, c up to a maximum degree lmax.

    No units are necessary for a, b and c, but they must be in the same units (DU). The coefficients are relative to a
    reference radius, which must equal the central body's radius in the simulation (see ``lref_radius`` and
    ``ref_radius``).

    Parameters
    ----------
    mass : float
        mass of the central body
    density : float
        density of the central body
    a : float
        length of the pricipal axis aligned with the x axis
    b : float, optional, default = a
        length of the pricipal axis aligned with the y axis
    c : float, optional, default = b
        length of the pricipal axis aligned with the z axis
    lmax : int, optional, default = 6
        The maximum spherical harmonic degree. Degrees above 6 are computed, with a warning.
    lref_radius : boolean, optional, default = False
        Boolean value to return the reference radius calculated by SHTOOLS
    ref_radius : float, optional, default = None
        Reference radius to scale the gravitational coefficients to

    Returns
    -------
    clm : ndarry, shape (2, lmax+1, lmax+1)
        numpy ndarray of the gravitational potential spherical harmonic coefficients.
        This is a three-dimensional array formatted as coeffs[i, degree, order],
        where i=0 corresponds to positive orders and i=1 to negative orders.
        With ``lref_radius``, the tuple ``(clm, ref_radius)``.

    Raises
    ------
    ModuleNotFoundError
        If pyshtools is not installed.
    """
    pysh = _pyshtools()
    _check_lmax(lmax)
    Gmass = GC * mass  # SHTOOLS uses an SI G value, and divides it before using the mass; NO NEED TO CHANGE UNITS
    shape_SH = pysh.SHGrid.from_ellipsoid(lmax=lmax, a=a, b=b, c=c)
    clm_class = pysh.SHGravCoeffs.from_shape(shape_SH, rho=density, gm=Gmass)
    return _finish(clm_class, shape_SH, lref_radius, ref_radius)


def clm_from_relief(mass, density, grid, lmax=6, lref_radius=False, ref_radius=None):
    """
    Creates and returns the gravity coefficients for a body with a given DH grid up to a maximum degree lmax.

    The coefficients are relative to a reference radius, which must equal the central body's radius in the simulation
    (see ``lref_radius`` and ``ref_radius``).

    Parameters
    ----------
    mass : float
        mass of the central body
    density : float
        density of the central body
    grid : array
        DH grid of the surface relief of the body
    lmax : int, optional, default = 6
        The maximum spherical harmonic degree. Degrees above 6 are computed, with a warning.
    lref_radius : boolean, optional, default = False
        Boolean value to return the reference radius calculated by SHTOOLS
    ref_radius : float, optional, default = None
        Reference radius to scale the gravitational coefficients to

    Returns
    -------
    clm : ndarry, shape (2, lmax+1, lmax+1)
        numpy ndarray of the gravitational potential spherical harmonic coefficients.
        This is a three-dimensional array formatted as coeffs[i, degree, order],
        where i=0 corresponds to positive orders and i=1 to negative orders.
        With ``lref_radius``, the tuple ``(clm, ref_radius)``.

    Raises
    ------
    ModuleNotFoundError
        If pyshtools is not installed.
    """
    pysh = _pyshtools()
    _check_lmax(lmax)
    Gmass = GC * mass  # SHTOOLS uses an SI G value, and divides it before using the mass; NO NEED TO CHANGE UNITS
    shape_SH = pysh.SHGrid.from_array(grid)
    clm_class = pysh.SHGravCoeffs.from_shape(shape_SH, rho=density, gm=Gmass, lmax=lmax)
    return _finish(clm_class, shape_SH, lref_radius, ref_radius)
