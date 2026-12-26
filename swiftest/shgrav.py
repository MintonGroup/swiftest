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

import numpy as np

# Above this degree the coefficients of a body's own shape change little (the characteristic wavelength is then shorter
# than the body's radius), while the cost of the gravity calculation grows.
LMAX_ADVISED = 6

# The shape of an ellipsoid is sampled on a grid this many times finer than the degree of the coefficients, with at least
# GRID_MIN_LMAX. The powers of the relief that the coefficients sum (see _gravity_coefficients) hold degrees up to
# lmax + 3 times those of the relief, and this grid resolves them: the coefficients agree with the exact ones of a
# homogeneous ellipsoid to about 1e-13 for axis ratios up to 3:1.
GRID_OVERSAMPLE = 8
GRID_MIN_LMAX = 48

# A density that differs from mass / volume by more than this, relative, is reported.
DENSITY_RTOL = 0.01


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


def _gravity_coefficients(pysh: Any, shape: Any, mass: float, density: float, lmax: int) -> Any:
    """The pyshtools gravity coefficients of a shape of uniform density, for a body of the given mass."""
    # pyshtools turns GM back into a mass with its own G, so the mass and the density may be in any units, as long as
    # the density's unit of length is that of the shape
    gm = pysh.constants.G.value * mass
    # pyshtools sums the powers h^n of the relief h about the mean sphere up to n = nmax (Wieczorek and Phillips 1998).
    # For a uniform density, the coefficient of degree l integrates r^(l+3) = (r0 + h)^(l+3), whose powers of h end at
    # n = l + 3, so nmax = lmax + 3 makes the sum exact. pyshtools' default of 7 truncates it from degree 5 up, by 2% at
    # degree 8 for an ellipsoid of axes 3:2:1.2.
    return pysh.SHGravCoeffs.from_shape(shape, rho=density, gm=gm, lmax=lmax, nmax=lmax + 3)


def _finish(clm_class: Any, lref_radius: bool, ref_radius: float | None) -> Any:
    """
    The coefficients as Swiftest takes them, relative to ``ref_radius`` when it is given and otherwise to the mean
    radius of the shape, which is returned with them when ``lref_radius`` is set.
    """
    if ref_radius is not None:
        clm_class = clm_class.change_ref(r0=ref_radius)
    clm = clm_class.to_array(normalization="4pi")  # 4pi normalization, not scaled by 4*pi
    # pyshtools integrates only the relief about the sphere of the mean radius, so its degree-0 term holds only the mass
    # of that relief. The degree-0 term of the body's field is its whole mass.
    clm[0, 0, 0] = 1.0
    if lref_radius:
        return clm, float(clm_class.r0)
    return clm


def clm_from_ellipsoid(mass, density=None, a=None, b=None, c=None, lmax=6, lref_radius=False, ref_radius=None):
    """
    Creates and returns the gravity coefficients of a homogeneous ellipsoid with principal axes a, b, c up to a maximum
    degree lmax.

    The axes and ``ref_radius`` must be in the same units of length (DU). The coefficients are relative to a reference
    radius, which must equal the central body's radius in the simulation: give it as ``ref_radius``, or set
    ``lref_radius`` to have the radius returned with the coefficients.

    Parameters
    ----------
    mass : float
        Mass of the body.
    density : float, optional
        Density of the body, in units of mass per cubed unit of the axes. A homogeneous ellipsoid has the density
        ``mass / (4/3 pi a b c)``, which is used when it is not given. A density that differs from it by more than 1% is
        reported with a warning (it usually means that its unit of length is not that of the axes), and then used.
    a : float
        Length of the principal semi-axis aligned with the x axis.
    b : float, optional, default = a
        Length of the principal semi-axis aligned with the y axis.
    c : float, optional, default = b
        Length of the principal semi-axis aligned with the z axis.
    lmax : int, optional, default = 6
        The maximum spherical harmonic degree. Degrees above 6 are computed, with a warning.
    lref_radius : bool, optional, default = False
        Return the reference radius with the coefficients.
    ref_radius : float, optional
        The reference radius of the coefficients. Without it, the coefficients are relative to the mean radius of the
        ellipsoid.

    Returns
    -------
    clm : ndarray, shape (2, lmax+1, lmax+1)
        The 4pi-normalized coefficients of the gravitational potential, formatted as ``clm[i, degree, order]``, where
        i=0 holds the cosine terms and i=1 the sine terms. ``clm[0, 0, 0]`` is 1.
        With ``lref_radius``, the tuple ``(clm, ref_radius)``.

    Raises
    ------
    ModuleNotFoundError
        If pyshtools is not installed.
    ValueError
        If ``a`` is not given, or the mass or an axis is not positive.
    """
    pysh = _pyshtools()
    _check_lmax(lmax)
    if a is None:
        raise ValueError("clm_from_ellipsoid needs the semi-axis a")
    b = a if b is None else b
    c = b if c is None else c
    if mass <= 0 or min(a, b, c) <= 0:
        raise ValueError("The mass and the semi-axes must be positive")
    uniform = mass / (4.0 / 3.0 * np.pi * a * b * c)
    if density is None:
        density = uniform
    elif abs(density / uniform - 1.0) > DENSITY_RTOL:
        warnings.warn(
            f"density {density:.6g} differs from mass / volume = {uniform:.6g}: give the density in units of mass per "
            "cubed unit of the axes, or leave it out",
            UserWarning,
            stacklevel=2,
        )
    shape_SH = pysh.SHGrid.from_ellipsoid(lmax=max(GRID_OVERSAMPLE * lmax, GRID_MIN_LMAX), a=a, b=b, c=c)
    return _finish(_gravity_coefficients(pysh, shape_SH, mass, density, lmax), lref_radius, ref_radius)


def clm_from_relief(mass, density, grid, lmax=6, lref_radius=False, ref_radius=None):
    """
    Creates and returns the gravity coefficients for a body with a given DH grid of its radius up to a maximum degree
    lmax.

    The coefficients of degree 1 and up are those of the shape filled with the given density, and the degree-0 term is
    the whole mass. The grid and ``ref_radius`` must be in the same units of length (DU), and the density in units of
    mass per cubed DU. The coefficients are relative to a reference radius, which must equal the central body's radius in
    the simulation: give it as ``ref_radius``, or set ``lref_radius`` to have the radius returned with the coefficients.

    Parameters
    ----------
    mass : float
        Mass of the body.
    density : float
        Density of the material of the shape.
    grid : array
        DH grid of the radius of the body's surface. The coefficients are accurate when it resolves degrees up to
        about 8 lmax, which the powers of the relief that they sum hold.
    lmax : int, optional, default = 6
        The maximum spherical harmonic degree. Degrees above 6 are computed, with a warning.
    lref_radius : bool, optional, default = False
        Return the reference radius with the coefficients.
    ref_radius : float, optional
        The reference radius of the coefficients. Without it, the coefficients are relative to the mean radius of the
        grid.

    Returns
    -------
    clm : ndarray, shape (2, lmax+1, lmax+1)
        The 4pi-normalized coefficients of the gravitational potential, formatted as ``clm[i, degree, order]``, where
        i=0 holds the cosine terms and i=1 the sine terms. ``clm[0, 0, 0]`` is 1.
        With ``lref_radius``, the tuple ``(clm, ref_radius)``.

    Raises
    ------
    ModuleNotFoundError
        If pyshtools is not installed.
    """
    pysh = _pyshtools()
    _check_lmax(lmax)
    shape_SH = pysh.SHGrid.from_array(grid)
    return _finish(_gravity_coefficients(pysh, shape_SH, mass, density, lmax), lref_radius, ref_radius)
