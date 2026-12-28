"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Shape models: closed triangle meshes of a body's surface.

:func:`load_shape` reads the formats small-body shape models come in, such as those of the PDS Small Bodies Node
(https://sbn.psi.edu/pds/shape-models/), and returns a :class:`ShapeModel`. A shape model gives a body of uniform
density its mass properties (volume, centre of mass, inertia tensor), its exact spherical harmonic gravity
coefficients, and the ellipsoids that stand in for it in collision detection (the ``collision_geometry`` setting of
:meth:`swiftest.Simulation.set_parameter`). Pass one to :meth:`swiftest.Simulation.add_body` or
:meth:`swiftest.Simulation.modify_body` with ``shape=``.

Formats read without extra packages:

- Wavefront OBJ (``.obj``), PLY (``.ply``, ASCII or binary), STL (``.stl``, ASCII or binary) and OFF (``.off``).
- PDS and Gaskell plate models (``.tab``, ``.plt``, ``.txt``, ``.dat``): a vertex count, the vertices, a plate count
  and the plates, or ``v x y z`` and ``f i j k`` lines.
- Gaskell implicitly connected quadrilateral models (ICQ), with ``icq`` in the file name.
- Radius grids ``lat lon r`` on a regular grid, as in older SBN archives.

Any other format that `trimesh <https://trimesh.org>`__ or `meshio <https://github.com/nschloe/meshio>`__ reads also
loads when that package is installed.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from ._compiled import core

if TYPE_CHECKING:
    import astropy.units as u
    import numpy.typing as npt

__all__ = ["BodyShape", "ShapeModel", "load_shape"]

# Faces processed at a time in the spherical harmonic quadrature, which bounds its memory
_CHUNK = 4096

# Ellipsoid fits a shape model provides
ELLIPSOID_FITS = ("inertia", "bounding")


def _length_unit(unit: Any) -> u.UnitBase:
    import astropy.units as un

    unit = un.Unit(unit)
    if unit.physical_type != "length":
        raise ValueError(f"A shape model's unit must be a length, not {unit}")
    return unit


@dataclass(frozen=True, eq=False)
class ShapeModel:
    """
    A closed triangle mesh of a body's surface.

    The faces wind counter-clockwise seen from outside, so their normals point out. The mass properties are those of a
    body of uniform density filling the mesh; they hold for any closed mesh, convex or not.

    Parameters
    ----------
    vertices : array-like of float, shape (nvert, 3)
        Vertex positions, in ``unit``, in the body's own frame (the frame its spin and attitude refer to).
    faces : array-like of int, shape (nface, 3)
        The three vertices of each face, counted from 0.
    unit : str or astropy unit, default "km"
        Unit of length of the vertices.
    name : str, optional
        Name of the model, such as the file it came from.
    """

    vertices: np.ndarray
    faces: np.ndarray
    unit: Any = "km"
    name: str | None = None
    _props: dict = field(default_factory=dict, init=False, repr=False)

    def __post_init__(self) -> None:
        v = np.ascontiguousarray(self.vertices, dtype=np.float64)
        f = np.ascontiguousarray(self.faces, dtype=np.int64)
        if v.ndim != 2 or v.shape[1] != 3 or v.shape[0] < 4:
            raise ValueError(f"vertices must be an (nvert, 3) array with nvert >= 4, not {v.shape}")
        if f.ndim != 2 or f.shape[1] != 3 or f.shape[0] < 4:
            raise ValueError(f"faces must be an (nface, 3) array with nface >= 4, not {f.shape}")
        if f.min() < 0 or f.max() >= v.shape[0]:
            raise ValueError("faces refer to vertices that do not exist (indices count from 0)")
        if not np.all(np.isfinite(v)):
            raise ValueError("vertices must be finite")
        v.flags.writeable = False
        f.flags.writeable = False
        object.__setattr__(self, "vertices", v)
        object.__setattr__(self, "faces", f)
        object.__setattr__(self, "unit", _length_unit(self.unit))

    def __repr__(self) -> str:
        name = f"{self.name!r}, " if self.name else ""
        return f"ShapeModel({name}nvert={self.nvert}, nface={self.nface}, unit={self.unit})"

    # Counts and conversions

    @property
    def nvert(self) -> int:
        """Number of vertices."""
        return int(self.vertices.shape[0])

    @property
    def nface(self) -> int:
        """Number of faces."""
        return int(self.faces.shape[0])

    def to(self, unit: Any) -> ShapeModel:
        """The same model with its vertices in another unit of length."""
        unit = _length_unit(unit)
        factor = float(self.unit.to(unit))
        return ShapeModel(self.vertices * factor, self.faces, unit=unit, name=self.name)

    def scaled(self, factor: float) -> ShapeModel:
        """The model scaled by ``factor`` about its frame's origin."""
        return ShapeModel(self.vertices * float(factor), self.faces, unit=self.unit, name=self.name)

    def centered(self) -> ShapeModel:
        """The model moved so that its centre of mass is at the origin, its axes unchanged."""
        return ShapeModel(self.vertices - self.center_of_mass, self.faces, unit=self.unit, name=self.name)

    def rotated(self, matrix: npt.ArrayLike) -> ShapeModel:
        """The model with each vertex multiplied by a 3x3 rotation ``matrix``."""
        m = np.asarray(matrix, dtype=np.float64)
        if m.shape != (3, 3) or not np.allclose(m @ m.T, np.eye(3), atol=1e-10) or np.linalg.det(m) < 0:
            raise ValueError("matrix must be a 3x3 rotation matrix")
        return ShapeModel(self.vertices @ m.T, self.faces, unit=self.unit, name=self.name)

    # Mass properties (of a uniform body filling the mesh, per unit density)

    def _mass_properties(self) -> tuple[float, np.ndarray, np.ndarray]:
        if "mass" not in self._props:
            v, f = self.vertices, self.faces
            a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
            dv = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0
            vol = float(dv.sum())
            if not vol > 0.0:
                raise ValueError(f"{self._label()}: the mesh encloses no volume (is it closed, and wound consistently?)")
            com = (dv[:, None] * (a + b + c)).sum(0) / (4.0 * vol)
            # Second moments of the tetrahedra (origin, a, b, c): dv/20 (sum_i x_i x_i^T + s s^T), s = a + b + c
            s = a + b + c
            p = (
                np.einsum("n,ni,nj->ij", dv, a, a)
                + np.einsum("n,ni,nj->ij", dv, b, b)
                + np.einsum("n,ni,nj->ij", dv, c, c)
                + np.einsum("n,ni,nj->ij", dv, s, s)
            ) / 20.0
            p -= vol * np.outer(com, com)
            inertia = np.trace(p) * np.eye(3) - p
            self._props["mass"] = (vol, com, inertia)
        return self._props["mass"]

    @property
    def volume(self) -> float:
        """Volume enclosed, in ``unit**3``."""
        return self._mass_properties()[0]

    @property
    def center_of_mass(self) -> np.ndarray:
        """Centre of mass (of a uniform body), in the model's frame."""
        return self._mass_properties()[1].copy()

    @property
    def inertia(self) -> np.ndarray:
        """Inertia tensor about the centre of mass, per unit density (``unit**5``), in the model's axes."""
        return self._mass_properties()[2].copy()

    @property
    def radius(self) -> float:
        """Radius of the sphere of the same volume."""
        return (3.0 * self.volume / (4.0 * math.pi)) ** (1.0 / 3.0)

    @property
    def max_radius(self) -> float:
        """Largest distance of a vertex from the centre of mass: the radius of the body's Brillouin sphere."""
        return float(np.max(np.linalg.norm(self.vertices - self.center_of_mass, axis=1)))

    @property
    def inner_radius(self) -> float:
        """Distance from the centre of mass to the nearest point of the surface: the radius of the largest sphere about
        the centre that the body holds.
        """
        if "inner" not in self._props:
            v = self.vertices - self.center_of_mass
            f = self.faces
            self._props["inner"] = float(np.min(_origin_triangle_distance(v[f[:, 0]], v[f[:, 1]], v[f[:, 2]])))
        return self._props["inner"]

    def principal_axes(self) -> tuple[np.ndarray, np.ndarray]:
        """
        Principal moments and axes of the inertia tensor.

        Returns
        -------
        moments : ndarray, shape (3,)
            Principal moments per unit density, in increasing order (A <= B <= C).
        axes : ndarray, shape (3, 3)
            A rotation matrix whose columns are the principal axes in the model's frame, in the same order.
        """
        moments, axes = np.linalg.eigh(self.inertia)
        if np.linalg.det(axes) < 0.0:
            axes[:, 2] = -axes[:, 2]
        return moments, axes

    def Ip(self) -> np.ndarray:
        """Principal moments of inertia per M R^2, with R the radius of the sphere of the same volume (``Ip``)."""
        moments, _ = self.principal_axes()
        return moments / (self.volume * self.radius**2)

    def byorp_coefficients(self, inc: float, *, nphase: int = 72) -> tuple[float, float]:
        """
        Orbit-averaged BYORP coefficients of a synchronous secondary on a circular orbit.

        The mesh frame has +x pointing away from the primary, +y along the motion and +z along the orbit pole.
        Pass the angle between the mutual and heliocentric orbit planes in degrees. The first coefficient times
        the radiation pressure (incident flux divided by c) times the volume-equivalent radius squared divided by
        mass gives the signed transverse acceleration for ``byorp_accel``. The second uses the same scale and
        gives the signed inclination rate in radians per unit time after division by the circular speed.

        Follows Ćuk & Burns (2005), Eqs. 7–8, with zero thermal inertia, no shadowing and no factor of 2/3.
        Solar longitude is averaged analytically. Use an even number of binary phases to sample opposite points
        in pairs. The mesh is used as oriented, so choose the leading hemisphere before calling this method.
        """
        _, _, transverse, tilt = self._recoil_coefficients(inc, nphase)
        return transverse, tilt

    def yorp_coefficients(self, obliquity: float, *, nphase: int = 72) -> tuple[float, float]:
        """
        Dimensionless axial and obliquity torques for rotation about the mesh's +z axis.

        Give obliquity in degrees. Multiply by F R³ / c for torque, where F is mean irradiance and R the
        volume-equivalent radius. Positive components increase angular speed and obliquity, respectively.
        Uses the same normal recoil as :meth:`byorp_coefficients`, with the lever arm from the center of mass.
        """
        spin, tilt, _, _ = self._recoil_coefficients(obliquity, nphase)
        return spin, tilt

    def recoil_tables(self, angles: npt.ArrayLike | None = None, *, nphase: int = 72) -> tuple[np.ndarray, np.ndarray]:
        """
        Generate the YORP and BYORP tables in one pass, in the mesh frame.

        The angle grid in degrees defaults to 0 through 180 in 5 degree steps. Each result has three columns,
        angle and two coefficients, ready for Simulation.set_yorp_tables or Simulation.set_byorp_tables.
        The two angles coincide for synchronous rotation with the spin parallel to the mutual orbit pole.
        Coefficients use unit normal recoil (Ćuk & Burns 2005). Use efficiency=2/3 for Lambertian emission.
        """
        grid = np.arange(0.0, 181.0, 5.0) if angles is None else np.asarray(angles, dtype=float)
        if (
            grid.ndim != 1
            or grid.size < 2
            or grid[0] != 0
            or grid[-1] != 180
            or not np.isfinite(grid).all()
            or np.any(np.diff(grid) <= 0)
        ):
            raise ValueError("angles must increase strictly from 0 to 180 degrees")
        rows = np.array([self._recoil_coefficients(angle, nphase) for angle in grid])
        return np.column_stack((grid, rows[:, :2])), np.column_stack((grid, rows[:, 2:]))

    def radiation_recoil(
        self, direction: npt.ArrayLike, *, self_interaction: str = "none", rays: int = 256
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Instantaneous dimensionless force and spin torque from facet reradiation.

        Supply a vector from the body toward the light in mesh coordinates, or an array (..., 3) of
        such vectors. Each result has the same shape. Multiply by F R² / c for force and F R³ / c for
        torque about the center of mass, with R the volume-equivalent radius. Includes normal emission
        with unit recoil and zero thermal inertia. Excludes incident photon momentum. Lambertian emission
        has 2/3 of this recoil.

        ``self_interaction`` is what the facets do to each other's light, as for the simulation parameter
        ``facet_self_interaction``: ``"none"``, ``"shadow"``, ``"recapture"`` or ``"heating"``. The last two
        trace ``rays`` rays from each facet.
        """
        sun = np.asarray(direction, dtype=float)
        if sun.shape[-1:] != (3,) or not np.isfinite(sun).all():
            raise ValueError("Expected finite vectors with three components")
        length = np.linalg.norm(sun, axis=-1, keepdims=True)
        if np.any(length == 0):
            raise ValueError("Source directions must be nonzero")
        choices = ("none", "shadow", "recapture", "heating")
        if self_interaction.lower() not in choices:
            raise ValueError(f"self_interaction must be one of {choices}, not {self_interaction!r}")
        directions = (sun / length).reshape(-1, 3)
        choice = choices.index(self_interaction.lower())
        if choice > 0:
            if choice == 1:
                rays = 1  # The view factors do not matter
            vertices = (self.vertices - self.center_of_mass) / self.radius
            force, torque, *_ = core.mesh_recoil(vertices, self.faces, directions, rays)
            return 1.5 * force[:, choice].reshape(sun.shape), 1.5 * torque[:, choice].reshape(sun.shape)
        normals, force, torque = self._recoil_facets()
        forces, torques = np.empty_like(directions), np.empty_like(directions)
        # Bound the directions-by-facets temporary for high-resolution meshes.
        batch = max(1, 1_000_000 // self.nface)
        for i in range(0, len(directions), batch):
            sl = slice(i, i + batch)
            incidence = np.maximum(0.0, directions[sl] @ normals.T)
            forces[sl], torques[sl] = incidence @ force, incidence @ torque
        return forces.reshape(sun.shape), torques.reshape(sun.shape)

    def _recoil_facets(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if "recoil" not in self._props:
            # Area vectors and lever arms in units of the volume-equivalent radius.
            a, b, c = self.vertices[self.faces].transpose(1, 0, 2)
            area_vector = 0.5 * np.cross(b - a, c - a) / self.radius**2
            area = np.linalg.norm(area_vector, axis=1)
            if np.any(area == 0):
                raise ValueError("Radiation recoil requires nondegenerate facets")
            arm = ((a + b + c) / 3 - self.center_of_mass) / self.radius
            force = -area_vector
            self._props["recoil"] = (area_vector / area[:, None], force, np.cross(arm, force))
        return self._props["recoil"]

    def _recoil_coefficients(self, angle: float, nphase: int) -> tuple[float, float, float, float]:
        if not 0 <= angle <= 180:
            raise ValueError("angle must be between 0 and 180 degrees")
        if not isinstance(nphase, (int, np.integer)) or nphase < 4 or nphase % 2:
            raise ValueError("nphase must be an even integer of at least 4")
        normals, force, torque = self._recoil_facets()
        nx, ny, nz = normals.T
        si, ci = np.sin(np.radians(angle)), np.cos(np.radians(angle))
        total = np.zeros(4)
        for phase in np.arange(nphase) * (2 * np.pi / nphase):
            cp, sp = np.cos(phase), np.sin(phase)
            # The source orbit pole is (0, -sin i, cos i). Average the positive incidence cosine
            # over source longitude analytically. Increasing obliquity points along inertial +y.
            projection = ci * nz - si * (sp * nx + cp * ny)
            weight = np.sqrt(np.maximum(0.0, 1.0 - projection**2))
            tx, ty, tz = weight @ torque
            _, fy, fz = weight @ force
            total += (tz, sp * tx + cp * ty, fy, -cp * fz)
        if angle in (0, 90, 180):
            total[1::2] = 0.0
        axial, obliquity, transverse, tilt = total / (np.pi * nphase)
        return float(axial), float(obliquity), float(transverse), float(tilt)

    # Ellipsoids

    def ellipsoid(self, fit: str = "inertia") -> tuple[np.ndarray, np.ndarray]:
        """
        An ellipsoid that stands in for the body, centred on its centre of mass and aligned with its principal axes.

        Parameters
        ----------
        fit : {"inertia", "bounding"}, default "inertia"
            ``"inertia"``: the ellipsoid with the body's volume and the ratios of its principal moments (the
            dynamically equivalent equal-volume ellipsoid). ``"bounding"``: the smallest ellipsoid with the same centre
            and axes that encloses every vertex, so that it never misses a contact the shape would have.

        Returns
        -------
        semi_axes : ndarray, shape (3,)
            Semi-axes, along the principal axes of increasing moment (so ``semi_axes[0]`` is the longest).
        axes : ndarray, shape (3, 3)
            Rotation matrix whose columns are those axes in the model's frame.
        """
        fit = fit.lower()
        if fit not in ELLIPSOID_FITS:
            raise ValueError(f"fit must be one of {ELLIPSOID_FITS}, not {fit!r}")
        moments, axes = self.principal_axes()
        a, b, c = moments
        # A uniform ellipsoid has A = M (b^2 + c^2) / 5, so its squared semi-axes are 5 (B + C - A) / (2 M) and so on
        sq = np.array([b + c - a, a + c - b, a + b - c]) * 5.0 / (2.0 * self.volume)
        if np.any(sq <= 0.0):
            raise ValueError(f"{self._label()}: its principal moments fit no ellipsoid")
        semi = np.sqrt(sq)
        semi *= self.radius / np.prod(semi) ** (1.0 / 3.0)
        if fit == "bounding":
            semi = _bounding_semi_axes((self.vertices - self.center_of_mass) @ axes, semi)
        return semi, axes

    # Gravity

    def c_lm(self, lmax: int, ref_radius: float | None = None) -> np.ndarray:
        """
        Exact spherical harmonic gravity coefficients of the body of uniform density filling the mesh.

        The coefficients are about the centre of mass, in the model's axes, 4-pi normalized and without the
        Condon-Shortley phase (the convention of :func:`swiftest.shgrav.clm_from_ellipsoid`). Each face spans a
        tetrahedron with the centre; the solid harmonics are homogeneous polynomials, so the radial integral is
        analytic and a quadrature on each face exact to degree ``lmax`` makes the result exact to rounding, for any
        closed mesh.

        Parameters
        ----------
        lmax : int
            Largest degree.
        ref_radius : float, optional
            Reference radius, in ``unit``. Defaults to :attr:`radius`, the body radius Swiftest refers its fields to.

        Returns
        -------
        ndarray, shape (2, lmax + 1, lmax + 1)
            ``[0, l, m]`` holds C_lm and ``[1, l, m]`` holds S_lm; ``[0, 0, 0]`` is 1.
        """
        lmax = int(lmax)
        if lmax < 0:
            raise ValueError("lmax must be >= 0")
        if ref_radius is None:
            ref_radius = self.radius
        vol = self.volume
        v = self.vertices - self.center_of_mass
        f = self.faces
        uq, wq, wt = _triangle_rule(lmax)
        acc = np.zeros((2, lmax + 1, lmax + 1))
        for s in range(0, len(f), _CHUNK):
            ff = f[s : s + _CHUNK]
            a, b, c = v[ff[:, 0]], v[ff[:, 1]], v[ff[:, 2]]
            det = np.einsum("ij,ij->i", a, np.cross(b, c))
            p = a[:, None, :] + uq[None, :, None] * (b - a)[:, None, :] + wq[None, :, None] * (c - a)[:, None, :]
            wgt = (det[:, None] * wt[None, :]).ravel()
            acc += _solid_harmonic_sums(lmax, p[..., 0].ravel(), p[..., 1].ravel(), p[..., 2].ravel(), wgt)
        degree = np.arange(lmax + 1)
        acc /= ((degree + 3) * (2 * degree + 1) * vol * float(ref_radius) ** degree)[None, :, None]
        acc[1, :, 0] = 0.0
        return acc

    # Checks

    def check(self) -> None:
        """
        Raise a ValueError unless the mesh is closed and consistently wound: every edge is shared by exactly two faces
        that traverse it in opposite directions, and it encloses a positive volume.
        """
        f = self.faces
        if np.any((f[:, 0] == f[:, 1]) | (f[:, 1] == f[:, 2]) | (f[:, 0] == f[:, 2])):
            raise ValueError(f"{self._label()}: a face repeats a vertex")
        directed = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
        n = self.nvert
        code = directed[:, 0] * n + directed[:, 1]
        if np.unique(code).size != code.size:
            raise ValueError(f"{self._label()}: an edge is traversed twice in the same direction (inconsistent winding)")
        reverse = directed[:, 1] * n + directed[:, 0]
        if not np.all(np.isin(reverse, code)):
            raise ValueError(f"{self._label()}: the mesh is not closed (an edge belongs to only one face)")
        self._mass_properties()

    def _label(self) -> str:
        return self.name or "shape model"

    # Construction

    @classmethod
    def from_ellipsoid(cls, a: float, b: float | None = None, c: float | None = None, *, subdivisions: int = 4,
                       unit: Any = "km") -> ShapeModel:  # fmt: skip
        """
        A mesh of the ellipsoid with semi-axes ``a``, ``b`` and ``c`` along x, y and z: a subdivided icosahedron,
        with ``20 * 4**subdivisions`` faces.
        """
        b = a if b is None else b
        c = b if c is None else c
        v, f = _icosphere(int(subdivisions))
        return cls(v * np.array([a, b, c], dtype=np.float64), f, unit=unit, name="ellipsoid")

    @classmethod
    def from_radius_grid(cls, lats: npt.ArrayLike, lons: npt.ArrayLike, radii: npt.ArrayLike, *, unit: Any = "km",
                         name: str | None = None) -> ShapeModel:  # fmt: skip
        """
        A closed mesh from the radii of a body on a grid of latitudes and longitudes about its origin, as in the radius
        grids of the PDS (which :func:`load_shape` reads whole). Use it to make a coarser model from a grid, by taking
        every other row and column.

        Parameters
        ----------
        lats : (nlat,) array-like of float
            Latitudes of the rows (degrees). A row at a pole becomes one vertex; a grid that stops short of a pole is
            closed by a vertex on the axis.
        lons : (nlon,) array-like of float
            East longitudes of the columns (degrees), evenly spaced around the body; a column at 360 degrees that
            repeats the one at 0 is dropped.
        radii : (nlat, nlon) array-like of float
            Radius at each latitude and longitude.
        unit : str or astropy unit, default "km"
            Unit of the radii.
        name : str, optional
            Name of the model.
        """
        lats = np.asarray(lats, dtype=np.float64)
        lons = np.asarray(lons, dtype=np.float64)
        grid = np.asarray(radii, dtype=np.float64)
        if grid.shape != (lats.size, lons.size):
            raise ValueError(f"radii must have the shape (nlat, nlon) = {(lats.size, lons.size)}, not {grid.shape}")
        if np.isnan(grid).any() or np.any(grid <= 0.0):
            raise ValueError("The radii must be positive")
        order = np.argsort(lats)[::-1]
        lats, grid = lats[order], grid[order]
        order = np.argsort(lons)
        lons, grid = lons[order], grid[:, order]
        if lons.size > 1 and np.isclose(lons[-1] - lons[0], 360.0):
            lons, grid = lons[:-1], grid[:, :-1]
        v, f = _latlon_grid_to_mesh(grid, lats, lons)
        shape = cls(v, f, unit=unit, name=name)
        shape.check()
        return shape


@dataclass(frozen=True, eq=False)
class BodyShape:
    """
    What stands in for a body in collision detection besides its sphere (``collision_geometry``): an ellipsoid, a
    mesh, or both, in the body's frame (that of its ``attitude``) with its centre of mass at the origin, in the
    simulation's distance unit. :meth:`swiftest.Simulation.add_body` makes one from ``shape=`` or ``semi_axes=``, and
    :attr:`swiftest.Simulation.shapes` holds them by body id.
    """

    #: The shape model, its vertices in the body frame (DU).
    mesh: ShapeModel | None = None
    #: Semi-axes of the ellipsoid (DU).
    semi_axes: np.ndarray | None = None
    #: Quaternion (scalar first) of the ellipsoid's axes in the body frame: the columns of its rotation matrix are the
    #: directions of ``semi_axes``.
    ellipsoid_frame: np.ndarray = field(default_factory=lambda: np.array([1.0, 0.0, 0.0, 0.0]))
    #: Whether the mesh gives the body's gravity near it. The field is that of a uniform
    #: body filling the mesh, exact on and near the surface, blended into the body's spherical harmonics (``c_lm``)
    #: farther out.
    gravity: bool = False

    def __post_init__(self) -> None:
        if self.mesh is None and self.semi_axes is None:
            raise ValueError("A body shape needs a mesh or semi-axes")
        if self.gravity and self.mesh is None:
            raise ValueError("A body shape that gives the body's gravity needs a mesh")
        object.__setattr__(self, "gravity", bool(self.gravity))
        if self.semi_axes is not None:
            semi = np.asarray(self.semi_axes, dtype=np.float64).reshape(3)
            if not np.all(semi > 0.0):
                raise ValueError("The semi-axes of an ellipsoid must be positive")
            object.__setattr__(self, "semi_axes", semi)
        q = np.asarray(self.ellipsoid_frame, dtype=np.float64).reshape(4)
        object.__setattr__(self, "ellipsoid_frame", q / np.linalg.norm(q))

    @property
    def inner_radius(self) -> float:
        """Radius of the largest sphere about the centre that each of the body's representations holds (DU)."""
        radii = []
        if self.mesh is not None:
            radii.append(self.mesh.inner_radius)
        if self.semi_axes is not None:
            radii.append(float(np.min(self.semi_axes)))
        return min(radii)

    @property
    def outer_radius(self) -> float:
        """Radius of the smallest sphere about the centre that holds each of the body's representations (DU)."""
        radii = []
        if self.mesh is not None:
            radii.append(float(np.max(np.linalg.norm(self.mesh.vertices, axis=1))))
        if self.semi_axes is not None:
            radii.append(float(np.max(self.semi_axes)))
        return max(radii)


def body_shape_properties(
    shape: ShapeModel | str | Path | None,
    semi_axes: npt.ArrayLike | None,
    *,
    du_unit: Any,
    ellipsoid_fit: str = "inertia",
    shape_lmax: int = 0,
    shape_gravity: bool = False,
    radius: float | None = None,
    attitude: npt.ArrayLike | None = None,
    rotating: bool = True,
) -> tuple[BodyShape, dict[str, Any]]:
    """
    The shape of a body and the properties it gives the body, as :meth:`swiftest.Simulation.add_body` uses them.

    The body's frame is the shape model's own (moved to its centre of mass) when ``shape_lmax >= 2``, since its
    spherical harmonic field (``c_lm``) is given in that frame. Otherwise it is the model's principal frame, of
    increasing moment (the body frame of a body without a field): the mesh is turned into it, and an ``attitude``
    given for the model's frame is turned with it.

    Parameters
    ----------
    shape : ShapeModel, str or Path, or None
        The shape model, or a file :func:`load_shape` reads (in km).
    semi_axes : (3,) array-like of float, optional
        Semi-axes of an ellipsoid along the body frame's axes (DU), given instead of or as well as the one fitted to the
        shape.
    du_unit : astropy unit
        The simulation's distance unit.
    ellipsoid_fit : {"inertia", "bounding"}, default "inertia"
        How the ellipsoid is fitted to the shape (:meth:`ShapeModel.ellipsoid`), when ``semi_axes`` is not given.
    shape_lmax : int, default 0
        Largest degree of the gravity field worked out from the shape (0: none).
    shape_gravity : bool, default False
        The mesh gives the body's gravity near it (:attr:`BodyShape.gravity`). Needs ``shape`` and ``shape_lmax >= 2``.
    radius : float, optional
        The body's radius (DU), to which ``c_lm`` and ``Ip`` refer. Defaults to the radius of the sphere of the shape's
        volume, or of the ellipsoid's.
    attitude : (4,) array-like of float, optional
        The attitude (body frame to inertial frame) of the shape model's frame.
    rotating : bool, default True
        The body can have an attitude (``rotation`` is on). It then gets one if none is given: the identity.

    Returns
    -------
    BodyShape
        The shape in the body frame.
    dict
        ``radius`` and ``volume`` (DU, DU**3), ``Ip``, ``c_lm`` (or None) and ``attitude`` (or None).
    """
    if shape_gravity and (shape is None or int(shape_lmax or 0) < 2):
        raise ValueError("shape_gravity needs a shape model and shape_lmax >= 2")
    if shape is not None and not isinstance(shape, ShapeModel):
        shape = load_shape(shape)
    props: dict[str, Any] = {"c_lm": None, "attitude": None}
    q_user = None if attitude is None else np.asarray(attitude, dtype=np.float64).reshape(4)
    if q_user is not None and not np.all(np.isfinite(q_user)):
        q_user = None
    if shape is not None:
        mesh = shape.to(du_unit)
        mesh = ShapeModel(mesh.vertices, mesh.faces, unit=mesh.unit, name=mesh.name).centered()
        lmax = int(shape_lmax or 0)
        if lmax >= 2:
            frame = np.eye(3)
        else:
            _, frame = mesh.principal_axes()
            mesh = mesh.rotated(frame.T)
        volume = mesh.volume
        r_ref = float(radius) if radius is not None else mesh.radius
        moments, axes = mesh.principal_axes()
        props["Ip"] = moments / (volume * r_ref**2)
        if lmax > 0:
            props["c_lm"] = mesh.c_lm(lmax, ref_radius=r_ref)
        if semi_axes is None:
            semi, eaxes = mesh.ellipsoid(ellipsoid_fit)
            eframe = _matrix_to_quat(eaxes)
        else:
            semi, eframe = np.asarray(semi_axes, dtype=np.float64), np.array([1.0, 0.0, 0.0, 0.0])
        # The attitude of the body frame: that of the model's frame, turned into the body frame
        q_frame = _matrix_to_quat(frame)
        if q_user is not None:
            props["attitude"] = _quat_mul(q_user, q_frame)
        elif rotating:
            props["attitude"] = np.array([1.0, 0.0, 0.0, 0.0])
        props["radius"] = r_ref
        props["volume"] = volume
        body = BodyShape(mesh=mesh, semi_axes=semi, ellipsoid_frame=eframe, gravity=bool(shape_gravity))
    else:
        semi = np.asarray(semi_axes, dtype=np.float64).reshape(3)
        volume = 4.0 * math.pi * float(np.prod(semi)) / 3.0
        r_ref = float(radius) if radius is not None else float(np.prod(semi)) ** (1.0 / 3.0)
        a2, b2, c2 = semi**2
        props["Ip"] = np.array([b2 + c2, a2 + c2, a2 + b2]) / (5.0 * r_ref**2)
        if q_user is not None:
            props["attitude"] = q_user / np.linalg.norm(q_user)
        elif rotating:
            props["attitude"] = np.array([1.0, 0.0, 0.0, 0.0])
        props["radius"] = r_ref
        props["volume"] = volume
        body = BodyShape(semi_axes=semi)
    return body, props


def load_shape(path: str | Path, unit: Any = "km", *, fmt: str | None = None, repair: bool = True) -> ShapeModel:
    """
    Read a shape model from a file.

    Parameters
    ----------
    path : str or Path
        The file. See :mod:`swiftest.shape` for the formats.
    unit : str or astropy unit, default "km"
        Unit of length of the file's vertices. PDS shape models are in km.
    fmt : {"obj", "ply", "stl", "off", "plate", "icq", "latlon"}, optional
        Format, if it cannot be told from the file's name and first lines. Anything else is passed to trimesh or
        meshio.
    repair : bool, default True
        Fill small holes (a missing plate or two, which conversions of archive models sometimes drop), with a warning,
        and turn the mesh outward if it is inside out.

    Returns
    -------
    ShapeModel
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"No shape model at {path}")
    fmt = (fmt or _guess_format(path)).lower()
    readers = {
        "obj": _read_obj,
        "ply": _read_ply,
        "stl": _read_stl,
        "off": _read_off,
        "plate": _read_plate,
        "icq": _read_icq,
        "latlon": _read_latlon,
    }
    v, f = readers.get(fmt, _read_generic)(path)
    v, f = _drop_unused(np.asarray(v, dtype=np.float64), np.asarray(f, dtype=np.int64))
    if repair:
        f = _fill_holes(f, name=path.name)
        if _signed_volume(v, f) < 0.0:
            f = f[:, ::-1].copy()
    shape = ShapeModel(v, f, unit=unit, name=path.name)
    shape.check()
    return shape


# Rotations


def _matrix_to_quat(m: np.ndarray) -> np.ndarray:
    """Quaternion (scalar first, q0 >= 0) of a rotation matrix."""
    m = np.asarray(m, dtype=np.float64)
    tr = np.trace(m)
    if tr > 0.0:
        s = 2.0 * math.sqrt(1.0 + tr)
        q = np.array([0.25 * s, (m[2, 1] - m[1, 2]) / s, (m[0, 2] - m[2, 0]) / s, (m[1, 0] - m[0, 1]) / s])
    elif m[0, 0] > m[1, 1] and m[0, 0] > m[2, 2]:
        s = 2.0 * math.sqrt(1.0 + m[0, 0] - m[1, 1] - m[2, 2])
        q = np.array([(m[2, 1] - m[1, 2]) / s, 0.25 * s, (m[0, 1] + m[1, 0]) / s, (m[0, 2] + m[2, 0]) / s])
    elif m[1, 1] > m[2, 2]:
        s = 2.0 * math.sqrt(1.0 + m[1, 1] - m[0, 0] - m[2, 2])
        q = np.array([(m[0, 2] - m[2, 0]) / s, (m[0, 1] + m[1, 0]) / s, 0.25 * s, (m[1, 2] + m[2, 1]) / s])
    else:
        s = 2.0 * math.sqrt(1.0 + m[2, 2] - m[0, 0] - m[1, 1])
        q = np.array([(m[1, 0] - m[0, 1]) / s, (m[0, 2] + m[2, 0]) / s, (m[1, 2] + m[2, 1]) / s, 0.25 * s])
    q /= np.linalg.norm(q)
    return -q if q[0] < 0.0 else q


def _quat_to_matrix(q: npt.ArrayLike) -> np.ndarray:
    """Rotation matrix of a quaternion (scalar first)."""
    w, x, y, z = np.asarray(q, dtype=np.float64) / np.linalg.norm(q)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
        ]
    )


def _quat_mul(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Product of two quaternions (scalar first): the rotation q followed by p."""
    p0, p1, p2, p3 = p
    q0, q1, q2, q3 = q
    r = np.array(
        [
            p0 * q0 - p1 * q1 - p2 * q2 - p3 * q3,
            p0 * q1 + p1 * q0 + p2 * q3 - p3 * q2,
            p0 * q2 - p1 * q3 + p2 * q0 + p3 * q1,
            p0 * q3 + p1 * q2 - p2 * q1 + p3 * q0,
        ]
    )
    return r / np.linalg.norm(r)


def _origin_triangle_distance(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Distance from the origin to each triangle (a, b, c), by the closest point on the triangle (Ericson 2005)."""
    p = np.zeros_like(a)
    ab, ac, ap = b - a, c - a, p - a
    d1 = np.einsum("ij,ij->i", ab, ap)
    d2 = np.einsum("ij,ij->i", ac, ap)
    bp = p - b
    d3 = np.einsum("ij,ij->i", ab, bp)
    d4 = np.einsum("ij,ij->i", ac, bp)
    cp = p - c
    d5 = np.einsum("ij,ij->i", ab, cp)
    d6 = np.einsum("ij,ij->i", ac, cp)
    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    with np.errstate(divide="ignore", invalid="ignore"):
        denom = va + vb + vc
        v = np.where(denom != 0.0, vb / denom, 0.0)
        w = np.where(denom != 0.0, vc / denom, 0.0)
        closest = a + ab * v[:, None] + ac * w[:, None]
        # Vertex and edge regions
        t_ab = np.where(d1 - d3 != 0.0, d1 / (d1 - d3), 0.0)
        t_ac = np.where(d2 - d6 != 0.0, d2 / (d2 - d6), 0.0)
        t_bc = np.where((d4 - d3) + (d5 - d6) != 0.0, (d4 - d3) / ((d4 - d3) + (d5 - d6)), 0.0)
    regions = [
        ((d1 <= 0) & (d2 <= 0), a),
        ((d3 >= 0) & (d4 <= d3), b),
        ((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + ab * t_ab[:, None]),
        ((d6 >= 0) & (d5 <= d6), c),
        ((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + ac * t_ac[:, None]),
        ((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0), b + (c - b) * t_bc[:, None]),
    ]
    done = np.zeros(len(a), dtype=bool)
    for mask, point in regions:
        sel = mask & ~done
        closest[sel] = point[sel]
        done |= sel
    return np.linalg.norm(closest, axis=1)


# Spherical harmonics of a polyhedron


def _norm(deg: int, m: int) -> float:
    return math.sqrt((2.0 - (m == 0)) * (2 * deg + 1) * math.factorial(deg - m) / math.factorial(deg + m))


def _solid_harmonic_sums(lmax: int, x: np.ndarray, y: np.ndarray, z: np.ndarray, wgt: np.ndarray) -> np.ndarray:
    """
    sum_n wgt[n] r^l Pbar_lm(cos theta) {cos, sin}(m phi) over the points, 4-pi normalized, without the Condon-Shortley
    phase. The regular solid harmonics are built as polynomials of x, y and z, with no singularity at the origin or on
    the poles, and summed as soon as each is made.
    """
    out = np.zeros((2, lmax + 1, lmax + 1))
    r2 = x * x + y * y + z * z
    re = np.ones_like(x)
    im = np.zeros_like(x)
    for m in range(lmax + 1):
        # r^l P_lm(cos theta) e^(i m phi) = (x + i y)^m Q_lm(z, r^2), unnormalized
        q_mm = float(np.prod(np.arange(1, 2 * m, 2))) if m > 0 else 1.0
        wre, wim = wgt * re, wgt * im
        qlm2 = None
        qlm1 = np.full_like(x, q_mm)
        out[0, m, m] = _norm(m, m) * (qlm1 @ wre)
        out[1, m, m] = _norm(m, m) * (qlm1 @ wim)
        for deg in range(m + 1, lmax + 1):
            if deg == m + 1:
                ql = (2 * m + 1) * z * qlm1
            else:
                ql = ((2 * deg - 1) * z * qlm1 - (deg + m - 1) * r2 * qlm2) / (deg - m)
            out[0, deg, m] = _norm(deg, m) * (ql @ wre)
            out[1, deg, m] = _norm(deg, m) * (ql @ wim)
            qlm2, qlm1 = qlm1, ql
        re, im = re * x - im * y, re * y + im * x
    return out


def _triangle_rule(order: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A collapsed Gauss-Legendre rule on the unit triangle (u, v >= 0, u + v <= 1), exact to degree ``order``."""
    n = order // 2 + 2
    xi, w = np.polynomial.legendre.leggauss(n)
    a = (1.0 + xi) / 2.0
    wa = w / 2.0
    uu, bb = np.meshgrid(a, a, indexing="ij")
    wu, wb = np.meshgrid(wa, wa, indexing="ij")
    return uu.ravel(), ((1.0 - uu) * bb).ravel(), (wu * wb * (1.0 - uu)).ravel()


# Mesh helpers


def _bounding_semi_axes(x: np.ndarray, guess: np.ndarray) -> np.ndarray:
    """
    Semi-axes of the smallest ellipsoid centred on the origin and aligned with the coordinate axes that encloses the
    points x. With u_k = 1 / a_k^2 the problem is convex: maximize sum(log u) subject to x^2 u <= 1 at every point.
    Only the points on the convex hull matter.
    """
    from scipy.optimize import minimize
    from scipy.spatial import ConvexHull

    pts = x[ConvexHull(x).vertices] if x.shape[0] > 16 else x
    sq = pts**2
    # Start inside the feasible set: the guess, enlarged until it encloses every point
    u0 = 1.0 / (guess * float(np.max(np.sqrt(np.sum((pts / guess) ** 2, axis=1))))) ** 2
    scale = u0.copy()
    res = minimize(
        lambda w: -np.sum(np.log(w)),
        np.ones(3),
        jac=lambda w: -1.0 / w,
        method="SLSQP",
        bounds=[(1e-6, None)] * 3,
        constraints=[{"type": "ineq", "fun": lambda w: 1.0 - sq @ (w * scale), "jac": lambda w: -sq * scale}],
        options={"maxiter": 500, "ftol": 1e-14},
    )
    u = (res.x if res.success else np.ones(3)) * scale
    semi = 1.0 / np.sqrt(u)
    # Make sure of the enclosure despite the solver's tolerance
    return semi * max(1.0, float(np.max(np.sqrt(np.sum((pts / semi) ** 2, axis=1)))))


def _signed_volume(v: np.ndarray, f: np.ndarray) -> float:
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


def _drop_unused(v: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Remove the vertices no face uses, such as the centre point some plate models carry."""
    used = np.unique(f)
    if used.size == v.shape[0]:
        return v, f
    remap = np.full(v.shape[0], -1, dtype=np.int64)
    remap[used] = np.arange(used.size)
    return v[used], remap[f]


def _fill_holes(f: np.ndarray, name: str = "mesh", max_loop: int = 64) -> np.ndarray:
    """
    Close small holes by fanning a triangle over each loop of boundary edges (an edge with no reverse partner). Archive
    conversions sometimes drop a plate: PSI's OBJ of Eros (ver64q) has 49151 of 49152.
    """
    directed = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    present = set(map(tuple, directed.tolist()))
    boundary = [(a, b) for a, b in directed.tolist() if (b, a) not in present]
    if not boundary:
        return f
    nxt = {b: a for a, b in boundary}
    new, seen = [], set()
    for start in list(nxt):
        if start in seen:
            continue
        loop = [start]
        seen.add(start)
        while nxt.get(loop[-1], start) != start:
            loop.append(nxt[loop[-1]])
            seen.add(loop[-1])
            if len(loop) > max_loop:
                raise ValueError(f"{name}: boundary loop longer than {max_loop} edges; the mesh has a hole, not a gap")
        for k in range(1, len(loop) - 1):
            new.append([loop[0], loop[k], loop[k + 1]])
    if not new:
        return f
    warnings.warn(f"{name}: filled {len(new)} missing face(s) in {len(boundary)}-edge hole(s)", stacklevel=3)
    return np.concatenate([f, np.array(new, dtype=np.int64)])


def _icosphere(subdivisions: int) -> tuple[np.ndarray, np.ndarray]:
    """A unit sphere: an icosahedron with each face split into 4, ``subdivisions`` times, its vertices on the sphere."""
    t = (1.0 + math.sqrt(5.0)) / 2.0
    v = [[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t],
         [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]]  # fmt: skip
    f = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6],
         [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10],
         [8, 6, 7], [9, 8, 1]]  # fmt: skip
    verts = [np.array(p, dtype=np.float64) / math.sqrt(1.0 + t * t) for p in v]
    faces = f
    for _ in range(subdivisions):
        cache: dict[tuple[int, int], int] = {}

        def middle(i: int, j: int, cache: dict[tuple[int, int], int] = cache) -> int:
            key = (min(i, j), max(i, j))
            if key not in cache:
                p = verts[i] + verts[j]
                verts.append(p / np.linalg.norm(p))
                cache[key] = len(verts) - 1
            return cache[key]

        refined = []
        for a, b, c in faces:
            ab, bc, ca = middle(a, b), middle(b, c), middle(c, a)
            refined += [[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]
        faces = refined
    return np.array(verts), np.array(faces, dtype=np.int64)


# Readers


def _guess_format(path: Path) -> str:
    name = path.name.lower()
    suffix = path.suffix.lower()
    if suffix in (".obj", ".ply", ".stl", ".off"):
        return suffix[1:]
    if "icq" in name:
        return "icq"
    if suffix in (".tab", ".plt", ".txt", ".dat", ".wrl") or suffix == "":
        first = [ln.split() for ln in _head(path, 2)]
        if not first:
            raise ValueError(f"{path}: empty file")
        if first[0][0].lower() in ("v", "f"):
            return "obj"
        if len(first[0]) == 1:
            return "plate"
        if len(first[0]) == 3:
            return "latlon"
        return "plate"
    return "generic"


def _head(path: Path, n: int) -> list[str]:
    out = []
    with Path(path).open(errors="replace") as fh:
        for ln in fh:
            if ln.strip() and not ln.lstrip().startswith("#"):
                out.append(ln)
                if len(out) == n:
                    break
    return out


def _polygons_to_triangles(polys: list[list[int]]) -> np.ndarray:
    tri = []
    for p in polys:
        for k in range(1, len(p) - 1):
            tri.append([p[0], p[k], p[k + 1]])
    return np.array(tri, dtype=np.int64)


def _read_obj(path: Path) -> tuple[np.ndarray, np.ndarray]:
    verts, polys = [], []
    with Path(path).open(errors="replace") as fh:
        for ln in fh:
            tok = ln.split()
            if not tok:
                continue
            if tok[0] == "v":
                verts.append([float(x) for x in tok[1:4]])
            elif tok[0] == "f":
                idx = [int(t.split("/")[0]) for t in tok[1:]]
                polys.append([i - 1 if i > 0 else len(verts) + i for i in idx])
    return np.array(verts), _polygons_to_triangles(polys)


def _read_off(path: Path) -> tuple[np.ndarray, np.ndarray]:
    with Path(path).open(errors="replace") as fh:
        lines = [ln.split("#")[0].split() for ln in fh]
    lines = [t for t in lines if t]
    head = lines[0]
    start = 1
    if head[0].upper().endswith("OFF"):
        if len(head) > 1:
            counts = head[1:]
        else:
            counts = lines[1]
            start = 2
    else:
        counts = head
    nv, nf = int(counts[0]), int(counts[1])
    v = np.array([[float(x) for x in t[:3]] for t in lines[start : start + nv]])
    polys = [[int(x) for x in t[1 : 1 + int(t[0])]] for t in lines[start + nv : start + nv + nf]]
    return v, _polygons_to_triangles(polys)


_PLY_TYPES = {
    "char": "i1", "int8": "i1", "uchar": "u1", "uint8": "u1", "short": "i2", "int16": "i2", "ushort": "u2",
    "uint16": "u2", "int": "i4", "int32": "i4", "uint": "u4", "uint32": "u4", "float": "f4", "float32": "f4",
    "double": "f8", "float64": "f8",
}  # fmt: skip


def _read_ply(path: Path) -> tuple[np.ndarray, np.ndarray]:
    with Path(path).open("rb") as fh:
        if fh.readline().strip() != b"ply":
            raise ValueError(f"{path}: not a PLY file")
        fmt = None
        elements: list[list[Any]] = []
        while True:
            ln = fh.readline()
            if not ln:
                raise ValueError(f"{path}: PLY header has no end_header")
            tok = ln.decode("ascii", errors="replace").split()
            if not tok:
                continue
            if tok[0] == "format":
                fmt = tok[1]
            elif tok[0] == "element":
                elements.append([tok[1], int(tok[2]), []])
            elif tok[0] == "property":
                elements[-1][2].append(tok[1:])
            elif tok[0] == "end_header":
                break
        body = fh.read()
    verts = faces = None
    if fmt == "ascii":
        rows = iter(body.decode("ascii", errors="replace").split("\n"))
        for name, count, props in elements:
            data = []
            for _ in range(count):
                tok = next(rows).split()
                while not tok:
                    tok = next(rows).split()
                data.append(tok)
            if name == "vertex":
                names = [p[-1] for p in props]
                cols = [names.index(k) for k in ("x", "y", "z")]
                verts = np.array([[float(t[c]) for c in cols] for t in data])
            elif name == "face":
                faces = _polygons_to_triangles([[int(x) for x in t[1 : 1 + int(t[0])]] for t in data])
        return verts, faces
    endian = "<" if fmt == "binary_little_endian" else ">"
    pos = 0
    for name, count, props in elements:
        if all(p[0] != "list" for p in props):
            dtype = np.dtype([(p[1], endian + _PLY_TYPES[p[0]]) for p in props])
            arr = np.frombuffer(body, dtype=dtype, count=count, offset=pos)
            pos += dtype.itemsize * count
            if name == "vertex":
                verts = np.stack([arr["x"], arr["y"], arr["z"]], axis=1).astype(np.float64)
            continue
        # A list property (the face's vertex indices): read row by row
        polys = []
        for _ in range(count):
            row = []
            for p in props:
                if p[0] == "list":
                    ct = np.dtype(endian + _PLY_TYPES[p[1]])
                    it = np.dtype(endian + _PLY_TYPES[p[2]])
                    n = int(np.frombuffer(body, dtype=ct, count=1, offset=pos)[0])
                    pos += ct.itemsize
                    row = np.frombuffer(body, dtype=it, count=n, offset=pos).tolist()
                    pos += it.itemsize * n
                else:
                    pos += np.dtype(_PLY_TYPES[p[0]]).itemsize
            polys.append(row)
        if name == "face":
            faces = _polygons_to_triangles(polys)
    if verts is None or faces is None:
        raise ValueError(f"{path}: PLY file without vertex and face elements")
    return verts, faces


def _read_stl(path: Path) -> tuple[np.ndarray, np.ndarray]:
    data = path.read_bytes()
    if data[:5].lower() == b"solid" and b"facet" in data[:1024]:
        pts = [
            [float(x) for x in ln.split()[1:4]]
            for ln in data.decode("ascii", errors="replace").splitlines()
            if ln.strip().startswith("vertex")
        ]
        tri = np.array(pts).reshape(-1, 3, 3)
    else:
        n = int(np.frombuffer(data, dtype="<u4", count=1, offset=80)[0])
        rec = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("attr", "<u2")])
        tri = np.frombuffer(data, dtype=rec, count=n, offset=84)["v"].astype(np.float64)
    # STL repeats each vertex in every face that uses it: merge them by position
    pts = tri.reshape(-1, 3)
    uniq, inverse = np.unique(pts, axis=0, return_inverse=True)
    return uniq, inverse.reshape(-1, 3).astype(np.int64)


def _read_plate(path: Path) -> tuple[np.ndarray, np.ndarray]:
    with Path(path).open(errors="replace") as fh:
        toks = [ln.split() for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    if toks[0][0].lower() in ("v", "f"):
        return _read_obj(path)
    nv = int(toks[0][0])
    v = np.array([[float(x) for x in t[-3:]] for t in toks[1 : 1 + nv]])
    nf = int(toks[1 + nv][0])
    f = np.array([[int(x) for x in t[-3:]] for t in toks[2 + nv : 2 + nv + nf]], dtype=np.int64)
    # Plates count their vertices from 1
    return v, f - 1


def _read_icq(path: Path) -> tuple[np.ndarray, np.ndarray]:
    with Path(path).open() as fh:
        q = int(fh.readline().split()[0])
    data = np.loadtxt(path, skiprows=1)
    n = q + 1
    pts = data.reshape(6, n, n, 3).reshape(-1, 3)
    # The six faces of the cube share their edges: merge those vertices by position
    _, uniq, inverse = np.unique(np.round(pts, 9), axis=0, return_index=True, return_inverse=True)
    idx = inverse.reshape(6, n, n)
    faces = []
    for k in range(6):
        a, b, c, d = idx[k, :-1, :-1], idx[k, :-1, 1:], idx[k, 1:, 1:], idx[k, 1:, :-1]
        faces.append(np.stack([a, b, c], -1).reshape(-1, 3))
        faces.append(np.stack([a, c, d], -1).reshape(-1, 3))
    f = np.concatenate(faces)
    f = f[(f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 0] != f[:, 2])]
    return pts[uniq], f


def _read_latlon(path: Path) -> tuple[np.ndarray, np.ndarray]:
    d = np.loadtxt(path)
    lat, lon, r = d[:, 0], d[:, 1], d[:, 2]
    lats = np.unique(lat)[::-1]
    lons = np.unique(lon)
    grid = np.full((lats.size, lons.size), np.nan)
    il = {val: i for i, val in enumerate(lats)}
    jl = {val: j for j, val in enumerate(lons)}
    for a, b, c in zip(lat, lon, r, strict=True):
        grid[il[a], jl[b]] = c
    if np.isclose(lons[-1] - lons[0], 360.0):
        grid, lons = grid[:, :-1], lons[:-1]
    if np.isnan(grid).any():
        raise ValueError(f"{path}: the radius grid has gaps")
    return _latlon_grid_to_mesh(grid, lats, lons)


def _latlon_grid_to_mesh(grid: np.ndarray, lats_deg: np.ndarray, lons_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """A closed mesh from a radius grid r[lat, lon], latitudes descending. A pole row becomes one vertex; a grid
    without poles is closed with a vertex at each end.
    """
    lat = np.radians(lats_deg)
    lon = np.radians(lons_deg)
    nlat, nlon = grid.shape
    verts: list[list[float]] = []
    rows = []
    for i in range(nlat):
        if abs(abs(lats_deg[i]) - 90.0) < 1e-9:
            rows.append([len(verts)] * nlon)
            verts.append([0.0, 0.0, math.copysign(float(np.mean(grid[i])), lats_deg[i])])
            continue
        row = []
        for j in range(nlon):
            r = grid[i, j]
            row.append(len(verts))
            verts.append([r * np.cos(lat[i]) * np.cos(lon[j]), r * np.cos(lat[i]) * np.sin(lon[j]), r * np.sin(lat[i])])
        rows.append(row)
    rows_arr = np.array(rows)
    faces = []
    for i in range(nlat - 1):
        for j in range(nlon):
            a, b = rows_arr[i, j], rows_arr[i, (j + 1) % nlon]
            c, d = rows_arr[i + 1, (j + 1) % nlon], rows_arr[i + 1, j]
            for tri in ((a, d, c), (a, c, b)):
                if len(set(tri)) == 3:
                    faces.append(tri)
    # Cap a grid that stops short of a pole with a fan to a vertex on the axis
    for i, sign in ((0, 1.0), (nlat - 1, -1.0)):
        if abs(abs(lats_deg[i]) - 90.0) >= 1e-9:
            apex = len(verts)
            verts.append([0.0, 0.0, sign * float(np.mean(grid[i]))])
            for j in range(nlon):
                a, b = rows_arr[i, j], rows_arr[i, (j + 1) % nlon]
                faces.append((apex, a, b) if sign > 0 else (apex, b, a))
    return np.array(verts, dtype=np.float64), np.array(faces, dtype=np.int64)


def _read_generic(path: Path) -> tuple[np.ndarray, np.ndarray]:
    try:
        import trimesh
    except ModuleNotFoundError:
        trimesh = None
    if trimesh is not None:
        mesh = trimesh.load(path, force="mesh", process=True)
        return np.asarray(mesh.vertices, dtype=np.float64), np.asarray(mesh.faces, dtype=np.int64)
    try:
        import meshio
    except ModuleNotFoundError as exc:
        raise ValueError(f"{path}: unknown shape model format. Install trimesh or meshio to read it, or pass fmt=.") from exc
    mesh = meshio.read(path)
    tri = mesh.cells_dict.get("triangle")
    if tri is None:
        raise ValueError(f"{path}: no triangle cells")
    return np.asarray(mesh.points, dtype=np.float64), np.asarray(tri, dtype=np.int64)
