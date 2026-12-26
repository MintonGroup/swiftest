"""
Swiftest's methods on xarray objects, as the ``swiftest`` accessor of every ``xarray.Dataset`` and ``xarray.DataArray``.

.. code-block:: python

    elements = sim.init_cond.swiftest.xv2el()
    speed = ds["vh"].swiftest.magnitude()

The methods return new objects and leave the one they are called on unchanged. ``SwiftestDataset`` and
``SwiftestDataArray``, the subclasses that held these methods before, are deprecated.
"""

from __future__ import annotations

import numpy as np
import xarray as xr
from scipy.spatial.transform import Rotation as R  # noqa: N817

from . import _warn
from .constants import CB_TYPE_NAME
from .orientation import principal_axes_from_attitude, rotation_from_attitude
from .tool import _SPIN_ELEMENT_NAMES, _angular_momentum_direction, _spin_elements


def _index_dim(ds: xr.Dataset) -> str:
    """The body dimension of a dataset: ``id`` or ``name``."""
    if "id" in ds.dims:
        return "id"
    if "name" in ds.dims:
        return "name"
    raise ValueError("Dataset must have an 'id' or 'name' dimension")


def _attitude_rotation(da: xr.DataArray) -> R:
    """The SciPy rotation of an attitude DataArray with at most one dimension besides ``quaternion``."""
    if "quaternion" not in da.dims:
        raise ValueError("DataArray must have a 'quaternion' dimension")
    other = [d for d in da.dims if d != "quaternion"]
    if len(other) > 1:
        raise ValueError(
            f"A rotation needs at most one dimension besides 'quaternion', not {other}: select one body or one time first"
        )
    return rotation_from_attitude(da.transpose(*other, "quaternion").values)


def _attitude_principal_axes(da: xr.DataArray) -> xr.DataArray:
    """The principal axes of an attitude DataArray, with dimensions (..., axis, space)."""
    if "quaternion" not in da.dims:
        raise ValueError("DataArray must have a 'quaternion' dimension")
    axes = xr.apply_ufunc(
        principal_axes_from_attitude,
        da,
        input_core_dims=[["quaternion"]],
        output_core_dims=[["axis", "space"]],
        dask="parallelized",
        output_dtypes=[np.float64],
        dask_gufunc_kwargs={"output_sizes": {"axis": 3, "space": 3}},
    )
    return axes.assign_coords(axis=["x", "y", "z"], space=["x", "y", "z"]).rename("principal_axes")


@xr.register_dataarray_accessor("swiftest")
class SwiftestDataArrayAccessor:
    """Swiftest's methods on an ``xarray.DataArray``, as ``da.swiftest``."""

    def __init__(self, da: xr.DataArray):
        self._obj = da

    def magnitude(self, name: str | None = None) -> xr.DataArray:
        """
        Computes the magnitude of a vector quantity. Note: The DataArray must have the "space" dimension.

        Parameters
        ----------
        name : str, optional
            Name of the new DataArray. By default, the string "_mag" is appended to the original name.

        Returns
        -------
        mag : xarray.DataArray
            DataArray containing the magnitude of the vector quantity
        """
        da = self._obj
        dim = "space"
        if dim not in da.dims:
            raise ValueError(f"Dimension {dim} not found in DataArray")
        if name is None and isinstance(da.name, str):
            name = da.name + "_mag"
        mag = xr.apply_ufunc(np.linalg.norm, da, input_core_dims=[[dim]], kwargs={"axis": -1}, dask="allowed")
        return mag.rename(name)

    def rotation(self) -> R:
        """
        The SciPy rotation of an attitude DataArray, from the body frame to the inertial frame.

        The DataArray must have the ``quaternion`` dimension and at most one other, such as ``time`` for one body or
        ``name`` at one time. Swiftest stores quaternions scalar first; this does the reordering SciPy needs.

        Returns
        -------
        scipy.spatial.transform.Rotation
            One rotation, or a stack along the other dimension.

        Raises
        ------
        ValueError
            If an attitude is not finite (the body has none).
        """
        return _attitude_rotation(self._obj)

    def principal_axes(self) -> xr.DataArray:
        """
        A body's principal axes in the inertial frame, from an attitude DataArray.

        Returns
        -------
        xarray.DataArray
            The axes with the dimensions of the attitude, ``quaternion`` replaced by ``axis`` and ``space``:
            ``axes.sel(axis="z")`` is the body's z axis as an inertial vector. Bodies without an attitude give NaN.
        """
        return _attitude_principal_axes(self._obj)

    def rotate(self, rotation: R) -> xr.DataArray:
        """
        Rotates a vector quantity. The DataArray must have the "space" dimension.

        Parameters
        ----------
        rotation : scipy.spatial.transform.Rotation
            The rotation to apply. A stack of rotations is applied in sequence, the first one first.

        Returns
        -------
        xarray.DataArray
            The rotated vectors
        """
        da = self._obj
        if "space" not in da.dims:
            raise ValueError("DataArray must have a 'space' dimension")

        if not rotation.single:
            # A stack of rotations is applied in sequence: compose it into one rotation, the first one applied first
            composite = rotation[0]
            for single_rotation in rotation[1:]:
                composite = single_rotation * composite
            rotation = composite

        def apply_rotation(vector, rotation):
            return rotation.apply(vector)

        return xr.apply_ufunc(
            apply_rotation,
            da,
            kwargs={"rotation": rotation},
            input_core_dims=[["space"]],
            output_core_dims=[["space"]],
            vectorize=True,
            dask="parallelized",
            output_dtypes=[da.dtype],
        )


@xr.register_dataset_accessor("swiftest")
class SwiftestDatasetAccessor:
    """Swiftest's methods on an ``xarray.Dataset``, as ``ds.swiftest``."""

    def __init__(self, ds: xr.Dataset):
        self._obj = ds

    def rotation(self) -> R:
        """
        The SciPy rotation of the dataset's ``attitude``, from the body frame to the inertial frame.

        See :meth:`SwiftestDataArrayAccessor.rotation`; select one body or one time first.
        """
        return _attitude_rotation(self._require_attitude())

    def principal_axes(self) -> xr.DataArray:
        """
        The bodies' principal axes in the inertial frame, from the dataset's ``attitude``.

        See :meth:`SwiftestDataArrayAccessor.principal_axes`.
        """
        return _attitude_principal_axes(self._require_attitude())

    def _require_attitude(self) -> xr.DataArray:
        if "attitude" not in self._obj:
            raise ValueError("The dataset has no 'attitude': no body in it was given one")
        return self._obj["attitude"]

    def rotate(self, rotvec=None, pole=None, skip_vars=("space", "Ip")):
        """
        Rotates the coordinate system such that the z-axis is aligned with an input pole.  The new pole is defined by the input vector.

        All variables that have the "space" dimension are rotated, except for those passed to the skip_vars parameter.
        The dataset itself is not changed: like other xarray methods, this returns a new dataset.

        Parameters
        ----------
        rotvec: (N,3) or (3,) float array
            Rotation vector, or a stack of N rotation vectors applied in sequence, the first one first
        pole : (3) float array
            New pole vector
        skip_vars : list of str, optional
            List of variable names to skip. The default is ['space','Ip'].

        Returns
        -------
        ds : xarray.Dataset
            A new dataset with the rotation applied to all variables with the "space" dimension

        Notes
        -----
        You can pass either rotvec or pole, but not both. If both, or none, are passed, the function will raise an exception.
        """
        if rotvec is not None and pole is not None:
            raise ValueError("You can only pass either rotvec or pole, but not both")
        if rotvec is None and pole is None:
            raise ValueError("You must pass either rotvec or pole")

        if "space" not in self._obj.dims:
            raise ValueError("Dataset must have a 'space' dimension")

        # Verify that the new pole is a 3-element array
        if pole is not None:
            if len(pole) != 3:
                raise ValueError("Pole vector must be a 3-element array")

            # Normalize the new pole vector to ensure it is a unit vector
            pole_mag = np.linalg.norm(pole)
            unit_pole = pole / pole_mag

            # Define the original and target vectors
            # The smallest rotation that takes the pole to the z-axis: about pole x z, by the angle between them.
            # (Built here rather than with Rotation.align_vectors, whose answer for one pair of vectors depends on
            # the SciPy version.)
            axis = np.cross(unit_pole, [0.0, 0.0, 1.0])
            sin_angle = np.linalg.norm(axis)
            angle = np.arctan2(sin_angle, unit_pole[2])
            if sin_angle > 0.0:
                rotvec = R.from_rotvec(axis / sin_angle * angle)
            else:  # the pole is already along +z (no rotation) or -z (half a turn about x)
                rotvec = R.from_rotvec([angle, 0.0, 0.0])
        elif rotvec is not None:
            rotvec = np.asarray(rotvec)
            if (rotvec.shape[-1]) != 3:
                raise ValueError("Rotation vector must be a 3-element array")

            rotvec = R.from_rotvec(rotvec)

        # Rotate a copy, so that the caller's dataset is left unchanged
        ds = self._obj.copy()
        for var in self._obj.variables:
            if "space" in self._obj[var].dims and var not in skip_vars:
                ds[var] = self._obj[var].swiftest.rotate(rotvec)

        return ds

    def to_units(
        self,
        MU: str | None = None,
        DU: str | None = None,
        TU: str | None = None,
        MU2KG: float | None = None,
        DU2M: float | None = None,
        TU2S: float | None = None,
    ) -> xr.Dataset:
        """
        Return a copy of the dataset with every quantity converted to other units. The dataset is not changed.

        The dataset must record its units, as the datasets a :class:`~swiftest.Simulation` hands out do
        (``sim.init_cond``, ``sim.to_xarray()``). Units not given are kept.

        Parameters
        ----------
        MU, DU, TU : str, astropy unit or Quantity, optional
            The mass, distance and time units, by name as for :meth:`~swiftest.Simulation.set_unit_system`.
        MU2KG, DU2M, TU2S : float, optional
            The units as conversion factors to SI. Give either the name or the factor of a unit, not both.

        Returns
        -------
        xarray.Dataset
            The converted copy, recording its new units.

        Raises
        ------
        ValueError
            If the dataset does not record its units, a unit is not recognized, or a variable's units are not known.
        """
        from . import units

        ds = self._obj
        old = units.system_of(ds)
        factors, names = {}, []
        for kind, key, unit, factor, label in (
            ("mass", "MU2KG", MU, MU2KG, "MU"),
            ("distance", "DU2M", DU, DU2M, "DU"),
            ("time", "TU2S", TU, TU2S, "TU"),
        ):
            if unit is not None and factor is not None:
                raise ValueError(f"Give either {label} or {key}, not both")
            if unit is not None:
                name, factors[key] = units.parse_unit(kind, unit)
            elif factor is not None:
                factors[key] = float(factor)
                name = units.name_for_factor(kind, factor) or label
            else:
                factors[key] = float(getattr(old, key))
                name = ds.attrs.get(f"{label}_name", label)
            names.append(name)
        new = units.UnitSystem(**factors)
        return units.annotate(units.convert_dataset(ds, old, new), new, (names[0], names[1], names[2]))

    def spin_elements(self) -> xr.Dataset:
        """
        Compute the spin elements from the current state of each body.

        Returns
        -------
        xarray.Dataset
            The obliquity and precession angle in degrees and rotation period in
            simulation time units. Obliquity is the angle between the spin axis
            and the orbit normal. Precession angle is measured in the orbital
            plane from the ascending node toward the direction of motion. For
            coplanar orbits, the simulation's positive x axis is the origin.
            Undefined quantities are NaN.

        Notes
        -----
        The two angles are undefined for a central body or a zero spin. The
        precession angle is also undefined when the spin is parallel or
        antiparallel to the orbit normal.
        """
        ds = self._obj
        h = None
        if "rh" in ds and "vh" in ds:
            h = xr.apply_ufunc(
                np.cross,
                ds["rh"],
                ds["vh"],
                input_core_dims=[["space"], ["space"]],
                output_core_dims=[["space"]],
                dask="parallelized",
                output_dtypes=[float],
            )
        if "inc" in ds and "capom" in ds:
            normal = xr.apply_ufunc(
                _angular_momentum_direction,
                ds["inc"],
                ds["capom"],
                output_core_dims=[["space"]],
                dask="parallelized",
                output_dtypes=[float],
                dask_gufunc_kwargs={"output_sizes": {"space": 3}},
            ).assign_coords(space=["x", "y", "z"])
            h = normal if h is None else h.where(np.isfinite(h).all("space"), normal)
        if h is None:
            if "rot" not in ds:
                raise ValueError("Spin elements require orbital states or rotation vectors")
            h = xr.full_like(ds["rot"], np.nan, dtype=float)

        if "particle_type" in ds:
            h = h.where(ds["particle_type"] != CB_TYPE_NAME)
        rot = ds["rot"] if "rot" in ds else xr.full_like(h, np.nan, dtype=float)
        elements = xr.apply_ufunc(
            _spin_elements,
            h,
            rot,
            input_core_dims=[["space"], ["space"]],
            output_core_dims=[[], [], []],
            dask="parallelized",
            output_dtypes=[float, float, float],
        )
        result = xr.Dataset(data_vars=dict(zip(_SPIN_ELEMENT_NAMES, elements, strict=True)))
        result["obliquity"].attrs["units"] = "degree"
        result["precession_angle"].attrs["units"] = "degree"
        result["rotation_period"].attrs["units"] = "TU"
        return result

    def el2xv(self, GMcb: xr.DataArray | float | None = None) -> xr.Dataset:
        """
        Converts a Dataset's orbital elements to Cartesian state vectors. The DataArray must have the appropriate dimensions for orbital elements.

        Parameters
        ----------
        GMcb : xr.DataArray or float
            Gravitational parameter of the central body

        Returns
        -------
        xarray.Dataset
            Dataset containing the computed state vectors (position 'rh' and velocity 'vh').
        """
        ds = self._obj
        from .core import el2xv, xv2el

        if "space" not in ds.dims:
            raise ValueError("Dataset must have a 'space' dimension")

        required_vars = ["a", "e", "inc", "capom", "omega", "capm"]
        for var in required_vars:
            if var not in ds.variables:
                raise ValueError(f"Dataset must have '{var}' variables")

        index_dim = _index_dim(ds)

        if GMcb is None:
            if "Gmass" not in ds:
                raise ValueError("Dataset must have a 'Gmass' variable for the central body")
            if "particle_type" in ds.variables:
                gmcb_da: xr.DataArray = ds["Gmass"].where(ds["particle_type"] == CB_TYPE_NAME, drop=True)
            else:
                gmcb_da = ds["Gmass"].where(ds["id"] == 0, drop=True)
            if gmcb_da.size != 1:
                raise ValueError("Dataset must have a single central body")
        elif isinstance(GMcb, xr.DataArray):
            gmcb_da = GMcb
        else:
            gmcb_da = xr.DataArray(data=GMcb)

        if "id" in gmcb_da.dims:
            gmcb_da = gmcb_da.isel(id=0)
        elif "name" in gmcb_da.dims:
            gmcb_da = gmcb_da.isel(name=0)

        for dim in ds.a.dims:
            if dim not in gmcb_da.dims:
                gmcb_da = gmcb_da.expand_dims(dim={dim: ds[dim]})

        if "Gmass" in ds:
            mu = xr.where(ds["Gmass"] > 0.0, gmcb_da + ds["Gmass"], gmcb_da)
        else:
            mu = gmcb_da

        # Prepare the orbital elements for the function call
        a = ds["a"].astype(np.float64)
        e = ds["e"].astype(np.float64)
        inc = ds["inc"].astype(np.float64)
        capom = ds["capom"].astype(np.float64)
        omega = ds["omega"].astype(np.float64)
        capm = ds["capm"].astype(np.float64)
        mu = mu.astype(np.float64)

        # Use apply_ufunc to convert orbital elements back to state vectors
        rh, vh = xr.apply_ufunc(
            el2xv,  # Function to apply
            mu,
            a,
            e,
            inc,
            capom,
            omega,
            capm,  # Inputs
            input_core_dims=[
                [index_dim],
                [index_dim],
                [index_dim],
                [index_dim],
                [index_dim],
                [index_dim],
                [index_dim],
            ],  # Core dimensions for each input
            output_core_dims=[
                [index_dim, "space"],
                [index_dim, "space"],
            ],  # Core dimensions for outputs (position and velocity vectors)
            vectorize=True,  # Automatically vectorize over non-core dimensions
            dask="parallelized",  # Enable parallelized computation for Dask arrays, if applicable
            output_dtypes=[np.float64, np.float64],  # Expected data types for outputs
        )

        # Compute the remaining orbital elements (varpi, lam, f, cape, capf) from the resulting state vectors. The anomalies
        # need a Kepler solve, and the Fortran core is the one place that has one, so this goes through xv2el.
        _, _, _, _, _, _, varpi, lam, f, cape, capf = xr.apply_ufunc(
            xv2el,
            mu,
            rh,
            vh,
            input_core_dims=[[index_dim], [index_dim, "space"], [index_dim, "space"]],
            output_core_dims=[[index_dim]] * 11,
            vectorize=True,
            dask="parallelized",
            output_dtypes=[np.float64] * 11,
        )

        # Create a new Dataset with the state vectors and derived angular elements
        new_vars = {"rh": rh, "vh": vh, "varpi": varpi, "lam": lam, "f": f, "cape": cape, "capf": capf}
        dataset = xr.Dataset(new_vars)
        if "name" in dataset.variables:
            dataset = dataset.drop_vars("name")
        dsnew = xr.merge([dataset, ds], compat="override", join="outer")

        return dsnew

    def xv2el(self, GMcb: xr.DataArray | float | None = None) -> xr.Dataset:
        """
        Converts A Dataset's Cartesian state vectors to orbital elements. The DataArray must have the "space" dimension.

        Parameters
        ----------
        GMcb : xr.DataArray or float
            Gravitational parameter of the central body

        Returns
        -------
        xarray.Dataset
            Dataset containing the computed orbital elements.
        """
        ds = self._obj
        from .core import xv2el

        if "space" not in ds.dims:
            raise ValueError("Dataset must have a 'space' dimension")
        if "rh" not in ds.variables or "vh" not in ds.variables:
            raise ValueError("Dataset must have 'rh' and 'vh' variables")

        index_dim = _index_dim(ds)

        if GMcb is None:
            if "Gmass" not in ds:
                raise ValueError("Dataset must have a 'Gmass' variable for the central body")
            if "particle_type" in ds.variables:
                gmcb_da: xr.DataArray = ds["Gmass"].where(ds["particle_type"] == CB_TYPE_NAME, drop=True)
            else:
                gmcb_da = ds["Gmass"].where(ds["id"] == 0, drop=True)
            if (gmcb_da.isel(time=0) if "time" in gmcb_da.dims else gmcb_da).size != 1:
                raise ValueError("Dataset must have a single central body")
        elif isinstance(GMcb, xr.DataArray):
            gmcb_da = GMcb
        else:
            gmcb_da = xr.DataArray(data=GMcb)

        if "id" in gmcb_da.dims:
            gmcb_da = gmcb_da.isel(id=0)
        elif "name" in gmcb_da.dims:
            gmcb_da = gmcb_da.isel(name=0)

        for dim in ds.rh.dims:
            if dim not in gmcb_da.dims and dim not in ["space"]:
                gmcb_da = gmcb_da.expand_dims(dim={dim: ds[dim]})

        if "Gmass" in ds:
            mu = xr.where(ds["Gmass"] > 0.0, gmcb_da + ds["Gmass"], gmcb_da)
        else:
            mu = gmcb_da

        # Prepare the cartesian state vectors for the function call
        rh = ds["rh"].astype(np.float64)
        vh = ds["vh"].astype(np.float64)
        mu = mu.astype(np.float64)

        result = xr.apply_ufunc(
            xv2el,
            mu,
            rh,
            vh,
            input_core_dims=[[index_dim], [index_dim, "space"], [index_dim, "space"]],
            output_core_dims=[[index_dim]] * 11,
            vectorize=True,
            dask="parallelized",
            output_dtypes=[np.float64] * 11,
        )

        varnames = ["a", "e", "inc", "capom", "omega", "capm", "varpi", "lam", "f", "cape", "capf"]
        dataset = xr.Dataset({var: result[i] for i, var in enumerate(varnames)})
        if "name" in dataset.variables:
            dataset = dataset.drop_vars("name")
        dsnew = xr.merge([dataset, ds], compat="override", join="outer")

        return dsnew

    def h2b(self) -> xr.Dataset:
        """
        Convert heliocentric state vectors (``rh``, ``vh``) to barycentric state vectors (``rb``, ``vb``)
        using the Fortran coordinate conversion bindings.

        Returns
        -------
        xarray.Dataset
            Dataset with ``rb`` and ``vb`` variables added/updated.
        """
        ds = self._obj
        from .core import h2b

        if "space" not in ds.dims:
            raise ValueError("Dataset must have a 'space' dimension")
        if "rh" not in ds.variables or "vh" not in ds.variables:
            raise ValueError("Dataset must have 'rh' and 'vh' variables")
        if "Gmass" not in ds.variables:
            raise ValueError("Dataset must have a 'Gmass' variable")

        index_dim = _index_dim(ds)

        gmass = ds["Gmass"].astype(np.float64)
        rh = ds["rh"].astype(np.float64)
        vh = ds["vh"].astype(np.float64)

        # In Arrow-loaded datasets the central body may have NaN in rh/vh; by definition
        # the central body sits at the heliocentric origin (rh = 0, vh = 0).
        cb_mask = None
        if "particle_type" in ds.variables:
            pt = ds["particle_type"]
            if "time" in pt.dims:
                pt = pt.isel(time=0)
            cb_mask = pt == CB_TYPE_NAME
        elif "id" in ds.variables:
            cb_mask = ds["id"] == 0
        if cb_mask is not None:
            rh = xr.where(cb_mask & np.isnan(rh), 0.0, rh)
            vh = xr.where(cb_mask & np.isnan(vh), 0.0, vh)

        rb, vb = xr.apply_ufunc(
            h2b,
            gmass,
            rh,
            vh,
            input_core_dims=[[index_dim], [index_dim, "space"], [index_dim, "space"]],
            output_core_dims=[[index_dim, "space"], [index_dim, "space"]],
            vectorize=True,
            dask="parallelized",
            output_dtypes=[np.float64, np.float64],
        )

        dataset = xr.Dataset({"rb": rb, "vb": vb})
        if "name" in dataset.variables:
            dataset = dataset.drop_vars("name")
        dsnew = xr.merge([dataset, ds], compat="override", join="outer")
        return dsnew

    def b2h(self) -> xr.Dataset:
        """
        Convert barycentric state vectors (``rb``, ``vb``) to heliocentric state vectors (``rh``, ``vh``)
        using the Fortran coordinate conversion bindings.

        Returns
        -------
        xarray.Dataset
            Dataset with ``rh`` and ``vh`` variables added/updated.
        """
        ds = self._obj
        from .core import b2h

        if "space" not in ds.dims:
            raise ValueError("Dataset must have a 'space' dimension")
        if "rb" not in ds.variables or "vb" not in ds.variables:
            raise ValueError("Dataset must have 'rb' and 'vb' variables")

        index_dim = _index_dim(ds)

        # Locate the central body index (id == 0, or particle_type == Central Body, or fallback 0)
        cb_idx = 0
        if "particle_type" in ds.variables:
            pt = ds["particle_type"]
            if "time" in pt.dims:
                pt = pt.isel(time=0)
            matches = np.flatnonzero(pt.values == CB_TYPE_NAME)
            if matches.size > 0:
                cb_idx = int(matches[0])
        elif "id" in ds.variables:
            ids = ds["id"].values
            matches = np.flatnonzero(ids == 0)
            if matches.size > 0:
                cb_idx = int(matches[0])

        rb = ds["rb"].astype(np.float64)
        vb = ds["vb"].astype(np.float64)

        rh, vh = xr.apply_ufunc(
            b2h,
            rb,
            vb,
            kwargs={"cb_index": cb_idx},
            input_core_dims=[[index_dim, "space"], [index_dim, "space"]],
            output_core_dims=[[index_dim, "space"], [index_dim, "space"]],
            vectorize=True,
            dask="parallelized",
            output_dtypes=[np.float64, np.float64],
        )

        dataset = xr.Dataset({"rh": rh, "vh": vh})
        if "name" in dataset.variables:
            dataset = dataset.drop_vars("name")
        dsnew = xr.merge([dataset, ds], compat="override", join="outer")
        return dsnew


def _deprecated(old: str, new: str) -> None:
    _warn.warn(f"{old} is deprecated: use {new}", DeprecationWarning)


class SwiftestDataArray(xr.DataArray):
    """
    Deprecated: an ``xarray.DataArray`` with Swiftest's methods. Use a plain ``xarray.DataArray`` and its ``swiftest``
    accessor (``da.swiftest.magnitude()``) instead.
    """

    __slots__ = ()

    def to_dataset(self, *args, **kwargs) -> SwiftestDataset:
        return SwiftestDataset(super().to_dataset(*args, **kwargs))

    def magnitude(self, name: str | None = None) -> SwiftestDataArray:
        """Deprecated: use ``da.swiftest.magnitude()``."""
        _deprecated("SwiftestDataArray.magnitude()", "da.swiftest.magnitude()")
        return SwiftestDataArray(self.swiftest.magnitude(name))

    def rotate(self, rotation: R) -> SwiftestDataArray:
        """Deprecated: use ``da.swiftest.rotate()``."""
        _deprecated("SwiftestDataArray.rotate()", "da.swiftest.rotate()")
        return SwiftestDataArray(self.swiftest.rotate(rotation))


class SwiftestDataset(xr.Dataset):
    """
    Deprecated: an ``xarray.Dataset`` with Swiftest's methods. Use a plain ``xarray.Dataset`` and its ``swiftest``
    accessor (``ds.swiftest.xv2el()``) instead.

    The datasets a :class:`~swiftest.Simulation` holds are still of this class for the deprecation period, so that code
    calling the old methods on them keeps working, with a warning. Its variables come out as
    :class:`SwiftestDataArray` for the same reason.
    """

    __slots__ = ()

    def __init__(self, ds: xr.Dataset | None = None, **kwargs):
        if ds is not None and isinstance(ds, xr.Dataset):
            super().__init__(data_vars=ds.data_vars, coords=ds.coords, attrs=ds.attrs)
        else:
            super().__init__(**kwargs)

    # Only for the methods of the deprecated SwiftestDataArray; goes with this class
    def _construct_dataarray(self, name) -> SwiftestDataArray:
        return SwiftestDataArray(super()._construct_dataarray(name))

    def rotate(self, rotvec=None, pole=None, skip_vars=("space", "Ip")) -> SwiftestDataset:
        """Deprecated: use ``ds.swiftest.rotate()``."""
        _deprecated("SwiftestDataset.rotate()", "ds.swiftest.rotate()")
        return SwiftestDataset(self.swiftest.rotate(rotvec=rotvec, pole=pole, skip_vars=skip_vars))

    def spin_elements(self) -> SwiftestDataset:
        """Deprecated: use ``ds.swiftest.spin_elements()``."""
        _deprecated("SwiftestDataset.spin_elements()", "ds.swiftest.spin_elements()")
        return SwiftestDataset(self.swiftest.spin_elements())

    def el2xv(self, GMcb: xr.DataArray | float | None = None) -> SwiftestDataset:
        """Deprecated: use ``ds.swiftest.el2xv()``."""
        _deprecated("SwiftestDataset.el2xv()", "ds.swiftest.el2xv()")
        return SwiftestDataset(self.swiftest.el2xv(GMcb))

    def xv2el(self, GMcb: xr.DataArray | float | None = None) -> SwiftestDataset:
        """Deprecated: use ``ds.swiftest.xv2el()``."""
        _deprecated("SwiftestDataset.xv2el()", "ds.swiftest.xv2el()")
        return SwiftestDataset(self.swiftest.xv2el(GMcb))

    def h2b(self) -> SwiftestDataset:
        """Deprecated: use ``ds.swiftest.h2b()``."""
        _deprecated("SwiftestDataset.h2b()", "ds.swiftest.h2b()")
        return SwiftestDataset(self.swiftest.h2b())

    def b2h(self) -> SwiftestDataset:
        """Deprecated: use ``ds.swiftest.b2h()``."""
        _deprecated("SwiftestDataset.b2h()", "ds.swiftest.b2h()")
        return SwiftestDataset(self.swiftest.b2h())


def _held(ds: xr.Dataset | None = None) -> SwiftestDataset:
    """
    A dataset as a Simulation holds it: for the deprecation period a :class:`SwiftestDataset`, so the old methods still
    work on it; afterwards the plain dataset.
    """
    if ds is None:
        return SwiftestDataset()
    return ds if isinstance(ds, SwiftestDataset) else SwiftestDataset(ds)
