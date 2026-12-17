from __future__ import annotations

import numpy as np
import xarray as xr
from scipy.spatial.transform import Rotation as R  # noqa: N817

from .constants import CB_TYPE_NAME
from .tool import _SPIN_ELEMENT_NAMES, _angular_momentum_direction, _spin_elements


class SwiftestDataArray(xr.DataArray):
    """
    N-dimensional ``xarray.DataArray``-like array. Inherits from ``xarray.DataArray`` and has its own set of methods and attributes specific to the Swiftest project.

    Parameters
    ----------
    *args:
        Arguments for the ``xarray.DataArray`` class
    **kwargs:
        Keyword arguments for the ``xarray.DataArray`` class

    Notes
    -----
    See `xarray.DataArray <https://docs.xarray.dev/en/stable/generated/xarray.DataArray.html>`__
    for further information about DataArrays.
    """

    __slots__ = ()

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

    @classmethod
    def _construct_direct(cls, *args, **kwargs):
        """
        Override to make the result a ``swiftest.SwiftestDataArray`` class.
        """
        return cls(xr.DataArray._construct_direct(*args, **kwargs))

    def to_dataset(self):
        """Converts a ``SwiftestDataArray`` into a ``SwiftestDataset`` with a single data variable."""
        xrds = super().to_dataset()
        return SwiftestDataset(xrds)

    def magnitude(self, name: str | None = None):
        """
        Computes the magnitude of a vector quantity. Note: The DataArray must have the "space" dimension.

        Parameters
        ----------
        name : str, optional
            Name of the new DataArray. By default, the string "_mag" is appended to the original name.

        Returns
        -------
        mag : SwiftestDataArray
            DataArray containing the magnitude of the vector quantity
        """
        dim = "space"
        if dim not in self.dims:
            raise ValueError(f"Dimension {dim} not found in DataArray")
        if name is None and isinstance(self.name, str):
            name = self.name + "_mag"
        da = xr.apply_ufunc(np.linalg.norm, self, input_core_dims=[[dim]], kwargs={"axis": -1}, dask="allowed")

        da = da.rename(name)
        return SwiftestDataArray(da)

    def rotate(self, rotation):
        """
        Rotates a vector quantity using a rotation matrix. The DataArray must have the "space" dimension.

        Parameters
        ----------
        rotation : (3) float array
            Rotation vector
        """
        if "space" not in self.dims:
            raise ValueError("DataArray must have a 'space' dimension")

        # Define a function to apply the rotation, which will be used with apply_ufunc
        def apply_rotation(vector, rotation):
            vcopy = vector.copy()
            if not rotation.single:
                # If 'rotation' is a stack of rotations, apply each rotation sequentially
                for single_rotation in rotation:
                    vector = single_rotation.apply(vcopy)
                return vector
            else:
                # If 'rotation' represents a single rotation, apply it directly
                return rotation.apply(vcopy)

        da = xr.apply_ufunc(
            apply_rotation,
            self,
            kwargs={"rotation": rotation},
            input_core_dims=[["space"]],
            output_core_dims=[["space"]],
            vectorize=True,
            dask="parallelized",
            output_dtypes=[self.dtype],
        )
        return SwiftestDataArray(da)


class SwiftestDataset(xr.Dataset):
    """
    A ``xarray.Dataset``-like, multi-dimensional, in memory, array database.  Inherits from ``xarray.Dataset`` and has its own set of methods and attributes specific to the Swiftest project.

    Parameters
    ----------
    *args:
        Arguments for the ``xarray.Dataset`` class
    **kwargs:
        Keyword arguments for the ``xarray.Dataset`` class

    Notes
    -----
    See `xarray.Dataset <https://docs.xarray.dev/en/stable/generated/xarray.Dataset.html>`__ for further information about Datasets.
    """

    __slots__ = ()

    def __init__(
        self,
        ds: xr.Dataset | None = None,
        **kwargs,
    ):
        if ds is not None and isinstance(ds, xr.Dataset):
            super().__init__(data_vars=ds.data_vars, coords=ds.coords, attrs=ds.attrs)
        else:
            super().__init__(**kwargs)

    def __getitem__(self, key):
        """Override to make sure the result is an instance of ``swiftest.SwiftestDataArray`` or ``swiftest.SwiftestDataset``."""
        value = super().__getitem__(key)

        if isinstance(value, xr.DataArray):
            value = SwiftestDataArray(value)
        elif isinstance(value, xr.Dataset):
            value = SwiftestDataset(value)

        return value

    def _calculate_binary_op(self, *args, **kwargs):
        """Override to make the result a complete instance of ``swiftest.SwiftestDataset``."""
        ds = super()._calculate_binary_op(*args, **kwargs)
        if not isinstance(ds, SwiftestDataset):
            ds = SwiftestDataset(ds)
        ds = SwiftestDataset(ds)

        return ds

    def _construct_dataarray(self, name) -> SwiftestDataArray:
        """Override to make the result an instance of ``swiftest.SwiftestDataArray``."""
        xarr = super()._construct_dataarray(name)
        return SwiftestDataArray(xarr)

    @classmethod
    def _construct_direct(cls, *args, **kwargs):
        """Override to make the result an ``swiftest.SwiftestDataset`` class."""
        return cls(xr.Dataset._construct_direct(*args, **kwargs))

    def _replace(self, *args, **kwargs):
        """Override to make the result a complete instance of ``swiftest.SwiftestDataset``."""
        ds = super()._replace(*args, **kwargs)

        if not isinstance(ds, SwiftestDataset):
            ds = SwiftestDataset(ds)

        return ds

    @classmethod
    def from_dataframe(cls, dataframe):
        """Override to make the result a ``swiftest.SwiftestDataset`` class."""
        return cls(
            {col: ("index", dataframe[col].values) for col in dataframe.columns},
            coords={"index": dataframe.index},
        )

    @classmethod
    def from_dict(cls, data, **kwargs):
        """Override to make the result a ``swiftest.SwiftestDataset`` class."""
        return cls(
            {key: ("index", val) for key, val in data.items()},
            coords={"index": range(len(next(iter(data.values()))))},
            **kwargs,
        )

    def rotate(self, rotvec=None, pole=None, skip_vars=("space", "Ip")):
        """
        Rotates the coordinate system such that the z-axis is aligned with an input pole.  The new pole is defined by the input vector.

        All variables that have the "space" dimension are rotated, except for those passed to the skip_vars parameter.
        The dataset itself is not changed: like other xarray methods, this returns a new dataset.

        Parameters
        ----------
        rotvec: (N,3) or (3,) float array
            Rotation vector
        pole : (3) float array
            New pole vector
        skip_vars : list of str, optional
            List of variable names to skip. The default is ['space','Ip'].

        Returns
        -------
        ds : SwiftestDataset
            A new dataset with the rotation applied to all variables with the "space" dimension

        Notes
        -----
        You can pass either rotvec or pole, but not both. If both, or none, are passed, the function will raise an exception.
        """
        if rotvec is not None and pole is not None:
            raise ValueError("You can only pass either rotvec or pole, but not both")
        if rotvec is None and pole is None:
            raise ValueError("You must pass either rotvec or pole")

        if "space" not in self.dims:
            raise ValueError("Dataset must have a 'space' dimension")

        # Verify that the new pole is a 3-element array
        if pole is not None:
            if len(pole) != 3:
                raise ValueError("Pole vector must be a 3-element array")

            # Normalize the new pole vector to ensure it is a unit vector
            pole_mag = np.linalg.norm(pole)
            unit_pole = pole / pole_mag

            # Define the original and target vectors
            target_vector = np.array([0, 0, 1])  # Rotate so that the z-axis is aligned with the new pole
            original_vector = unit_pole.reshape(1, 3)

            # Use align_vectors to get the rotation that aligns the z-axis with Mars_rot
            rotvec, _ = R.align_vectors(target_vector, original_vector)
        elif rotvec is not None:
            rotvec = np.asarray(rotvec)
            if (rotvec.shape[-1]) != 3:
                raise ValueError("Rotation vector must be a 3-element array")

            rotvec = R.from_rotvec(rotvec)

        # Rotate a copy, so that the caller's dataset is left unchanged
        ds = self.copy()
        for var in self.variables:
            if "space" in self[var].dims and var not in skip_vars:
                ds[var] = self[var].rotate(rotvec)

        return ds

    def spin_elements(self) -> SwiftestDataset:
        """
        Compute the spin elements from the current state of each body.

        Returns
        -------
        SwiftestDataset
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
        h = None
        if "rh" in self and "vh" in self:
            h = xr.apply_ufunc(
                np.cross,
                self["rh"],
                self["vh"],
                input_core_dims=[["space"], ["space"]],
                output_core_dims=[["space"]],
                dask="parallelized",
                output_dtypes=[float],
            )
        if "inc" in self and "capom" in self:
            normal = xr.apply_ufunc(
                _angular_momentum_direction,
                self["inc"],
                self["capom"],
                output_core_dims=[["space"]],
                dask="parallelized",
                output_dtypes=[float],
                dask_gufunc_kwargs={"output_sizes": {"space": 3}},
            ).assign_coords(space=["x", "y", "z"])
            h = normal if h is None else h.where(np.isfinite(h).all("space"), normal)
        if h is None:
            if "rot" not in self:
                raise ValueError("Spin elements require orbital states or rotation vectors")
            h = xr.full_like(self["rot"], np.nan, dtype=float)

        if "particle_type" in self:
            h = h.where(self["particle_type"] != CB_TYPE_NAME)
        rot = self["rot"] if "rot" in self else xr.full_like(h, np.nan, dtype=float)
        elements = xr.apply_ufunc(
            _spin_elements,
            h,
            rot,
            input_core_dims=[["space"], ["space"]],
            output_core_dims=[[], [], []],
            dask="parallelized",
            output_dtypes=[float, float, float],
        )
        result = SwiftestDataset(data_vars=dict(zip(_SPIN_ELEMENT_NAMES, elements, strict=True)))
        result["obliquity"].attrs["units"] = "degree"
        result["precession_angle"].attrs["units"] = "degree"
        result["rotation_period"].attrs["units"] = "TU"
        return result

    def el2xv(self, GMcb: xr.DataArray | float | None = None) -> SwiftestDataset:
        """
        Converts a Dataset's orbital elements to Cartesian state vectors. The DataArray must have the appropriate dimensions for orbital elements.

        Parameters
        ----------
        GMcb : xr.DataArray or float
            Gravitational parameter of the central body

        Returns
        -------
        SwiftestDataset
            Dataset containing the computed state vectors (position 'rh' and velocity 'vh').
        """
        from .core import el2xv, xv2el

        if "space" not in self.dims:
            raise ValueError("Dataset must have a 'space' dimension")

        required_vars = ["a", "e", "inc", "capom", "omega", "capm"]
        for var in required_vars:
            if var not in self.variables:
                raise ValueError(f"Dataset must have '{var}' variables")

        # Identify the index dimension
        if "id" in self.dims:
            index_dim = "id"
        elif "name" in self.dims:
            index_dim = "name"
        else:
            raise ValueError("Dataset must have an 'id' or 'name' dimension")

        if GMcb is None:
            if "Gmass" not in self:
                raise ValueError("Dataset must have a 'Gmass' variable for the central body")
            if "particle_type" in self.variables:
                gmcb_da: xr.DataArray = self["Gmass"].where(self["particle_type"] == CB_TYPE_NAME, drop=True)
            else:
                gmcb_da = self["Gmass"].where(self["id"] == 0, drop=True)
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

        for dim in self.a.dims:
            if dim not in gmcb_da.dims:
                gmcb_da = gmcb_da.expand_dims(dim={dim: self[dim]})

        if "Gmass" in self:
            mu = xr.where(self["Gmass"] > 0.0, gmcb_da + self["Gmass"], gmcb_da)
        else:
            mu = gmcb_da

        # Prepare the orbital elements for the function call
        a = self["a"].astype(np.float64)
        e = self["e"].astype(np.float64)
        inc = self["inc"].astype(np.float64)
        capom = self["capom"].astype(np.float64)
        omega = self["omega"].astype(np.float64)
        capm = self["capm"].astype(np.float64)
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
        dsnew = xr.merge([dataset, self], compat="override")

        return SwiftestDataset(dsnew)

    def xv2el(self, GMcb: xr.DataArray | float | None = None) -> SwiftestDataset:
        """
        Converts A Dataset's Cartesian state vectors to orbital elements. The DataArray must have the "space" dimension.

        Parameters
        ----------
        GMcb : xr.DataArray or float
            Gravitational parameter of the central body

        Returns
        -------
        SwiftestDataset
            Dataset containing the computed orbital elements.
        """
        from .core import xv2el

        if "space" not in self.dims:
            raise ValueError("Dataset must have a 'space' dimension")
        if "rh" not in self.variables or "vh" not in self.variables:
            raise ValueError("Dataset must have 'rh' and 'vh' variables")

        if "id" in self.dims:
            index_dim = "id"
        elif "name" in self.dims:
            index_dim = "name"
        else:
            raise ValueError("Dataset must have an 'id' or 'name' dimension")

        if GMcb is None:
            if "Gmass" not in self:
                raise ValueError("Dataset must have a 'Gmass' variable for the central body")
            if "particle_type" in self.variables:
                gmcb_da: xr.DataArray = self["Gmass"].where(self["particle_type"] == CB_TYPE_NAME, drop=True)
            else:
                gmcb_da = self["Gmass"].where(self["id"] == 0, drop=True)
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

        for dim in self.rh.dims:
            if dim not in gmcb_da.dims and dim not in ["space"]:
                gmcb_da = gmcb_da.expand_dims(dim={dim: self[dim]})

        if "Gmass" in self:
            mu = xr.where(self["Gmass"] > 0.0, gmcb_da + self["Gmass"], gmcb_da)
        else:
            mu = gmcb_da

        # Prepare the cartesian state vectorsfor the function call
        rh = self["rh"].astype(np.float64)
        vh = self["vh"].astype(np.float64)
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
        dsnew = xr.merge([dataset, self], compat="override")

        return SwiftestDataset(dsnew)

    def h2b(self) -> SwiftestDataset:
        """
        Convert heliocentric state vectors (``rh``, ``vh``) to barycentric state vectors (``rb``, ``vb``)
        using the Fortran coordinate conversion bindings.

        Returns
        -------
        SwiftestDataset
            Dataset with ``rb`` and ``vb`` variables added/updated.
        """
        from .core import h2b

        if "space" not in self.dims:
            raise ValueError("Dataset must have a 'space' dimension")
        if "rh" not in self.variables or "vh" not in self.variables:
            raise ValueError("Dataset must have 'rh' and 'vh' variables")
        if "Gmass" not in self.variables:
            raise ValueError("Dataset must have a 'Gmass' variable")

        if "id" in self.dims:
            index_dim = "id"
        elif "name" in self.dims:
            index_dim = "name"
        else:
            raise ValueError("Dataset must have an 'id' or 'name' dimension")

        gmass = self["Gmass"].astype(np.float64)
        rh = self["rh"].astype(np.float64)
        vh = self["vh"].astype(np.float64)

        # In Arrow-loaded datasets the central body may have NaN in rh/vh; by definition
        # the central body sits at the heliocentric origin (rh = 0, vh = 0).
        cb_mask = None
        if "particle_type" in self.variables:
            pt = self["particle_type"]
            if "time" in pt.dims:
                pt = pt.isel(time=0)
            cb_mask = pt == CB_TYPE_NAME
        elif "id" in self.variables:
            cb_mask = self["id"] == 0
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
        dsnew = xr.merge([dataset, self], compat="override")
        return SwiftestDataset(dsnew)

    def b2h(self) -> SwiftestDataset:
        """
        Convert barycentric state vectors (``rb``, ``vb``) to heliocentric state vectors (``rh``, ``vh``)
        using the Fortran coordinate conversion bindings.

        Returns
        -------
        SwiftestDataset
            Dataset with ``rh`` and ``vh`` variables added/updated.
        """
        from .core import b2h

        if "space" not in self.dims:
            raise ValueError("Dataset must have a 'space' dimension")
        if "rb" not in self.variables or "vb" not in self.variables:
            raise ValueError("Dataset must have 'rb' and 'vb' variables")

        if "id" in self.dims:
            index_dim = "id"
        elif "name" in self.dims:
            index_dim = "name"
        else:
            raise ValueError("Dataset must have an 'id' or 'name' dimension")

        # Locate the central body index (id == 0, or particle_type == Central Body, or fallback 0)
        cb_idx = 0
        if "particle_type" in self.variables:
            pt = self["particle_type"]
            if "time" in pt.dims:
                pt = pt.isel(time=0)
            matches = np.flatnonzero(pt.values == CB_TYPE_NAME)
            if matches.size > 0:
                cb_idx = int(matches[0])
        elif "id" in self.variables:
            ids = self["id"].values
            matches = np.flatnonzero(ids == 0)
            if matches.size > 0:
                cb_idx = int(matches[0])

        rb = self["rb"].astype(np.float64)
        vb = self["vb"].astype(np.float64)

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
        dsnew = xr.merge([dataset, self], compat="override")
        return SwiftestDataset(dsnew)
