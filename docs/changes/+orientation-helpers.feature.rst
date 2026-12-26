``attitude`` in :meth:`~swiftest.Simulation.add_body` and :meth:`~swiftest.Simulation.modify_body` now also takes a
:class:`scipy.spatial.transform.Rotation`, so that its scalar-first quaternion need not be built by hand. The
``swiftest`` xarray accessor gives an attitude ``rotation()``, a SciPy rotation, and ``principal_axes()``, the body's
axes in the inertial frame. :func:`swiftest.attitude_from_rotation` and :func:`swiftest.rotation_from_attitude` convert
between the two orders, and :func:`swiftest.Ip_from_ellipsoid` gives the normalized moments of inertia of a
homogeneous ellipsoid.
