###################################
Shape models and collision geometry
###################################

Swiftest finds collisions between spheres by default: two bodies collide when their centres come within the sum of
their radii. A small body is rarely a sphere. An asteroid three times as long as it is wide reaches far past the sphere
of its volume at its ends and falls well short of it at its sides, so a body passing it can hit or miss where a sphere
would do the opposite. Swiftest can stand a body's ellipsoid or its shape model (a closed triangle mesh, such as those
of the `PDS Small Bodies Node <https://sbn.psi.edu/pds/shape-models/>`__) in for its sphere when it looks for
collisions.

Reading a shape model
=====================

:func:`swiftest.shape.load_shape` reads a shape model and returns a :class:`swiftest.shape.ShapeModel`. It reads
Wavefront OBJ, PLY, STL and OFF files, PDS and Gaskell plate models, Gaskell ICQ models and ``lat lon r`` radius grids
without extra packages; with `trimesh <https://trimesh.org>`__ or `meshio <https://github.com/nschloe/meshio>`__
installed it reads anything they read. The unit of the vertices is km unless you give another:

.. code-block:: python

    from swiftest.shape import load_shape

    eros = load_shape("eros_001708.obj")          # km
    print(eros.volume, eros.radius, eros.max_radius)
    semi_axes, axes = eros.ellipsoid("inertia")   # or "bounding"
    clm = eros.c_lm(8)                            # exact gravity field of a uniform body

``load_shape`` fills a missing face or two, which conversions of archive models sometimes drop, and turns an
inside-out mesh outward (``repair=False`` turns this off). It checks that the mesh is closed and consistently wound.

A shape model gives a body of uniform density its volume, centre of mass, inertia tensor and principal moments, the
radius of the sphere of its volume, its exact spherical harmonic gravity coefficients (:meth:`ShapeModel.c_lm`), and two
ellipsoids about its centre of mass along its principal axes: the ellipsoid of the same volume and principal moments
(``"inertia"``), and the smallest one that holds the whole shape (``"bounding"``).
:meth:`ShapeModel.from_ellipsoid` makes a mesh of an ellipsoid.

Giving a body its shape
=======================

Pass the shape to :meth:`swiftest.Simulation.add_body` with ``shape``, one body at a time, or give an ellipsoid with
``semi_axes``:

.. code-block:: python

    import astropy.units as u
    import swiftest

    sim = swiftest.Simulation(collision_geometry="SHAPE", rotation=True)
    sim.add_solar_system_body("Sun")
    sim.add_body(name="Eros", shape=eros, density=2.67 * u.g / u.cm**3, a=1.458, e=0.223, inc=10.8,
                 rotation_period=5.27 * u.h)
    sim.add_body(name="Rock", semi_axes=[3.0, 1.0, 1.0] * u.km, mass=1e13 * u.kg, a=1.2)

The shape gives the body what you do not pass yourself:

* its ``radius``, that of the sphere of its volume (a radius you give is the one ``Ip`` and ``c_lm`` refer to);
* its ``mass``, from ``density`` and its volume (give ``mass``, ``Gmass`` or ``density``);
* its principal moments ``Ip``;
* its ellipsoid, fitted to the shape as ``ellipsoid_fit`` says (``"inertia"`` by default), unless you give
  ``semi_axes``;
* an identity ``attitude`` when ``rotation`` is on, so that the shape turns with the body; and
* with ``shape_lmax``, its gravity field ``c_lm`` to that degree (none by default).

The body's frame is the shape's principal frame, the axes of increasing moment, into which the mesh is turned: that is
the frame of the attitude of a body without a gravity field. With ``shape_lmax >= 2`` it is the model's own frame,
in which the field is given. An ``attitude`` you pass is that of the model's frame, and is turned with the mesh.

The shapes are kept in :attr:`Simulation.shapes`, by body id, and written with the initial conditions
(``shapes.arrows``, ``shape_vertices.arrows`` and ``shape_faces.arrows``) and to the output, so a restart keeps them. A
central body can have a shape too; ``rmin`` then defaults to the radius of the largest sphere about its centre that the
shape holds.

Choosing the collision geometry
===============================

``collision_geometry`` (``COLLISION_GEOMETRY`` in ``param.yaml``) chooses what stands in for each body:

``"SPHERE"`` (default)
    Every body is its sphere, as before. The fastest.
``"ELLIPSOID"``
    A body with an ellipsoid is its ellipsoid.
``"SHAPE"``
    A body with a shape model is its mesh; one with only an ellipsoid is its ellipsoid.

A body without the representation asked for falls back to its ellipsoid, then to its sphere, so one run can mix shaped
and spherical bodies. Shapes cost nothing for pairs that never come near: the shape's bounding sphere screens every
pair first.

How collisions are found
========================

For a pair in which one body has a shape in use, the other is swept as a sphere of its radius (a point for a test
particle) along the pair's relative two-body path over the step, seen from the shaped body as it turns. A pair that
never comes within the shape's bounding sphere misses; one that comes within the largest sphere the shape holds hits;
the rest are tested against the shape along the path, piece by piece against its chords, with a bound on how far the
curved path strays from them. The mesh test uses a bounding volume hierarchy over the faces and a grid of samples of
the signed distance; the ellipsoid test is exact. A test particle or a body hitting a central body with a shape in use
is found the same way.

Limitations
===========

* When both bodies of a pair have shapes, the larger shape (by its bounding sphere) is tested against the smaller
  body's sphere.
* The body a collision makes has no attitude, so with ``rotation`` on it stands in by its sphere even when it keeps the
  id of its largest impactor; fragments are spheres.
* The test particles of WHM, RMVS and Helio hit massive bodies as spheres (their encounters are not resolved); their hits
  on a central body with a shape do use the shape.
* Shapes are for massive bodies and the central body, not test particles.
* Without ``rotation``, a body's shape keeps its orientation in the inertial frame.
