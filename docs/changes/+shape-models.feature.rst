Bodies can have shapes in collision detection. ``swiftest.shape.load_shape`` reads shape models (OBJ, PLY, STL, OFF, PDS
and Gaskell plate and ICQ models, radius grids, and anything trimesh or meshio reads) into a ``ShapeModel``, which gives
a uniform body its mass properties, its exact gravity coefficients and its inertia and bounding ellipsoids.
``add_body`` takes ``shape=`` or ``semi_axes=`` for a massive body or the central body, and fills in its radius, mass
from ``density``, ``Ip``, attitude and (with ``shape_lmax``) ``c_lm``. The new ``collision_geometry`` parameter
(``COLLISION_GEOMETRY``: ``SPHERE``, the default, ``ELLIPSOID`` or ``SHAPE``) chooses what stands in for a body when
collisions are found, falling back to the ellipsoid, then the sphere. SyMBA and IAS15 test the shape along each pair's
two-body path over the step as the body turns, and every integrator uses a central body's shape for its impacts. The
shapes are saved with the initial conditions and the output, so restarts keep them. See "Shape models and collision
geometry" in the user guide.
