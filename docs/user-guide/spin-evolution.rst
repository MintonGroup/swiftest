######################
Secular spin evolution
######################

Swiftest can evolve the rotation vector of an orbiting massive body with
gravitational precession and tabulated YORP torques. Both options default
to off. They use the same ``rot`` field as :doc:`Yarkovsky <Yarkovsky-effect>`.
The spin update brackets each outer orbital step. The orbital integrator
supplies the heliocentric position and velocity at each endpoint.

Gravitational precession
========================

Set ``spin_precession=True`` in Python or ``SPIN_PRECESSION YES`` in
``param.in``. Supply ``rot`` in degrees per time unit and the normalized
principal moments ``Ip=[A, B, C]``, with spin along the third principal axis.
For a sphere with equal moments the precession torque vanishes.

Let :math:`\boldsymbol{s}` be the spin direction and :math:`\boldsymbol{n}`
the instantaneous osculating orbit normal. The obliquity is the angle
between those vectors. The secular equation follows the central point-mass
term in
`Zeebe (2022), equations 1 to 5 <https://doi.org/10.3847/1538-3881/ac80f8>`__.

.. math::

    \dot{\boldsymbol{s}} = \alpha (\boldsymbol{n}\cdot\boldsymbol{s})
        (\boldsymbol{s}\times\boldsymbol{n}),\qquad
    \alpha = \frac{3GM_c}{2\omega a^3(1-e^2)^{3/2}}
              \frac{C-(A+B)/2}{C}.

An acute spin tilt therefore precesses in the retrograde direction around a
fixed orbit normal. With a moving orbit normal the spin can also change its
obliquity. For each spin substep the code integrates precession exactly at
fixed orbital elements and angular speed. The osculating orbit can include
any :doc:`central gravity harmonics <gravitational-harmonics>` supported by
Swiftest. These harmonics change the orbit driving the secular spin. This
equation uses the central monopole for the direct torque on the orbiting spin
and prescribes the orbit without a reaction term. It represents solar-only
forcing for a heliocentric planet. Zeebe's effective lunar term and geodetic
precession are outside this model.

Tabulated YORP
==============

Set ``yorp=True`` and ``yorp_file="yorp.in"`` in Python. The equivalent input
keys are ``YORP YES`` and ``YORP_FILE yorp.in``. Relative paths resolve
from the simulation directory. Python enables rotation with either spin
option. Native input also requires ``ROTATION YES``, and YORP requires
``CHK_CLOSE YES`` to retain the body radii. Supply mass, radius, a nonzero
spin and a positive polar moment for each target.

In Python, supply the tables as arrays to create and select the input
file directly. The keys are the names used in ``add_body``.

.. code-block:: python

    sim.set_yorp_tables(
        {"Example asteroid": [[0, 7e-20, 0], [60, 7e-20, -1e-18], [180, 7e-20, 0]]},
        efficiency={"Example asteroid": 0.33},
    )

A scalar efficiency applies to every supplied table. Use
``sim.set_feature(yorp=False)`` to disable YORP and retain the tables.
The generated ``yorp.python.in`` file belongs with the restart parameters.

The YORP file begins with the number of tables. Each table starts with a body
name, an efficiency multiplier and the number of rows. Quote names that
contain spaces. Each row contains obliquity in degrees, the signed axial
torque divided by the polar moment, and the signed tilt torque divided by the
polar moment. Both rates are in rad/s² at a **2.5 au** semimajor axis, **1 km**
radius and **2500 kg/m³** bulk density, the convention used for the Brož
comparison. Rows must increase strictly from 0° to 180°. A positive tilt
torque increases obliquity. Swiftest takes the tilt torque to be zero at the
two poles. Untabulated bodies receive zero YORP torque.

This illustrative file gives a 60° prograde asteroid a positive spin
acceleration and a negative tilt acceleration. The numbers illustrate the
file format. Use coefficients for the actual shape and thermal properties
when interpreting a physical run.

.. code-block:: text

    1
    "Example asteroid" 0.33 5
      0  7.0e-20  0.0
     30  7.0e-20 -1.0e-18
     60  7.0e-20 -1.0e-18
     90  7.0e-20 -1.0e-18
    180  7.0e-20  0.0

Swiftest uses cubic Hermite interpolation in obliquity, with slopes estimated
from neighboring nodes. It multiplies the rates by the efficiency and by
:math:`(2.5\,\mathrm{au}/a)^2(1\,\mathrm{km}/R)^2(2500\,\mathrm{kg\,m^{-3}}/\rho)`.
The midpoint update evolves the angular speed with the scaled axial rate and
the tilt with the scaled tilt rate divided by the angular speed. It is
centered between precession half steps when both options are enabled.
Choose a step that resolves the spin changes in addition to the orbital
dynamics. A spin that reaches zero stalls and stays zero. Tumbling, fission
and new post-collision shapes require physical inputs beyond the tabulated
law. Tables are associated by body name, so any remnant carrying a tabulated
name uses that table with its current size and density.

Both models act on bound orbits. Save the YORP file with the simulation. A
restart uses the saved spin and reopens the table path from the restart
parameters. With conservation tracking active, ``yorp`` records rotational
work and spin angular impulse. ``spin_precession`` records the spin impulse
from the prescribed-orbit torque. In both cases the mass change is zero.

See the `Brož RMVS3 reference <https://github.com/miroslavbroz/swift_rmvs3_fp_ye_yorp>`__
and the scripts in ``examples/SpinBenchmarks`` for verification against
reference torque coefficients and with time-dependent SHTOOLS orbits.
