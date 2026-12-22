Each body can have its own specific heat capacity for the Yarkovsky force: ``heat_capacity`` in ``add_body`` and
``modify_body``, in J/(kg K) as an astropy Quantity or in simulation units. With the body's density it sets the
volumetric heat capacity of its thermal state, and with its thermal inertia its conductivity. It is saved with the
body's other thermal properties and restored on a restart.
