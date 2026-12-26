import numpy as np
import xarray as xr

import swiftest

# Uranus's mass and radius are the units of mass and distance
uranus = swiftest.get_solar_system_body("Uranus")
sim = swiftest.Simulation(integrator="ringmoons", MU2KG=uranus["mass"], DU2M=uranus["radius"], TU="yr", clean=True)
sim.add_solar_system_body("Uranus", align_to_central_body_rotation=True)
sim.modify_body(name="Uranus", k2=0.104, Q=3000.0)

# Disk particles of 100 m and 2100 kg/m^3, in simulation units
r_p = 100.0 * sim.M2DU
rho_p = 2100.0 * sim.KG2MU / sim.M2DU**3
m_p = 4.0 / 3.0 * np.pi * r_p**3 * rho_p

# The fluid Roche limit, with Uranus's density in these units
rho_cb = 1.0 / (4.0 / 3.0 * np.pi)
frl = 2.456 * (rho_cb / rho_p) ** (1.0 / 3.0)

# A power-law disk with 8000 kg/m^2 at the fluid Roche limit, cut off there
sigma_frl = 8000.0 * sim.KG2MU / sim.M2DU**2
alpha = -3.0
sim.add_ring(
    r_p=r_p,
    m_p=m_p,
    mass_distribution={
        "type": "powerlaw",
        "sigma0": sigma_frl * frl ** (-alpha),
        "alpha": alpha,
        "nbins": 512,
        "r_outer": 1.2 * frl,
    },
)
sim.ring["sigma"] = xr.where(sim.ring.r < frl, sim.ring.sigma, xr.zeros_like(sim.ring.sigma))

sim.set_parameter(tstop=10e9, dt=1e3, tstep_out=10e6)
sim.run()
