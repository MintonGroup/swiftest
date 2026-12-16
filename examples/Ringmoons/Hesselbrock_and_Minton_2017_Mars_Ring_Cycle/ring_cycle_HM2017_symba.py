"""
The start of the Hesselbrock & Minton (2017) Mars ring-moon cycle with ringmoons-symba.

The setup is that of ring_cycle_HM2017.py, but satellites that grow past a cut-off mass leave the 1D seed model and become
SyMBA bodies that interact fully with each other, with Mars (tides included) and with the ring. The step is 1/20 of the
orbital period at the fluid Roche limit, where the satellites form, so only the beginning of the 4 Gy cycle is practical.
Run ring_cycle_HM2017.py over the same time for the seeds-only comparison.

    python ring_cycle_HM2017_symba.py --tstop 100 --tstep-out 1 --mfrag-kg 1e15
"""

import argparse

import numpy as np
import xarray as xr

import swiftest

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--tstop", type=float, default=100.0, help="Length of the run (y)")
parser.add_argument("--tstep-out", type=float, default=1.0, help="Output interval (y)")
parser.add_argument("--mfrag-kg", type=float, default=1.0e15, help="Mass at which a seed becomes a SyMBA body (kg)")
parser.add_argument("--simdir", default="simdata_symba", help="Simulation directory")
parser.add_argument("--seed", type=int, default=12345, help="Random seed for the orbits of new SyMBA bodies")
args = parser.parse_args()

cb = swiftest.get_solar_system_body("Mars")
r_cb = cb["radius"]
m_cb = cb["mass"]

sim = swiftest.Simulation(simdir=args.simdir, integrator="ringmoons-symba", MU2KG=m_cb, DU2M=r_cb, TU="yr", tide_model="CONSTANT_Q")
sim.clean()
sim.add_solar_system_body("Mars", align_to_central_body_rotation=True)
sim.modify_body(name="Mars", k2=0.164, Q=99.5)

# Convert to simulation units
r_p = 25.0e-2 * sim.M2DU  # disk particle size
rho_p = 1500.0 * sim.KG2MU / sim.M2DU**3  # disk particle density
m_p = 4.0 / 3.0 * np.pi * r_p**3 * rho_p  # disk particle mass

sim.add_ring(
    r_p=r_p,
    m_p=m_p,
    mass_distribution={
        "type": "powerlaw",
        "sigma0": 1.05e7 * sim.KG2MU / sim.M2DU**2,
        "alpha": -8.0,
        "nbins": 256,
        "r_outer": 8,
    },
)

# Remove ring material in the region beyond Deimos. We still have bins there in case material spreads out that far.
sim.ring["sigma"] = xr.where(sim.ring.r < 6.4 * r_cb, sim.ring.sigma, xr.zeros_like(sim.ring.sigma))

# The step is 1/20 of the orbital period at the fluid Roche limit (Ringmoons sets FRL = 2.456 R (rho_Mars / rho_p)^(1/3))
rho_cb = 1.0 / (4.0 / 3.0 * np.pi)  # Mars has unit mass and radius in these units
frl = 2.456 * (rho_cb / rho_p) ** (1.0 / 3.0)
period_frl = 2 * np.pi * np.sqrt(frl**3 / sim.GU)
dt = period_frl / 20

# Satellites more massive than the cut-off become SyMBA bodies, and every SyMBA body interacts fully with the others
gm_frag = sim.GU * args.mfrag_kg * sim.KG2MU
sim.set_parameter(
    tstop=args.tstop,
    dt=dt,
    tstep_out=args.tstep_out,
    dump_cadence=1,
    minimum_fragment_gmass=gm_frag,
    gmtiny=gm_frag,
    seed=args.seed,
)
print(f"FRL = {frl:.3f} R_Mars, period there = {period_frl * 365.25 * 24:.2f} h, dt = {dt:.4e} y")
sim.run()
