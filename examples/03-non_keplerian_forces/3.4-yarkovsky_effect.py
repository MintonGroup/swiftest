r"""
Thermal Yarkovsky Drift of a Small Asteroid
===========================================

The Yarkovsky effect arises from anisotropic thermal re-emission of absorbed sunlight by a rotating
asteroid. Prograde rotators (obliquity :math:`\gamma = 0^\circ`) drift outward
(:math:`\mathrm{d}a/\mathrm{d}t > 0`), whereas retrograde rotators (:math:`\gamma = 180^\circ`)
spiral inward (:math:`\mathrm{d}a/\mathrm{d}t < 0`). This example compares prograde, retrograde,
and non-Yarkovsky integrations of a 20-meter near-Earth asteroid over 1,000 years.
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Configure Prograde, Retrograde, and Control Runs
# ------------------------------------------------
# This example explicitly uses the Veras model (Ferich et al. 2022). Massive bodies require
# a spin vector ``rot`` along with Bond ``albedo``, ``emissivity``, rotational parameter ``rot_k``,
# and thermal inertia ``gamma`` converted into simulation units via
# :math:`\Gamma_{\rm sim} = \Gamma_{\rm SI} \cdot \mathrm{TU2S}^{5/2} / \mathrm{MU2KG}`.

radius_m = 10.0  # 20 m diameter asteroid
density_si = 1300.0  # kg/m^3
mass_kg = (4.0 / 3.0) * np.pi * radius_m**3 * density_si
t_rot_hr = 6.0  # 6-hour rotation period
spin_deg_per_yr = 360.0 / (t_rot_hr / (24.0 * 365.25))

gamma_si = 100.0  # J m^-2 K^-1 s^-1/2
albedo = 0.07
emissivity = 0.9
rot_k = 0.25

orbit_ic = {"a": 1.2, "e": 0.05, "inc": 3.0, "capom": 0.0, "omega": 0.0, "capm": 0.0}


def run_asteroid(simdir: str, *, yarkovsky: bool, obliquity_deg: float) -> tuple[np.ndarray, np.ndarray]:
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="whm",
        DU="AU",
        TU="yr",
        MU="kg",
        rotation=True,
        yarkovsky=yarkovsky,
        yarkovsky_model="VERAS",
        verbose=False,
    )
    sim.add_solar_system_body(["Sun"])

    obliq = np.deg2rad(obliquity_deg)
    rot_vec = np.array([np.sin(obliq), 0.0, np.cos(obliq)]) * spin_deg_per_yr
    gamma_sim = gamma_si * (sim.TU2S**2.5) / sim.MU2KG

    body_kwargs = {
        "name": "Asteroid",
        "radius": radius_m * sim.M2DU,
        "mass": mass_kg,
        "rot": rot_vec,
        "Ip": [0.4, 0.4, 0.4],
        **orbit_ic,
    }
    if yarkovsky:
        body_kwargs.update(albedo=albedo, emissivity=emissivity, gamma=gamma_sim, rot_k=rot_k)

    sim.add_body(**body_kwargs)
    sim.run(tstart=0.0, tstop=1000.0, dt=0.02, tstep_out=20.0, dump_cadence=0)

    tr = sim.trajectory("Asteroid", compute_elements=True)
    return ak.to_numpy(tr.time), ak.to_numpy(tr.a)


with tempfile.TemporaryDirectory() as tmpdir:
    t_pro, a_pro = run_asteroid(f"{tmpdir}/prograde", yarkovsky=True, obliquity_deg=0.0)
    t_ret, a_ret = run_asteroid(f"{tmpdir}/retrograde", yarkovsky=True, obliquity_deg=180.0)
    t_off, a_off = run_asteroid(f"{tmpdir}/control", yarkovsky=False, obliquity_deg=0.0)

da_pro_km = (a_pro - a_pro[0]) * swiftest.AU2M * 1e-3
da_ret_km = (a_ret - a_ret[0]) * swiftest.AU2M * 1e-3
da_off_km = (a_off - a_off[0]) * swiftest.AU2M * 1e-3

print(f"Prograde   da/dt : {(a_pro[-1] - a_pro[0]) / t_pro[-1] * 1e6:+.3f} x 10^-6 AU/Myr * 10^3")
print(f"Prograde   1 kyr drift : {da_pro_km[-1]:+.1f} km")
print(f"Retrograde 1 kyr drift : {da_ret_km[-1]:+.1f} km")
print(f"No-Yark    1 kyr drift : {da_off_km[-1]:+.3e} km")

# %%
# Plot Outward (Prograde) vs. Inward (Retrograde) Semi-Major Axis Drift
# ---------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8.8, 4.6), constrained_layout=True)

ax.plot(t_pro, da_pro_km, color="#1f77b4", lw=2.2, label=r"Prograde ($\gamma = 0^\circ$, outward drift)")
ax.plot(t_ret, da_ret_km, color="#d62728", lw=2.2, label=r"Retrograde ($\gamma = 180^\circ$, inward drift)")
ax.plot(t_off, da_off_km, color="0.35", ls="--", lw=1.5, label="Yarkovsky off (Keplerian control)")
ax.axhline(0.0, color="0.7", lw=0.8)
ax.set_xlabel("Time (yr)")
ax.set_ylabel(r"Semi-major Axis Drift $\Delta a = a(t) - a_0$ (km)")
ax.set_title("Yarkovsky Thermal Semi-Major Axis Drift ($D = 20$ m Asteroid at 1.2 AU)")
ax.legend(loc="upper left", frameon=True)
ax.grid(alpha=0.25)

plt.show()
