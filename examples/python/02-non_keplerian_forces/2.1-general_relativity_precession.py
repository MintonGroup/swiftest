r"""
General Relativistic Precession of Mercury
==========================================

This example compares two 2,000-year Solar System integrations with the ``whm`` integrator — one
with ``general_relativity=True`` and one purely Newtonian (``general_relativity=False``) — and
extracts Mercury's apsidal precession rate via ``sim.trajectory("Mercury", compute_elements=True)``.
Taking the difference isolates the relativistic contribution directly, recovering Einstein's
classic prediction of :math:`42.98''/\mathrm{century}`.
"""

import tempfile

import astropy.constants as const
import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Run Paired Solar System Integrations (GR On vs. GR Off)
# -------------------------------------------------------
# Both simulations share identical JPL Horizons initial conditions for the Sun and all eight
# planets, differing only in the ``general_relativity`` flag.

planets = ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
run_args = {
    "tstop": 2000.0,
    "dt": 0.01,
    "tstep_out": 20.0,
    "integrator": "whm",
    "compute_conservation_values": True,
}

with tempfile.TemporaryDirectory() as tmpdir:
    sim_gr = swiftest.Simulation(simdir=f"{tmpdir}/gr", verbose=False)
    sim_gr.add_solar_system_body(planets)
    sim_gr.run(**run_args, general_relativity=True)

    sim_nogr = swiftest.Simulation(simdir=f"{tmpdir}/nogr", verbose=False)
    sim_nogr.add_solar_system_body(planets)
    sim_nogr.run(**run_args, general_relativity=False)

    # %%
    # Extract Mercury's Longitude of Perihelion :math:`\varpi = \Omega + \omega`
    # --------------------------------------------------------------------------
    tr_gr = sim_gr.trajectory("Mercury", compute_elements=True)
    tr_nogr = sim_nogr.trajectory("Mercury", compute_elements=True)

    t_yr = ak.to_numpy(tr_gr.time)
    t_century = (t_yr * u.yr).to_value(100 * u.yr)
    varpi_gr = np.unwrap(ak.to_numpy(tr_gr.varpi), period=360.0)
    varpi_nogr = np.unwrap(ak.to_numpy(tr_nogr.varpi), period=360.0)

    # Relative precession in arcseconds
    deg2arcsec = u.deg.to(u.arcsec)
    dvarpi_gr_arcsec = (varpi_gr - varpi_gr[0]) * deg2arcsec
    dvarpi_nogr_arcsec = (varpi_nogr - varpi_nogr[0]) * deg2arcsec
    gr_excess_arcsec = dvarpi_gr_arcsec - dvarpi_nogr_arcsec

    # Linear fit over the 2,000-year span (arcsec / century)
    slope_gr = np.polyfit(t_century, dvarpi_gr_arcsec, 1)[0]
    slope_nogr = np.polyfit(t_century, dvarpi_nogr_arcsec, 1)[0]
    slope_excess = np.polyfit(t_century, gr_excess_arcsec, 1)[0]

    # Analytical Einstein formula: d(varpi)/dt = 6 * pi * GM / (c^2 * a * (1 - e^2) * P)
    a0 = float(tr_gr.a[0]) * u.au
    e0 = float(tr_gr.e[0])
    gm_sun = sim_gr.GU * u.au**3 / u.yr**2
    period = 2.0 * np.pi * np.sqrt(a0**3 / gm_sun)
    einstein = 6.0 * np.pi * gm_sun / (const.c**2 * a0 * (1.0 - e0**2)) / period * u.rad
    einstein_arcsec_century = einstein.to_value(u.arcsec / (100 * u.yr))

    print(f"Total precession (GR on)      : {slope_gr:7.2f} arcsec/century")
    print(f"Total precession (GR off)     : {slope_nogr:7.2f} arcsec/century")
    print(f"Isolated GR precession        : {slope_excess:7.2f} arcsec/century")
    print(f"Analytical Einstein prediction: {einstein_arcsec_century:7.2f} arcsec/century")

# %%
# Plot Total and Relativistic-Only Perihelion Precession
# ------------------------------------------------------
fig, axes = plt.subplots(2, 1, figsize=(9.5, 6.2), sharex=True, constrained_layout=True)

ax = axes[0]
ax.plot(t_yr, dvarpi_gr_arcsec / deg2arcsec, color="#1f77b4", lw=2.0, label="Swiftest WHM (GR enabled)")
ax.plot(t_yr, dvarpi_nogr_arcsec / deg2arcsec, color="#d62728", ls="--", lw=1.8, label="Swiftest WHM (Newtonian only)")
ax.set_ylabel(r"$\Delta \varpi$ (deg)")
ax.set_title("Mercury Perihelion Precession Over 2,000 Years")
ax.legend(loc="upper left", frameon=True)
ax.grid(alpha=0.25)

ax = axes[1]
ax.plot(t_yr, gr_excess_arcsec, color="#2ca02c", lw=2.2, label=f"Swiftest GR $-$ Newtonian ({slope_excess:.2f}''/century)")
ax.plot(
    t_yr,
    einstein_arcsec_century * t_century,
    color="black",
    ls=":",
    lw=1.8,
    label=f"Analytical Einstein ({einstein_arcsec_century:.2f}''/century)",
)
ax.set_xlabel("Time (yr)")
ax.set_ylabel(r"GR Excess $\Delta\varpi_{\rm GR} - \Delta\varpi_{\rm Newt}$ (arcsec)")
ax.set_title("Isolated Post-Newtonian General Relativistic Advance")
ax.legend(loc="upper left", frameon=True)
ax.grid(alpha=0.25)

plt.show()
