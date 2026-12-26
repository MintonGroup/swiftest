r"""
Oblate Central Body (J2) Nodal and Apsidal Precession
=====================================================

An oblate central body induces secular regression of the longitude of ascending node
(:math:`\dot{\Omega} < 0`) and precession of the argument of pericenter (:math:`\dot{\omega}`).
Swiftest lets you specify oblateness either via zonal moments (``j2rp2``, ``j4rp4``) or via
normalized spherical harmonic coefficients (``c_lm``). This example verifies both representations
against each other and against the classic analytical secular :math:`J_2` rates.
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Define an Oblate Central Body and Orbiting Test Particle
# --------------------------------------------------------
# We construct a flattened oblate body (units: km, days, kg) and compute its unnormalized
# :math:`J_2` and corresponding :math:`4\pi`-normalized :math:`C_{20} = -J_2 / \sqrt{5}` term.

cb_mass = 6.1e18 * u.kg
cb_radius = 123.0  # km
cb_rot = [0.0, 0.0, 1.0] * u.cycle / (7.004 * u.hour)

j2 = 0.08
j2rp2 = j2 * cb_radius**2

c_lm = np.zeros((2, 3, 3))
c_lm[0, 2, 0] = -j2 / np.sqrt(5.0)

a0, e0, inc0 = 400.0, 0.05, 15.0  # km, -, deg

with tempfile.TemporaryDirectory() as tmpdir:
    sim_j2 = swiftest.Simulation(simdir=f"{tmpdir}/j2", DU="km", TU="d", MU="kg", integrator="symba", verbose=False)
    sim_j2.add_body(
        name="OblateBody",
        mass=cb_mass,
        radius=cb_radius,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        rot=cb_rot,
        j2rp2=j2rp2,
    )
    sim_j2.add_body(name="Orbiter", a=a0, e=e0, inc=inc0, capom=0.0, omega=0.0, capm=0.0)
    sim_j2.run(tstart=0.0, tstop=30.0, dt=0.01, tstep_out=0.2)

    sim_sh = swiftest.Simulation(simdir=f"{tmpdir}/sh", DU="km", TU="d", MU="kg", integrator="symba", verbose=False)
    sim_sh.add_body(
        name="OblateBody",
        mass=cb_mass,
        radius=cb_radius,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        rot=cb_rot,
        c_lm=c_lm,
    )
    sim_sh.add_body(name="Orbiter", a=a0, e=e0, inc=inc0, capom=0.0, omega=0.0, capm=0.0)
    sim_sh.run(tstart=0.0, tstop=30.0, dt=0.01, tstep_out=0.2)

    tr_j2 = sim_j2.trajectory("Orbiter", compute_elements=True)
    tr_sh = sim_sh.trajectory("Orbiter", compute_elements=True)

    t_d = ak.to_numpy(tr_j2.time)
    capom_j2 = np.rad2deg(np.unwrap(np.deg2rad(ak.to_numpy(tr_j2.capom))))
    omega_j2 = np.rad2deg(np.unwrap(np.deg2rad(ak.to_numpy(tr_j2.omega))))
    capom_sh = np.rad2deg(np.unwrap(np.deg2rad(ak.to_numpy(tr_sh.capom))))
    omega_sh = np.rad2deg(np.unwrap(np.deg2rad(ak.to_numpy(tr_sh.omega))))

    # %%
    # Compare Against Analytical Secular :math:`J_2` Precession Rates
    # ---------------------------------------------------------------
    # First-order secular rates:
    # :math:`\dot{\Omega} = -\frac{3}{2} n J_2 \left(\frac{R}{p}\right)^2 \cos i`
    # and :math:`\dot{\omega} = \frac{3}{4} n J_2 \left(\frac{R}{p}\right)^2 (5\cos^2 i - 1)`.

    gm_cb = sim_j2.GU * cb_mass.to_value(u.kg)
    n_mean = np.sqrt(gm_cb / a0**3)  # rad / day
    p_semi = a0 * (1.0 - e0**2)
    inc_rad = np.deg2rad(inc0)

    d_capom_dt = np.rad2deg(-1.5 * n_mean * j2 * (cb_radius / p_semi) ** 2 * np.cos(inc_rad))
    d_omega_dt = np.rad2deg(0.75 * n_mean * j2 * (cb_radius / p_semi) ** 2 * (5.0 * np.cos(inc_rad) ** 2 - 1.0))

    max_diff_deg = max(float(np.max(np.abs(capom_j2 - capom_sh))), float(np.max(np.abs(omega_j2 - omega_sh))))
    print(f"Analytical dOmega/dt        : {d_capom_dt:+.3f} deg/day")
    print(f"Analytical domega/dt        : {d_omega_dt:+.3f} deg/day")
    print(f"Max |j2rp2 - c_lm| angle err: {max_diff_deg:.3e} deg")

# %%
# Visualize Nodal Regression and Apsidal Advance
# ----------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)

ax = axes[0]
ax.plot(t_d, capom_j2, color="#1f77b4", lw=2.2, label="Swiftest (j2rp2)")
ax.plot(t_d, capom_sh, color="#e67e22", ls="--", lw=1.6, label="Swiftest (c_lm, $C_{20}$)")
ax.plot(t_d, d_capom_dt * t_d, color="black", ls=":", lw=1.6, label="Secular analytical theory")
ax.set_xlabel("Time (days)")
ax.set_ylabel(r"Longitude of Ascending Node $\Omega$ (deg)")
ax.set_title(r"Nodal Regression ($\dot{\Omega} < 0$)")
ax.legend(loc="best", frameon=True)
ax.grid(alpha=0.25)

ax = axes[1]
ax.plot(t_d, omega_j2, color="#2ca02c", lw=2.2, label="Swiftest (j2rp2)")
ax.plot(t_d, omega_sh, color="#d62728", ls="--", lw=1.6, label="Swiftest (c_lm, $C_{20}$)")
ax.plot(t_d, d_omega_dt * t_d, color="black", ls=":", lw=1.6, label="Secular analytical theory")
ax.set_xlabel("Time (days)")
ax.set_ylabel(r"Argument of Pericenter $\omega$ (deg)")
ax.set_title(r"Apsidal Precession ($\dot{\omega} > 0$)")
ax.legend(loc="best", frameon=True)
ax.grid(alpha=0.25)

plt.show()
