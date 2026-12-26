r"""
Triaxial Non-Spherical Gravity Around Chariklo (Spherical Harmonics)
====================================================================

Small bodies such as the ringed centaur (10199) Chariklo are markedly triaxial, producing strong
non-axisymmetric gravitational perturbations on nearby ring particles and satellites. Swiftest
supports full rotating spherical-harmonic gravity fields via :math:`4\pi`-normalized coefficients
``c_lm`` (which can be passed directly or generated from principal axes with
:func:`swiftest.clm_from_ellipsoid` when ``pyshtools`` is installed).
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Compute Chariklo's :math:`4\pi`-Normalized Ellipsoid Gravity Coefficients
# -------------------------------------------------------------------------
# Following Leiva et al. (2017), Chariklo's Jacobi ellipsoid has semi-axes
# :math:`a = 157` km, :math:`b = 139` km, :math:`c = 86` km, reference radius :math:`R_0 = 123` km,
# and rotation period :math:`P_{\rm rot} = 7.004` hours. :func:`swiftest.clm_from_ellipsoid` expands the gravity field
# of a homogeneous body of that shape in Swiftest's geodesy (:math:`4\pi`) normalization, relative to :math:`R_0`.

cb_mass = 6.1e18 * u.kg
ref_radius = 123.0  # km
a_ax, b_ax, c_ax = 157.0, 139.0, 86.0  # km
cb_rot = [0.0, 0.0, 1.0] * u.cycle / (7.004 * u.hour)
density = (cb_mass / (4.0 / 3.0 * np.pi * a_ax * b_ax * c_ax * u.km**3)).to_value(u.kg / u.km**3)

c_lm, _ = swiftest.clm_from_ellipsoid(
    cb_mass.to_value(u.kg), density, a_ax, b_ax, c_ax, lmax=4, lref_radius=True, ref_radius=ref_radius
)

print(f"Reference radius : {ref_radius:.1f} km")
print(f"C_20 (oblateness): {c_lm[0, 2, 0]:+.5f}")
print(f"C_22 (ellipticity): {c_lm[0, 2, 2]:+.5f}")

# %%
# Integrate Ring Particles Around Rotating Triaxial Chariklo
# ----------------------------------------------------------
# We place three test particles spanning Chariklo's inner-to-ring radial zone (260, 320, and
# 391 km — the location of Chariklo's C1R ring) and integrate for 10 days.

radii_km = [260.0, 320.0, 391.0]
tp_names = [f"Ring_{int(r)}km" for r in radii_km]

with tempfile.TemporaryDirectory() as tmpdir:
    sim_tri = swiftest.Simulation(simdir=f"{tmpdir}/triaxial", DU="km", TU="d", MU="kg", integrator="symba", verbose=False)
    sim_tri.add_body(
        name="Chariklo",
        mass=cb_mass,
        radius=ref_radius,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        rot=cb_rot,
        c_lm=c_lm,
    )
    sim_tri.add_body(
        name=tp_names,
        a=radii_km,
        e=[0.005, 0.005, 0.005],
        inc=[2.0, 2.0, 2.0],
        capom=[0.0, 60.0, 120.0],
        omega=[0.0, 0.0, 0.0],
        capm=[0.0, 90.0, 180.0],
    )
    sim_tri.run(tstart=0.0, tstop=10.0, dt=0.005, tstep_out=0.05)

    trajs = {}
    for name in tp_names:
        tr = sim_tri.trajectory(name, compute_elements=True)
        trajs[name] = (
            ak.to_numpy(tr.time),
            ak.to_numpy(tr.a),
            ak.to_numpy(tr.e),
            ak.to_numpy(tr.inc),
        )

# %%
# Plot Non-Axisymmetric Orbital Perturbations Across Radial Distance
# ------------------------------------------------------------------
# Closer to the rotating triaxial body, the :math:`C_{22}` sectorial potential drives stronger
# short-period oscillations in semi-major axis and forced eccentricity.

fig, axes = plt.subplots(3, 1, figsize=(9.5, 7.2), sharex=True, constrained_layout=True)
colors = ["#d62728", "#1f77b4", "#2ca02c"]
labels = ["$a_0 = 260$ km (inner zone)", "$a_0 = 320$ km (mid zone)", "$a_0 = 391$ km (C1R ring)"]

for name, col, lbl in zip(tp_names, colors, labels, strict=True):
    t_d, a_km, e_val, inc_deg = trajs[name]
    axes[0].plot(t_d, a_km - a_km[0], color=col, lw=1.3, label=lbl)
    axes[1].plot(t_d, e_val, color=col, lw=1.3, label=lbl)
    axes[2].plot(t_d, inc_deg, color=col, lw=1.3, label=lbl)

axes[0].set_ylabel(r"$\Delta a = a - a_0$ (km)")
axes[0].set_title("Orbital Perturbations Around Rotating Triaxial Chariklo ($l_{\\max} = 4$)")
axes[0].legend(loc="upper right", ncol=3, fontsize=8.5, frameon=True)
axes[0].grid(alpha=0.25)

axes[1].set_ylabel("Osculating Eccentricity $e$")
axes[1].grid(alpha=0.25)

axes[2].set_xlabel("Time (days)")
axes[2].set_ylabel("Inclination $i$ (deg)")
axes[2].grid(alpha=0.25)

plt.show()
