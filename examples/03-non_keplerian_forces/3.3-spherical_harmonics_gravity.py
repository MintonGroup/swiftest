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

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Compute Chariklo's :math:`4\pi`-Normalized Ellipsoid Gravity Coefficients
# -------------------------------------------------------------------------
# Following Leiva et al. (2017), Chariklo's Jacobi ellipsoid has semi-axes
# :math:`a = 157` km, :math:`b = 139` km, :math:`c = 86` km, reference radius :math:`R_0 = 123` km,
# and rotation period :math:`P_{\rm rot} = 7.004` hours. For a homogeneous triaxial ellipsoid,
# the exact unnormalized degree-2 and degree-4 Stokes coefficients follow Balmino (1994), which
# we convert to Swiftest's geodesy (:math:`4\pi`) normalization.

cb_mass = 6.1e18  # kg
ref_radius = 123.0  # km
a_ax, b_ax, c_ax = 157.0, 139.0, 86.0  # km
cb_t_rot = 7.004 / 24.0  # days
cb_rot = [[0.0, 0.0, 360.0 / cb_t_rot]]  # deg / day


def triaxial_ellipsoid_clm(a: float, b: float, c: float, r0: float) -> np.ndarray:
    """Return 4-pi (geodesy) normalized C_lm up to degree l=4 for a homogeneous triaxial ellipsoid."""
    c_lm = np.zeros((2, 5, 5), dtype=np.float64)
    c_lm[0, 0, 0] = 1.0

    # Unnormalized degree-2 terms (Balmino 1994)
    c20_u = (2.0 * c**2 - a**2 - b**2) / (10.0 * r0**2)
    c22_u = (a**2 - b**2) / (20.0 * r0**2)

    # Unnormalized degree-4 terms (Balmino 1994)
    c40_u = (15.0 / 7.0) * (c20_u**2 + 2.0 * c22_u**2)
    c42_u = (5.0 / 7.0) * c20_u * c22_u
    c44_u = (5.0 / 28.0) * c22_u**2

    # Convert to 4-pi geodesy normalization: C_lm_bar = C_lm / sqrt((2 - delta_m0)*(2l+1)*(l-m)!/(l+m)!)
    c_lm[0, 2, 0] = c20_u / np.sqrt(5.0)
    c_lm[0, 2, 2] = c22_u / np.sqrt(5.0 / 12.0)
    c_lm[0, 4, 0] = c40_u / np.sqrt(9.0)
    c_lm[0, 4, 2] = c42_u / np.sqrt(2.0 * 9.0 / 360.0)
    c_lm[0, 4, 4] = c44_u / np.sqrt(2.0 * 9.0 / 40320.0)
    return c_lm


c_lm = triaxial_ellipsoid_clm(a_ax, b_ax, c_ax, ref_radius)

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
    sim_tri = swiftest.Simulation(simdir=f"{tmpdir}/triaxial", DU2M=1e3, TU="d", MU="kg", integrator="symba", verbose=False)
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
    sim_tri.run(tstart=0.0, tstop=10.0, dt=0.005, tstep_out=0.05, dump_cadence=0)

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
