r"""
Tidal Damping of a Rubble-Pile Secondary's Libration
====================================================

A binary asteroid's secondary turns once per orbit, but an impact, such as that of NASA's DART spacecraft on
Dimorphos, leaves it librating about that lock. The tides that its primary raises on it damp the libration, at a rate
set by how a rubble pile deforms and dissipates. This example compares three secondaries like Dimorphos, librating by
10 degrees about the direction to a Didymos-like primary:

* a rigid one, whose libration goes on undamped,
* a viscous rubble pile, with the ``rheology="rubble_pile_excited"`` preset: the elastic Love number of Goldreich &
  Sari (2009), :math:`k_2 = 10^{-5} (R / 1\,\mathrm{km})`, and the :math:`Q/k_2 = 50` that Burnett et al. (2026) find in
  discrete element models of a Dimorphos-like body in an excited state, flat over a band of tidal periods,
* a rubble pile whose dissipation is granular friction (Nimmo & Matsuyama 2019), modeled by modes that slip by friction
  (``friction_yield``): each is a spring in series with a slider, which holds while the tide sweeps less than its yield
  and slides beyond it. Three of them, with yields spread by factors of two, make an Iwan model.

The viscous pile damps the libration toward zero. The frictional one damps it as fast at first, but its modes stick one
by one as the libration shrinks, and the last one leaves it with an amplitude near the smallest threshold, 2 degrees:
friction cannot damp a libration that sweeps the tide less than its yield. Its energy loss stops there.

Didymos is spherical here, so that only the tides of Dimorphos act. The three runs cover 3 years each and take a few
seconds together.
"""

import tempfile

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.transform import Rotation

import swiftest

# %%
# The Binary
# ----------
#
# Didymos and Dimorphos after DART, roughly: masses from Daly et al. (2023), and for Dimorphos an ellipsoid with
# semi-axes of 90, 70 and 60 m, whose moments of inertia per :math:`m R^2` follow from its axes. Its free libration has
# the frequency :math:`n \sqrt{3 (B - A) / C}`.

M_didymos, M_dimorphos, a_binary = 5.4e11, 4.3e9, 1.19  # kg, kg, km
axes = np.array([0.090, 0.070, 0.060])  # km
R_dimorphos = np.prod(axes) ** (1 / 3)
Ip = np.array([axes[1] ** 2 + axes[2] ** 2, axes[0] ** 2 + axes[2] ** 2, axes[0] ** 2 + axes[1] ** 2]) / (5 * R_dimorphos**2)
libration0 = 10.0  # degrees
years = 3.0

# %%
# The Frictional Modes
# --------------------
#
# The tide of Didymos on Dimorphos has the size :math:`k_f \sqrt{2/3}\,(M_p / M_s) (R_s / a)^3` per :math:`m R^2`
# (Frobenius norm), and a libration by an angle :math:`\theta` turns it by :math:`\theta` back and forth, which sweeps
# it by about :math:`2 \theta` times that. A mode with the Love number :math:`k_i` holds the share :math:`k_i / k_f` of
# it, so the yield at which a libration of :math:`\theta_i` makes it slip is :math:`2 \theta_i k_i \sqrt{2/3}\,(M_p /
# M_s) (R_s / a)^3`.

tide = np.sqrt(2 / 3) * (M_didymos / M_dimorphos) * (R_dimorphos / a_binary) ** 3
thresholds = np.radians([2.0, 4.0, 8.0])
k_mode = np.full(3, 0.04)
frictional = {
    "k2_elastic": 1e-5 * R_dimorphos,
    "k2_mode": k_mode,
    "relaxation_time": np.zeros(3),
    "friction_yield": 2 * thresholds * k_mode * tide,
}
cases = {"Rigid": {}, "Viscous rubble pile": {"rheology": "rubble_pile_excited"}, "Frictional rubble pile": frictional}

# %%
# The Runs
# --------
#
# Dimorphos starts with its long axis toward Didymos and spins faster than its mean motion, so that it librates by 10
# degrees. The figure of a responding body starts in the steady state of its motion, and its frozen part is what is left
# of its observed figure, so all three start with the same shape.


def libration_angle(sim):
    """The angle of the long axis of Dimorphos from the direction to Didymos (degrees)."""
    body = sim.to_xarray("data").sel(name="Dimorphos")
    long_axis = Rotation.from_quat(body.attitude.values[:, [1, 2, 3, 0]]).apply([1.0, 0.0, 0.0])
    toward = -body.rh.values / np.linalg.norm(body.rh.values, axis=1)[:, np.newaxis]
    angle = np.arctan2(np.cross(toward, long_axis)[:, 2], np.sum(toward * long_axis, axis=1))
    return (body.time.values * u.day).to_value(u.yr), np.degrees(angle)


results = {}
with tempfile.TemporaryDirectory() as tmp:
    for label, response in cases.items():
        sim = swiftest.Simulation(simdir=f"{tmp}/{label.split()[0]}", integrator="whm", MU="kg", DU="km", TU="d",
                                  general_relativity=False, rotation=True, compute_conservation_values=True,
                                  verbose=False)  # fmt: skip
        n = np.sqrt(sim.GU * (M_didymos + M_dimorphos) / a_binary**3)
        period = 2 * np.pi / n
        w0 = n * np.sqrt(3 * (Ip[1] - Ip[0]) / Ip[2])
        sim.set_parameter(tstop=years * u.yr, dt=period / 100, tstep_out=12 * period / 100)
        sim.add_body(name="Didymos", mass=M_didymos, radius=0.38, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(name="Dimorphos", mass=M_dimorphos, radius=R_dimorphos, a=a_binary,
                     rot=[0.0, 0.0, np.degrees(n + np.radians(libration0) * w0)], Ip=Ip, attitude=[0.0, 0.0, 0.0, 1.0],
                     **response)  # fmt: skip
        sim.run()
        t, angle = libration_angle(sim)
        led = sim.ledger
        tides = led[led.name == "tides"]
        energy = -np.asarray(tides.E) * u.kg * u.km**2 / u.day**2
        results[label] = (t, angle, (np.asarray(tides.time) * u.day).to_value(u.yr), energy.to_value(u.J))
        print(f"{label}: libration amplitude over the last month {np.abs(angle[t > years - 1 / 12]).max():.2f} deg")
print(f"Period of the free libration: {(2 * np.pi / w0 * u.day).to(u.hour):.1f}, orbital period {(period * u.day).to(u.hour):.2f}")

# %%
# The Libration and the Energy Dissipated
# ---------------------------------------
#
# The envelope of the libration angle, its largest size over each five days (several libration periods), and the energy
# that the tides took from the rotation and the orbit. The dashed lines mark the thresholds of the three frictional modes.

colors = {"Rigid": "#7f7f7f", "Viscous rubble pile": "#1f77b4", "Frictional rubble pile": "#d62728"}
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6.5), sharex=True)
for label, (t, angle, te, dissipated) in results.items():
    span = (5 * u.day).to_value(u.yr)  # the envelope's window
    window = np.floor(t / span).astype(int)
    envelope = np.array([np.abs(angle[window == w]).max() for w in np.unique(window)])
    ax1.plot((np.unique(window) + 0.5) * span, envelope, color=colors[label], lw=2, label=label)
    if label != "Rigid":
        ax2.plot(te, dissipated, color=colors[label], lw=2, label=label)
for threshold in np.degrees(thresholds):
    ax1.axhline(threshold, color=colors["Frictional rubble pile"], lw=1, ls="--", alpha=0.6)
ax1.set_ylabel("Libration amplitude (deg)")
ax1.set_ylim(0, 11)
ax1.legend(frameon=False)
ax2.set_ylabel("Energy dissipated (J)")
ax2.set_xlabel("Time (y)")
ax2.legend(frameon=False)
for ax in (ax1, ax2):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=0.2)
fig.tight_layout()
plt.show()
