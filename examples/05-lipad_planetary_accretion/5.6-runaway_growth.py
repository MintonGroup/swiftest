r"""
Runaway Growth Under a Product Kernel
=====================================

This example repeats the runaway growth test of Levison, Duncan & Thommes (2012, Section 3.3). Wetherill (1990)
solved the coagulation equation analytically for a population of :math:`n_0` bodies of mass :math:`m_0` that merge
whenever they collide, with bodies of masses :math:`m_i` and :math:`m_j` colliding at the rate
:math:`A_{ij} = \gamma (m_i/m_0)(m_j/m_0)`. In terms of the normalized time :math:`\eta = \gamma n_0 t`, the number of
bodies of mass :math:`k m_0` is

.. math::

    n_k(\eta) = n_0 \frac{k^{k-2} \eta^{k-1} e^{-k\eta}}{k!},

and the mass-weighted mean mass is :math:`m_0 / (1 - \eta)`. At :math:`\eta = 1` the mean diverges: a single runaway
body detaches from the distribution and grows to hold a fraction

.. math::

    g(\eta) = 1 + W(-\eta e^{-\eta}) / \eta

of the mass for :math:`\eta > 1`, where :math:`W` is the principal branch of the Lambert function (this is Equation 34
of Levison et al. in closed form).

With ``collision_kernel="PRODUCT"``, LIPAD replaces its physical collision rates with this kernel. Positions and
velocities play no part, and colliding planetesimals always merge. As in the paper, the population starts with
:math:`10^{20}` bodies of :math:`10^6` g (40 cm), represented by 1000 tracers of :math:`10^{23}` g; a second run uses
5000 tracers. A tracer whose planetesimals reach the tracer's mass is promoted to a sub-embryo and leaves the
statistical populations; the paper stops its run at that point.

Each tracer's planetesimals evolve together, as a representative of the mass they hold, so they meet planetesimals of
every size: mass in a small planetesimal swept up by a larger one moves to the larger size. Under this kernel the
growth rate diverges as the runaway forms, so LIPAD splits each step into substeps short enough that planetesimals
grow by about 2% by accreting smaller ones (the paper's version of LIPAD used a variable time step instead). The two
runs take about 10 seconds and a minute.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gammaln, lambertw

import swiftest

# %%
# The Population and the Analytic Solution
# -----------------------------------------
# Units are AU, solar masses and years. With :math:`\gamma = 1 / (n_0 \, \mathrm{yr})`, :math:`\eta` is the time in
# years.

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
M0_G = 1e6  # initial planetesimal mass (g)
N0 = 1e20  # initial number of planetesimals
MTOT_G = N0 * M0_G
RHO = M0_G / (4 / 3 * np.pi * 40.0**3) * AU_CM**3 / MSUN_G  # 40 cm for 1e6 g, in solar masses per cubic AU


def log_nk(k, eta):
    """Natural log of the number of bodies of mass k m0 (Wetherill 1990), for k treated as continuous. Above k = 1000
    Stirling's series replaces log k!, so that the large terms cancel analytically rather than in floating point.
    """
    k = np.asarray(k, dtype=float)
    exact = (k - 2) * np.log(k) + (k - 1) * np.log(eta) - k * eta - gammaln(k + 1)
    stirling = -2.5 * np.log(k) - 0.5 * np.log(2 * np.pi) + k * (1 - eta + np.log(eta)) - np.log(eta) - 1 / (12 * k)
    return np.log(N0) + np.where(k < 1000, exact, stirling)


def analytic_cumulative(eta, kmax=1e18):
    """Mass (g) and cumulative number N(>=m) of the continuous distribution: an exact sum up to k = 10^4 and an
    integral over a logarithmic grid above it.
    """
    kd = np.arange(1.0, 1e4)
    kc = np.logspace(4, np.log10(kmax), 4000)
    nd = np.exp(log_nk(kd, eta))
    nc = np.exp(log_nk(kc, eta)) * kc  # per unit ln k
    seg = 0.5 * (nc[1:] + nc[:-1]) * np.diff(np.log(kc))
    tail_c = np.append(np.cumsum(seg[::-1])[::-1], 0.0)
    tail_d = np.cumsum(nd[::-1])[::-1] + tail_c[0]
    return np.concatenate([kd, kc]) * M0_G, np.concatenate([tail_d, tail_c])


K_GRID = np.logspace(0, 18, 400001)


def largest_analytic(eta):
    """The largest mass in the continuous distribution: the largest k m0 with n_k > 1."""
    return K_GRID[log_nk(K_GRID, eta) > 0].max() * M0_G


def largest_resolved(eta, mtr_g):
    """The largest mass a tracer of mass mtr can resolve: the largest k m0 with n_k k m0 > mtr."""
    return K_GRID[log_nk(K_GRID, eta) + np.log(K_GRID * M0_G) > np.log(mtr_g)].max() * M0_G


def gel_fraction(eta):
    """Fraction of the mass in the runaway body (zero before eta = 1)."""
    eta = np.asarray(eta, dtype=float)
    w = np.real(lambertw(-eta * np.exp(-eta)))
    return np.where(eta > 1, 1 + w / np.maximum(eta, 1e-300), 0.0)


# %%
# Running LIPAD
# -------------
# The tracers sit on nearly circular orbits at 1 AU. They feel only the Sun, and with damping, stirring and dynamical
# friction switched off nothing but the planetesimal sizes evolves. The tracers are given masses just below GMTINY,
# so that one whose planetesimals reach its mass is promoted.


def run_lipad(tmpdir, ntracer, tstop, seed):
    """Returns eta, the planetesimal masses of the tracers (g; NaN once promoted) and the promoted mask."""
    mtr = MTOT_G / ntracer / MSUN_G
    m0 = M0_G / MSUN_G
    s0 = (3 * m0 / (4 * np.pi * RHO)) ** (1 / 3)
    rng = np.random.default_rng(seed[1])
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="lipad",
        tstop=tstop,
        dt=0.0025,
        tstep_out=0.0025,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=seed,  # the collisions are random; a fixed seed makes the run repeatable
        verbose=False,
    )
    sim.set_parameter(gmtiny=sim.GU * mtr * (1 + 1e-9), verbose=False)
    sim.set_lipad(
        nstat_ratio=1,
        density_ps=RHO,
        radius_frag_min=0.1 * s0,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        collision_kernel="PRODUCT",
        kernel_gamma=1 / N0,
        kernel_mass0=m0,
        rmin_disk=0.5,
        rmax_disk=1.5,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"T{i:05d}" for i in range(ntracer)],
        a=rng.uniform(0.99, 1.01, ntracer),
        e=np.full(ntracer, 1e-4),
        inc=np.full(ntracer, 1e-3),
        capom=rng.uniform(0, 360, ntracer),
        omega=rng.uniform(0, 360, ntracer),
        capm=rng.uniform(0, 360, ntracer),
        mass=np.full(ntracer, mtr),
        radius=np.full(ntracer, s0),
        mass_ps=np.full(ntracer, m0),
    )
    sim.run()
    data = sim.to_xarray("data")
    tracers = data.sel(name=[n for n in data.name.values if n.startswith("T")])
    promoted = (tracers.Gmass >= sim.param["GMTINY"]).values.T
    mps = np.where(promoted, np.nan, tracers.mass_ps.values.T * MSUN_G)
    return data.time.values, mps, promoted


RUNS = {}
for ntracer, seed in ((1000, [90, 1]), (5000, [90, 5])):
    with tempfile.TemporaryDirectory() as tmpdir:
        RUNS[ntracer] = run_lipad(tmpdir, ntracer, 1.1, seed)

for ntracer, (eta, _, promoted) in RUNS.items():
    first = eta[np.argmax(promoted.any(axis=1))]
    print(
        f"{ntracer} tracers: first promotion at eta = {first:.3f}; promoted mass fraction at eta = 1.05: "
        f"{promoted[np.argmin(np.abs(eta - 1.05))].mean():.3f} (analytic {gel_fraction(1.05):.3f})"
    )

# %%
# The Largest Body
# ----------------
# The analog of Figure 7 of Levison et al.: the largest planetesimal (a promoted tracer counts as one body of the
# tracer's mass), with the largest mass in the analytic distribution (thick) and the largest mass a tracer can
# resolve, where the bodies of one size hold a tracer's mass (thin).

COLORS = {1000: "#1f77b4", 5000: "#2ca02c"}
eta_line = np.linspace(0.01, 1.1, 221)
fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
ax.plot(eta_line, [largest_analytic(e) for e in eta_line], "-", color="#d62728", lw=2.5, label="W90, largest body")
for ntracer, (eta, mps, promoted) in RUNS.items():
    mtr_g = MTOT_G / ntracer
    largest = np.where(promoted.any(axis=1), mtr_g, np.nanmax(mps, axis=1))
    ax.plot(eta, largest, "-", color=COLORS[ntracer], lw=1.5, label=f"Swiftest-LIPAD, {ntracer} tracers")
    ax.plot(
        eta_line,
        [largest_resolved(e, mtr_g) for e in eta_line],
        ":",
        color=COLORS[ntracer],
        lw=1,
        label=f"largest resolved by {ntracer} tracers",
    )
ax.axvline(1.0, color="gray", ls="--", lw=1)
ax.set_yscale("log")
ax.set_xlim(0, 1.1)
ax.set_ylim(1e6, 1e24)
ax.set_xlabel(r"$\eta = \gamma n_0 t$")
ax.set_ylabel("Largest mass (g)")
ax.set_title("Runaway growth under a product kernel (LDT12 Fig. 7)")
ax.grid(alpha=0.25)
ax.legend(loc="upper left", fontsize=8)

# %%
# The Mass Distribution
# ---------------------
# The analog of Figure 8: the cumulative number of planetesimals in the tracers that have not been promoted, against
# the analytic distribution. The cyan line is the number of planetesimals one tracer stands for, the fewest bodies of
# one mass that the 5000 tracers can show.

SNAPSHOTS = [0.3, 0.6, 0.9, 0.97, 1.0, 1.05]
fig, axes = plt.subplots(2, 3, figsize=(12, 7.5), sharex=True, sharey=True, constrained_layout=True)
m_line = np.logspace(6, 23, 50)
for ax, target in zip(axes.flat, SNAPSHOTS, strict=True):
    m, n = analytic_cumulative(target)
    ax.plot(m, n, "-", color="#d62728", lw=2, label="W90")
    for ntracer, (eta, mps, _) in RUNS.items():
        k = int(np.argmin(np.abs(eta - target)))
        mk = mps[k][np.isfinite(mps[k])]
        order = np.argsort(-mk)
        ax.step(
            mk[order],
            np.cumsum(MTOT_G / ntracer / mk[order]),
            where="post",
            color=COLORS[ntracer],
            lw=1.2,
            label=f"Swiftest-LIPAD, {ntracer} tracers",
        )
    ax.plot(m_line, MTOT_G / 5000 / m_line, "-", color="#17becf", lw=1, label="one of 5000 tracers")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e6, 1e23)
    ax.set_ylim(1, 3e20)
    ax.set_title(rf"$\eta$ = {target}")
    ax.grid(alpha=0.25)
for ax in axes[1]:
    ax.set_xlabel("Mass (g)")
for ax in axes[:, 0]:
    ax.set_ylabel(r"$N(\geq m)$")
axes[0, 0].legend(loc="lower left", fontsize=8)

# %%
# Mean Mass and Runaway Mass
# --------------------------
# Every tracer holds the same mass, so the mean planetesimal mass over the tracers is the mass-weighted mean of the
# distribution, :math:`m_0/(1-\eta)` before the runaway. After it, the mass of the promoted tracers is compared with
# the mass of the runaway, :math:`g(\eta)`.

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
eta_mean = np.linspace(0, 0.99, 200)
ax1.plot(eta_mean, M0_G / (1 - eta_mean), "-", color="#d62728", lw=2, label=r"W90, $m_0/(1-\eta)$")
eta_gel = np.linspace(0.9, 1.1, 201)
ax2.plot(eta_gel, gel_fraction(eta_gel), "-", color="#d62728", lw=2, label="W90 runaway")
for ntracer, (eta, mps, promoted) in RUNS.items():
    ax1.plot(eta, np.nanmean(mps, axis=1), "-", color=COLORS[ntracer], lw=1.5, label=f"Swiftest-LIPAD, {ntracer} tracers")
    ax2.plot(eta, promoted.mean(axis=1), "-", color=COLORS[ntracer], lw=1.5, label=f"promoted, {ntracer} tracers")
ax1.set_yscale("log")
ax1.set_xlim(0, 1.0)
ax1.set_ylim(1e6, 1e10)
ax1.set_xlabel(r"$\eta$")
ax1.set_ylabel("Mass-weighted mean mass (g)")
ax2.set_xlim(0.9, 1.1)
ax2.set_xlabel(r"$\eta$")
ax2.set_ylabel("Fraction of the mass")
for ax in (ax1, ax2):
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

# %%
# Results
# -------
# The mass distribution of the tracers follows Wetherill's solution down to the cyan line, where a single tracer
# stands for more bodies than the distribution holds, at every :math:`\eta`, and the mass-weighted mean follows
# :math:`m_0/(1-\eta)` until the runaway nears. The largest tracers lie between the largest analytic body and the
# largest mass a tracer can resolve, and the runaway (the first promotion) comes at :math:`\eta \approx 1.01` with
# 5000 tracers and :math:`\eta \approx 0.96` with 1000. Levison et al. found :math:`\eta = 1.05` and 1.09 with
# LIPAD, a 5-9% delay that they traced to the tracer resolution; in both codes the onset moves toward
# :math:`\eta = 1` as the number of tracers grows. With 1000 tracers, each of :math:`10^{23}` g, the tail of the
# distribution near the runaway mass is held by only a few tracers, so the first of them to break away does so early
# and the mean mass runs ahead of the solution.
#
# After the runaway the promoted tracers hold less mass than Wetherill's runaway with 5000 tracers. Once promoted,
# a sub-embryo takes no further part in the statistical collisions, so it no longer sweeps up the distribution as the
# analytic runaway does. Mass still reaches the promoted bodies, but only through tracers that meet a large tracer
# and are promoted in turn. The paper stops its run at the first promotion for the same reason.
#
# References:
#
# - Levison, H. F., Duncan, M. J., Thommes, E., 2012. A Lagrangian integrator for planetary accretion and dynamics
#   (LIPAD). AJ 144, 119.
# - Wetherill, G. W., 1990. Comparison of analytical and physical modeling of planetesimal accumulation. Icarus 88,
#   336-354.

plt.show()
