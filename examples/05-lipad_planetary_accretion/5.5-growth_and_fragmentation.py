r"""
Collisional Grinding, Growth and Fragmentation
==============================================

This example repeats the two tests of planetesimal size evolution of Levison, Duncan & Thommes (2012, Section 3.2).
In ``lipad`` each tracer stands for many planetesimals of one size and keeps its mass for the whole run; when its
planetesimals collide they grow or break up, and the tracer comes to stand for fewer, larger or more, smaller ones.
For each collision the specific impact energy is compared with the catastrophic disruption threshold
:math:`Q^*_D` (Benz & Asphaug 1999, basalt), which gives the mass of the largest remnant and the size distribution of
the fragments (Morbidelli et al. 2009). With probability equal to the largest remnant's share of the colliding mass the
target's planetesimals become largest remnants, and otherwise fragments drawn from that distribution. Velocities are
held fixed (no damping, stirring or dynamical friction), as in the paper, so only sizes evolve.

- **Grinding**: 1.3 Earth masses of 30 km planetesimals between 2.25 and 2.75 AU, with rms eccentricity 0.2. Their
  collisions are so violent that both bodies go straight to dust, so the mass left in planetesimals falls as
  :math:`M(t) = M_0 / (1 + R t)`, where :math:`R` is the collision rate of a planetesimal at the start. The paper
  does not give the inclinations; an rms inclination of 0.0075 gives the collision rate of its Figure 4. Here
  :math:`R` is also found independently of ``lipad``, by sampling the positions and velocities of the population on
  its Keplerian orbits and counting close pairs (the particle-in-a-box rate with the true orbital geometry).
- **Growth and fragmentation**: 1.6 Earth masses of 50 km planetesimals between 2 and 3 AU with rms eccentricity 0.01
  and inclination 0.005, represented by 20,000 tracers as in the paper. Collisions between equal bodies are gentle
  enough to merge them, while those onto smaller fragments erode and break them, so a tail of fragments develops
  while the largest bodies grow. The result is compared with the cumulative mass distribution from the Eulerian
  code of Morbidelli et al. (2009), read from Figure 5 of Levison et al. (2012).

Since no tracer here is heavy enough to feel the others, each one follows a Keplerian orbit, which the N-body step
integrates exactly at any step size, so long steps can be used. The grinding run takes under a minute and the growth
run about ten minutes.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

import swiftest

# %%
# Units and the Planetesimals
# ---------------------------
# Units are AU, solar masses and years.

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
MEARTH = 3.0034896e-6  # solar masses
GM_SUN = 4 * np.pi**2
S_FRAG = 1e5 / AU_CM  # smallest fragment, 1 km; smaller fragments are dust


def density(radius_km, mass_g):
    """Bulk density, in solar masses per cubic AU, of a sphere of the given radius and mass."""
    s = radius_km * 1e5 / AU_CM
    return mass_g / MSUN_G / (4 / 3 * np.pi * s**3)


def orbits(n, a, e_rms, i_rms, rng):
    """Semimajor axes uniform in a, and Rayleigh-distributed eccentricities and inclinations."""
    return {
        "a": rng.uniform(*a, n),
        "e": rng.rayleigh(e_rms / np.sqrt(2), n),
        "inc": np.rad2deg(rng.rayleigh(i_rms / np.sqrt(2), n)),
        "capom": rng.uniform(0, 360, n),
        "omega": rng.uniform(0, 360, n),
        "capm": rng.uniform(0, 360, n),
    }


def run_lipad(tmpdir, mtot, ntracer, radius_km, rho, a, e_rms, i_rms, tstop, dt, tstep_out, seed):
    """A ring of tracers whose planetesimals only collide."""
    s = radius_km * 1e5 / AU_CM
    m_ps = 4 / 3 * np.pi * rho * s**3
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="lipad",
        tstop=tstop,
        dt=dt,
        tstep_out=tstep_out,
        dump_cadence=0,
        gmtiny=GM_SUN * 1.0001 * mtot / ntracer,  # every tracer stays below the N-body threshold
        general_relativity=False,
        collision_model="merge",
        seed=seed,  # the collisions are random; a fixed seed makes the run repeatable
        verbose=False,
    )
    sim.set_lipad(
        nstat_ratio=2,
        density_ps=rho,
        radius_frag_min=S_FRAG,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=True,
        rmin_disk=0.7 * a[0],
        rmax_disk=1.3 * a[1],
        nbin_r=40,
        nbin_s=30,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"T{i:05d}" for i in range(ntracer)],
        **orbits(ntracer, a, e_rms, i_rms, np.random.default_rng(seed[1])),
        mass=np.full(ntracer, mtot / ntracer),
        radius=np.full(ntracer, s),
        mass_ps=np.full(ntracer, m_ps),
    )
    sim.run()
    data = sim.to_xarray("data")
    return data.time.values, data.mass.values, data.mass_ps.values, data.radius_ps.values


# %%
# Grinding
# --------
# 2000 tracers, each standing for about 11,000 planetesimals of 30 km.

GRIND = {"mtot": 1.3 * MEARTH, "radius_km": 30.0, "rho": 3.0 * AU_CM**3 / MSUN_G, "a": (2.25, 2.75)}  # 3 g/cm^3
GRIND.update({"e_rms": 0.2, "i_rms": 0.0075})


def collision_rate(case, nsample=400_000, nprobe=4000, eps=0.0075, seed=0):
    """Initial collision rate of a planetesimal, from a sample of the population's positions and velocities: the number
    density of neighbors within eps, times their mean relative speed, times the cross-section.
    """
    rng = np.random.default_rng(seed)
    el = orbits(nsample, case["a"], case["e_rms"], case["i_rms"], rng)
    a, e, inc = el["a"], el["e"], np.deg2rad(el["inc"])
    capom, omega, mean = np.deg2rad(el["capom"]), np.deg2rad(el["omega"]), np.deg2rad(el["capm"])
    ecc_anom = mean.copy()
    for _ in range(30):
        ecc_anom -= (ecc_anom - e * np.sin(ecc_anom) - mean) / (1 - e * np.cos(ecc_anom))
    n = np.sqrt(GM_SUN / a**3)
    denom = 1 - e * np.cos(ecc_anom)
    pq = [a * (np.cos(ecc_anom) - e), a * np.sqrt(1 - e**2) * np.sin(ecc_anom)]
    vpq = [-a * n * np.sin(ecc_anom) / denom, a * n * np.sqrt(1 - e**2) * np.cos(ecc_anom) / denom]

    def rotate(x, y):
        co, so, cw, sw, ci, si = np.cos(capom), np.sin(capom), np.cos(omega), np.sin(omega), np.cos(inc), np.sin(inc)
        return np.stack(
            [
                (co * cw - so * sw * ci) * x - (co * sw + so * cw * ci) * y,
                (so * cw + co * sw * ci) * x + (-so * sw + co * cw * ci) * y,
                sw * si * x + cw * si * y,
            ],
            axis=1,
        )

    r, v = rotate(*pq), rotate(*vpq)
    tree = cKDTree(r)
    s = case["radius_km"] * 1e5 / AU_CM
    m_ps = 4 / 3 * np.pi * case["rho"] * s**3
    nreal = case["mtot"] / m_ps
    rates = []
    for i in rng.choice(nsample, nprobe, replace=False):
        near = [j for j in tree.query_ball_point(r[i], eps) if j != i]
        speed = np.linalg.norm(v[near] - v[i], axis=1).sum() if near else 0.0
        rates.append(speed / (4 / 3 * np.pi * eps**3) * (nreal / nsample) * np.pi * (2 * s) ** 2)
    return np.mean(rates)


with tempfile.TemporaryDirectory() as tmpdir:
    t_g, mass_g, mps_g, rps_g = run_lipad(tmpdir, ntracer=2000, tstop=50000.0, dt=2.5, tstep_out=1000.0, seed=[7, 8], **GRIND)
frac_left = np.nansum(np.where(rps_g >= S_FRAG, mass_g, 0.0), axis=0) / GRIND["mtot"]
rate = collision_rate(GRIND)
print(f"Grinding: collision rate {rate:.2e} per year; mass left after {t_g[-1]:.0f} years {frac_left[-1]:.3f}")

# Figure 4 of Levison et al. (2012), read by eye
LDT12_FIG4 = {
    "t": [0, 10000, 20000, 30000, 40000, 50000],
    "lipad": [1.0, 0.93, 0.865, 0.81, 0.76, 0.715],
    "mbnl09": [1.0, 0.925, 0.855, 0.795, 0.745, 0.695],
}

fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
ax.plot(t_g, frac_left, "-", color="#1f77b4", lw=2, label="Swiftest lipad")
ax.plot(t_g, 1 / (1 + rate * t_g), "--", color="k", lw=1.5, label=r"$1/(1+Rt)$, $R$ from the orbits")
ax.plot(LDT12_FIG4["t"], LDT12_FIG4["lipad"], "o:", color="#1f77b4", mfc="none", label="LDT12 LIPAD (approx.)")
ax.plot(LDT12_FIG4["t"], LDT12_FIG4["mbnl09"], "s:", color="gray", mfc="none", label="LDT12 MBNL09 code (approx.)")
ax.set_xlabel("Time (yr)")
ax.set_ylabel("Fraction of mass remaining")
ax.set_title("Grinding of 30 km planetesimals (LDT12 Fig. 4)")
ax.grid(alpha=0.25)
ax.legend()

# %%
# Growth and Fragmentation
# ------------------------
# 20,000 tracers, each standing for about 320 planetesimals of 50 km and :math:`1.5 \times 10^{21}` g.

GROW = {"mtot": 1.6 * MEARTH, "radius_km": 50.0, "rho": density(50.0, 1.5e21), "a": (2.0, 3.0)}
GROW.update({"e_rms": 0.01, "i_rms": 0.005})
SNAPSHOTS = [2000, 10000, 50000, 200000]

with tempfile.TemporaryDirectory() as tmpdir:
    t_c, mass_c, mps_c, _ = run_lipad(tmpdir, ntracer=20000, tstop=SNAPSHOTS[-1], dt=5.0, tstep_out=1000.0, seed=[7, 9], **GROW)


def cumulative(k):
    """Cumulative number of planetesimals N(>m) in output frame k."""
    m = mps_c[:, k] * MSUN_G
    num = mass_c[:, k] / mps_c[:, k]
    ok = np.isfinite(m) & (m > 0)
    order = np.argsort(-m[ok])
    return m[ok][order], np.cumsum(num[ok][order])


# The cumulative distributions of the Eulerian code of Morbidelli et al. (2009), red curves of Figure 5 of Levison et
# al. (2012), digitized from the figure (good to about 10% in N)
# fmt: off
MBNL09_FIG5 = {
    2000: (
        [1.1e13, 7.9e13, 1.6e14, 2.9e14, 5.9e14, 1.1e15, 1.9e15, 3.5e15, 6.3e15, 1.1e16, 2.1e16, 3.7e16,
         6.7e16, 1.2e17, 2.2e17, 4e17, 7.2e17, 1.3e18, 2.3e18, 4.2e18, 7.6e18, 1.4e19, 2.5e19, 4.5e19, 8.1e19,
         1.5e20, 2.6e20, 4.8e20, 8.6e20, 1.2e21, 1.4e21, 1.6e21, 1.8e21, 2e21, 2.2e21, 2.5e21, 2.8e21, 3.2e21,
         3.6e21, 4e21],
        [8e8, 2.3e8, 1.3e8, 7.8e7, 4.8e7, 3.2e7, 2.3e7, 1.6e7, 1.2e7, 9.7e6, 8.2e6, 7e6, 7e6,
         6.3e6, 6.4e6, 5.9e6, 5.9e6, 5.8e6, 5.7e6, 5.8e6, 5.8e6, 5.8e6, 5.9e6, 5.8e6, 5.8e6,
         5.8e6, 5.9e6, 5.9e6, 5.9e6, 5.9e6, 5.9e6, 4e6, 4.4e5, 2.8e4, 4.8e3, 4.4e3, 4.3e3, 9.2e2,
         90, 12],
    ),
    10000: (
        [1.1e13, 1.9e13, 3.5e13, 6.2e13, 1.1e14, 2e14, 3.7e14, 6.6e14, 1.2e15, 2.2e15, 3.9e15, 7e15, 1.3e16,
         2.3e16, 4.1e16, 7.4e16, 1.3e17, 2.4e17, 4.4e17, 7.9e17, 1.4e18, 2.6e18, 4.6e18, 8.4e18, 1.5e19,
         2.7e19, 4.9e19, 8.9e19, 1.6e20, 2.9e20, 5.2e20, 9.4e20, 1.3e21, 1.5e21, 1.7e21, 1.9e21, 2.2e21,
         2.4e21, 2.7e21, 3.1e21, 3.5e21, 3.9e21, 4.4e21],
        [3.5e9, 3.4e9, 2.1e9, 1.3e9, 7.5e8, 4.6e8, 3.1e8, 1.8e8, 1.1e8, 7.4e7, 4.8e7, 3.2e7,
         2.1e7, 1.4e7, 1.1e7, 8.7e6, 7.2e6, 6.7e6, 6.2e6, 5.7e6, 5.4e6, 5.4e6, 5.4e6, 5.2e6,
         5.2e6, 5.4e6, 5.4e6, 5.4e6, 5.4e6, 5.4e6, 5.4e6, 5.4e6, 5.4e6, 4.9e6, 1.1e6, 1e5, 2.1e4,
         2e4, 2e4, 7.1e3, 1.8e3, 3.2e2, 1.3e2],
    ),
    50000: (
        [1.2e13, 2.2e13, 3.9e13, 7e13, 1.3e14, 2.3e14, 4.2e14, 7.5e14, 1.4e15, 2.4e15, 4.4e15, 8e15, 1.4e16,
         2.6e16, 4.7e16, 8.5e16, 1.5e17, 2.8e17, 5e17, 9.1e17, 1.6e18, 3e18, 5.3e18, 9.6e18, 1.7e19, 3.2e19,
         5.7e19, 1e20, 1.9e20, 3.4e20, 6.1e20, 1.1e21, 1.2e21, 1.4e21, 1.6e21, 1.8e21, 2e21, 2.2e21, 2.5e21,
         2.8e21, 3.2e21, 3.6e21, 4e21, 4.5e21, 5.1e21, 5.7e21, 6.5e21, 7.3e21, 8.2e21],
        [1.7e10, 1.5e10, 1.1e10, 6.5e9, 3.9e9, 2.4e9, 1.5e9, 9.4e8, 5.7e8, 3.4e8, 2.3e8, 1.4e8,
         8.4e7, 5.5e7, 3.6e7, 2.5e7, 1.8e7, 1.3e7, 9.7e6, 7.6e6, 6.3e6, 5.6e6, 5.6e6, 5.7e6,
         5.7e6, 5.7e6, 5.7e6, 5.7e6, 5.7e6, 5.7e6, 5.7e6, 5.7e6, 5.7e6, 5.7e6, 5.8e6, 5.2e6,
         1.8e6, 3.3e5, 1.1e5, 1e5, 1e5, 5.1e4, 2.1e4, 6e3, 1.8e3, 5.1e2, 1.1e2, 18, 3.5],
    ),
    200000: (
        [1.2e13, 2.2e13, 3.9e13, 7e13, 1.3e14, 2.3e14, 4.1e14, 7.4e14, 1.3e15, 2.4e15, 4.4e15, 7.9e15, 1.4e16,
         2.6e16, 4.6e16, 8.4e16, 1.5e17, 2.7e17, 4.9e17, 8.9e17, 1.6e18, 2.9e18, 5.2e18, 9.4e18, 1.7e19,
         3.1e19, 5.5e19, 1e20, 1.8e20, 3.3e20, 5.9e20, 1.1e21, 1.3e21, 1.5e21, 1.7e21, 1.9e21, 2.2e21, 2.4e21,
         2.7e21, 3.1e21, 3.5e21, 3.9e21, 4.4e21, 4.9e21, 5.5e21, 6.2e21, 7e21, 7.9e21, 8.9e21],
        [5.4e10, 5e10, 3.1e10, 1.9e10, 1.2e10, 7.3e9, 4.5e9, 2.8e9, 1.7e9, 1.1e9, 6.7e8, 4.1e8, 2.5e8,
         1.6e8, 1e8, 6e7, 4.1e7, 2.7e7, 1.8e7, 1.2e7, 6.8e6, 5.2e6, 4.7e6, 4.8e6, 4.8e6, 4.8e6,
         4.8e6, 4.8e6, 4.8e6, 4.8e6, 4.8e6, 4.8e6, 4.7e6, 4.7e6, 3e6, 1e6, 4.2e5, 3.3e5, 3.3e5,
         2.6e5, 1.5e5, 6.6e4, 3e4, 1.3e4, 5.9e3, 2.1e3, 6.8e2, 1.8e2, 35],
    ),
}
# fmt: on

fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharex=True, sharey=True, constrained_layout=True)
m_line = np.logspace(13, 23, 50)
for ax, t in zip(axes.flat, SNAPSHOTS, strict=True):
    k = int(np.argmin(np.abs(t_c - t)))
    m, n = cumulative(k)
    ax.step(m, n, where="post", color="k", lw=1.5, label="Swiftest lipad")
    ax.plot(*MBNL09_FIG5[t], "-", color="#d62728", lw=1.5, label="MBNL09 code (LDT12 Fig. 5)")
    ax.plot(m_line, GROW["mtot"] / 20000 * MSUN_G / m_line, "-", color="#17becf", lw=1, label="one tracer")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e13, 1e23)
    ax.set_ylim(1, 1e12)
    ax.set_title(f"t = {t:.0f} yr")
    ax.grid(alpha=0.25)
for ax in axes[1]:
    ax.set_xlabel("Mass (g)")
for ax in axes[:, 0]:
    ax.set_ylabel("N(>m)")
axes[0, 0].legend(loc="lower left")

for t in SNAPSHOTS:
    k = int(np.argmin(np.abs(t_c - t)))
    m, n = cumulative(k)
    print(f"Growth: t = {t:6.0f} yr  largest {m[0]:.2e} g  N(>2.5e21 g) {n[m > 2.5e21][-1] if (m > 2.5e21).any() else 0:.2e}")

# %%
# Results
# -------
# The grinding run follows :math:`1/(1+Rt)` with the collision rate found from the orbits, and the curves of
# Levison et al. In the growth run the largest bodies grow at the rate of the Eulerian code, and once the tail of
# fragments holds a significant mass its shape matches too. As the paper discusses, early on ``lipad`` cannot show a
# tail below the cyan line, where a single tracer stands for more bodies than the tail contains.
#
# References:
#
# - Benz, W., Asphaug, E., 1999. Catastrophic disruptions revisited. Icarus 142, 5-20.
# - Levison, H. F., Duncan, M. J., Thommes, E., 2012. A Lagrangian integrator for planetary accretion and dynamics
#   (LIPAD). AJ 144, 119.
# - Morbidelli, A., Bottke, W. F., Nesvorny, D., Levison, H. F., 2009. Asteroids were born big. Icarus 204, 558-573.

plt.show()
