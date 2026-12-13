r"""
Planetesimals to Embryos in a Dissipating Gas Disk
==================================================

This example sets up the "Nominal" simulation of Walsh & Levison (2019, Section 2.1), which follows the inner Solar
System from planetesimals to planets with every process of LIPAD on: gas drag and Type I damping in a gas disk that
dissipates, collisional damping, viscous stirring, dynamical friction, growth and fragmentation of planetesimals down to
1 m, promotion of tracers to sub-embryos and embryos, and collisions between embryos that can bounce or fragment.

The Nominal disk holds 3.32 Earth masses of planetesimals of radius 30 km (with a 1-sigma spread of 3 km) between 0.7
and 3.0 AU, with surface density :math:`\propto r^{-3/2}`, in 5000 tracers of density 3 g/cm\ :sup:`3`. The gas has a
midplane density of :math:`1.4 \times 10^{-9}` g/cm\ :sup:`3` at 1 AU, falling off as :math:`r^{-9/4}`, a scale height of
0.05 AU at 1 AU flaring as :math:`r^{1.25}`, and decays exponentially with an e-folding time of 2 Myr. Jupiter and Saturn
start on circular orbits at 3.5 and 6 AU with one Earth mass each (Walsh & Levison move them to 5.0 and 9.2 AU and give
them their real masses at 4 Myr, which this example, run to at most a few Myr, does not reach).

The paper leaves out the initial eccentricities and inclinations of the planetesimals, which here have Rayleigh
distributions with rms values of twice and once the reduced Hill radius of a planetesimal, as in Kokubo & Ida (2000). It
names Type I eccentricity damping (Tanaka & Ward 2004) but not migration, so Type I migration is off.

The growth of the largest body near 1 AU is compared with Figure 3 of the paper: the Nominal run of the original LIPAD
and the semi-analytic growth of Chambers (2006). The full Nominal run takes days; by default this script runs it at
reduced resolution for 20,000 years, about an hour on a laptop, which shows the first, runaway decade of growth. Set the
environment variable ``WL19_SIMDIR`` to the directory of a longer run made with ``run()`` to plot that one instead.
"""

import os
import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Units and the Nominal Disk
# --------------------------
# Units are AU, solar masses and years.

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
MEARTH = 3.0034896e-6
RHO = 3.0 * AU_CM**3 / MSUN_G  # 3 g/cm^3
R_PS, SIGMA_R_PS = 30e5 / AU_CM, 3e5 / AU_CM  # 30 +- 3 km
A_IN, A_OUT, M_DISK, N_TRACER = 0.7, 3.0, 3.32 * MEARTH, 5000

# Gallery run: the same surface density, with fewer tracers over the inner part of the disk, for a short time
GALLERY = {"ntracer": 1000, "a_out": 1.3, "tstop": 2.0e4}


def disk_mass(a_out, a_in=A_IN):
    """Mass of the Nominal disk between a_in and a_out: with surface density proportional to r^(-3/2), the mass inside r
    grows as r^(1/2).
    """
    return M_DISK * (np.sqrt(a_out) - np.sqrt(a_in)) / (np.sqrt(A_OUT) - np.sqrt(A_IN))


# %%
# The LIPAD Run
# -------------
# Each tracer stands for many planetesimals of the same size. Tracers sit just below ``gmtiny``; LIPAD's default
# embryo mass, 100 times a tracer, separates sub-embryos from embryos.


def run(simdir, ntracer=N_TRACER, a_out=A_OUT, tstop=2.0e6, tstep_out=1.0e4, dt=0.02, seed=1, e_hill=2.0, i_hill=1.0):
    """Builds and runs the Nominal simulation of Walsh & Levison (2019) in simdir, with ntracer tracers between 0.7 AU
    and a_out at the Nominal surface density. The initial eccentricities and inclinations have Rayleigh distributions
    with rms values of e_hill and i_hill reduced Hill radii of a planetesimal.
    """
    rng = np.random.default_rng(seed)
    mtr = disk_mass(a_out) / ntracer
    m_ps = 4 * np.pi * RHO * R_PS**3 / 3
    hill = (2 * m_ps / 3) ** (1 / 3)  # reduced Hill radius of a planetesimal
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=dt,
        tstep_out=tstep_out,
        dump_cadence=1,  # write every output: I/O is negligible next to the run
        general_relativity=False,
        collision_model="merge",
        rmin=0.1,
        rmax=100.0,
        seed=[seed, seed + 1],  # the statistical processes are random; a fixed seed makes the run repeatable
        verbose=False,
    )
    sim.set_parameter(gmtiny=sim.GU * mtr * (1 + 1e-7))
    sim.set_lipad(
        density_ps=RHO,
        radius_frag_min=1e2 / AU_CM,  # 1 m; smaller fragments are dust and leave the run
        embryo_fragmentation=True,
        self_gravity=True,
        gas_density0=1.4e-9 * AU_CM**3 / MSUN_G,
        gas_density_index=2.25,
        gas_scale_height0=0.05,
        gas_flare=1.25,
        gas_tdecay=2.0e6,
        type1=True,
        type1_ca=0.0,  # damping only
        rmin_disk=0.3,
        rmax_disk=3.5,
        nbin_r=100,
        nbin_s=30,
    )
    sim.add_solar_system_body("Sun")
    # Jupiter and Saturn of the first 4 Myr: one Earth mass each, on circular orbits at 3.5 and 6 AU
    sim.add_body(
        name=["Jupiter", "Saturn"],
        a=[3.5, 6.0],
        e=[0.0, 0.0],
        inc=[0.0, 0.0],
        capom=[0.0, 0.0],
        omega=[0.0, 0.0],
        capm=[0.0, 180.0],
        mass=[MEARTH, MEARTH],
        radius=[4.26e-5, 4.26e-5],
    )
    # Semimajor axes drawn from the r^(-3/2) surface density: the mass inside a grows as sqrt(a)
    u = rng.uniform(np.sqrt(A_IN), np.sqrt(a_out), ntracer)
    radius_ps = np.clip(rng.normal(R_PS, SIGMA_R_PS, ntracer), 0.5 * R_PS, 1.5 * R_PS)
    sim.add_body(
        name=[f"T{i:05d}" for i in range(ntracer)],
        a=u**2,
        e=rng.rayleigh(e_hill * hill / np.sqrt(2), ntracer),
        inc=np.rad2deg(rng.rayleigh(i_hill * hill / np.sqrt(2), ntracer)),
        capom=rng.uniform(0, 360, ntracer),
        omega=rng.uniform(0, 360, ntracer),
        capm=rng.uniform(0, 360, ntracer),
        mass=np.full(ntracer, mtr),
        radius=np.full(ntracer, (3 * mtr / (4 * np.pi * RHO)) ** (1 / 3)),
        mass_ps=4 * np.pi * RHO * radius_ps**3 / 3,
    )
    sim.run()
    return sim


# %%
# The Largest Body Near 1 AU
# --------------------------
# Until a body outgrows its tracer, the largest bodies are planetesimals inside tracers, whose size is the tracer's
# planetesimal mass. After that they are sub-embryos and embryos, whose size is their own mass.


def largest_near(data, gmtiny, a0, da):
    """Mass of the largest body with semimajor axis within da of a0 in each output frame: the planetesimal mass of a
    tracer, or the mass of a sub-embryo or embryo. The central body and the giant planets are left out.
    """
    a = data.a.values
    mass = data.mass.values
    mps = data.mass_ps.values
    gm = data.Gmass.values
    names = data.name.values.astype(str)
    keep = ~np.isin(names, ["Sun", "Jupiter", "Saturn"])
    near = keep[:, None] & np.isfinite(a) & (np.abs(a - a0) < da) & (mass > 0)
    body = np.where(gm >= gmtiny, mass, mps)
    return np.where(near.any(axis=0), np.nanmax(np.where(near, body, -np.inf), axis=0), np.nan)


simdir = os.environ.get("WL19_SIMDIR")
if simdir:
    sim = swiftest.Simulation(simdir=simdir, read_data=True, verbose=False)
    data = sim.data
else:
    with tempfile.TemporaryDirectory() as tmpdir:
        sim = run(tmpdir, ntracer=GALLERY["ntracer"], a_out=GALLERY["a_out"], tstop=GALLERY["tstop"], tstep_out=1.0e3)
        data = sim.to_xarray("data").load()
gmtiny = sim.param["GMTINY"]
t_myr = data.time.values / 1e6
m1au = largest_near(data, gmtiny, 1.0, 0.05) / MEARTH

# %%
# The Published Results
# ---------------------
# The Nominal run of the original LIPAD (blue) and the growth of Chambers (2006) with its fit to :math:`t^3` (black),
# digitized from Figure 3 of Walsh & Levison (2019), good to about 10%.
# fmt: off
WL19_FIG3_LIPAD = (
    [0.0100, 0.0201, 0.0300, 0.0402, 0.0494, 0.0596, 0.0685, 0.0804, 0.0922, 0.122, 0.199, 0.234, 0.293, 0.494,
     0.98, 1.27, 2.2, 2.9, 3.4, 3.9, 4.8, 5.5, 6.7],
    [2.0e-6, 4.4e-6, 1.45e-5, 2.4e-5, 4.0e-5, 1.03e-4, 1.55e-4, 2.6e-4, 4.0e-4, 6.1e-4, 7.0e-4, 2.1e-3, 2.1e-3, 6.2e-3,
     1.2e-2, 1.2e-2, 9.6e-2, 1.05e-1, 1.11e-1, 1.24e-1, 1.2e-1, 1.26e-1, 1.25e-1],
)
WL19_FIG3_CHAMBERS = (
    [0.0211, 0.0272, 0.0366, 0.0456, 0.0604, 0.0969, 0.124, 0.151, 0.201, 0.262, 0.319, 0.428, 0.524, 0.616, 0.751,
     0.946, 2.22, 3.11, 4.35],
    [1.36e-5, 2.32e-5, 4.75e-5, 8.42e-5, 1.72e-4, 6.29e-4, 1.18e-3, 2.03e-3, 4.43e-3, 8.42e-3, 1.36e-2, 2.65e-2,
     3.50e-2, 4.55e-2, 5.62e-2, 6.44e-2, 6.96e-2, 6.84e-2, 6.90e-2],
)
# fmt: on

# %%
# Comparison
# ----------

fig, ax = plt.subplots(figsize=(6.5, 4.5))
ax.loglog(*WL19_FIG3_CHAMBERS, "ko", ms=5, label="Chambers (2006)")
ax.loglog(*WL19_FIG3_LIPAD, "o-", color="tab:blue", ms=4, label="LIPAD (legacy) Nominal (Walsh & Levison 2019)")
ok = np.isfinite(m1au) & (t_myr > 0)
ax.loglog(t_myr[ok], m1au[ok], "s-", color="tab:red", ms=3, label="This run")
ax.set_xlabel("Time (Myr)")
ax.set_ylabel(r"Largest body at 0.95-1.05 AU ($M_\oplus$)")
ax.set_xlim(1e-3, 10)
ax.set_ylim(1e-7, 1)
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
plt.show()

# %%
# What to Expect
# --------------
# The largest bodies near 1 AU run away from the 30 km planetesimals within the first 10,000 years. In the gallery run
# they grow at the slope of the LIPAD Nominal run but about three times ahead of it, near Chambers (2006). The early
# growth depends on the unstated initial eccentricities: with rms values ten times larger (20 and 10 reduced Hill
# radii), the largest body near 1 AU reaches :math:`6.6 \times 10^{-7}\,M_\oplus` at 10,000 years instead of
# :math:`6.9 \times 10^{-6}`, which brackets the :math:`2 \times 10^{-6}` of Walsh & Levison. In the paper the
# largest bodies pass :math:`10^{-3}\,M_\oplus` near 0.1 Myr, slower than Chambers' :math:`t^3` once the
# planetesimals grind down, and stop near the isolation mass, about 0.1 Earth masses at 1 AU, by 2 Myr. The short
# gallery run covers only the runaway phase.
