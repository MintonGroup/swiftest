r"""
Sub-embryo Migration
====================

This example repeats the migration test of Levison, Duncan & Thommes (2012, Section 3.5). A sub-embryo of
:math:`6.8 \times 10^{-4}` Earth masses sits at 1 AU in a disk of 0.6 Earth masses spread from 0.915 to 1.085 AU. In a
direct N-body integration the disk is 200,000 planetesimals, each 227 times lighter than the sub-embryo, which is heavy
enough for planetesimal-driven migration (Kirsh et al. 2009). LIPAD instead uses 1000 tracers, each about as heavy as
the sub-embryo itself (1/1.13 of its mass), so the sub-embryo cannot migrate by scattering them directly. The paper
quotes mass ratios of 200 and 1.01, but the masses it gives make them 227 and 1.13, which are used here. LIPAD's
migration routine computes, from three-body encounters with the planetesimals the tracers stand for, the rate at
which the sub-embryo's orbit would change, and applies it smoothly.

The planetesimals have no gravity of their own in either code, and only dynamical friction and migration act on the
sub-embryo. The paper does not give the initial eccentricities and inclinations; here the rms eccentricity is 0.0015
and the rms inclination half that.

Planetesimal-driven migration starts as a random walk and runs away in a direction set by chance, so one run says
little about another. The example runs eight LIPAD realizations, which take about fifteen minutes in all, and
compares them with a direct integration of the 200,000 planetesimals with Swiftest's SyMBA (which takes about three
hours, and so is given as a table) and with Figure 11 of the paper.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Units and the Disk
# ------------------
# Units are AU, solar masses and years.

MEARTH = 3.0034896e-6
AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO = 3.0 * AU_CM**3 / MSUN_G  # 3 g/cm^3
M_EMB = 6.8e-4 * MEARTH
MDISK = 0.6 * MEARTH
NTRACER, NDIRECT = 1000, 200000
TSTOP = 3500.0
SEEDS = range(1, 9)
RHILL = (M_EMB / 3) ** (1 / 3)  # Hill radius of the sub-embryo at 1 AU
m_tr = MDISK / NTRACER
print(f"Sub-embryo / tracer mass {M_EMB / m_tr:.2f}; sub-embryo / planetesimal mass {M_EMB * NDIRECT / MDISK:.0f}")


def radius(m):
    return (3 * m / (4 * np.pi * RHO)) ** (1 / 3)


# %%
# The LIPAD Runs
# --------------
# ``gmtiny`` lies between the tracer and sub-embryo masses, so the sub-embryo is a sub-embryo and the tracers are
# tracers, and ``mass_embryo`` is well above the sub-embryo's mass. Collisional damping, viscous stirring and
# fragmentation among the tracers are off, since the planetesimals of the direct integration do not interact. The
# sub-embryo's radius is tiny, so it does not sweep up tracers, which would move it by jumps of its own mass.


def lipad_run(seed):
    """Semimajor axis of the sub-embryo every 70 yr in one LIPAD realization."""
    rng = np.random.default_rng(seed)
    with tempfile.TemporaryDirectory() as tmpdir:
        sim = swiftest.Simulation(
            simdir=tmpdir,
            integrator="lipad",
            tstop=TSTOP,
            dt=0.01,
            istep_out=7000,
            dump_cadence=0,
            general_relativity=False,
            collision_model="merge",
            seed=[seed, 7],
            rmin=0.05,
            verbose=False,
        )
        sim.set_parameter(gmtiny=sim.GU * 0.5 * (M_EMB + m_tr), verbose=False)
        sim.set_lipad(
            mass_embryo=10 * M_EMB,
            collisional_damping=False,
            viscous_stirring=False,
            fragmentation=False,
            nbin_r=40,
            nbin_s=10,
            rmin_disk=0.8,
            rmax_disk=1.25,
        )
        sim.add_solar_system_body("Sun")
        sim.add_body(name="E", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=M_EMB, radius=1e-7)
        sim.add_body(
            name=[f"T{i:04d}" for i in range(NTRACER)],
            a=rng.uniform(0.915, 1.085, NTRACER),
            e=rng.rayleigh(0.0015, NTRACER),
            inc=np.rad2deg(rng.rayleigh(0.00075, NTRACER)),
            capom=rng.uniform(0, 360, NTRACER),
            omega=rng.uniform(0, 360, NTRACER),
            capm=rng.uniform(0, 360, NTRACER),
            mass=np.full(NTRACER, m_tr),
            radius=np.full(NTRACER, radius(m_tr)),
            mass_ps=np.full(NTRACER, MDISK / NDIRECT),
        )
        sim.run()
        data = sim.to_xarray("data")
        return data.time.values, data.a.sel(name="E").values


runs = [lipad_run(seed) for seed in SEEDS]

# %%
# The Direct Integration
# ----------------------
# The direct reference was made with Swiftest's SyMBA from the same setup with 200,000 planetesimals of
# :math:`3 \times 10^{-6}` Earth masses in place of the tracers (``rng.rayleigh(0.0015, 200000)`` and so on, with
# seed 1), ``gmtiny`` at half the sub-embryo's mass so that the planetesimals do not attract one another, and output
# every 70 yr.
# fmt: off
# Semimajor axis of the sub-embryo every 70 yr in a direct SyMBA integration of the sub-embryo and 200,000
# planetesimals (see the text above)
DIRECT_T = np.arange(0.0, 3501.0, 70.0)
DIRECT_A = np.array([
    1.000000, 0.999469, 0.999658, 1.000024, 1.000014, 1.000254, 1.000160, 0.999876, 0.999777, 0.999933, 0.999946,
    1.000002, 1.000052, 1.000079, 1.000276, 1.000204, 0.999912, 0.999858, 0.999609, 0.999737, 0.999522, 0.999255,
    0.999500, 0.999750, 1.000003, 1.000820, 1.001588, 1.001946, 1.001983, 1.002711, 1.003145, 1.004191, 1.005184,
    1.006247, 1.007027, 1.007353, 1.008063, 1.008251, 1.008858, 1.008801, 1.009631, 1.009824, 1.010077, 1.009998,
    1.010281, 1.010785, 1.011495, 1.012100, 1.012915, 1.013600, 1.014484,
])
# Figure 11 of Levison et al. (2012), digitized every 50 yr (good to about 1e-4 AU): SyMBA (cyan) and LIPAD (red).
# Both curves start from the same point, at 0.99935 AU.
FIG11_T = np.arange(0.0, 3501.0, 50.0)
FIG11_SYMBA = np.array([
    0.99935, 0.99919, 0.99925, 0.99894, 0.99876, 0.99867, 0.99884, 0.99881, 0.99887, 0.99886, 0.99907, 0.99883,
    0.99901, 0.99884, 0.99903, 0.99905, 0.99904, 0.99913, 0.99904, 0.99901, 0.99897, 0.99881, 0.99873, 0.99851,
    0.99824, 0.99821, 0.99837, 0.99846, 0.99846, 0.99851, 0.99838, 0.99825, 0.99826, 0.99803, 0.99777, 0.99726,
    0.99717, 0.99687, 0.99656, 0.99645, 0.99614, 0.99602, 0.99582, 0.99561, 0.99515, 0.99493, 0.99473, 0.99454,
    0.99438, 0.99401, 0.99378, 0.99343, 0.99286, 0.99237, 0.99208, 0.99185, 0.99152, 0.99118, 0.99102, 0.99064,
    0.99049, 0.99008, 0.98961, 0.98943, 0.98885, 0.98814, 0.98774, 0.98711, 0.98657, 0.98607, 0.98561,
])
FIG11_LIPAD = np.array([
    0.99935, 0.99891, 0.99834, 0.99754, 0.99678, 0.99673, 0.99672, 0.99721, 0.99765, 0.99763, 0.99754, 0.99696,
    0.99642, 0.99662, 0.99682, 0.99691, 0.99699, 0.99685, 0.99671, 0.99666, 0.99656, 0.99619, 0.99586, 0.99588,
    0.99592, 0.99620, 0.99646, 0.99641, 0.99632, 0.99620, 0.99609, 0.99608, 0.99608, 0.99615, 0.99630, 0.99658,
    0.99682, 0.99661, 0.99637, 0.99585, 0.99534, 0.99520, 0.99508, 0.99492, 0.99473, 0.99418, 0.99365, 0.99347,
    0.99325, 0.99266, 0.99202, 0.99086, 0.98979, 0.98954, 0.98935, 0.98939, 0.98944, 0.98930, 0.98917, 0.98901,
    0.98884, 0.98838, 0.98787, 0.98686, 0.98581, 0.98456,
])  # to 3250 yr, where the curve leaves the figure
# fmt: on

# %%
# Results
# -------
# The left panel shows the change in the sub-embryo's semimajor axis, in Hill radii, in each run. The right panel
# shows how far each run has moved by 3500 yr, whichever way.

fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5), width_ratios=[2.2, 1], constrained_layout=True)
for k, (t, a) in enumerate(runs):
    ax.plot(t, (a - a[0]) / RHILL, color="0.6", lw=1, label="Swiftest-LIPAD, 1000 tracers" if k == 0 else None)
ax.plot(DIRECT_T, (DIRECT_A - DIRECT_A[0]) / RHILL, color="k", lw=2, label="Swiftest SyMBA, 200,000 planetesimals")
ax.plot(FIG11_T, (FIG11_SYMBA - FIG11_SYMBA[0]) / RHILL, color="#17becf", lw=2, label="SyMBA (LDT12 Fig. 11)")
ax.plot(FIG11_T[: len(FIG11_LIPAD)], (FIG11_LIPAD - FIG11_SYMBA[0]) / RHILL, color="#d62728", lw=2,
        label="LIPAD (legacy), LDT12 Fig. 11")
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("Time (yr)")
ax.set_ylabel(r"$\Delta a / r_H$")
ax.set_xlim(0, TSTOP)
ax.legend(loc="lower left", fontsize=9)
ax.grid(alpha=0.25)

moved = np.array([abs(a[-1] - a[0]) for _, a in runs]) / RHILL
bx.plot(np.zeros_like(moved), moved, "o", color="0.45", ms=7, label="Swiftest-LIPAD")
bx.plot([1], [abs(DIRECT_A[-1] - DIRECT_A[0]) / RHILL], "s", color="k", ms=8, label="Swiftest SyMBA")
bx.plot([1], [abs(FIG11_SYMBA[-1] - FIG11_SYMBA[0]) / RHILL], "s", color="#17becf", ms=8, label="SyMBA (LDT12)")
bx.set_xticks([0, 1], ["Swiftest-LIPAD", "direct"])
bx.set_xlim(-0.6, 1.6)
bx.set_ylim(bottom=0)
bx.set_ylabel(r"$|\Delta a| / r_H$ at 3500 yr")
bx.legend(loc="lower center", fontsize=9)
bx.grid(alpha=0.25)

print(f"|da| / r_H at 3500 yr: LIPAD {', '.join(f'{x:.1f}' for x in moved)} (median {np.median(moved):.1f})")
print(f"  direct SyMBA {abs(DIRECT_A[-1] - DIRECT_A[0]) / RHILL:.1f}; LDT12 SyMBA "
      f"{abs(FIG11_SYMBA[-1] - FIG11_SYMBA[0]) / RHILL:.1f}")

# %%
# In both codes the sub-embryo migrates by many Hill radii in 3500 yr, which it could not do in LIPAD without the
# migration routine, since the tracers are as heavy as it is. The direct integrations, ours and the paper's, wander
# for about 1500 yr and then run away, here outward and in the paper inward. The LIPAD runs start to drift sooner and
# more noisily, as the paper also found, and they run away in either direction. Across the realizations they move about
# 0.6 times as far as the two direct runs, which lie near the top of the LIPAD spread, as does the paper's single LIPAD
# run. More direct realizations would show how much of this difference is chance.
#
# References:
#
# - Kirsh, D. R., Duncan, M., Brasser, R., Levison, H. F., 2009. Simulations of planet migration driven by
#   planetesimal scattering. Icarus 199, 197-209.
# - Levison, H. F., Duncan, M. J., Thommes, E., 2012. A Lagrangian integrator for planetary accretion and dynamics
#   (LIPAD). AJ 144, 119.

plt.show()
