r"""
A Pebble Layer Held Up by Turbulence
====================================

In a laminar gas disk, solids settle toward the midplane: drag damps their vertical oscillation, and in the limit of
small Stokes number :math:`\mathrm{St} = \Omega t_s` they fall at their terminal speed :math:`v_z = -\Omega\,\mathrm{St}\,z`,
so a layer of grains thins as :math:`e^{-\Omega\,\mathrm{St}\,t}`. Turbulence in the gas stirs them back up. Settling
balances turbulent diffusion when the layer has the rms thickness

.. math::

   \sigma_z^2 = \frac{D_z}{\Omega\,\mathrm{St}} ,

with :math:`D_z` the vertical diffusion coefficient of the grains (Dubrulle, Morfill & Sterzik 1995; Youdin & Lithwick
2007). With the alpha prescription the gas diffuses with :math:`D = \alpha c_s H`, and LIPAD (Levison, Kretke & Duncan
2015) stirs a body with a random kick of :math:`\sqrt{D\,\delta t}/t_s` in a random direction after each drag substep
:math:`\delta t`. Its velocity then performs a random walk that drag pulls back within :math:`t_s`, and its position
diffuses with :math:`D_z = D/6` in each direction: each direction gets a third of the kicks' variance, and the walk adds
half of it per unit time. The variance of the layer thus relaxes as

.. math::

   \sigma_z^2(t) = \sigma_{\rm eq}^2 + \left(\sigma_0^2 - \sigma_{\rm eq}^2\right) e^{-2\Omega\,\mathrm{St}\,t},
   \qquad \sigma_{\rm eq}^2 = \frac{\alpha H^2}{6\,\mathrm{St}} .

That holds while the layer is thin compared with the gas. In a thicker one the grains high up meet thinner gas, so
their Stokes number, :math:`\mathrm{St}_0 e^{z^2/z_s^2}` with :math:`z_s` the gas scale length below, is larger and they
settle faster. The steady layer then has the profile
:math:`\rho_s \propto \exp[-(\Omega\,\mathrm{St}_0 z_s^2 / 2 D_z)(e^{z^2/z_s^2} - 1)]`, which this example uses for
:math:`\sigma_{\rm eq}`.

This example follows layers of 1 cm grains at 1 AU in a minimum-mass (Hayashi) nebula, in a laminar disk and with
:math:`\alpha = 10^{-4}`, :math:`10^{-3}` and :math:`10^{-2}`. At this size the gas drag is in the free-molecular
(Epstein) regime, :math:`t_s = \rho_p s / (\rho_g v_{\rm th})`, which gives :math:`\mathrm{St} \approx 2.7 \times 10^{-3}`,
so the grains move at their terminal velocity and the integrator moves them by a random step of :math:`\sqrt{D\,\Delta t}`
each N-body step :math:`\Delta t`, the net effect of the kicks over it.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# The Gas Disk and the Grains
# ---------------------------
# Units are AU, solar masses and years. The nebula is Hayashi's: midplane density
# :math:`\rho_g = 1.4 \times 10^{-9} \, \mathrm{g\,cm^{-3}} \, (r / 1 \, \mathrm{AU})^{-2.75}`, Gaussian in height,
# :math:`\rho_g \propto \exp(-z^2/z_s^2)`, with :math:`z_s = 0.047 \, \mathrm{AU} \, (r / 1 \, \mathrm{AU})^{1.25}`, so the
# scale height is :math:`H = z_s / \sqrt{2}` and the isothermal sound speed :math:`c_s = H \Omega`. The grains have a
# density of 3 g/cm^3.

GCC = 1e3 * swiftest.constants.AU2M**3 / swiftest.constants.MSun  # 1 g/cm^3 in solar masses per AU^3
RHO_G0 = 1.4e-9 * GCC
RHO_P = 3.0 * GCC
ZS0 = 0.047
GM_SUN = 4 * np.pi**2
OMEGA = np.sqrt(GM_SUN)  # at 1 AU, per year
H = ZS0 / np.sqrt(2)
S = 0.01 / swiftest.constants.AU2M  # 1 cm
V_TH = np.sqrt(8 / np.pi) * H * OMEGA
ST = OMEGA * RHO_P * S / (RHO_G0 * V_TH)
print(f"Stokes number of the grains at 1 AU: {ST:.2e}")

NTR = 200
SIGMA0 = 0.01  # initial rms height, in AU
TSTOP = 150.0
ALPHAS = [0.0, 1e-4, 1e-3, 1e-2]

# %%
# Run One Disk per Alpha
# ----------------------
# The grains start on circular orbits between 0.98 and 1.02 AU, with heights drawn from a Gaussian of rms
# :math:`\sigma_0 = 0.01` AU. Each tracer stands for many grains, and only the gas acts on them.

rng = np.random.default_rng(2015)
a = rng.uniform(0.98, 1.02, NTR)
inc = np.rad2deg(np.abs(rng.normal(0.0, SIGMA0, NTR)) / a)
capom = rng.uniform(0, 360, NTR)
capm = rng.uniform(0, 360, NTR)
names = [f"G{i:03d}" for i in range(NTR)]

sigma = {}
with tempfile.TemporaryDirectory() as tmpdir:
    for alpha in ALPHAS:
        sim = swiftest.Simulation(
            simdir=f"{tmpdir}/alpha{alpha:g}",
            integrator="lipad",
            tstop=TSTOP,
            dt=0.05,
            istep_out=30,
            dump_cadence=0,
            gmtiny=GM_SUN * 1e-9,
            general_relativity=False,
            seed=[15, 2015],
            verbose=False,
        )
        lipad = {"gas_density0": RHO_G0, "density_ps": RHO_P, "nstat_ratio": 3, "collisional_damping": False}
        lipad |= {"viscous_stirring": False, "dynamical_friction": False, "migration": False, "short_tstop": True}
        lipad |= {"radius_frag_min": 1e-16, "radius_dust": 1e-17}
        if alpha > 0:
            lipad |= {"turbulence": True, "turb_alpha": alpha}
        sim.set_lipad(**lipad)
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name=names,
            a=a,
            e=np.zeros(NTR),
            inc=inc,
            capom=capom,
            omega=np.zeros(NTR),
            capm=capm,
            mass=np.full(NTR, 1e-12),
            radius=np.full(NTR, S),
            radius_ps=np.full(NTR, S),
        )
        sim.run()
        data = sim.to_xarray("data")
        z = data.rh.sel(name=names, space="z").values
        sigma[alpha] = np.sqrt(np.mean(z**2, axis=0))
        t = data.time.values

# %%
# Compare with the Relaxation of the Layer
# ----------------------------------------
# The theory uses the Stokes number and scale height at 1 AU (the grains span 0.98 to 1.02 AU) and starts from the
# measured rms height: heights :math:`a \sin i \sin u` of orbits with rms inclination :math:`\sigma_0 / a` have rms
# :math:`\sigma_0 / \sqrt{2}`.


def sigma_eq(alpha):
    """Rms thickness of the steady layer in the stratified gas."""
    dz = alpha * OMEGA * H**2 / 6
    zz = np.linspace(0.0, 4 * ZS0, 4001)
    profile = np.exp(-(OMEGA * ST * ZS0**2 / (2 * dz)) * np.expm1((zz / ZS0) ** 2))
    return np.sqrt(np.trapezoid(zz**2 * profile, zz) / np.trapezoid(profile, zz))


fig, ax = plt.subplots(figsize=(7, 4.6), constrained_layout=True)
colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(ALPHAS)))
for alpha, c in zip(ALPHAS, colors, strict=True):
    seq2 = sigma_eq(alpha) ** 2 if alpha > 0 else 0.0
    s0 = sigma[alpha][0]
    theory = np.sqrt(seq2 + (s0**2 - seq2) * np.exp(-2 * OMEGA * ST * t))
    label = "laminar" if alpha == 0 else rf"$\alpha = 10^{{{np.log10(alpha):.0f}}}$"
    ax.semilogy(t, sigma[alpha], color=c, lw=2, label=label)
    ax.semilogy(t, theory, color=c, lw=1, ls="--")
    if alpha > 0:
        late = t > 3 / (2 * OMEGA * ST)
        ratio = np.mean(sigma[alpha][late]) / np.sqrt(seq2)
        print(f"alpha = {alpha:g}: late rms height / sigma_eq = {ratio:.2f}")
ax.plot([], [], color="k", lw=1, ls="--", label="theory")
ax.set_xlabel("Time (yr)")
ax.set_ylabel("rms height of the layer (AU)")
ax.set_title(f"1 cm grains at 1 AU (St = {ST:.1e})")
ax.legend(loc="lower left")
plt.show()
