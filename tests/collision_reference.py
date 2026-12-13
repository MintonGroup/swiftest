"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Independent Python reference for the collisional regime model that Swiftest uses with ``collision_model="FRAGGLE"``.

It was written from the papers, not from the Fortran, so that the tests in ``test_collision_regime.py`` can catch
transcription errors. Equation numbers refer to:

LS12  Leinhardt, Z.M., Stewart, S.T., 2012. Collisions between gravity-dominated bodies. I. Outcome regimes and scaling
      laws. ApJ 745, 79.
HG20  Hyodo, R., Genda, H., 2020. Escape and accretion by cratering impacts: Formulation of scaling relations for
      high-speed ejecta. ApJ 898, 30.
KG10  Kokubo, E., Genda, H., 2010. Formation of terrestrial planets from protoplanets under a realistic accretion
      condition. ApJL 714, L21.
RA19  Rufu, R., Aharonson, O., 2019. Impact dynamics of moons within a planetary potential. JGR Planets 124, 1008.
E20   Emsenhuber, A., Cambioni, S., Asphaug, E., Gabriel, T.S.J., Schwartz, S.R., Furfaro, R., 2020. Realistic
      on-the-fly outcomes of planetary collisions. II. Bringing machine learning to N-body simulations. ApJ 891, 6.

Swiftest departs from LS12 in these documented ways, which the reference follows:

1. The merging threshold (LS12 Equation 53) takes R' as the radius of a sphere with the combined volume of the target
   and the interacting part of the projectile, which allows the two bodies to have different densities.
2. Grazing impacts slower than the KG10 hit-and-run velocity merge (graze and merge).
3. The catastrophic disruption criterion is scaled by (V_Hill / V_esc)^(2 - 3 mu_bar) for impacts inside a planetary
   potential (RA19 Equation 3), with V_Hill the escape speed from the mutual Hill sphere and V_esc the mutual surface
   escape speed.
4. The remnants of a hit and run come from the E20 neural network for the accretion efficiencies, in place of the
   reverse impact of LS12 Section 4.2. The network's weights cannot be derived independently, so they are copied from
   the collresolve library (Apache License 2.0); the tests check them against the SPH results that E20 tabulates.
5. Projectiles less massive than 1/500 of the target use the HG20 cratering model.
6. A merger that would spin the merged body faster than the Holsapple (2007) cohesionless limit becomes a hit and run.
7. The energy lost in a fragmenting collision is the fraction 1 - 1/c* of the impact kinetic energy in the center of
   mass frame. At the catastrophic disruption threshold of a head-on impact between equal masses this equals the
   (c* - 1) times the binding energy implied by LS12 Equation (28), and it can never exceed the energy of the impact.
"""

import numpy as np

G = 6.6743e-11  # Must match the Fortran GC constant to the precision the tests need
DENSITY1 = 1000.0  # LS12 standard density (kg/m^3)
MU_BAR = 0.37  # LS12 material parameter for small bodies
BETA = 2.85  # LS12 slope of the fragment size distribution
ETA = -1.5  # LS12 Equation (44)
SUPERCAT_QRATIO = 1.8  # LS12 Section 4.1: QR / Q*RD at Mlr = 0.1 Mtot
KG10 = (2.43, -0.0408, 1.86, 1.08)  # KG10 Equation (3)
MAX_ROT_SI = np.degrees(7.108e-4)  # Holsapple (2007) cohesionless limit (deg/s)
CRATER_MASS_RATIO = 500.0  # Target to projectile mass ratio above which HG20 is used

MERGE, DISRUPTION, SUPERCATASTROPHIC, GRAZE_AND_MERGE, HIT_AND_RUN = 1, 2, 3, 4, 5


def c_star(rc1):
    """LS12 Fig. 4: c* = 5 for ~1 km bodies and 1.9 for ~10^4 km bodies, interpolated in log radius."""
    lo, hi = 1.0e3, 1.0e7
    if rc1 < lo:
        return 5.0
    if rc1 > hi:
        return 1.9
    return 5.0 + (1.9 - 5.0) * np.log(rc1 / lo) / np.log(hi / lo)


def energy_loss(cstar, mu, Vimp):
    """
    Energy lost in a fragmenting collision: the fraction 1 - 1/c* of the impact kinetic energy in the center of mass
    frame (departure 7).
    """
    return (1.0 - 1.0 / cstar) * 0.5 * mu * Vimp**2


def impact_parameter(r_targ, v_targ, r_proj, v_proj):
    """B = sin(theta), theta the angle between the separation and the relative velocity (LS12 Fig. 2)."""
    dr = np.asarray(r_proj, float) - np.asarray(r_targ, float)
    dv = np.asarray(v_proj, float) - np.asarray(v_targ, float)
    return np.linalg.norm(np.cross(dr, dv)) / np.linalg.norm(dr) / np.linalg.norm(dv)


def qrd_gamma1(rc1, cstar):
    """LS12 Equation (28): the principal disruption curve."""
    return cstar * 0.8 * np.pi * DENSITY1 * G * rc1**2


def mass_ratio_factor(gamma):
    """LS12 Equation (23)."""
    return ((gamma + 1.0) ** 2 / (4.0 * gamma)) ** (2.0 / (3.0 * MU_BAR) - 1.0)


def universal_law(QR, Qstar, mtot):
    """LS12 Equations (5) and (44): mass of the largest remnant."""
    if QR / Qstar < SUPERCAT_QRATIO:
        return (1.0 - QR / (2.0 * Qstar)) * mtot
    return 0.1 * (QR / (SUPERCAT_QRATIO * Qstar)) ** ETA * mtot


def ls12(Mcb, Mtarg, Mp, Rtarg, Rp, r_targ, r_proj, v_targ, v_proj, rho_targ, rho_proj, min_mfrag=0.0):
    """
    The LS12 regime as Swiftest applies it. Returns a dict of the regime, Mlr, Mslr, and the intermediate quantities.

    Positions and velocities are barycentric (the pair's center of mass also gives the semimajor axis for the RA19
    correction).
    """
    r_targ, r_proj, v_targ, v_proj = (np.asarray(x, float) for x in (r_targ, r_proj, v_targ, v_proj))
    Mtot = Mtarg + Mp
    mu = Mtarg * Mp / Mtot
    Vimp = np.linalg.norm(v_proj - v_targ)
    b = impact_parameter(r_targ, v_targ, r_proj, v_proj)

    # LS12 Equation (11): interacting fraction of the projectile
    ell = (Rtarg + Rp) * (1.0 - b)
    alpha = ell**2 * (3.0 * Rp - ell) / (4.0 * Rp**3) if ell < 2.0 * Rp else 1.0
    mu_alpha = Mtarg * alpha * Mp / (Mtarg + alpha * Mp)

    rc1 = (3.0 * Mtot / (4.0 * np.pi * DENSITY1)) ** (1.0 / 3.0)
    cstar = c_star(rc1)
    Vesc = np.sqrt(2.0 * G * Mtot / (Rtarg + Rp))  # Mutual surface escape speed (KG10, RA19)
    # LS12 Equation (53), with departure 1
    Mprime = Mtarg + alpha * Mp
    Rprime = (3.0 * (Mtarg / rho_targ + alpha * Mp / rho_proj) / (4.0 * np.pi)) ** (1.0 / 3.0)
    Vmerge = np.sqrt(2.0 * G * Mprime / Rprime)

    # Departure 3: RA19 correction for impacts within a planetary potential
    # The semimajor axis is that of the pair's center of mass, so the result does not depend on which body is the target
    r_com = (Mtarg * r_targ + Mp * r_proj) / Mtot
    v_com = (Mtarg * v_targ + Mp * v_proj) / Mtot
    energy = 0.5 * v_com @ v_com - G * Mcb / np.linalg.norm(r_com)
    a_targ = -G * Mcb / (2.0 * energy)
    rhill = a_targ * (Mtot / (3.0 * (Mcb + Mtot))) ** (1.0 / 3.0)  # Mutual Hill radius
    rsum = Rtarg + Rp
    if rsum < rhill:  # RA19 Equation (1)
        Vhill = np.sqrt(2.0 * G * Mtot * ((rhill**2 - rhill * rsum) / (rhill**2 - 0.5 * rsum**2)) / rsum)
    else:
        Vhill = Vesc
    hill_factor = (Vhill / Vesc) ** (2.0 - 3.0 * MU_BAR)

    gamma = Mp / Mtarg
    Qstar = qrd_gamma1(rc1, cstar) * mass_ratio_factor(gamma)  # LS12 Equation (23)
    Qstar_oblique = (mu / mu_alpha) ** (2.0 - 1.5 * MU_BAR) * Qstar * hill_factor  # LS12 Equation (15)

    def velocity(QR):  # LS12 Equation (1) solved for the impact velocity
        return np.sqrt(2.0 * QR * Mtot / mu)

    Verosion = velocity(2.0 * (1.0 - Mtarg / Mtot) * Qstar_oblique)  # Mlr = Mtarg in the universal law
    Vsupercat = velocity(SUPERCAT_QRATIO * Qstar_oblique)  # Mlr = 0.1 Mtot in the universal law
    zeta = (Mtarg - Mp) / Mtot
    theta = 1.0 - b
    C1, C2, C3, C4 = KG10
    Vhr = Vesc * (C1 * zeta**2 * theta**2.5 + C2 * zeta**2 + C3 * theta**2.5 + C4)  # KG10 Equation (3)
    bcrit = Rtarg / (Rtarg + Rp)  # LS12 Equation (6)
    QR = 0.5 * mu * Vimp**2 / Mtot

    if Mtarg < min_mfrag or Mp < min_mfrag or Vimp < Vmerge:
        regime = MERGE
    elif Vimp < Verosion:
        if b < bcrit:
            regime = MERGE  # partial accretion
        elif Vimp < Vhr:
            regime = MERGE  # graze and merge (departure 2)
        else:
            regime = HIT_AND_RUN
    elif Vimp < Vsupercat:
        regime = DISRUPTION
    else:
        regime = SUPERCATASTROPHIC

    if regime == HIT_AND_RUN:
        xi_L, xi_S = accretion_efficiency_e20(Mtarg, gamma, np.degrees(np.arcsin(min(b, 1.0))), Vimp / Vesc)
        Mlr = Mtarg + xi_L * Mp
        Mslr = max(Mp * (1.0 + xi_S), min_mfrag)
    else:
        Mlr = max(universal_law(QR, Qstar_oblique, Mtot), min_mfrag)
        Mslr = max(Mtot * (3.0 - BETA) * (1.0 - Mlr / Mtot) / (2.0 * BETA), min_mfrag)  # LS12 Equation (37)
    if Mtot - Mlr - Mslr < 0.0:
        Mlr = Mtot - Mslr
    if Mslr > Mlr:
        Mlr, Mslr = Mslr, Mlr

    return {
        "regime": regime,
        "Mlr": Mlr,
        "Mslr": Mslr,
        "Qloss": energy_loss(cstar, mu, Vimp),
        "b": b,
        "bcrit": bcrit,
        "alpha": alpha,
        "Vimp": Vimp,
        "Vesc": Vesc,
        "Vmerge": Vmerge,
        "Verosion": Verosion,
        "Vsupercat": Vsupercat,
        "Vhr": Vhr,
        "QR": QR,
        "Qstar": Qstar_oblique,
    }


# E20 neural network for the accretion efficiencies, from collresolve (cambioni2019/accretion_efficiency.c)
# Copyright (c) 2019 Arizona Board of Regents, licensed under the Apache License, Version 2.0
E20_BI = np.array([-2.0, 0.1, 0.1, 1.0])
E20_AI = np.array([1.0, 3.33333333333333, 0.0223713646532438, 0.666666666666667])
E20_A1 = np.array(
    [
        [
            -0.99259839053989929,
            0.449187477909109,
            0.075714686288260766,
            -0.020452590896203708,
            -0.58210516295726789,
            -0.013375250174277573,
            -0.48230946052460555,
            0.16155327325554553,
            0.10059744565500377,
            0.13487202760093472,
        ],
        [
            -0.54850611624671042,
            -1.734400064893842,
            0.12915537201987323,
            0.51316347585462074,
            -1.8203395764481449,
            -1.3335444899051745,
            -1.3867410094961816,
            -0.052339441637571961,
            0.036215339838831268,
            1.207085191429994,
        ],
        [
            -0.74716820627104474,
            1.2785409210221961,
            1.2652684857190708,
            2.3907390150920693,
            -0.027941098981490296,
            1.1616118117854528,
            1.1396670154660771,
            1.4257102657167255,
            0.87383172088677019,
            1.3677821392485054,
        ],
        [
            -1.4700873121241802,
            -0.31715783969951872,
            2.3291763959280321,
            -0.69301858150785567,
            0.927299850211842,
            1.6777369443192311,
            1.0506189979021969,
            3.18380459684492,
            -2.329702148199758,
            -0.75080966510173219,
        ],
    ]
)  # [input][output]
E20_B1 = np.array(
    [
        2.6073917552308483,
        -1.0543123438098263,
        0.96084184343995738,
        0.69887250663650113,
        -0.98100464756141359,
        -0.906472183922059,
        -1.1101160800828256,
        2.8254372986637817,
        -2.9400814516311091,
        1.9583962053001855,
    ]
)
E20_A2 = np.array(
    [
        [
            -0.87990456358613534,
            0.335543031246743,
            0.3581652750145079,
            0.58460887529764316,
            -0.45423132008533629,
            0.64895072596147585,
            -0.021596476946219717,
        ],
        [
            0.22475402459940549,
            -0.17485625690465434,
            -0.67256888021927785,
            -0.11002848850414457,
            0.14385499031001098,
            0.013825160492508339,
            0.39563080034309944,
        ],
        [
            2.1447041514117435,
            1.0671671005511982,
            -0.68997027346305106,
            -0.27342197218341729,
            1.1158837017809888,
            1.4084051655938017,
            -0.61034530498228023,
        ],
        [
            0.56030858631123337,
            2.0206686741989626,
            1.0360206955111424,
            -1.3364754692561343,
            0.91162901010430253,
            0.7376073950802593,
            0.67893901758448283,
        ],
        [
            0.74389027973146282,
            0.048848059692643719,
            -0.626257013955689,
            0.84295465866421748,
            -0.11000121156688385,
            0.61945691827036709,
            0.562156280988821,
        ],
        [
            1.3382486343175444,
            -0.20922932495558832,
            0.38144254432319952,
            -0.52674278682366749,
            0.2243971147692253,
            0.016630541015777888,
            -0.24014117875728225,
        ],
        [
            -1.0718243092718496,
            0.24617839735881439,
            0.24867754258386898,
            -0.81352902234736746,
            0.17254616035570938,
            -0.020410456814524996,
            0.068276600591814229,
        ],
        [
            -0.72208026395591307,
            2.4518440419430951,
            -0.65330625662048869,
            -0.58097734345701046,
            0.78955639574419723,
            -0.824353140870295,
            -0.33162033495057408,
        ],
        [
            -2.8858350457936264,
            -1.7494915582502779,
            -0.79025917768403275,
            -0.18106778121125583,
            -1.7844260497243247,
            -0.47059907849077875,
            0.1609032536893332,
        ],
        [
            0.46928043044999546,
            -0.60635394949707533,
            -0.20210050646504393,
            -0.7942878116668044,
            -0.48335886235441328,
            0.087153327942112557,
            0.74539974921278862,
        ],
    ]
)  # [input][output]
E20_B2 = np.array(
    [
        1.9419204301505677,
        -2.3602001842178129,
        0.063446988508151655,
        1.0048637842885846,
        -0.55849965456441653,
        1.5882132856273441,
        2.4891174723212859,
    ]
)
E20_A3 = np.array(
    [
        [-0.34035179476411376, 2.0954445444771603],
        [-0.29216640695761847, 1.3584206111291943],
        [0.030079636529542306, 0.36228562742969384],
        [-1.731732654101318e-5, -0.60968713698202848],
        [0.12300830290120388, -0.97034128143693188],
        [0.31073727469560125, -0.90262887636934974],
        [1.2083519248324135, 0.55989998922383477],
    ]
)  # [input][output]
E20_B4 = np.array([0.5941676668573361, -0.9515431408306219])
E20_AO = np.array([0.404858299595142, 2.0])
E20_BO = np.array([-3.94, -1.0])
MEARTH_E20 = 3.986004e14 / 6.67408e-11  # Earth mass used by collresolve (kg)


def accretion_efficiency_e20(Mtarg, gamma, theta, vratio):
    """
    E20 accretion efficiencies (xi_L, xi_S) of the largest and second-largest remnants. theta is the impact angle in
    degrees (0 is head on) and vratio the impact speed over the mutual escape speed. Inputs are clamped to the training
    range, and the result is limited so that mass is conserved, as in collresolve.
    """
    x = np.array([np.log10(Mtarg / MEARTH_E20), gamma, theta, vratio])
    x = np.clip(x, E20_BI, E20_BI + 2.0 / E20_AI)
    v = (x - E20_BI) * E20_AI - 1.0
    v = np.tanh(v @ E20_A1 + E20_B1)
    v = np.tanh(v @ E20_A2 + E20_B2)
    xi_L, xi_S = (v @ E20_A3 + E20_B4) / E20_AO + E20_BO
    if xi_L > 1.0:
        xi_L, xi_S = 1.0, -1.0
    elif xi_L + xi_S > 0.0:
        xi_S = -xi_L
    return xi_L, max(xi_S, -1.0)


# HG20 Table 1
HG20_TAR = (4.12e-5, 2.71e-3, 5.13e-1, 1.52e-5, -3.21e-3, 1.41e-1, -4.02)
HG20_IMP = (-7.06e-5, 1.54e-2, -1.93e-1, 3.34e-5, -5.13e-3, 1.28e-1, -8.71e-1)
HH11_K, HH11_C0, HH11_MU = 0.3, 1.5, 0.55


def hg20(Mtarg, Mp, Rtarg, r_targ, r_proj, v_targ, v_proj, min_mfrag=0.0):
    """
    The HG20 cratering regime as Swiftest applies it. The impact angle theta is measured from the horizon (90 degrees is
    vertical).
    """
    r_targ, r_proj, v_targ, v_proj = (np.asarray(x, float) for x in (r_targ, r_proj, v_targ, v_proj))
    Mtot = Mtarg + Mp
    dr = r_proj - r_targ
    dv = v_proj - v_targ
    Vimp = np.linalg.norm(dv)
    cos_angle = np.clip(dr @ dv / (np.linalg.norm(dr) * Vimp), -1.0, 1.0)
    theta = np.arccos(cos_angle) - np.pi / 2.0
    theta_deg = np.degrees(theta)
    vesc = np.sqrt(2.0 * G * Mtarg / Rtarg)
    x = vesc / (Vimp * np.sin(theta))

    a, b, c, d, e, f, g = HG20_TAR
    mu_tar = a * theta_deg**2 + b * theta_deg + c  # HG20 Equation (4)
    C_tar = np.exp(d * theta_deg**3 + e * theta_deg**2 + f * theta_deg + g)  # HG20 Equation (5)
    C_hh11 = 3.0 * HH11_K / (4.0 * np.pi) * HH11_C0 ** (3.0 * HH11_MU)
    M_esc_tar = max(min(C_tar * x ** (-3.0 * mu_tar), C_hh11 * x ** (-3.0 * HH11_MU)), 0.0)  # HG20 Equation (6)

    if theta_deg < 15.0:
        mu_imp, C_imp = 0.0, 1.0
    else:
        a, b, c, d, e, f, g = HG20_IMP
        mu_imp = a * theta_deg**2 + b * theta_deg + c  # HG20 Equation (8)
        C_imp = np.exp(d * theta_deg**3 + e * theta_deg**2 + f * theta_deg + g)  # HG20 Equation (9)
    M_esc_imp = min(max(C_imp * x ** (-3.0 * mu_imp), 0.0), 1.0)  # HG20 Equation (7)

    M_esc = M_esc_tar + M_esc_imp  # In units of the projectile mass
    if Mtarg < min_mfrag or Mp < min_mfrag or M_esc < 1.0:
        regime = MERGE
    else:
        regime = DISRUPTION
    Mlr = Mtarg - M_esc_tar * Mp + (1.0 - M_esc_imp) * Mp
    Mslr = max(Mtot * (3.0 - BETA) * (1.0 - Mlr / Mtot) / (2.0 * BETA), min_mfrag)  # LS12 Equation (37)
    if Mslr > Mlr:
        Mlr, Mslr = Mslr, Mlr
    rc1 = (3.0 * Mtot / (4.0 * np.pi * DENSITY1)) ** (1.0 / 3.0)
    return {
        "regime": regime,
        "Mlr": Mlr,
        "Mslr": Mslr,
        "Qloss": energy_loss(c_star(rc1), Mtarg * Mp / Mtot, Vimp),
        "theta": theta_deg,
        "M_esc": M_esc * Mp,
    }


def regime(mass, radius, rb, vb, Ip=None, Lrot=None, Mcb=1.98840987e30, min_mfrag=0.0, max_rot=MAX_ROT_SI):
    """The full Swiftest regime decision (the Python twin of ``swiftest.core.collision_regime``)."""
    mass = np.asarray(mass, float)
    radius = np.asarray(radius, float)
    rb = np.asarray(rb, float)
    vb = np.asarray(vb, float)
    Ip = np.full((2, 3), 0.4) if Ip is None else np.asarray(Ip, float)
    Lrot = np.zeros((2, 3)) if Lrot is None else np.asarray(Lrot, float)
    jt, jp = (0, 1) if mass[0] >= mass[1] else (1, 0)
    density = mass / (4.0 / 3.0 * np.pi * radius**3)
    Mtot = mass.sum()
    if mass[jt] / mass[jp] > CRATER_MASS_RATIO:
        out = hg20(mass[jt], mass[jp], radius[jt], rb[jt], rb[jp], vb[jt], vb[jp], min_mfrag)
    else:
        out = ls12(
            Mcb,
            mass[jt],
            mass[jp],
            radius[jt],
            radius[jp],
            rb[jt],
            rb[jp],
            vb[jt],
            vb[jp],
            density[jt],
            density[jp],
            min_mfrag,
        )
    if out["regime"] == MERGE:
        radius_merge = np.cbrt((radius**3).sum())
        Ip_merge = (mass[:, None] * Ip).sum(0) / Mtot
        mu = mass[0] * mass[1] / Mtot
        rrel, vrel = rb[1] - rb[0], vb[1] - vb[0]
        Ltot = mu * np.cross(rrel, vrel) + Lrot.sum(0)
        I_merge = Ip_merge[2] * Mtot * radius_merge**2
        rot = np.degrees(Ltot) / I_merge
        if np.linalg.norm(rot) > max_rot:
            out["regime"] = HIT_AND_RUN
            out["Mlr"], out["Mslr"] = mass[jt], mass[jp]
            out["Qloss"] = 0.0
        else:
            out["Mlr"], out["Mslr"] = Mtot, 0.0
            # Energy lost in a perfect merger: relative kinetic energy, mutual potential, self-binding energy of uniform
            # spheres, and spin energy, before minus after
            E_spin = sum(Lrot[j] @ Lrot[j] / (2.0 * Ip[j, 2] * mass[j] * radius[j] ** 2) for j in range(2))
            E_before = (
                0.5 * mu * vrel @ vrel - G * mass[0] * mass[1] / np.linalg.norm(rrel) - 0.6 * G * (mass**2 / radius).sum() + E_spin
            )
            E_after = -0.6 * G * Mtot**2 / radius_merge + Ltot @ Ltot / (2.0 * I_merge)
            out["Qloss"] = E_before - E_after
    out["mass_dist"] = np.array([out["Mlr"], out["Mslr"], max(Mtot - out["Mlr"] - out["Mslr"], 0.0)])
    return out
