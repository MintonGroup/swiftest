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
M18   Mustill, A.J., Davies, M.B., Johansen, A., 2018. The dynamical evolution of transiting planetary systems including
      a realistic collision prescription. MNRAS 478, 2896.

Swiftest departs from LS12 in these documented ways, which the reference follows:

1. The merging threshold is the escape velocity from a body of mass Mtot and radius RC1 at the LS12 standard density of
   1000 kg/m^3, rather than LS12 Equation (53).
2. Grazing impacts slower than the KG10 hit-and-run velocity merge (graze and merge).
3. The catastrophic disruption criterion is scaled by (V_Hill / V_esc)^(2 - 3 mu_bar) for impacts inside a planetary
   potential (RA19 Equation 3).
4. The reverse impact of a hit and run (LS12 Section 4.2) uses the M18 radius for RC1, from the real densities.
5. Projectiles less massive than 1/500 of the target use the HG20 cratering model.
6. A merger that would spin the merged body faster than the Holsapple (2007) cohesionless limit becomes a hit and run.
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
    Vesc = np.sqrt(2.0 * G * Mtot / rc1)  # Departure 1

    # Departure 3: RA19 correction for impacts within a planetary potential
    # The semimajor axis is that of the pair's center of mass, so the result does not depend on which body is the target
    r_com = (Mtarg * r_targ + Mp * r_proj) / Mtot
    v_com = (Mtarg * v_targ + Mp * v_proj) / Mtot
    energy = 0.5 * v_com @ v_com - G * Mcb / np.linalg.norm(r_com)
    a_targ = -G * Mcb / (2.0 * energy)
    rhill = a_targ * (Mtarg / (3.0 * (Mcb + Mtarg))) ** (1.0 / 3.0)
    rsum = Rtarg + Rp
    if rsum < rhill:
        Vhill = np.sqrt(2.0 * G * Mtarg * ((rhill**2 - rhill * rsum) / (rhill**2 - 0.5 * rsum**2)) / rsum)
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

    if Mtarg < min_mfrag or Mp < min_mfrag or Vimp < Vesc:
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
        Mlr = Mtarg
        Mslr = max(reverse_impact_mslr(Mtarg, Mp, Rtarg, Rp, rho_targ, rho_proj, ell, Vimp, cstar, hill_factor), min_mfrag)
    else:
        Mlr = max(universal_law(QR, Qstar_oblique, Mtot), min_mfrag)
        Mslr = max(Mtot * (3.0 - BETA) * (1.0 - Mlr / Mtot) / (2.0 * BETA), min_mfrag)  # LS12 Equation (37)
    if Mtot - Mlr - Mslr < 0.0:
        Mlr = Mtot - Mslr
    if Mslr > Mlr:
        Mlr, Mslr = Mslr, Mlr

    U = 3.0 * G * Mtot / (5.0 * rc1)  # LS12 Equation (27): specific gravitational binding energy
    return {
        "regime": regime,
        "Mlr": Mlr,
        "Mslr": Mslr,
        "Qloss": (cstar - 1.0) * U * Mtot,
        "b": b,
        "bcrit": bcrit,
        "alpha": alpha,
        "Vimp": Vimp,
        "Vesc": Vesc,
        "Verosion": Verosion,
        "Vsupercat": Vsupercat,
        "Vhr": Vhr,
        "QR": QR,
        "Qstar": Qstar_oblique,
    }


def reverse_impact_mslr(Mtarg, Mp, Rtarg, Rp, rho_targ, rho_proj, ell, Vimp, cstar, hill_factor):
    """
    LS12 Section 4.2: the projectile's largest remnant after a hit and run, from the reverse impact of the interacting part
    of the target onto the projectile.
    """
    # LS12 Equations (46) to (48): interacting mass of the target
    if ell < 2.0 * Rp:
        phi = 2.0 * np.arccos((ell - Rp) / Rp)
        A = Rp**2 * (np.pi - (phi - np.sin(phi)) / 2.0)
    else:
        A = np.pi * Rp**2
    L = 2.0 * np.sqrt(Rtarg**2 - (Rtarg - ell / 2.0) ** 2)
    Mint = rho_targ * A * L

    mtot_rev = Mint + Mp
    mu_rev = Mint * Mp / mtot_rev  # LS12 Equation (49)
    gamma_rev = Mint / Mp  # LS12 Equation (50)
    rc1_rev = (3.0 * (Mint / rho_targ + Mp / rho_proj) / (4.0 * np.pi)) ** (1.0 / 3.0)  # Departure 4 (M18)
    Qstar_rev = qrd_gamma1(rc1_rev, cstar) * mass_ratio_factor(gamma_rev) * hill_factor  # LS12 Equation (52)
    QR_rev = 0.5 * mu_rev * Vimp**2 / mtot_rev
    return min(universal_law(QR_rev, Qstar_rev, mtot_rev), Mp)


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
    U = 3.0 * G * Mtot / (5.0 * rc1)
    return {
        "regime": regime,
        "Mlr": Mlr,
        "Mslr": Mslr,
        "Qloss": (c_star(rc1) - 1.0) * U * Mtot,
        "theta": theta_deg,
        "M_esc": M_esc * Mp,
    }


def regime(mass, radius, rb, vb, Ip=None, Ltot=None, Mcb=1.98840987e30, min_mfrag=0.0, max_rot=MAX_ROT_SI):
    """The full Swiftest regime decision (the Python twin of ``swiftest.core.collision_regime``)."""
    mass = np.asarray(mass, float)
    radius = np.asarray(radius, float)
    rb = np.asarray(rb, float)
    vb = np.asarray(vb, float)
    Ip = np.full((2, 3), 0.4) if Ip is None else np.asarray(Ip, float)
    if Ltot is None:
        rcom = (mass[:, None] * rb).sum(0) / mass.sum()
        vcom = (mass[:, None] * vb).sum(0) / mass.sum()
        Ltot = (mass[:, None] * np.cross(rb - rcom, vb - vcom)).sum(0)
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
        rot = np.degrees(np.asarray(Ltot, float)) / (Ip_merge[2] * Mtot * radius_merge**2)
        if np.linalg.norm(rot) > max_rot:
            out["regime"] = HIT_AND_RUN
            out["Mlr"], out["Mslr"] = mass[jt], mass[jp]
        else:
            out["Mlr"], out["Mslr"] = Mtot, 0.0
    out["mass_dist"] = np.array([out["Mlr"], out["Mslr"], max(Mtot - out["Mlr"] - out["Mslr"], 0.0)])
    return out
