#!/usr/bin/env python3
r"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Design the canonical initial conditions of the legacy validation scenarios (``<scenario>/swifter/pl.in`` and ``tp.in``).

Most scenarios share one system: an oblate Sun, the four giant planets and a set of test particles. Each particle has a
*role*: it is placed so that it reaches one specific fate (survives, is discarded by one specific check, has a deep or
a shallow planetary encounter, hits a planet). One short run then exercises many code paths at once, and the expected
fates, recorded in ``scenarios.json``, let the tests say which feature broke.

* Heliocentric-discard particles are set directly from two-body orbital elements about the Sun.
* Encounter particles (and the SyMBA embryos) are *aimed*: the massive system (Sun with J2/J4, planets, embryos,
  perfect mergers) is integrated forward with DOP853, then a massless particle is started at the target planetocentric
  periapsis at time ``t_hit`` and integrated backward in that field to ``t0``.

Run from this directory, then regenerate the legacy outputs with ``generate_fixtures.py``::

    python design_ics.py            # writes every designed scenario
    python design_ics.py --check    # prints the designed close approaches without writing anything
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

FIXTURE_ROOT = Path(__file__).resolve().parent
GM_SUN = 39.476926408897626  # 4 pi^2: AU, yr
RTOL, ATOL = 1e-13, 1e-16

# The four giant planets (Swifter ids 2-5): Gmass, rhill, radius, rh, vh. Exact strings keep every digit.
GIANTS = [
    ("3.7692249572111536e-02", "3.3901868800577273e-01", "4.6700000000000002e-04",
     ("3.9974696448335654e+00", "2.9437876497198543e+00", "-1.0164785229123965e-01"),
     ("-1.6689522611254939e+00", "2.3526546380237403e+00", "2.7636478920675257e-02")),
    ("1.1285900583334106e-02", "4.5500742738420730e-01", "3.8900000000000002e-04",
     ("-5.4190834031430555e+00", "-8.3508242886358861e+00", "3.6085227005695003e-01"),
     ("1.5933157889242358e+00", "-1.1166908813946286e+00", "-4.3886836945724900e-02")),
    ("1.7236589307129081e-03", "4.7672113274665673e-01", "1.7000000000000001e-04",
     ("1.0870194041891043e+01", "1.6219664831351270e+01", "-8.0556891033659789e-02"),
     ("-1.2028319787828006e+00", "7.3452053014752960e-01", "1.8308120424556092e-02")),
    ("2.0336100445660474e-03", "7.7017096804004748e-01", "1.6500000000000000e-04",
     ("2.9679963439378383e+01", "-3.1480776923095148e+00", "-6.1912870069565895e-01"),
     ("1.1114364676467610e-01", "1.1484410062932555e+00", "-2.6206733372560517e-02")),
]  # fmt: skip
GIANT_NAMES = ("Jupiter", "Saturn", "Uranus", "Neptune")

# The symba_merger massive bodies (ids 2-4): two bodies on colliding orbits and a third bystander.
MERGER_BODIES = [
    ("3.9476926408897627e-04", "2.2407023732785827e-02", "8.0000000000000002e-03",
     ("1.4849999999999999e+00", "0.0000000000000000e+00", "0.0000000000000000e+00"),
     ("-0.0000000000000000e+00", "5.1816884518545754e+00", "0.0000000000000000e+00")),
    ("2.3686155845338577e-04", "1.8898815748423104e-02", "6.0000000000000001e-03",
     ("1.5249999999999999e+00", "2.0000000000000000e-03", "0.0000000000000000e+00"),
     ("-5.5000000000000004e-01", "5.1816884518545754e+00", "0.0000000000000000e+00")),
    ("3.9476926408897632e-03", "1.2873191794741734e-01", "1.0000000000000000e-03",
     ("-3.9979542451742454e+00", "-1.6023627975444041e-01", "5.9036726563202649e-02"),
     ("6.2565149239712611e-02", "-3.1396830468532078e+00", "-2.8347453652121289e-02")),
]  # fmt: skip


# ---------------------------------------------------------------------------------------------------------------------
# Dynamics
# ---------------------------------------------------------------------------------------------------------------------
def aobl(dr: np.ndarray, j2rp2: float, j4rp4: float) -> np.ndarray:
    """Oblateness acceleration of bodies at heliocentric positions ``dr`` (n, 3), as in Swift's obl_acc.f."""
    r2 = np.sum(dr * dr, axis=1)
    irh = 1.0 / np.sqrt(r2)
    rinv2 = irh**2
    t0 = -GM_SUN * rinv2 * rinv2 * irh
    t1 = 1.5 * j2rp2
    t2 = dr[:, 2] ** 2 * rinv2
    t3 = 1.875 * j4rp4 * rinv2
    fac1 = t0 * (t1 - t3 - (5.0 * t1 - (14.0 - 21.0 * t2) * t3) * t2)
    fac2 = 2.0 * t0 * (t1 - (2.0 - (14.0 * t2 / 3.0)) * t3)
    out = dr * fac1[:, None]
    out[:, 2] += fac2 * dr[:, 2]
    return out


@dataclass
class Massive:
    """A massive body of the designed system (the Sun is handled separately)."""

    name: str
    gm: float
    radius: float
    rh: np.ndarray
    vh: np.ndarray
    rhill: float = 0.0
    strings: tuple | None = None  # exact strings (Gmass, rhill, radius, rh, vh) for bodies taken from a fixture


@dataclass
class Segment:
    """A piece of the massive-body trajectory between mergers. Row 0 of every state is the Sun."""

    t0: float
    t1: float
    names: list[str]
    gm: np.ndarray
    radius: np.ndarray
    sol: object = None


@dataclass
class System:
    j2rp2: float
    j4rp4: float
    bodies: list[Massive]
    t0: float
    tstop: float
    segments: list[Segment] = field(default_factory=list)
    merges: list[tuple[float, str, str]] = field(default_factory=list)

    def _rhs(self, gm: np.ndarray):
        n = len(gm)

        def f(_t, y):
            x = y[: 3 * n].reshape(n, 3)
            v = y[3 * n :].reshape(n, 3)
            d = x[None, :, :] - x[:, None, :]
            r2 = np.sum(d * d, axis=2)
            np.fill_diagonal(r2, 1.0)
            inv3 = r2**-1.5
            np.fill_diagonal(inv3, 0.0)
            a = np.einsum("ij,ijk->ik", inv3 * gm[None, :], d)
            if self.j2rp2 != 0.0 or self.j4rp4 != 0.0:
                ao = aobl(x[1:] - x[0], self.j2rp2, self.j4rp4)
                a[1:] += ao
                a[0] -= np.sum(gm[1:, None] * ao, axis=0) / gm[0]
            return np.concatenate([v.ravel(), a.ravel()])

        return f

    def integrate(self) -> None:
        names = ["Sun"] + [b.name for b in self.bodies]
        gm = np.array([GM_SUN] + [b.gm for b in self.bodies])
        radius = np.array([0.0] + [b.radius for b in self.bodies])
        # Barycentric start (the Sun at the origin heliocentrically)
        x = np.vstack([np.zeros(3)] + [b.rh for b in self.bodies])
        v = np.vstack([np.zeros(3)] + [b.vh for b in self.bodies])
        t = self.t0
        while True:
            n = len(gm)
            pairs = [(i, j) for i in range(1, n) for j in range(i + 1, n)]
            events = []
            for i, j in pairs:

                def ev(_t, y, i=i, j=j, n=n, rsum=radius[i] + radius[j]):
                    xx = y[: 3 * n].reshape(n, 3)
                    return np.linalg.norm(xx[i] - xx[j]) - rsum

                ev.terminal = True
                ev.direction = -1
                events.append(ev)
            sol = solve_ivp(
                self._rhs(gm), (t, self.tstop), np.concatenate([x.ravel(), v.ravel()]), method="DOP853",
                rtol=RTOL, atol=ATOL, dense_output=True, events=events or None,
            )  # fmt: skip
            seg = Segment(t, float(sol.t[-1]), list(names), gm.copy(), radius.copy(), sol.sol)
            self.segments.append(seg)
            hit = [k for k, te in enumerate(sol.t_events or []) if len(te)]
            if not hit or sol.t[-1] >= self.tstop:
                break
            i, j = pairs[hit[0]]
            t = float(sol.t[-1])
            y = sol.y[:, -1]
            x = y[: 3 * n].reshape(n, 3).copy()
            v = y[3 * n :].reshape(n, 3).copy()
            m = gm[i] + gm[j]
            x[i] = (gm[i] * x[i] + gm[j] * x[j]) / m
            v[i] = (gm[i] * v[i] + gm[j] * v[j]) / m
            radius[i] = (radius[i] ** 3 + radius[j] ** 3) ** (1.0 / 3.0)
            gm[i] = m
            self.merges.append((t, names[i], names[j]))
            keep = [k for k in range(n) if k != j]
            x, v, gm, radius = x[keep], v[keep], gm[keep], radius[keep]
            names = [names[k] for k in keep]

    def segment(self, t: float) -> Segment:
        for s in self.segments:
            if s.t0 <= t <= s.t1:
                return s
        raise ValueError(f"t={t} is outside the integrated span")

    def state(self, t: float, name: str) -> tuple[np.ndarray, np.ndarray]:
        """Heliocentric position and velocity of body ``name`` at time ``t``."""
        s = self.segment(t)
        n = len(s.gm)
        y = s.sol(t)
        x = y[: 3 * n].reshape(n, 3)
        v = y[3 * n :].reshape(n, 3)
        k = s.names.index(name)
        return x[k] - x[0], v[k] - v[0]

    def _tp_rhs(self):
        def f(t, y):
            s = self.segment(min(max(t, self.segments[0].t0), self.segments[-1].t1))
            n = len(s.gm)
            xs = s.sol(t)[: 3 * n].reshape(n, 3)
            d = xs - y[:3]
            a = np.sum(s.gm[:, None] * d / np.sum(d * d, axis=1)[:, None] ** 1.5, axis=0)
            if self.j2rp2 != 0.0 or self.j4rp4 != 0.0:
                a += aobl((y[:3] - xs[0])[None, :], self.j2rp2, self.j4rp4)[0]
            return np.concatenate([y[3:], a])

        return f

    def _bary(self, t: float) -> tuple[np.ndarray, np.ndarray]:
        s = self.segment(t)
        n = len(s.gm)
        y = s.sol(t)
        return y[: 3 * n].reshape(n, 3)[0], y[3 * n :].reshape(n, 3)[0]

    def trace_back(self, t_hit: float, rh: np.ndarray, vh: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Integrate a massless particle with heliocentric state (rh, vh) at ``t_hit`` back to t0."""
        xs, vs = self._bary(t_hit)
        sol = solve_ivp(
            self._tp_rhs(), (t_hit, self.t0), np.concatenate([rh + xs, vh + vs]), method="DOP853", rtol=RTOL,
            atol=ATOL, dense_output=True,
        )  # fmt: skip
        xs0, vs0 = self._bary(self.t0)
        return sol.y[:3, -1] - xs0, sol.y[3:, -1] - vs0

    def closest_approach(self, rh0: np.ndarray, vh0: np.ndarray, name: str) -> tuple[float, float]:
        """
        Forward-integrate a massless particle from t0 and return (time, distance) of its closest approach to ``name``.

        Used by ``--check`` to confirm that an aimed particle reaches its target.
        """
        xs, vs = self._bary(self.t0)
        sol = solve_ivp(
            self._tp_rhs(), (self.t0, self.tstop), np.concatenate([rh0 + xs, vh0 + vs]), method="DOP853", rtol=RTOL,
            atol=ATOL, dense_output=True,
        )  # fmt: skip
        ts = np.linspace(self.t0, self.tstop, 20001)
        best = (np.inf, 0.0)
        for t in ts:
            try:
                p, _ = self.state(t, name)
            except ValueError:
                continue
            xb, _ = self._bary(t)
            d = np.linalg.norm(sol.sol(t)[:3] - xb - p)
            if d < best[0]:
                best = (d, t)
        # refine around the coarse minimum
        lo, hi = best[1] - (ts[1] - ts[0]), best[1] + (ts[1] - ts[0])
        for t in np.linspace(max(lo, self.t0), min(hi, self.tstop), 4001):
            try:
                p, _ = self.state(t, name)
            except ValueError:
                continue
            xb, _ = self._bary(t)
            d = np.linalg.norm(sol.sol(t)[:3] - xb - p)
            if d < best[0]:
                best = (d, t)
        return best[1], best[0]


# ---------------------------------------------------------------------------------------------------------------------
# Particle roles
# ---------------------------------------------------------------------------------------------------------------------
def el2xv(mu: float, a: float, e: float, inc: float, capom: float, omega: float, f: float):
    """Two-body heliocentric state from elements (angles in degrees, true anomaly ``f``)."""
    inc, capom, omega, f = np.radians([inc, capom, omega, f])
    p = a * (1.0 - e * e)
    r = p / (1.0 + e * np.cos(f))
    xo = np.array([r * np.cos(f), r * np.sin(f), 0.0])
    vo = np.sqrt(mu / p) * np.array([-np.sin(f), e + np.cos(f), 0.0])
    co, so, ci, si, cw, sw = np.cos(capom), np.sin(capom), np.cos(inc), np.sin(inc), np.cos(omega), np.sin(omega)
    rot = np.array(
        [
            [co * cw - so * sw * ci, -co * sw - so * cw * ci, so * si],
            [so * cw + co * sw * ci, -so * sw + co * cw * ci, -co * si],
            [sw * si, cw * si, ci],
        ]
    )
    return rot @ xo, rot @ vo


def true_anomaly_at(a: float, e: float, r: float, outbound: bool = True) -> float:
    """True anomaly (degrees) at which a conic with semimajor axis ``a`` and eccentricity ``e`` has radius ``r``."""
    p = a * (1.0 - e * e)
    f = np.degrees(np.arccos((p / r - 1.0) / e))
    return f if outbound else -f


@dataclass
class Role:
    """A designed particle. ``kind`` is 'elements' (set directly) or 'aim' (traced back from a periapsis)."""

    name: str
    fate: str  # expected Swiftest status at tstop, or the discard it must suffer
    kind: str
    elements: tuple = ()
    target: str = ""
    t_hit: float = 0.0
    q: float = 0.0  # planetocentric periapsis (AU)
    vinf: float = 1.5  # approach speed at infinity relative to the target (AU/yr)
    tilt: float = 20.0  # degrees: orientation of the encounter plane
    phase: float = 0.0  # degrees: periapsis direction in that plane
    gm: float = 0.0  # > 0 for an aimed massive body (SyMBA embryo or semi-interacting body)
    radius: float = 0.0


# Heliocentric checks (rmin=0.1, qmin=0.3, rmaxu=50, rmax=100), see SHARED_LIMITS
HELIO_ROLES = [
    Role("TP_SURVIVE_7AU", "ACTIVE", "elements", (7.5, 0.05, 3.0, 40.0, 80.0, 10.0)),
    Role("TP_SURVIVE_14AU", "ACTIVE", "elements", (14.0, 0.10, 6.0, 120.0, 30.0, 200.0)),
    Role("TP_SURVIVE_24AU", "ACTIVE", "elements", (24.0, 0.05, 2.0, 250.0, 300.0, 100.0)),
    Role("TP_SURVIVE_45AU", "ACTIVE", "elements", (45.0, 0.10, 12.0, 10.0, 150.0, 290.0)),
    Role("TP_RMIN", "DISCARDED_RMIN", "elements", (0.16, 0.875, 10.0, 0.0, 0.0, 180.0)),
    Role("TP_QMIN", "DISCARDED_PERI", "elements", (1.5, 0.82, 5.0, 70.0, 20.0, -100.0)),
    Role("TP_RMAX", "DISCARDED_RMAX", "elements", (80.0, 0.9, 8.0, 200.0, 0.0, true_anomaly_at(80.0, 0.9, 99.0))),
    Role("TP_RMAXU", "DISCARDED_RMAXU", "elements", (-40.0, 1.5, 15.0, 300.0, 0.0, true_anomaly_at(-40.0, 1.5, 48.0))),
]  # fmt: skip
SHARED_LIMITS = {"rmin": 0.1, "rmax": 100.0, "rmaxu": 50.0, "qmin": 0.3}

# Planetary encounters. The planet-hit particle aims at 0.3 planetary radii; the survivors at a deep (well inside
# the RMVS planetocentric region) and a shallow (outer Hill sphere) periapsis.
PLANET_HIT = Role("TP_HIT_JUPITER", "DISCARDED_PLANET", "aim", target="Jupiter", t_hit=1.0, q=0.3 * 4.67e-4)
ENCOUNTER_ROLES = [
    Role("TP_ENC_DEEP_SATURN", "ACTIVE", "aim", target="Saturn", t_hit=1.6, q=0.02 * 0.455, tilt=35.0, phase=60.0),
    Role("TP_ENC_SHALLOW_JUPITER", "ACTIVE", "aim", target="Jupiter", t_hit=2.2, q=0.4 * 0.339, tilt=-15.0,
         phase=200.0),
]  # fmt: skip

# SyMBA massive extras: one fully interacting embryo with a deep Saturn encounter (multi-level recursion), and two
# semi-interacting bodies (GM < GMTINY): one deep in Jupiter's Hill sphere, one encountering the embryo.
GMTINY = 3.9476926408897626e-05
EMBRYO = Role("PL_EMBRYO", "ACTIVE", "aim", target="Saturn", t_hit=1.3, q=0.05 * 0.455, tilt=10.0, phase=120.0,
              gm=2.0e-4, radius=4.5e-5)  # fmt: skip
SEMI_ROLES = [
    Role("PL_SEMI_JUPITER", "ACTIVE", "aim", target="Jupiter", t_hit=1.9, q=0.03 * 0.339, tilt=-30.0, phase=300.0,
         gm=1.0e-6, radius=1.0e-5),
    Role("PL_SEMI_EMBRYO", "ACTIVE", "aim", target="PL_EMBRYO", t_hit=2.4, q=0.01, vinf=1.0, tilt=50.0, phase=30.0,
         gm=1.0e-6, radius=1.0e-5),
]  # fmt: skip


def periapsis_state(sys_: System, role: Role) -> tuple[np.ndarray, np.ndarray]:
    """Heliocentric state at t_hit of a particle at planetocentric periapsis ``q`` of a hyperbola about the target."""
    s = sys_.segment(role.t_hit)
    mu = s.gm[s.names.index(role.target)]
    vp = np.sqrt(role.vinf**2 + 2.0 * mu / role.q)
    tilt, ph = np.radians(role.tilt), np.radians(role.phase)
    n = np.array([np.sin(tilt) * np.sin(ph), -np.sin(tilt) * np.cos(ph), np.cos(tilt)])
    u = np.array([np.cos(ph), np.sin(ph), 0.0])
    u -= n * np.dot(u, n)
    u /= np.linalg.norm(u)
    w = np.cross(n, u)
    p, v = sys_.state(role.t_hit, role.target)
    return p + role.q * u, v + vp * w


# ---------------------------------------------------------------------------------------------------------------------
# Scenario designs
# ---------------------------------------------------------------------------------------------------------------------
def _giants() -> list[Massive]:
    out = []
    for name, (gm, rhill, rad, rh, vh) in zip(GIANT_NAMES, GIANTS, strict=True):
        out.append(
            Massive(name, float(gm), float(rad), np.array(rh, float), np.array(vh, float), float(rhill),
                    strings=(gm, rhill, rad, rh, vh))
        )  # fmt: skip
    return out


def _rhill(gm: float, rh: np.ndarray, vh: np.ndarray) -> float:
    r = np.linalg.norm(rh)
    a = 1.0 / (2.0 / r - np.dot(vh, vh) / GM_SUN)
    return a * (gm / (3.0 * GM_SUN)) ** (1.0 / 3.0)


@dataclass
class Design:
    massive: list[Massive]
    tps: list[tuple[str, str, np.ndarray, np.ndarray]]  # (role, fate, rh, vh)
    pl_fates: dict[str, str]
    merges: list


def design(name: str, sc: dict) -> Design:
    j2, j4 = sc["j2rp2"], sc["j4rp4"]
    roles: list[Role] = []
    massive_roles: list[Role] = []
    if name == "symba_merger":
        massive = [
            Massive(f"PL_MERGER_{k}", float(b[0]), float(b[2]), np.array(b[3], float), np.array(b[4], float),
                    float(b[1]), strings=b)
            for k, b in enumerate(MERGER_BODIES)
        ]  # fmt: skip
    else:
        massive = _giants()
        if name == "symba_encounters":
            massive_roles = [EMBRYO, *SEMI_ROLES]
        roles = list(HELIO_ROLES)
        # symba_oblate stays free of close encounters so that it can match Swift to roundoff (see scenarios.json)
        if sc["chk_close"] and name != "symba_oblate":
            roles.append(PLANET_HIT)
        if name in ("rmvs_encounters", "symba_encounters"):
            roles += ENCOUNTER_ROLES

    # Aimed massive bodies are traced as massless particles in the field of the bodies placed before them, then
    # added to the system (their masses are small enough that the aim survives).
    for mr in massive_roles:
        sys_ = System(j2, j4, massive, sc["t0"], sc["tstop"])
        sys_.integrate()
        rh, vh = sys_.trace_back(mr.t_hit, *periapsis_state(sys_, mr))
        massive.append(Massive(mr.name, mr.gm, mr.radius, rh, vh, _rhill(mr.gm, rh, vh)))

    sys_ = System(j2, j4, massive, sc["t0"], sc["tstop"])
    sys_.integrate()

    if name == "symba_merger":
        t_m, a, b = sys_.merges[0]
        roles = [
            Role("TP_SURVIVE_2AU", "ACTIVE", "elements", (2.5, 0.05, 2.0, 30.0, 10.0, 200.0)),
            Role("TP_SURVIVE_3AU", "ACTIVE", "elements", (3.2, 0.10, 4.0, 160.0, 70.0, 20.0)),
            Role("TP_HIT_MERGED", "DISCARDED_PLANET", "aim", target=a, t_hit=round(t_m + 0.12, 3), q=0.3 * 9.0e-3,
                 vinf=2.0),
        ]  # fmt: skip

    tps = []
    for r in roles:
        if r.kind == "elements":
            rh, vh = el2xv(GM_SUN, *r.elements)
        else:
            rh, vh = sys_.trace_back(r.t_hit, *periapsis_state(sys_, r))
        tps.append((r.name, r.fate, rh, vh))
    pl_fates = {m.name: "ACTIVE" for m in massive}
    for _, _a, b in sys_.merges:
        pl_fates[b] = "MERGED"
    return Design(massive, tps, pl_fates, sys_.merges)


def write_design(name: str, sc: dict, d: Design) -> dict:
    """Write ``<name>/swifter/pl.in`` and ``tp.in``; return the role/fate maps keyed by Swifter id."""
    out = FIXTURE_ROOT / name / "swifter"
    out.mkdir(parents=True, exist_ok=True)
    fmt = lambda x: f"{x:.16e}"  # noqa: E731
    rows = [str(len(d.massive) + 1), f"1 {fmt(GM_SUN)}", "0.0 0.0 0.0", "0.0 0.0 0.0"]
    pl_roles = {}
    for k, m in enumerate(d.massive):
        pid = k + 2
        pl_roles[str(pid)] = {"role": m.name, "fate": d.pl_fates[m.name]}
        if m.strings is not None:
            gm, rhill, rad, rh, vh = m.strings
        else:
            gm, rhill, rad = fmt(m.gm), fmt(m.rhill), fmt(m.radius)
            rh, vh = [fmt(x) for x in m.rh], [fmt(x) for x in m.vh]
        hdr = f"{pid} {gm}" + (f" {rhill}" if sc["rhill_present"] else "")
        rows.append(hdr)
        if sc["chk_close"]:
            rows.append(rad)
        rows += [" ".join(rh), " ".join(vh)]
    (out / "pl.in").write_text("\n".join(rows) + "\n")

    first = len(d.massive) + 2
    rows = [str(len(d.tps))]
    tp_roles = {}
    for k, (role, fate, rh, vh) in enumerate(d.tps):
        tid = first + k
        tp_roles[str(tid)] = {"role": role, "fate": fate}
        rows += [str(tid), " ".join(fmt(x) for x in rh), " ".join(fmt(x) for x in vh)]
    (out / "tp.in").write_text("\n".join(rows) + "\n")
    return {"pl": pl_roles, "tp": tp_roles}


DESIGNED = ("whm_discards", "helio_discards", "rmvs_encounters", "symba_oblate", "symba_encounters", "symba_merger")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenario", action="append", choices=DESIGNED)
    ap.add_argument("--check", action="store_true", help="Report designed close approaches; write nothing.")
    a = ap.parse_args(argv)
    manifest_path = FIXTURE_ROOT / "scenarios.json"
    manifest = json.loads(manifest_path.read_text())
    for name in a.scenario or DESIGNED:
        sc = manifest[name]
        d = design(name, sc)
        print(f"[{name}] {len(d.massive)} massive bodies, {len(d.tps)} test particles, merges: {d.merges}")
        if a.check:
            sys_ = System(sc["j2rp2"], sc["j4rp4"], d.massive, sc["t0"], sc["tstop"])
            sys_.integrate()
            for role, _fate, rh, vh in d.tps:
                for target in [m.name for m in d.massive]:
                    t, dist = sys_.closest_approach(rh, vh, target)
                    if dist < 0.6:
                        print(f"   {role:26s} -> {target:16s} closest {dist:.4e} AU at t={t:.4f}")
            continue
        roles = write_design(name, sc, d)
        manifest[name]["roles"] = roles
    if not a.check:
        manifest_path.write_text(json.dumps(manifest, indent=4) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
