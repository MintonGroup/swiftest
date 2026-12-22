"""
The split of the energy change into numerical error and modeled sources and sinks (#288), in a system that exercises
every kind of booking at once: Mars with a degree-10 gravity field and a tracked spin, Phobos and Deimos with tides and
the Yarkovsky force, and the Sun (luminous) and Jupiter as external perturbers.

The energy moves between the orbits, Mars's spin (through the torque of its field, which has an axial part from the
tesseral terms), the satellites' spins and the perturbers' field. Tides and the Yarkovsky force change it from outside,
and the perturbers' motion changes the potential energy in their field. All of that must land in ``dE_modeled``, and
only integration error in ``dE_numerical``.
"""

from pathlib import Path

import numpy as np
import pytest
from test_external_perturbers import (
    AU,
    DEIMOS_M,
    DT,
    JUPITER_M,
    MARS_M,
    MARS_SPIN,
    PHOBOS_M,
    R_MARS,
    _mars_heliocentric,
    _total_ledger,
)
from test_status_report import _table

import swiftest

LMAX = 10
TSTOP = 20.0  # d
LAG = 600.0 / 86400.0  # tidal time lag, d


def _mars_clm(lmax: int = LMAX, seed: int = 288) -> np.ndarray:
    """
    4-pi normalized coefficients of a Mars-like field: Mars's C20, C22 and S22, and the other terms to degree lmax drawn
    from a Kaula rule, sigma_l = 5e-5 / l^2. Every order is present, so the field is not symmetric about the spin axis.
    """
    rng = np.random.default_rng(seed)
    c = np.zeros((2, lmax + 1, lmax + 1))
    c[0, 0, 0] = 1.0
    for degree in range(2, lmax + 1):
        sigma = 5e-5 / degree**2
        c[0, degree, : degree + 1] = rng.normal(0.0, sigma, degree + 1)
        c[1, degree, 1 : degree + 1] = rng.normal(0.0, sigma, degree)
    c[0, 2, 0], c[0, 2, 1], c[1, 2, 1] = -8.7450e-4, 0.0, 0.0
    c[0, 2, 2], c[1, 2, 2] = -8.4590e-5, 4.8939e-5
    return c


def _mars_system(simdir: Path, integrator: str, dt: float = DT, tides: bool = True,
                 yarkovsky: bool = True) -> swiftest.Simulation:  # fmt: skip
    """The full system, run for TSTOP days with a frame a day."""
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=TSTOP, dt=dt,
                              tstep_out=1.0, rotation=True, tides=tides, yarkovsky=yarkovsky,
                              compute_conservation_values=True, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=MARS_SPIN,
                 Ip=[0.366] * 3, c_lm=_mars_clm(), k2=0.17, tidal_time_lag=LAG)  # fmt: skip
    gamma = 50.0 * sim.TU2S**2.5 / sim.MU2KG  # thermal inertia, 50 J m^-2 K^-1 s^-1/2
    for name, mass, radius, a, e, inc, period in (("Phobos", PHOBOS_M, 11.1e3, 9376e3, 0.0151, 1.08, 0.31891),
                                                  ("Deimos", DEIMOS_M, 6.2e3, 23463e3, 0.0003, 1.79, 1.26244)):  # fmt: skip
        sim.add_body(name=name, mass=mass, radius=radius / AU, a=a / AU, e=e, inc=inc, capom=10, omega=20, capm=30,
                     rot=[0.0, 0.0, 360.0 / period], Ip=[0.4] * 3, k2=0.01, tidal_time_lag=LAG, albedo=0.07,
                     emissivity=0.9, gamma=gamma, rot_k=0.25)  # fmt: skip
    sim.add_body(name="Tp", a=15000e3 / AU, e=0.01, inc=5.0, capom=70, omega=80, capm=90)
    host_rh, host_vh = _mars_heliocentric()
    child = sim.add_external_perturbers(host_rh=host_rh, host_vh=host_vh, verbose=False)
    lsun = 3.828e26 / sim.MU2KG / sim.DU2M**2 * sim.TU2S**3
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], luminosity=lsun)
    child.add_body(name="Jupiter", mass=JUPITER_M, radius=7e7 / AU, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                   capm=20)  # fmt: skip
    sim.run()
    return sim


def _scale(sim: swiftest.Simulation) -> float:
    cons = sim.conservation
    return abs(float(np.asarray(cons["KE_orbit"])[0] + np.asarray(cons["PE"])[0]))


def _split(sim: swiftest.Simulation) -> tuple[np.ndarray, np.ndarray]:
    """dE_numerical and dE_modeled, relative to the starting orbital energy."""
    cons = sim.conservation
    return np.asarray(cons["dE_numerical"]) / _scale(sim), np.asarray(cons["dE_modeled"]) / _scale(sim)


def _booked(sim: swiftest.Simulation, name: str) -> np.ndarray:
    """The energy a ledger entry has booked, relative to the starting orbital energy."""
    led = sim.ledger
    return np.asarray(led[led.name == name].E) / _scale(sim)


@pytest.mark.parametrize("integrator", ["whm", "helio", "symba"])
def test_numerical_error_falls_with_the_step(tmp_path, integrator):
    """
    The change of the total energy is the numerical error plus the modeled change, which is everything the ledger, the
    collisions and the untracked losses book. The numerical error falls as the square of the step, so nothing modeled
    is left in it, and the perturbers' field changes the energy by far more than it.
    """
    sim = _mars_system(tmp_path / "dt", integrator)
    cons = sim.conservation
    num, mod = _split(sim)
    total = np.asarray(cons["TE"])
    parts = sum(np.asarray(cons[k]) for k in ("KE_orbit", "KE_rot", "PE", "PE_external_perturbers", "BE"))
    assert total == pytest.approx(parts, rel=1e-14)
    # TE holds Mars's spin energy, millions of times the orbital energy, so it is only as precise as that
    roundoff = 8 * np.finfo(float).eps * np.max(np.abs(total)) / _scale(sim)
    assert np.max(np.abs((total - total[0]) / _scale(sim) - num - mod)) < roundoff
    E_led, _ = _total_ledger(sim)
    booked = (E_led + np.asarray(cons["E_collisions"]) + np.asarray(cons["E_untracked"])) / _scale(sim)
    assert mod == pytest.approx(booked, rel=1e-12, abs=1e-18)
    for name in ("external_perturbers", "tides", "yarkovsky"):
        assert np.max(np.abs(_booked(sim, name))) > 0.0, name
    assert np.max(np.abs(_booked(sim, "external_perturbers"))) > 100 * np.max(np.abs(num))

    half = _mars_system(tmp_path / "half", integrator, dt=DT / 2)
    assert np.max(np.abs(num)) / np.max(np.abs(_split(half)[0])) > 3.5


@pytest.mark.parametrize("integrator", ["whm", "ias15"])
def test_tides_and_yarkovsky_are_booked_exactly(tmp_path, integrator):
    """
    Tides and the Yarkovsky force change the energy by far less than the integration error, so their bookings are
    checked by turning them off: the numerical error is then all but the same, and the energy they change goes wholly
    into the modeled change.
    """
    full = _mars_system(tmp_path / "full", integrator)
    tides = _mars_system(tmp_path / "tides", integrator, yarkovsky=False)
    neither = _mars_system(tmp_path / "neither", integrator, tides=False, yarkovsky=False)
    num_full, _ = _split(full)
    num_tides, _ = _split(tides)
    num_neither, _ = _split(neither)
    E_tides = np.max(np.abs(_booked(tides, "tides")))
    E_yark = np.max(np.abs(_booked(full, "yarkovsky")))
    assert E_tides > 1e-9
    assert E_yark > 1e-13
    assert np.max(np.abs(num_tides - num_neither)) < 1e-3 * E_tides
    assert np.max(np.abs(num_full - num_tides)) < 0.1 * E_yark


def test_log_reports_the_split(tmp_path):
    """The log's dE_num/|E0| and dE_mod/|E0| are the output's dE_numerical and dE_modeled over the same |E0|."""
    sim = _mars_system(tmp_path, "whm")
    cons = sim.conservation
    header, rows = _table(tmp_path / "swiftest.log")
    num_log = np.array([float(row[header.index("dE_num/|E0|")]) for row in rows])
    mod_log = np.array([float(row[header.index("dE_mod/|E0|")]) for row in rows])
    num = np.asarray(cons["dE_numerical"])
    mod = np.asarray(cons["dE_modeled"])
    assert len(num_log) == len(num)
    E0 = mod[-1] / mod_log[-1]
    # The log prints three significant figures
    big = np.abs(num) > 1e-3 * np.max(np.abs(num))
    assert num_log[big] == pytest.approx(num[big] / E0, rel=6e-3)
    big = np.abs(mod) > 1e-3 * np.max(np.abs(mod))
    assert mod_log[big] == pytest.approx(mod[big] / E0, rel=6e-3)
