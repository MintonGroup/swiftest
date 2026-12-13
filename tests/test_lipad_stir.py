"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Viscous stirring in the SyMBA-LIPAD integrator: a cold ring of tracers is heated, the energy the encounters add is booked
to the "viscous_stirring" ledger entry, the z component of angular momentum is conserved, and the results do not depend
on the number of threads or on a restart. The comparison with a direct N-body simulation is gallery example 5.3.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_collide import _ledger, _rms, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

NTRACER = 100
NPS = 4  # planetesimals per tracer
M_PS = 1e-9  # solar masses
S_PS = 540e5 / 1.495978707e13  # AU


@pytest.fixture
def cold_ring(tmp_path: Path) -> Path:
    """A ring of tracers at 0.95-1.05 AU, each standing for four planetesimals of 540 km, with rms eccentricity and
    inclination 3e-5 and viscous stirring as the only statistical process (Levison, Duncan & Thommes 2012, Section 3.4).
    """
    rng = np.random.default_rng(34)
    sim = swiftest.Simulation(
        simdir=tmp_path / "sim",
        integrator="lipad",
        tstop=60.0,
        dt=0.005,
        istep_out=1200,
        dump_cadence=5,
        gmtiny=4 * np.pi**2 * 1e-8,
        general_relativity=False,
        seed=[3, 4],
        verbose=False,
    )
    sim.clean()
    sim.set_lipad(
        nstat_ratio=4,
        density_ps=M_PS / (4 / 3 * np.pi * S_PS**3),
        radius_frag_min=S_PS / 10,
        collisional_damping=False,
        viscous_stirring=True,
        dynamical_friction=False,
        fragmentation=False,
        rmin_disk=0.9,
        rmax_disk=1.1,
        nbin_r=10,
        nbin_s=4,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"T{i:03d}" for i in range(NTRACER)],
        a=rng.uniform(0.95, 1.05, NTRACER),
        e=rng.rayleigh(3e-5 / np.sqrt(2), NTRACER),
        inc=np.rad2deg(rng.rayleigh(3e-5 / np.sqrt(2), NTRACER)),
        capom=rng.uniform(0, 360, NTRACER),
        omega=rng.uniform(0, 360, NTRACER),
        capm=rng.uniform(0, 360, NTRACER),
        mass=np.full(NTRACER, NPS * M_PS),
        radius=np.full(NTRACER, S_PS),
        mass_ps=np.full(NTRACER, M_PS),
    )
    sim.save()
    return sim.simdir


def test_stirring_heats_a_cold_ring(cold_ring):
    """Encounters raise the random velocities of a cold ring many times over. Eccentricities grow first: inclinations
    stay near their initial value until the ring is no longer thinner than the encounter circle. Over 60 yr the growth of
    the inclinations depends on the random draws (between 1.9 and 6.8 times over five seeds), so it is only required to
    be clear of the noise.
    """
    run = _run(cold_ring, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    e_rms, i_rms = _rms(cold_ring / "data.swiftest")
    assert e_rms[-1] > 10 * e_rms[0]
    assert i_rms[-1] > 1.5 * i_rms[0]
    assert e_rms[-1] > i_rms[-1]


def test_ledger_and_angular_momentum(cold_ring, tmp_path):
    """The viscous_stirring ledger entry holds the energy the encounters add, so what is left matches the error of a run
    without stirring, and the z component of the angular momentum is conserved.
    """
    nostir = tmp_path / "nostir"
    shutil.copytree(cold_ring, nostir)
    _patch(nostir / "param.in", {"LIPAD_VISCOUS_STIRRING": "F"})
    for simdir in (cold_ring, nostir):
        run = _run(simdir, "param.in")
        assert run.returncode == 0, run.stdout + run.stderr
    assert "viscous_stirring" not in _read(nostir / "data.swiftest" / "ledger.arrows")["name"].to_pylist()

    def changes(out):
        cons = _read(out / "conservation.arrows").to_pydict()
        te = np.array(cons["TE"])
        lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
        return te - te[0], lt - lt[0], te[0], lt[0]

    de, dl, e0, l0 = changes(cold_ring / "data.swiftest")
    de_free, dl_free, _, _ = changes(nostir / "data.swiftest")
    e_led, l_led = _ledger(cold_ring / "data.swiftest", "viscous_stirring")
    # The total energy is written to a few ulp, which exceeds the integration error of a run this short
    err_e = max(np.max(np.abs(de_free)), 4 * np.spacing(abs(e0)))
    assert e_led[-1] > 0
    assert de[-1] > 30 * err_e
    assert np.max(np.abs(de - e_led)) < 2 * err_e
    err_l = np.max(np.linalg.norm(dl_free, axis=1))
    assert np.max(np.linalg.norm(dl - l_led, axis=1)) < 2 * err_l + 1e-12 * np.linalg.norm(l0)
    assert np.max(np.abs(l_led[:, 2])) < 1e-12 * abs(l0[2])


def test_threads_and_restart_reproduce_the_run(cold_ring, tmp_path):
    """The deviates are named by body, step, encounter and draw, so one thread and four give the same run, and a run
    restarted from a dump continues exactly as if it had not stopped.
    """
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(cold_ring, four)
    shutil.copytree(cold_ring, split)
    assert _run(cold_ring, "param.in", threads=1).returncode == 0
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "30.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "60.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    for name in ("pl_states.arrows", "ledger.arrows"):
        ref = _read(cold_ring / "data.swiftest" / name)
        assert _read(four / "data.swiftest" / name).equals(ref)
        assert _read(split / "data.swiftest" / name).equals(ref)
