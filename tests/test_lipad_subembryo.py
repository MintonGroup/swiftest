"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Close encounters between sub-embryos and tracers in the SyMBA-LIPAD integrator. As in LIPAD (routine symba6_kick), a
tracer in a close encounter with a sub-embryo is pulled by it, while the sub-embryo feels nothing from the tracer. The
sub-embryo therefore stirs the tracers about as a full embryo of the same mass does, and the energy and angular momentum
that this one-way force changes are booked to the "subembryo_encounters" ledger entry, which closes the books exactly.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_collide import _ledger, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO = 3.0 * AU_CM**3 / MSUN_G  # 3 g/cm^3 in solar masses per cubic AU
M_EMB, M_TR, NTR = 1e-8, 1e-10, 300  # embryo mass, tracer mass, number of tracers (solar masses)


def _radius(m):
    return (3 * m / (4 * np.pi * RHO)) ** (1 / 3)


def _ring(simdir: Path) -> Path:
    """An embryo of 1e-8 solar masses on a circular orbit at 1 AU in a ring of 300 tracers of 1e-10 solar masses at
    0.97-1.03 AU, with every statistical operator off. GMTINY lies between the two masses and LIPAD_GMEMBRYO above the
    embryo, so the embryo is a sub-embryo.
    """
    rng = np.random.default_rng(1)
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=300.0,
        dt=0.005,
        istep_out=6000,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[3, 4],
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * 1e-9, verbose=False)
    sim.set_lipad(
        mass_embryo=1e-7,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        nbin_r=20,
        nbin_s=10,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(name="E", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=M_EMB, radius=_radius(M_EMB))
    sim.add_body(
        name=[f"T{i:03d}" for i in range(NTR)],
        a=rng.uniform(0.97, 1.03, NTR),
        e=rng.rayleigh(1e-3, NTR),
        inc=np.rad2deg(rng.rayleigh(5e-4, NTR)),
        capom=rng.uniform(0, 360, NTR),
        omega=rng.uniform(0, 360, NTR),
        capm=rng.uniform(0, 360, NTR),
        mass=np.full(NTR, M_TR),
        radius=np.full(NTR, _radius(M_TR)),
        mass_ps=np.full(NTR, 1e-12),
    )
    sim.save()
    return sim.simdir


def _near_e_rms(out: Path) -> tuple[float, float]:
    """Rms eccentricity, at the start and the end, of the tracers that start within 0.01 AU of the embryo's orbit."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    rh, vh = np.array(states["rh"].to_pylist()), np.array(states["vh"].to_pylist())
    ids = np.array(states["id"].to_pylist())
    gm_sun = 4 * np.pi**2 * 0.99999

    def elements(off, n):
        r, v = rh[off : off + n], vh[off : off + n]
        h = np.cross(r, v)
        evec = np.cross(v, h) / gm_sun - r / np.linalg.norm(r, axis=1)[:, None]
        a = 1 / (2 / np.linalg.norm(r, axis=1) - np.sum(v**2, axis=1) / gm_sun)
        return ids[off : off + n], a, np.linalg.norm(evec, axis=1)

    first = elements(frames["pl_offset"][0], frames["npl"][0])
    last = elements(frames["pl_offset"][-1], frames["npl"][-1])
    # The embryo was added first (id 1), then the tracers
    near = {n for n, a in zip(first[0], first[1], strict=True) if n > 1 and abs(a - 1.0) < 0.01}
    rms = [np.sqrt(np.mean([e**2 for n, e in zip(el[0], el[2], strict=True) if n in near])) for el in (first, last)]
    return rms[0], rms[1]


@pytest.fixture
def ring(tmp_path: Path) -> Path:
    return _ring(tmp_path / "sub")


def test_subembryo_stirs_tracers(ring, tmp_path):
    """A sub-embryo stirs the tracers near its orbit about as much as a full embryo of the same mass does."""
    full = tmp_path / "full"
    shutil.copytree(ring, full)
    _patch(full / "param.in", {"LIPAD_GMEMBRYO": f"{4 * np.pi**2 * 2e-9:.16e}"})
    for d in (ring, full):
        run = _run(d, "param.in")
        assert run.returncode == 0, run.stdout + run.stderr
    e0, e_sub = _near_e_rms(ring / "data.swiftest")
    _, e_full = _near_e_rms(full / "data.swiftest")
    assert e_full > 1.3 * e0
    assert e_sub > 1.3 * e0
    assert e_sub == pytest.approx(e_full, rel=0.25)


def test_ledger_closes_the_books(ring):
    """The subembryo_encounters ledger entry holds exactly the energy and angular momentum that the one-way pull of the
    sub-embryo gives the tracers.
    """
    run = _run(ring, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = ring / "data.swiftest"
    cons = _read(out / "conservation.arrows").to_pydict()
    te = np.array(cons["TE"])
    lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
    e_led, l_led = _ledger(out, "subembryo_encounters")
    assert abs(e_led[-1]) > 1e-9 * abs(te[0])
    assert np.max(np.abs(te - te[0] - e_led)) < 1e-14 * abs(te[0])
    assert np.max(np.abs(lt[:, 2] - lt[0, 2] - l_led[:, 2])) < 1e-14 * np.linalg.norm(lt[0])
    assert np.max(np.linalg.norm(lt - lt[0] - l_led, axis=1)) < 1e-10 * np.linalg.norm(lt[0])
