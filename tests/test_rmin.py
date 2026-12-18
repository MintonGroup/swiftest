"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests that a minimum distance (rmin, CHK_RMIN) set by the user is kept: when bodies are added in Python, and when the
central body grows by absorbing the bodies discarded inside rmin during a run.
"""

import contextlib
import io
import tempfile
from pathlib import Path

import numpy as np
import pytest

import swiftest

RMIN = 1.0  # AU, far outside the Sun


def new_sim(simdir, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return swiftest.Simulation(simdir=simdir, verbose=False, **kwargs)


def test_rmin_kept_when_bodies_are_added():
    """A user's rmin survives adding the central body and other bodies, whether set before or after."""
    with tempfile.TemporaryDirectory() as d:
        sim = new_sim(d, rmin=RMIN)
        sim.add_solar_system_body("Sun")
        assert float(sim.param["CHK_RMIN"]) == pytest.approx(RMIN)
        sim.add_body(name="a", a=5.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0)
        assert float(sim.param["CHK_RMIN"]) == pytest.approx(RMIN)
        sim.set_parameter(rmin=2.0 * RMIN)
        sim.add_body(name="b", a=6.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0)
        assert float(sim.param["CHK_RMIN"]) == pytest.approx(2.0 * RMIN)


def test_rmin_follows_central_body_by_default():
    """Without a value of the user's, rmin is the radius of the central body."""
    with tempfile.TemporaryDirectory() as d:
        sim = new_sim(d)
        sim.add_solar_system_body("Sun")
        rsun = float(sim.init_cond.radius.isel(name=0).values.item())
        assert float(sim.param["CHK_RMIN"]) == pytest.approx(rsun)
        sim.add_body(name="a", a=5.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0)
        assert float(sim.param["CHK_RMIN"]) == pytest.approx(rsun)


def test_rmin_inside_central_body_is_raised():
    """An rmin inside the central body is raised to its radius."""
    with tempfile.TemporaryDirectory() as d:
        sim = new_sim(d, rmin=1e-4)
        sim.add_solar_system_body("Sun")
        rsun = float(sim.init_cond.radius.isel(name=0).values.item())
        assert float(sim.param["CHK_RMIN"]) == pytest.approx(rsun)


def test_symba_keeps_discarding_inside_rmin():
    """
    Every massive body that comes inside rmin is discarded, not only the first. Discarding a body merges it into the
    central body, which must not lower rmin to the central body's radius. The rmin saved in the dump files is the user's.
    """
    with tempfile.TemporaryDirectory() as d:
        sim = new_sim(d, integrator="symba", rmin=RMIN)
        sim.add_solar_system_body("Sun")
        # One body starts inside rmin; the other starts at aphelion (2 AU) with perihelion 0.3 AU, and crosses rmin later
        a2, e2 = 1.15, 0.7391304347826086
        sim.add_body(
            name=["inside", "plunger"],
            a=[0.5, a2],
            e=[0.0, e2],
            inc=[0.0, 0.0],
            capom=[0.0, 0.0],
            omega=[0.0, 0.0],
            capm=[0.0, 180.0],
            Gmass=[1e-10, 1e-10],
            radius=[1e-6, 1e-6],
        )
        # Leave out the perihelion check (qmin, which follows rmin), so that only rmin discards the bodies
        sim.param["CHK_QMIN"] = -1.0
        with contextlib.redirect_stdout(io.StringIO()):
            sim.run(dt=0.001, tstop=1.0, istep_out=100, dump_cadence=1)
        last = sim.to_xarray().isel(time=-1)
        remaining = [str(n) for n, gm in zip(last.name.values, last.Gmass.values, strict=True) if np.isfinite(gm)]
        assert "inside" not in remaining
        assert "plunger" not in remaining, "the second body inside rmin was not discarded"
        dumps = [Path(d) / "data.swiftest" / "param.resolved.in"]
        assert dumps[0].is_file(), "the solver did not record its parameters"
        for dump in dumps:
            values = dict(
                line.split(None, 1) for line in dump.read_text().splitlines() if line.strip() and not line.startswith("!")
            )
            assert float(values["CHK_RMIN"]) == pytest.approx(RMIN), dump.name
