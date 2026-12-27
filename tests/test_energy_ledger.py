"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of the energy bookkeeping: the potential energy must describe the same pairs and distances as the forces, and
processes outside the N-body problem (non-gravitational forces, discards) must book the energy, angular momentum, and
mass they change into their own ledger entries (sim.ledger, and the E_<name>, L_<name>, and GM_<name> xarray
variables). The mass of the
bodies (GMbodies: everything but the central body's initial mass) must then be conserved to round-off.
"""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

import swiftest
from swiftest.arrow_data import ledger_names


def _frame_at(sim, t):
    """The index of the output frame at time t."""
    return int(np.argmin(np.abs(np.asarray(sim.frames.time) - t)))


def _frame_states(sim: swiftest.Simulation):
    """Per-frame central body G*mass, and heliocentric positions, velocities, and G*masses of the massive bodies."""
    frames = sim.frames
    out = []
    for k in range(len(frames)):
        pl = frames["pl"][k]
        out.append(
            (
                float(frames["cb"]["Gmass"][k]),
                np.array([[v.x, v.y, v.z] for v in pl["rh"]]) if len(pl) else np.zeros((0, 3)),
                np.asarray(pl["Gmass"], dtype=float),
            )
        )
    return out


def _potential_energy(GMcb: float, G: float, rh: np.ndarray, Gm: np.ndarray, GMtiny: float = 0.0) -> float:
    """Newtonian potential energy over the central body terms and the pairs that interact (SyMBA rule)."""
    pe = -np.sum(GMcb * Gm / np.linalg.norm(rh, axis=1)) / G
    for i in range(len(Gm)):
        for j in range(i + 1, len(Gm)):
            if Gm[i] < GMtiny and Gm[j] < GMtiny:
                continue
            pe -= Gm[i] * Gm[j] / np.linalg.norm(rh[i] - rh[j]) / G
    return pe


def _add_veritas(sim: swiftest.Simulation, e: float = 0.1, gamma_si: float = 4000.0) -> None:
    """A 100 m asteroid on a Veritas-like orbit, with Yarkovsky parameters from Ferich et al. (2022)."""
    density, radius = 1300.0, 100.0  # kg/m^3, m
    mass = 4.0 / 3.0 * np.pi * density * radius**3
    rot = np.array([0.0, 0.0, 1.0]) * 360.0 / (6.0 * 3600.0) * sim.TU2S  # 6 h prograde spin, deg/TU
    sim.add_body(
        name="Veritas",
        radius=radius / sim.DU2M,
        mass=mass / sim.MU2KG,
        rot=rot,
        a=3.165802,
        e=e,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=0.0,
        albedo=0.07,
        emissivity=0.9,
        gamma=gamma_si * (sim.TU2S**2.5) / sim.MU2KG,
        rot_k=0.25,
    )


def _ledger_entry(sim: swiftest.Simulation, name: str):
    """The ledger records of one process, in frame order."""
    led = sim.ledger
    return led[led.name == name]


def _bodies_mass_balance(ds) -> np.ndarray:
    """Relative change of the bodies' mass, with escaped and ledger mass added back."""
    bal = np.asarray(ds["GMbodies"], dtype=float) + np.asarray(ds["GMescape"], dtype=float)
    for name in ledger_names(list(ds.data_vars)):
        bal = bal - np.asarray(ds[f"GM_{name}"], dtype=float)
    return (bal - bal[0]) / bal[0]


def _make_ring_simulation(simdir: str, r_outer: float, tstop: float = 2000.0) -> swiftest.Simulation:
    """A Mars ring with uniform surface density out to r_outer (in Mars radii)."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        extensions={"ringmoons": {"conversions": False}},
        MU2KG=6.4171e23,
        DU2M=3.3895e6,
        TU="yr",
        tstop=tstop,
        dt=20.0,
        tstep_out=tstop / 2,
        verbose=False,
    )
    sim.clean()
    sim.add_body(
        name="Mars",
        mass=1.0,
        radius=1.0,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        rot=[0.0, 0.0, 360.0 * 365.25 / 1.025957],
        Ip=[0.366, 0.366, 0.366],
        k2=0.164,
        Q=99.5,
        j2rp2=1.9555e-3,
        j4rp4=-1.5e-5,
    )
    r_p = 0.25 * sim.M2DU
    sim.ringmoons.set_parameter(
        nbins=64,
        r_outer=r_outer,
        particle_radius=r_p,
        particle_density=1500.0 * sim.KG2MU / sim.M2DU**3,
        albedo=0.07,
        emissivity=0.9,
        rot_k=0.25,
        gamma=1500.0 * (sim.TU2S**2.5) / sim.MU2KG,
    )
    sim.add_ring(
        mass_distribution={
            "type": "powerlaw",
            "sigma0": (1.05e5 * 2 / 115.7181) * sim.KG2MU / sim.M2DU**2,
            "alpha": 0.0,
            "edge": r_outer,
        }
    )
    return sim


class TestEnergyLedger(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.simdir = self.tmpdir.name

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_potential_energy_uses_heliocentric_distance(self):
        """
        The central body potential must use each body's distance from the central body. Using the distance from the
        barycenter made the energy of a Sun-Jupiter-Saturn system appear to vary by 1e-4 over an orbit.
        """
        sim = swiftest.Simulation(
            simdir=self.simdir,
            integrator="symba",
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=10.0,
            dt=0.01,
            istep_out=100,
            dump_cadence=0,
            general_relativity=False,
            verbose=False,
        )
        sim.add_solar_system_body(["Sun", "Jupiter", "Saturn"])
        sim.run()

        frames = sim.frames
        G = float(frames["cb"]["Gmass"][0]) / float(frames["cb"]["mass"][0])
        pe = np.asarray(sim.conservation["PE"])
        for k, (GMcb, rh, Gm) in enumerate(_frame_states(sim)):
            pe_ref = _potential_energy(GMcb, G, rh, Gm)
            self.assertLess(abs(pe[k] - pe_ref), 1e-13 * abs(pe_ref), f"frame {k}: PE {pe[k]} != {pe_ref}")

        te = np.asarray(sim.conservation["TE"])
        self.assertLess(np.max(np.abs(te / te[0] - 1.0)), 1e-9)

    def test_semi_interacting_pairs_not_in_potential_energy(self):
        """
        Pairs of semi-interacting bodies (Gmass < GMTINY) exert no force on each other in SyMBA, so they must not
        contribute to the potential energy either, in both the TRIANGULAR and FLAT interaction loops.
        """
        GMtiny = 1e-7
        n = 20
        rng = np.random.default_rng(7)
        a = rng.uniform(2.0, 2.05, n)
        capm = rng.uniform(0.0, 5.0, n)
        pe_by_loop = {}
        for loops in ("TRIANGULAR", "FLAT"):
            with tempfile.TemporaryDirectory() as simdir:
                sim = swiftest.Simulation(
                    simdir=simdir,
                    integrator="symba",
                    DU="AU",
                    TU="y",
                    MU="Msun",
                    tstop=1.0,
                    dt=0.01,
                    istep_out=20,
                    dump_cadence=0,
                    general_relativity=False,
                    gmtiny=GMtiny,
                    interaction_loops=loops,
                    verbose=False,
                )
                sim.add_solar_system_body(["Sun", "Jupiter"])
                sim.add_body(
                    name=[f"tiny{i}" for i in range(n)],
                    a=a,
                    e=np.full(n, 0.05),
                    inc=np.full(n, 1.0),
                    capom=np.zeros(n),
                    omega=np.zeros(n),
                    capm=capm,
                    mass=np.full(n, 2e-9),
                    radius=np.full(n, 1e-7),
                )
                sim.run()
                frames = sim.frames
                self.assertEqual(int(frames["nplm"][0]), 1)
                G = float(frames["cb"]["Gmass"][0]) / float(frames["cb"]["mass"][0])
                pe = np.asarray(sim.conservation["PE"])
                for k, (GMcb, rh, Gm) in enumerate(_frame_states(sim)):
                    pe_ref = _potential_energy(GMcb, G, rh, Gm, GMtiny=GMtiny)
                    self.assertLess(abs(pe[k] - pe_ref), 1e-13 * abs(pe_ref), f"{loops} frame {k}")
                pe_by_loop[loops] = pe
        np.testing.assert_allclose(pe_by_loop["FLAT"], pe_by_loop["TRIANGULAR"], rtol=1e-14, atol=0.0)

    def test_yarkovsky_ledger_closes_energy_and_momentum(self):
        """
        The Yarkovsky force changes the orbital energy and angular momentum of a small asteroid. The E_yarkovsky and
        L_yarkovsky ledger entries must account for those changes, leaving only integration error.
        """
        sim = swiftest.Simulation(
            simdir=self.simdir,
            integrator="symba",
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=1e3,
            dt=0.05,
            istep_out=2000,
            dump_cadence=0,
            yarkovsky=True,
            yarkovsky_model="VERAS",
            general_relativity=False,
            verbose=False,
        )
        sim.add_solar_system_body(name=["Sun"], align_to_central_body_rotation=True)
        _add_veritas(sim)
        sim.run()

        cons = sim.conservation
        self.assertEqual(sorted(set(sim.ledger.name.to_list())), ["spin_precession", "yarkovsky"])
        yark = _ledger_entry(sim, "yarkovsky")
        np.testing.assert_array_equal(np.asarray(yark.frame_id), np.asarray(sim.frames.frame_id))
        self.assertNotIn("TE", sim.frames.fields)

        # The Sun's rotational energy dominates TE, so compare against the orbital energy, which holds all the change
        e_orb = np.asarray(cons["KE_orbit"]) + np.asarray(cons["PE"])
        e_yark = np.asarray(yark.E)
        de = e_orb - e_orb[0]
        scale = abs(e_orb[0])
        self.assertGreater(de[-1] / scale, 1e-7, "Yarkovsky drift too small to test the ledger")
        self.assertLess(np.max(np.abs(de - e_yark)) / scale, 1e-12)

        L = np.array([[v.x, v.y, v.z] for v in cons["L_orbit"]])
        L_yark = np.array([[v.x, v.y, v.z] for v in yark.L])
        dL = L - L[0]
        self.assertGreater(np.linalg.norm(dL[-1]) / np.linalg.norm(L[0]), 1e-7)
        self.assertLess(np.max(np.linalg.norm(dL - L_yark, axis=1)) / np.linalg.norm(L[0]), 1e-12)

        np.testing.assert_array_equal(np.asarray(yark.GM), 0.0)

        # The xarray view exposes the ledger as one variable per entry and quantity
        ds = sim.to_xarray("data")
        self.assertEqual(sorted(ledger_names(list(ds.data_vars))), ["spin_precession", "yarkovsky"])
        np.testing.assert_array_equal(ds["E_yarkovsky"].values, e_yark)
        np.testing.assert_array_equal(ds["L_yarkovsky"].values, L_yark)

    def test_yarkovsky_ledger_survives_restart(self):
        """A restarted run must continue the ledger totals rather than start them from zero."""
        run_args = {
            "integrator": "symba",
            "DU": "AU",
            "TU": "y",
            "MU": "Msun",
            "tstop": 100.0,
            "dt": 0.05,
            "istep_out": 100,
            "dump_cadence": 1,
            "yarkovsky": True,
            "yarkovsky_rho_cp": 850000.0,
            "general_relativity": False,
            "verbose": False,
        }
        with self.assertWarns(FutureWarning):  # the deprecated yarkovsky_rho_cp still reaches a restart
            sim = swiftest.Simulation(simdir=self.simdir, **run_args)
        sim.add_solar_system_body(name=["Sun"], align_to_central_body_rotation=True)
        _add_veritas(sim)
        sim.run()
        e_full = np.asarray(_ledger_entry(sim, "yarkovsky").E)
        self.assertNotEqual(e_full[-1], 0.0)

        restart_iout = 1000
        sim_restart = swiftest.Simulation(simdir=self.simdir, read_data=True, verbose=False)
        self.assertEqual(sim_restart.param["YARKOVSKY_MODEL"], "VOKROUHLICKY")
        self.assertEqual(sim_restart.param["YARKOVSKY_RHO_CP"], 850000.0)
        sim_restart.run(restart_from=_frame_at(sim_restart, restart_iout * sim_restart.param["DT"]))
        e_restart = np.asarray(_ledger_entry(sim_restart, "yarkovsky").E)
        np.testing.assert_array_equal(e_restart, e_full)

    def test_discards_ledger_closes_mass_energy_and_momentum(self):
        """Without SyMBA's collision bookkeeping, removed bodies are booked into the "discards" entry."""
        for integrator in ("helio", "whm"):
            with self.subTest(integrator=integrator):
                simdir = Path(self.simdir) / integrator
                sim = swiftest.Simulation(
                    simdir=simdir, integrator=integrator, tstop=20.0, dt=0.001, tstep_out=1.0, rmax=20.0, verbose=False
                )
                sim.add_solar_system_body(["Sun", "Jupiter", "Saturn"])
                # Aphelion 22.5 is beyond rmax; perihelion 0.1 is inside rmin
                sim.add_body(name="escaper", a=15.0, e=0.5, inc=3.0, capom=0.0, omega=0.0, capm=0.0, mass=1e-5, radius=1e-5)
                sim.add_body(name="plunger", a=1.0, e=0.9, inc=1.0, capom=10.0, omega=0.0, capm=180.0, mass=2e-6, radius=1e-5)
                sim.set_parameter(rmin=0.2, compute_conservation_values=True, verbose=False)
                sim.run()
                ds = sim.to_xarray()

                self.assertEqual(sorted(ledger_names(list(ds.data_vars))), ["discards", "spin_precession"])
                Gm_removed = float(ds["Gmass"].sel(name=["escaper", "plunger"]).isel(time=0).sum())
                self.assertAlmostEqual(float(ds["GM_discards"][-1]) / -Gm_removed, 1.0, delta=1e-14)
                self.assertLess(np.abs(_bodies_mass_balance(ds)).max(), 1e-14)

                E = np.asarray(ds["TE"]) - np.asarray(ds["E_discards"])
                L = (
                    np.asarray(ds["L_orbit"])
                    + np.asarray(ds["L_rot"])
                    - np.asarray(ds["L_discards"])
                    - np.asarray(ds["L_spin_precession"])
                )
                self.assertLess(np.abs((E - E[0]) / E[0]).max(), 1e-7)
                self.assertLess(np.linalg.norm(L - L[0], axis=1).max() / np.linalg.norm(L[0]), 1e-6)

    def test_ring_mass_stays_in_system(self):
        """Ring material that spreads to the outer edge becomes a seed, and material that reaches the inner edge falls on
        the planet, so the bodies' mass is conserved.
        """
        sim = _make_ring_simulation(self.simdir, r_outer=4.0)
        sim.run()
        ds = sim.to_xarray()
        self.assertGreater(int(ds["nseed"][-1]), 0)
        self.assertLess(np.abs(_bodies_mass_balance(ds)).max(), 1e-13)

    def test_ring_outer_edge_must_clear_roche_limit(self):
        """A ring whose outer edge is too close to the fluid Roche limit (about 3.39 Mars radii here) is refused."""
        sim = _make_ring_simulation(self.simdir, r_outer=3.6)
        sim.save()
        # The driver stops the process it runs in, so run it in its own
        run = subprocess.run(
            [sys.executable, "-c", "from swiftest.core import driver; driver('ringmoons', 'param.yaml', 'QUIET')"],
            cwd=self.simdir,
            capture_output=True,
            text=True,
            timeout=300,
        )
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("too close to the fluid Roche limit", run.stdout + run.stderr)


class TestLedgerNames(unittest.TestCase):
    def test_ledger_names(self):
        fields = ["TE", "E_collisions", "E_untracked", "GMescape", "L_escape", "E_gas", "L_gas", "GM_gas", "E_only"]
        self.assertEqual(ledger_names(fields), ["gas"])


if __name__ == "__main__":
    unittest.main()
