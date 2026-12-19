"""The run's status report in swiftest.log: a table with one row per frame, its columns named for what they count."""

from pathlib import Path

import pytest

import swiftest


def _table(log: Path) -> tuple[list[str], list[list[str]]]:
    """The header and rows of the status table in a log (the header is repeated every 40 rows)."""
    header, rows = None, []
    for line in log.read_text().splitlines():
        fields = line.split()
        if line.lstrip().startswith("time ("):
            header = ["time"] + fields[2:]
        elif header is not None and len(fields) == len(header) and fields[1].endswith("%"):
            rows.append(fields)
    return header, rows


@pytest.mark.parametrize("integrator", ["whm", "symba"])
def test_status_table(tmp_path, integrator):
    """One row per frame, the last not repeated, with pl, tp (and plm in SyMBA) and the conservation errors."""
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator=integrator,
        tstop=1.0,
        dt=0.01,
        tstep_out=0.25,
        compute_conservation_values=True,
        verbose=False,
    )
    sim.add_solar_system_body(["Sun", "Jupiter", "Saturn"])
    sim.add_body(name="tp1", a=5.5, e=0.05, inc=1.0)
    sim.run()

    header, rows = _table(tmp_path / "swiftest.log")
    counts = ["pl", "plm", "tp"] if integrator == "symba" else ["pl", "tp"]
    assert header == ["time", "done", *counts, "dE/|E0|", "dL/L0", "dM/M0", "wall/step", "elapsed", "ETA"]
    assert [float(row[0]) for row in rows] == pytest.approx([0.0, 0.25, 0.5, 0.75, 1.0])
    assert rows[-1][1] == "100.0%"
    assert all(row[header.index("pl")] == "2" and row[header.index("tp")] == "1" for row in rows)


def test_status_table_addon_counts(tmp_path):
    """An add-on's counts (Ringmoons' seeds) follow the system's own."""
    from test_ringmoons import DT, _spawning_ring_sim

    sim = _spawning_ring_sim(tmp_path, 8 * DT)
    sim.run()

    header, rows = _table(tmp_path / "swiftest.log")
    assert header[2:6] == ["pl", "plm", "tp", "seeds"]
    assert len(rows) == 5
    assert int(rows[0][header.index("seeds")]) == 0
    assert int(rows[-1][header.index("seeds")]) > 0


def test_status_table_external_perturbers(tmp_path):
    """An external perturber simulation writes its own table, with the wall time of its steps but no elapsed or ETA."""
    from test_external_perturbers import _make_simulation

    sim = _make_simulation(tmp_path, tstop=120.0)
    sim.set_parameter(tstep_out=30.0, verbose=False)
    sim.run()

    header, rows = _table(tmp_path / "swiftest.log")
    assert header[-2:] == ["elapsed", "ETA"]
    assert [float(row[0]) for row in rows] == pytest.approx([0.0, 30.0, 60.0, 90.0, 120.0])

    header, rows = _table(tmp_path / "external_perturbers" / "swiftest.log")
    assert header == ["time", "done", "pl", "tp", "dE/|E0|", "dL/L0", "dM/M0", "wall/step"]
    # The child steps 34.348 days at a time, one step ahead of the run it drives
    dtc = float(rows[1][0])
    assert [float(row[0]) for row in rows] == pytest.approx([i * dtc for i in range(len(rows))], rel=1e-4)
    assert float(rows[-1][0]) > 120.0
