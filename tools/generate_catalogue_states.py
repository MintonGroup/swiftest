#!/usr/bin/env python3
"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Write the barycentric states of the catalogue's bodies at the MBCL epoch into swiftest/solar_system_properties.json.

``add_solar_system_body`` uses these states for a body in the catalogue at the default epoch, without querying JPL
Horizons. The script makes the query ``add_solar_system_body`` makes for any other epoch: each body's state relative to
the Sun, in the J2000 ecliptic frame and in TDB at 00:00 of the epoch date. It adds the Sun's state relative to the
solar system barycenter and stores the sum, so the heliocentric state ``add_solar_system_body`` takes back out is the
one Horizons gives. (Relative to the barycenter Horizons can answer from another solution: for Ceres, 2000001, it uses
the DE440 perturber's orbit, but the small-body database's orbit relative to the Sun.) Run it only to regenerate the table on purpose, for example when the epoch or the ephemerides
change, and commit the result:

    python tools/generate_catalogue_states.py

It needs astroquery (``pip install swiftest[horizons]``) and the network.
"""

from __future__ import annotations

import argparse
import datetime
import json
import re
from pathlib import Path

from astroquery.jplhorizons import Horizons

from swiftest import constants

CATALOGUE = Path(__file__).resolve().parents[1] / "swiftest" / "solar_system_properties.json"
# Horizons knows the large asteroids and dwarf planets of the DE440 perturber set by SPK id 2000000 + number; for the
# others the SPK id is out of bounds, and the small-body database's solution is asked for by number instead
_SMALL_BODY_OFFSET = 2000000


def _query(target: str, epoch: str, id_type: str | None, location: str) -> tuple[list[float], list[float], str, str]:
    """The state of one body relative to ``location`` (m, m/s), its Horizons target name and Horizons' API version."""
    stop = (datetime.date.fromisoformat(epoch) + datetime.timedelta(days=1)).isoformat()
    kwargs = {"id_type": id_type} if id_type else {}
    jpl = Horizons(id=target, location=location, epochs={"start": epoch, "stop": stop, "step": "1d"}, **kwargs)
    table = jpl.vectors(refplane="ecliptic")
    rb = [float(table[k][0]) * constants.AU2M for k in ("x", "y", "z")]
    vb = [float(table[k][0]) * constants.AU2M / constants.JD2S for k in ("vx", "vy", "vz")]
    match = re.search(r"API VERSION:\s*(\S+)", jpl.last_response.text)
    return rb, vb, str(table["targetname"][0]), match.group(1) if match else "unknown"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1], formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("--epoch", default=constants.MINTON_BCL, help="ISO date of the states (default: MBCL)")
    args = parser.parse_args()

    data = json.loads(CATALOGUE.read_text(encoding="utf-8"))
    states = {}
    sun_rb, sun_vb, _, version = _query("10", args.epoch, None, "@0")
    versions = {version}
    for body_id, row in data["bodies"].items():
        if body_id == "10":
            states[body_id] = {"rb": sun_rb, "vb": sun_vb, "horizons_target": "10 (relative to @0)"}
            print(f"{row['name']:<28} {'Sun (10)':<36} 10")
            continue
        try:
            rh, vh, name, version = _query(body_id, args.epoch, None, "@sun")
            target = body_id
        except ValueError:
            if int(body_id) < _SMALL_BODY_OFFSET:
                raise
            target = str(int(body_id) - _SMALL_BODY_OFFSET)
            rh, vh, name, version = _query(target, args.epoch, "smallbody", "@sun")
            target = f"{target} (smallbody)"
        versions.add(version)
        rb = [r + s for r, s in zip(rh, sun_rb, strict=True)]
        vb = [v + s for v, s in zip(vh, sun_vb, strict=True)]
        states[body_id] = {"rb": rb, "vb": vb, "horizons_target": target}
        print(f"{row['name']:<28} {name:<36} {target}")

    data["version"] = 2
    data["sources"]["horizons_states"] = {
        "citation": (
            "JPL Horizons vectors relative to the Sun (location @sun), plus the Sun's relative to the solar system "
            "barycenter (location @0), J2000 ecliptic frame, TDB, "
            f"retrieved {datetime.date.today().isoformat()} (Horizons API version {', '.join(sorted(versions))})"
        ),
        "url": "https://ssd.jpl.nasa.gov/horizons/",
    }
    data["states"] = {
        "epoch": args.epoch,
        "time_scale": "TDB",
        "frame": "J2000 ecliptic, relative to the solar system barycenter",
        "units": {"rb": "m", "vb": "m/s"},
        "source": "horizons_states",
        "bodies": states,
    }
    CATALOGUE.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote the states of {len(states)} bodies at {args.epoch} to {CATALOGUE}")


if __name__ == "__main__":
    main()
