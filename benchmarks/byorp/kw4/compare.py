"""Moshup–Squannit, McMahon & Scheeres (2010), Tables 1–3. SI throughout."""

import argparse
import hashlib
import io
import tempfile
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import requests
from scipy.constants import astronomical_unit, c
from scipy.spatial.transform import Rotation

import swiftest
from swiftest.shape import load_shape

HERE = Path(__file__).resolve().parent
DATA = HERE / "runs"
URL = "https://sbnarchive.psi.edu/pds4/non_mission/gbo.ast.jpl.radar.shape_models_V1_0.zip"
SHA = "d8cbc8d847c7568d7ddf06b92b4ae5ab2775bcb3dd0e1116050a2d75a468112e"
MA, MB = 2.353e12, 1.35e11
A, E = 2548.0, 0.0004
AS, ES = 0.642 * astronomical_unit, 0.6884
GM = 1.3271244e20
G1 = 1e17
INC, NODE = 168.07, -28.1487
YEAR = 2 * np.pi * np.sqrt(AS**3 / GM)
MU = 6.67430e-11 * (MA + MB)
N = np.sqrt(MU / A**3)
P = 2 * np.pi / N
Z = np.array([0.0, 0.0, 1.0])


def meshes():
    DATA.mkdir(exist_ok=True)
    archive = DATA / "radar.zip"
    if not archive.exists():
        response = requests.get(URL, timeout=60)
        response.raise_for_status()
        raw = response.content
        if hashlib.sha256(raw).hexdigest() != SHA:
            raise ValueError("Unexpected PDS bundle")
        with tempfile.NamedTemporaryFile(dir=DATA, delete=False) as tmp:
            tmp.write(raw)
        Path(tmp.name).replace(archive)
    raw = archive.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("Invalid local PDS bundle")
    models = []
    with tempfile.TemporaryDirectory() as tmp, ZipFile(io.BytesIO(raw)) as bundle:
        for body in ["primary", "secondary"]:
            name = f"a66391_1999kw4_{body}.obj"
            path = Path(tmp) / name
            path.write_bytes(bundle.read(next(p for p in bundle.namelist() if p.endswith("/" + name))))
            m = load_shape(path, unit="km", repair=False).to("m").centered()
            m.check()
            if m.nface != (9168 if body == "primary" else 2292):
                raise ValueError(f"Unexpected face count for {body}")
            models.append(m)
    return models


def run(kind, steps, days=None, multiplier=None):
    alpha, beta = meshes()
    model = kind.split("_")[0]
    rubble = model.endswith("tide")
    gravity = model.removesuffix("tide")
    dual = gravity == "dual"
    poly = gravity in ("poly", "dual")
    high = gravity in ("poly", "harm", "alpha", "dual")
    response = {"rheology": "rubble_pile"} if rubble else {}
    full = not kind.startswith("beta")
    dark = "dark" in kind
    flip = kind.endswith("in")
    duration = YEAR if days is None else days * 86400
    count = round(duration / P * steps)
    if count < 1:
        raise ValueError("Choose a duration of at least one inner step")
    dt = duration / count
    with tempfile.TemporaryDirectory() as root:
        sim = swiftest.Simulation(
            simdir=root,
            integrator="whm",
            DU="m",
            MU="kg",
            TU="s",
            general_relativity=False,
            rotation=True,
            shape_gravity_inner=10.0 if dual else 4.0 if poly else 1.5,
            shape_gravity_outer=11.0 if dual else 5.0 if poly else 2.0,
            facet_radiation=not dark,
            dt=dt,
            tstop=duration,
            istep_out=max(1, steps // 16),
            verbose=False,
        )
        # The mutual orbit starts at periapse in the xy plane. Tilt the primary 3 degrees in the full runs.
        alpha_rot = Rotation.from_euler("x", 3, degrees=True)
        primary = (
            {
                "shape": alpha,
                "shape_lmax": 16 if high else (2 if gravity == "quad" else 0),
                "shape_gravity": poly,
                **response,
                "rot": alpha_rot.apply(Z) * 360 / (2.7645 * 3600),
                "attitude": np.roll(alpha_rot.as_quat(), 1),
            }
            if full
            else {"radius": 1.0}
        )
        sim.add_body(name="Moshup", mass=MA, rh=Z * 0, vh=Z * 0, **primary)
        # Explicit input attitudes refer to the PDS axes. The two long-axis directions are distinct.
        moon = {} if full else {"Ip": [0.4] * 3}
        if high and gravity != "alpha":
            moon["shape_lmax"] = 12
            moon["shape_gravity"] = dual
        moon.update(response)
        ecc = E if full else 0.0
        sim.add_body(
            name="Squannit",
            mass=MB,
            shape=beta,
            rh=[A * (1 - ecc), 0.0, 0.0],
            vh=[0.0, N * A * np.sqrt((1 + ecc) / (1 - ecc)), 0.0],
            rot=Z * np.degrees(N),
            attitude=[0.0, 0.0, 0.0, 1.0] if flip else [1.0, 0.0, 0.0, 0.0],
            **moon,
        )
        # Start at heliocentric aphelion, with the Sun on the solar ascending node.
        frame = Rotation.from_euler("ZX", [NODE, INC], degrees=True)
        outer = sim.add_external_perturbers(
            host_rh=frame.apply([-AS * (1 + ES), 0.0, 0.0]),
            host_vh=frame.apply([0.0, -np.sqrt(GM / AS * (1 - ES) / (1 + ES)), 0.0]),
            step_multiplier=multiplier,
            verbose=False,
        )
        outer.add_body(name="Sun", Gmass=GM, radius=6.957e8, luminosity=4 * np.pi * c * G1, rh=Z * 0, vh=Z * 0)
        sim.run()
        print("Outer step multiplier", sim.param["EXT_PERT_NSUB"], flush=True)
        ds = sim.to_xarray("data")
        b = ds.sel(name="Squannit")
        t = b.time.values
        r, v = b.rh.values, b.vh.values
        x = Rotation.from_quat(np.roll(b.attitude.values, -1, axis=1)).apply([1.0, 0.0, 0.0])
        h = np.cross(r, v)
        angle = np.degrees(np.arctan2(np.sum(np.cross(r, x) * h, axis=1) / np.linalg.norm(h, axis=1), np.sum(r * x, axis=1)))
        angle = (angle + 90) % 180 - 90
        ledger = sim.ledger
        dissipation = -np.asarray(ledger[ledger.name == "tides"].E) if rubble else np.zeros_like(t)
        if rubble and (len(dissipation) != len(t) or (days is None and not dissipation[-1] > 0)):
            raise ValueError("Missing tidal dissipation")
        if poly and np.max(np.linalg.norm(r, axis=1)) >= (
            10 * min(alpha.max_radius, beta.max_radius) if dual else 4 * alpha.max_radius
        ):
            raise ValueError("A body left the exact gravity region")
        photons = ledger[ledger.name == "facet_radiation"]
        work = np.zeros_like(t) if dark else np.asarray(photons.E)
        lz = np.zeros_like(t) if dark else np.asarray(photons.L.z)
        if not np.isclose(t[-1], duration) or not np.isfinite(b.a.values).all():
            raise RuntimeError(f"Incomplete orbit for {kind}")
        suffix = "" if days is None else f"_{days:g}d"
        if multiplier != 1:
            suffix += "_auto" if multiplier is None else f"_k{multiplier}"
        path = DATA / f"{kind}_{steps}{suffix}.npz"
        np.savez(
            path,
            multiplier=sim.param["EXT_PERT_NSUB"],
            t=t,
            a=b.a.values,
            e=b.e.values,
            angle=angle,
            dissipation=dissipation,
            work=work,
            lz=lz,
            h=h,
            r=r,
            v=v,
        )
        print(path, len(t), t[-1], b.a.values[[0, -1]], angle.min(), angle.max(), work[-1], lz[-1], flush=True)


def gravity_cases():
    """Additional cases relative to the original quadrupole suite."""
    for n in (64, 128):
        for model in ("harm", "alpha", "poly", "quadtide", "polytide"):
            yield model + "_dark_in", n
            if model not in ("harm", "alpha"):
                yield model + "_in", n
    for model in ("dual", "dualtide"):
        for state in ("in", "dark_in"):
            yield model + "_" + state, 128
    for model in ("poly", "polytide"):
        for state in ("dark", "out"):
            yield model + "_" + state, 128


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    choices = ["all", "gravity", "long"] + [
        k + "_" + o
        for k in ["both", "beta", "quad", "quadtide", "poly", "polytide", "harm", "harmtide", "alpha", "dual", "dualtide"]
        for o in ["in", "out", "dark", "dark_in"]
    ]
    p.add_argument("kind", choices=choices)
    p.add_argument("steps", type=int, nargs="?", default=128)
    p.add_argument("--days", type=float)
    p.add_argument("--step-multiplier", type=int, help="Outer timestep in inner steps (default automatic)")
    args = p.parse_args()
    if args.kind == "long":
        if args.days is not None or args.step_multiplier is not None or args.steps != 128:
            p.error("The gallery suite fixes the duration and both timesteps")
        for model in ("quad", "quadtide", "harm", "harmtide"):
            for side in ("in", "dark_in"):
                run(f"{model}_{side}", 128, 4 * YEAR / 86400, 128)
    elif args.kind in ("all", "gravity"):
        if args.days is not None or args.step_multiplier is not None:
            p.error("--days and --step-multiplier are only for individual runs")
        if args.kind == "all":
            for model in ("beta", "both", "quad"):
                for name in ("dark", "dark_in", "in", "out"):
                    if model == "beta" and name == "dark_in":
                        continue
                    for steps in (64, 128):
                        run(f"{model}_{name}", steps, multiplier=1)
        for kind, steps in gravity_cases():
            run(kind, steps, multiplier=1)
        for k in (None, 128):
            for case in ("dualtide_in", "dualtide_dark_in"):
                run(case, 128, multiplier=k)
    else:
        run(args.kind, args.steps, args.days, args.step_multiplier)
