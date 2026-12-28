"""Matched KW4 experiments. Run compare.py all before this script."""

import csv

import matplotlib.pyplot as plt
import numpy as np
from analyze import fluence
from compare import DATA, ES, HERE, YEAR, P
from scipy.constants import Julian_year
from scipy.interpolate import CubicHermiteSpline


def load(name, n, suffix=""):
    with np.load(DATA / f"{name}_{n}{suffix}.npz") as z:
        return dict(z)


def phase(body, ref):
    x, y = ref["r"][:, :2], body["r"][:, :2]
    return np.degrees(np.unwrap(np.arctan2(x[:, 0] * y[:, 1] - x[:, 1] * y[:, 0], np.sum(x * y, axis=1))))


def fit(x, y):
    return np.polyfit(x, y, 1)[0]


def differences(lit, dark):
    if not np.array_equal(lit["t"], dark["t"]) or not np.isclose(lit["t"][-1], YEAR):
        raise ValueError("Mismatched control or partial year")
    return (lit["a"] - dark["a"]) * 100


def compare(kind, n, side="in"):
    dark = "dark_in" if side == "in" else "dark"
    base = load(f"{kind}_{dark}", n)
    lit = load(f"{kind}_{side}", n)
    tide = load(f"{kind}tide_{dark}", n)
    both = load(f"{kind}tide_{side}", n)
    t = base["t"]
    f = fluence(t) * YEAR / Julian_year
    tidal = differences(tide, base)
    rad = differences(both, tide)
    rad_alone = differences(lit, base)
    total = differences(both, base)
    np.testing.assert_allclose(total, tidal + rad, atol=1e-9)
    drift = fit(t / Julian_year, tidal)
    recoil = fit(f, rad)

    def window(periods):
        first = t < periods * P
        last = t > YEAR - periods * P
        return (rad[last].mean() - rad[first].mean()) / (f[last].mean() - f[first].mean())

    return (
        {
            "model": kind,
            "steps": n,
            "orientation": side,
            "rad_only_cm_yr": fit(f, rad_alone),
            "tide_only_cm_yr": drift,
            "rad_with_tides_cm_yr": recoil,
            "combined_cm_yr": drift + recoil,
            "rad_window16": window(16),
            "rad_window32": window(32),
            "dissipated_J": both["dissipation"][-1],
            "max_libration_deg": abs(both["angle"]).max(),
            "final_phase_deg": phase(both, base)[-1],
        },
        t,
        total,
        tidal,
    )


def interpolation(k):
    """Isolate the error of cubic Hermite interpolation on a Kepler ellipse, excluding the binary's small reflex."""

    def ellipse(t):
        m = 2 * np.pi * t / YEAR - np.pi
        u = m.copy()
        for _ in range(10):
            u -= (u - ES * np.sin(u) - m) / (1 - ES * np.cos(u))
        pos = np.column_stack([np.cos(u) - ES, np.sin(u) * np.sqrt(1 - ES**2)])
        vel = np.column_stack([-np.sin(u), np.cos(u) * np.sqrt(1 - ES**2)]) * (2 * np.pi / YEAR / (1 - ES * np.cos(u)))[:, None]
        return pos, vel

    t = np.linspace(0, YEAR, round(YEAR / P * 128) + 1)
    nodes = np.arange(0, YEAR + t[1] * k, t[1] * k)
    interp = CubicHermiteSpline(nodes, *ellipse(nodes))(t)
    ratio = np.linalg.norm(ellipse(t)[0], axis=1) / np.linalg.norm(interp, axis=1)
    return {
        "outer_days": k * t[1] / 86400,
        "peak_flux_error_pct": 100 * max(abs(ratio**2 - 1)),
        "peak_inverse_cube_error_pct": 100 * max(abs(ratio**3 - 1)),
    }


def write(name, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    cases = [(k, n, "in") for k in ("quad", "poly") for n in (64, 128)] + [("poly", 128, "out"), ("dual", 128, "in")]
    results = [compare(*case) for case in cases]
    write("gravity.csv", [row for row, *_ in results])
    checks = []
    for n in (64, 128):
        base = load("quad_dark_in", n)
        poly = load("poly_dark_in", n)
        for kind in ("quad", "alpha", "harm", "poly", "dual"):
            if kind == "dual" and n != 128:
                continue
            run = load(kind + "_dark_in", n)
            checks.append(
                {
                    "model": kind,
                    "steps": n,
                    "final_phase_vs_quad_deg": phase(run, base)[-1],
                    "max_distance_vs_poly_m": np.linalg.norm(run["r"] - poly["r"], axis=1).max(),
                    "max_libration_deg": abs(run["angle"]).max(),
                    "mean_osculating_e": run["e"].mean(),
                }
            )
    write("fields.csv", checks)
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(9, 6.7), sharex=True, layout="constrained")
    fig.suptitle("1999 KW4   /   Gravity, solar recoil and rubble-pile tides", fontsize=16, color="#16344b", weight="bold")
    for k, label, color in [("alpha", "Moshup degree 16 only", "#797794"), ("dual", "Both polyhedra", "#076978")]:
        ref = load("quad_dark_in", 128)
        ax.plot(ref["t"] / 86400, phase(load(k + "_dark_in", 128), ref), color=color, label=label)
    ax.set_ylabel("Phase vs. degree two (°)")
    ax.set_title("Gravity only, identical initial states", loc="left", fontsize=11)
    for index, label, color in [(1, "Degree two", "#bf552f"), (-1, "Both polyhedra", "#076978")]:
        _, t, total, tidal = results[index]
        bins = np.array_split(np.arange(len(t)), 16)
        days = [t[x].mean() / 86400 for x in bins]
        bx.plot(days, [total[x].mean() for x in bins], marker="o", ms=4, color=color, label=label)
    bx.plot(days, [tidal[x].mean() for x in bins], ls="--", color="#65517d", label="Tides alone, both polyhedra")
    bx.set_title("Radiation and tides relative to each gravity model’s rigid, unilluminated control", loc="left", fontsize=11)
    bx.set_ylabel("Semimajor axis difference (cm)")
    bx.set_xlabel("Days from heliocentric aphelion")
    for a in (ax, bx):
        a.spines[:].set_visible(False)
        a.grid(axis="y", color="#dee4ea")
        a.axvline(YEAR / 172800, color="#758491", ls=":")
        a.set_xlim(0, YEAR / 86400)
        a.legend(frameon=False, loc="upper left")
    fig.savefig(HERE / "gravity.png", dpi=160)
    plt.close(fig)
    outer = []
    for suffix in ("", "_k128", "_auto"):
        lit = load("dualtide_in", 128, suffix)
        dark = load("dualtide_dark_in", 128, suffix)
        k = int(lit.get("multiplier", 1))
        if k != int(dark.get("multiplier", 1)):
            raise ValueError("Outer steps differ")
        outer.append(
            dict(
                multiplier=k,
                **interpolation(k),
                rad_with_tides_cm_yr=fit(fluence(lit["t"]) * YEAR / Julian_year, differences(lit, dark)),
                final_phase_deg=phase(lit, dark)[-1],
            )
        )
    write("outer.csv", outer)


if __name__ == "__main__":
    main()
