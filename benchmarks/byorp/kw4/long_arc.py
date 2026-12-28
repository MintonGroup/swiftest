"""Fit each solar revolution and the four-revolution arc from compare.py long."""

import numpy as np
from analyze import fluence
from compare import YEAR, P
from gravity import load, phase, write
from scipy.constants import Julian_year


def rows(model):
    suffix = f"_{4 * YEAR / 86400:g}d_k128"
    base, lit, tide, both = [load(model + tag, 128, suffix) for tag in ("_dark_in", "_in", "tide_dark_in", "tide_in")]
    t = base["t"]
    for run in (base, lit, tide, both):
        if int(run["multiplier"]) != 128 or not np.array_equal(run["t"], t) or not np.isclose(t[-1], 4 * YEAR):
            raise ValueError("Expected four matched revolutions at K=128")
    exposure = fluence(t) * YEAR / Julian_year
    years = t / Julian_year
    tidal = (tide["a"] - base["a"]) * 100
    radiation = (lit["a"] - base["a"]) * 100
    recoil = (both["a"] - tide["a"]) * 100
    offset = phase(both, tide)
    for label, start, end in [("all", 0, 4)] + [(str(i + 1), i, i + 1) for i in range(4)]:
        window = (t >= start * YEAR) & (t <= end * YEAR)
        first = window & (t < start * YEAR + 16 * P)
        last = window & (t > end * YEAR - 16 * P)

        def slope(x, y, window=window):
            return np.polyfit(x[window], y[window], 1)[0]

        def span(y, last=last, first=first):
            return y[last].mean() - y[first].mean()

        yield {
            "gravity": model,
            "solar_orbit": label,
            "rigid_rad_cm_yr": slope(exposure, radiation),
            "dark_tides_cm_yr": slope(years, tidal),
            "rad_with_tides_cm_yr": slope(exposure, recoil),
            "combined_cm_yr": slope(years, tidal) + slope(exposure, recoil),
            "combined_time_fit_cm_yr": slope(years, recoil + tidal),
            "combined_window16_cm_yr": span(recoil) / span(exposure) + span(tidal) / span(years),
            "max_libration_deg": np.max(abs(both["angle"][window])),
            "final_phase_lit_vs_dark_deg": offset[window][-1],
        }


if __name__ == "__main__":
    write("long_arc.csv", [*rows("quad"), *rows("harm")])
