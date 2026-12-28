"""Compare the circular secular prediction with paired WHM trajectories."""

import csv

import matplotlib.pyplot as plt
import numpy as np
from compare import AS, DATA, ES, G1, HERE, INC, MB, YEAR, A, N, P, meshes
from scipy.constants import Julian_year


def secular():
    """Eq. (87). Average projected facet areas over the Sun's orbit and synchronous rotation."""
    _, beta = meshes()
    a, b, c = beta.vertices[beta.faces].transpose(1, 0, 2)
    area = np.cross(b - a, c - a) / 2
    normal = area / np.linalg.norm(area, axis=1)[:, None]
    # The paper's +x (outward) and +y (prograde) are opposite the PDS axes for the Fig. 10 case.
    phase = np.arange(720) * np.pi / 360
    inc = np.radians(INC)
    pole = np.stack([np.sin(phase) * np.sin(inc), np.cos(phase) * np.sin(inc), np.full_like(phase, np.cos(inc))])
    # Over solar longitude the mean positive incidence cosine is the projected normal length divided by pi.
    mean = np.sqrt(np.maximum(0.0, 1 - (normal @ pole) ** 2)).mean(axis=1) / np.pi
    coeff = -(mean @ area) * [-1, -1, 1]
    pressure = G1 / AS**2 / np.sqrt(1 - ES**2)
    rate = 2 / N * pressure * (2 / 3) * coeff[1] / MB * 100 * Julian_year
    print("Mean area vector (m²)", coeff, "circular da/dt (cm/yr)", rate)
    return rate


def fluence(t):
    """Cumulative normalized inverse-square flux is unwrapped true anomaly divided by 2 pi."""
    m = 2 * np.pi * t / YEAR - np.pi
    u = m.copy()
    for _ in range(10):
        u -= (u - ES * np.sin(u) - m) / (1 - ES * np.cos(u))
    f = np.arctan2(np.sqrt(1 - ES**2) * np.sin(u), np.cos(u) - ES)
    return (np.unwrap(f) + np.pi) / (2 * np.pi)


def measure(kind, side, steps):
    dark = "dark_in" if side == "in" and kind != "beta" else "dark"
    with np.load(DATA / f"{kind}_{side}_{steps}.npz") as lit, np.load(DATA / f"{kind}_{dark}_{steps}.npz") as control:
        t = lit["t"]
        if not np.array_equal(t, control["t"]) or not np.isclose(t[-1], YEAR):
            raise ValueError("Expected matched epochs covering one heliocentric orbit")
        da = 100 * (lit["a"] - control["a"])
        f = fluence(t)
        # Short-period oscillations are much larger than the signal. Fit a free intercept.
        rate = np.polyfit(f, da, 1)[0] * Julian_year / YEAR

        def window(n):
            start = t < n * P
            end = t > YEAR - n * P
            return (da[end].mean() - da[start].mean()) / (f[end].mean() - f[start].mean()) * Julian_year / YEAR

        # Signed separation of the two radius vectors in the original mutual plane.
        r0, r1 = control["r"][:, :2], lit["r"][:, :2]
        phase = np.degrees(np.unwrap(np.arctan2(r0[:, 0] * r1[:, 1] - r0[:, 1] * r1[:, 0], np.sum(r0 * r1, axis=1))))
        row = [
            kind,
            side,
            steps,
            rate,
            window(16),
            window(32),
            1.5 * P * rate / (100 * A),
            abs(lit["angle"]).max(),
            lit["lz"][-1],
            phase[-1],
        ]
        print(kind, side, steps, *[round(v, 4) for v in row[3:]])
        return row, t, da, f, phase


if __name__ == "__main__":
    theory = secular()
    rows = []
    curves = {}
    for kind in ("beta", "both", "quad"):
        for side in ("in", "out"):
            for steps in (64, 128):
                row, t, da, f, phase = measure(kind, side, steps)
                if kind == "quad" and steps == 128:
                    curves[side] = (da, phase)
                rows.append(row)
    with (HERE / "rates.csv").open("w", newline="") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            [
                "model",
                "PDS_x",
                "steps_per_period",
                "fit_cm_yr",
                "end16_cm_yr",
                "end32_cm_yr",
                "kepler_equivalent_dP_s_yr",
                "max_abs_libration_deg",
                "photon_Lz_kg_m2_s",
                "final_projected_phase_deg",
            ]
        )
        writer.writerows(rows)

    # Bin the differences after matching the output epochs, never before subtraction.
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    fig.subplots_adjust(top=0.8, bottom=0.10, left=0.12, right=0.96, hspace=0.18)
    fig.text(0.12, 0.93, "1999 KW4   /   Squannit’s orbit around Moshup", fontsize=19, weight="bold", color="#142e49")
    fig.text(
        0.12, 0.878, "One heliocentric revolution  ·  Both radar meshes  ·  Solar recoil relative to matched dark runs", fontsize=11
    )
    for ax in (top, bottom):
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color="#dce4eb")
        ax.axhline(0, color="#8595a4", lw=0.9)
        ax.axvline(YEAR / 172800, color="#8595a4", ls=":", lw=1.1)
        ax.tick_params(length=0, pad=8)
        ax.set_xlim(0, YEAR / 86400)
    bins = np.array_split(np.arange(len(t)), 16)

    def average(x):
        return np.array([x[b].mean() for b in bins])

    for side, color, name in [("in", "#007873", "PDS +x toward Moshup"), ("out", "#bb4934", "PDS +x away")]:
        da, phase = curves[side]
        top.plot(average(t) / 86400, average(da), color=color, marker="o", ms=5, lw=2, label=name)
        bottom.plot(t / 86400, phase, color=color, lw=1.3)
    # The secular model supplies an orbit-averaged rate, not an intra-year time series.
    top.scatter(
        [YEAR / 86400] * 2,
        np.array([1, -1]) * theory * YEAR / Julian_year,
        marker="D",
        s=42,
        c="#142e49",
        clip_on=False,
        label="Eq. 87 at orbit end",
    )
    top.set_ylabel("Change in semimajor axis (cm)")
    top.set_ylim(-4.6, 4.6)
    top.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(-0.02, 1.01))
    bottom.set_ylabel("Projected orbital phase (°)")
    bottom.set_xlabel("Days from heliocentric aphelion")
    bottom.text(YEAR / 172800 + 2, 0.92, "Perihelion", color="#536676")
    fig.savefig(HERE / "kw4.png", dpi=160)
    plt.close(fig)
