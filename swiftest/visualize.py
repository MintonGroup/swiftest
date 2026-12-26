"""
Copyright 2025 - David Minton,
This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from __future__ import annotations

from typing import Any

import awkward as ak
import numpy as np
import xarray as xr


def _pyplot() -> Any:
    """
    Return ``matplotlib.pyplot``, or raise ``ImportError`` saying how to install it.
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError(
            "Plotting needs matplotlib, which is not installed. Install it with `pip install swiftest[plot]` "
            "(or `pip install matplotlib`)."
        ) from exc
    return plt


def _square_plot():
    plt = _pyplot()
    figsize = (4, 4)
    fig = plt.figure(figsize=figsize, dpi=300)
    plt.tight_layout(pad=0)

    ax = plt.Axes(fig, [0.1, 0.1, 0.8, 0.8])
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_aspect("equal")
    fig.add_axes(ax)
    return fig, ax


def select_one_collision(collisions: ak.Array | xr.Dataset, collision_id: int) -> Any:
    """
    Extract a single collision event by ``collision_id``.

    Supports both Swiftest's Arrow-backed Awkward Array ``sim.collision_tree`` and legacy
    Xarray ``collisions`` datasets (from ``sim.to_xarray("collisions")``).
    """
    if isinstance(collisions, ak.Array):
        matches = collisions[collisions.collision_id == collision_id]
        if len(matches) == 0:
            raise KeyError(f"collision_id {collision_id} not found in collision_tree")
        return matches[0]

    if isinstance(collisions, xr.Dataset):
        ds = collisions.sel(collision_id=collision_id)
        if "name" in ds.dims:
            bgood = ds.sel(stage="before")["name"].where(ds.sel(stage="before")["particle_type"] != "nan", drop=True)
            agood = ds.sel(stage="after")["name"].where(ds.sel(stage="after")["particle_type"] != "nan", drop=True)
            goodname = np.unique(np.concatenate((bgood, agood)))
            return ds.sel(name=goodname)
        if "collision_body" in ds.dims and "id" in ds:
            valid_mask = (ds["id"] >= 0).any(dim="stage")
            return ds.isel(collision_body=np.flatnonzero(np.asarray(valid_mask.values)))
        return ds

    raise TypeError(f"Unsupported collisions container type: {type(collisions).__name__}")


def collisions(collisions: ak.Array | xr.Dataset, collision_id: int):
    """
    Create a square scatter plot of the before and after body positions for ``collision_id``.
    """
    fig, ax = _square_plot()
    event = select_one_collision(collisions, collision_id)

    if isinstance(collisions, ak.Array):
        before = event.before
        after = event.after
        if len(before) > 0:
            ax.scatter(
                np.asarray(before.rh.x),
                np.asarray(before.rh.y),
                label="before",
                alpha=0.7,
                edgecolor="black",
            )
        if len(after) > 0:
            ax.scatter(
                np.asarray(after.rh.x),
                np.asarray(after.rh.y),
                label="after",
                alpha=0.7,
                marker="^",
                edgecolor="black",
            )
    else:
        for stage, marker in (("before", "o"), ("after", "^")):
            sub = event.sel(stage=stage)
            if "rh" in sub:
                x = np.asarray(sub["rh"].sel(space="x").values, dtype=float)
                y = np.asarray(sub["rh"].sel(space="y").values, dtype=float)
                valid = np.isfinite(x) & np.isfinite(y)
                if np.any(valid):
                    ax.scatter(x[valid], y[valid], label=stage, alpha=0.7, marker=marker, edgecolor="black")

    ax.legend(loc="best", frameon=False)
    return fig, ax


# ----------------------------------------------------------------------------------------------------------------------
# Plots of a run. Each takes the Simulation whose output it draws, draws into ``ax`` when given one (or a new figure),
# and returns the Axes, or the Animation for the animated ones. They read the output, so a run in a temporary directory
# must be plotted before the directory is removed; an Animation reads nothing after it is made.
# ----------------------------------------------------------------------------------------------------------------------

ORIGIN_COLORS = {
    "Initial conditions": "0.25",
    "Merger": "#257de0",
    "Disruption": "#e0a100",
    "Supercatastrophic": "#e0247d",
    "Hit and run fragmentation": "#2ca02c",
}
"""The colour of each ``origin_type`` in :func:`element_scatter`."""

_SPACE = {"x": 0, "y": 1, "z": 2}
_ELEMENT_LABELS = {
    "a": "Semimajor axis",
    "e": "Eccentricity",
    "inc": "Inclination",
    "capom": "Longitude of the ascending node",
    "omega": "Argument of pericentre",
    "capm": "Mean anomaly",
    "q": "Pericentre distance",
    "Q": "Apocentre distance",
}
_ELEMENT_KINDS = {"a": "distance", "q": "distance", "Q": "distance", "inc": "deg", "capom": "deg", "omega": "deg", "capm": "deg"}


def _axes(ax: Any = None, figsize: tuple[float, float] = (6.4, 4.8)) -> Any:
    """The Axes to draw into: ``ax``, or one on a new figure."""
    if ax is not None:
        return ax
    _, ax = _pyplot().subplots(figsize=figsize, layout="constrained")
    return ax


def sim_unit(sim: Any, kind: str) -> Any:
    """
    The astropy unit of a simulation's mass, distance or time unit.

    Parameters
    ----------
    sim : Simulation
        The simulation.
    kind : {"mass", "distance", "time"}
        Which unit.

    Returns
    -------
    astropy.units.UnitBase
        The named astropy unit when the simulation's unit name is one with the same size (``AU``, ``kg``), otherwise a
        unit defined with the simulation's name and size.
    """
    import astropy.units as u

    try:
        name, factor, si = {
            "mass": (sim.MU_name, sim.MU2KG, u.kg),
            "distance": (sim.DU_name, sim.DU2M, u.m),
            "time": (sim.TU_name, sim.TU2S, u.s),
        }[kind]
    except KeyError:
        raise ValueError(f"kind must be 'mass', 'distance' or 'time', not {kind!r}") from None
    name = str(name) if name else kind[0].upper() + "U"
    try:
        unit = u.Unit({"y": "yr", "MSun": "M_sun"}.get(name, name))
        if np.isclose(unit.to(si), factor, rtol=1e-9, atol=0.0):
            return unit
    except (ValueError, u.UnitConversionError, TypeError):
        pass
    return u.def_unit(name, factor * si)


def _unit_label(unit: Any) -> str:
    text = unit.to_string()
    return {"AU": "AU", "yr": "yr", "M_sun": r"$M_\odot$", "deg": "deg"}.get(text, text)


def _factor(sim: Any, kind: str, unit: Any) -> tuple[float, Any]:
    """The factor from the simulation's unit of ``kind`` to ``unit`` (the simulation's own unit if None), and the unit."""
    native = sim_unit(sim, kind)
    if unit is None:
        return 1.0, native
    import astropy.units as u

    unit = u.Unit(unit)
    return float(native.to(unit)), unit


def orbits(
    sim: Any,
    names: Any,
    plane: str = "xy",
    *,
    distance_unit: Any = None,
    colors: Any = None,
    legend: bool = True,
    ax: Any = None,
) -> Any:
    """
    The paths of bodies about the central body, projected onto a plane.

    Parameters
    ----------
    sim : Simulation
        A simulation that has been run.
    names : str, int or sequence of them
        The bodies, by name or id (see :meth:`~swiftest.Simulation.trajectory`).
    plane : {"xy", "xz", "yz"}, default "xy"
        The plane of the projection.
    distance_unit : astropy unit, optional
        The unit of the axes. Defaults to the simulation's distance unit.
    colors : sequence of colours, optional
        One colour per body. Defaults to Matplotlib's colour cycle.
    legend : bool, default True
        Label the bodies in a legend.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if len(plane) != 2 or any(c not in _SPACE for c in plane) or plane[0] == plane[1]:
        raise ValueError(f"plane must be two of x, y and z, such as 'xy', not {plane!r}")
    if isinstance(names, (str, int, np.integer)):
        names = [names]
    names = list(names)
    if colors is not None and len(colors) != len(names):
        raise ValueError(f"Got {len(colors)} colours for {len(names)} bodies")
    scale, unit = _factor(sim, "distance", distance_unit)
    ax = _axes(ax, figsize=(5.5, 5.0))
    ax.scatter([0.0], [0.0], color="gold", edgecolor="darkorange", s=80, zorder=5)
    for k, name in enumerate(names):
        track = sim.trajectory(name)
        coords = [scale * ak.to_numpy(getattr(track.rh, c)) for c in plane]
        style = {} if colors is None else {"color": colors[k]}
        ax.plot(*coords, lw=0.9, label=str(name), **style)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel(f"${plane[0]}$ ({_unit_label(unit)})")
    ax.set_ylabel(f"${plane[1]}$ ({_unit_label(unit)})")
    if legend:
        ax.legend(fontsize="small", frameon=False)
    return ax


_CONSERVATION_LABELS = {
    "energy": r"Energy $|\Delta E / E_0|$",
    "energy_numerical": r"Energy, numerical $|\Delta E / E_0|$",
    "energy_modeled": r"Energy, modeled $|\Delta E / E_0|$",
    "angular_momentum": r"Angular momentum $|\Delta \mathbf{L}| / |\mathbf{L}_0|$",
}


def conservation(
    sim: Any,
    quantities: Any = ("energy_numerical", "angular_momentum"),
    *,
    time_unit: Any = None,
    ax: Any = None,
) -> Any:
    """
    The relative conservation errors of a run against time, on a logarithmic scale.

    Parameters
    ----------
    sim : Simulation
        A simulation run with ``compute_conservation_values=True``.
    quantities : sequence of str, default ("energy_numerical", "angular_momentum")
        Variables of :meth:`~swiftest.Simulation.conservation_errors` to draw. ``energy_numerical`` and
        ``angular_momentum`` leave out the changes made by collisions, escapes and other modeled processes, and so
        show the integration error.
    time_unit : astropy unit, optional
        The unit of the time axis. Defaults to the simulation's time unit.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into.

    Returns
    -------
    matplotlib.axes.Axes
    """
    errors = sim.conservation_errors()
    if errors is None:
        raise ValueError("The run did not track conservation: run it with compute_conservation_values=True")
    if isinstance(quantities, str):
        quantities = [quantities]
    unknown = [q for q in quantities if q not in errors]
    if unknown:
        raise ValueError(f"Unknown quantities {unknown}: choose from {list(errors.data_vars)}")
    scale, unit = _factor(sim, "time", time_unit)
    t = scale * errors["time"].values
    ax = _axes(ax, figsize=(6.4, 3.6))
    tiny = np.finfo(np.float64).eps / 2
    for q in quantities:
        ax.semilogy(t[1:], np.maximum(np.abs(errors[q].values[1:]), tiny), lw=1.2, label=_CONSERVATION_LABELS.get(q, q))
    ax.set_xlabel(f"Time ({_unit_label(unit)})")
    ax.set_ylabel("Relative error")
    ax.legend(fontsize="small", frameon=False)
    return ax


def _frame_elements(sim: Any, frame_index: Any) -> list[dict[str, np.ndarray]]:
    """The osculating elements, mass, id and origin of the orbiting massive bodies at the given frames."""
    origin = dict(zip(ak.to_list(sim.bodies.id), ak.to_list(sim.bodies.origin_type), strict=True))
    pl = sim.frames.pl
    out = []
    for k in frame_index:
        el = pl[k].xv2el()
        d = {name: ak.to_numpy(el[name]) for name in el.fields if name in _ELEMENT_LABELS}
        if "a" in d and "e" in d:
            d["q"] = d["a"] * (1.0 - d["e"])
            d["Q"] = d["a"] * (1.0 + d["e"])
        d["mass"] = ak.to_numpy(pl[k].mass)
        d["id"] = ak.to_numpy(pl[k].id)
        d["origin_type"] = np.array([origin.get(int(i), "Initial conditions") for i in d["id"]], dtype=object)
        orbiting = np.isfinite(d["a"]) & (d["a"] > 0) if "a" in d else np.ones(len(d["id"]), bool)
        out.append({key: value[orbiting] for key, value in d.items()})
    return out


def element_scatter(
    sim: Any,
    x: str = "a",
    y: str = "e",
    *,
    frame: int = -1,
    animate: bool = False,
    frames: Any = None,
    colors: dict[str, Any] | None = None,
    max_size: float = 60.0,
    xlim: Any = None,
    ylim: Any = None,
    legend: bool = True,
    time_unit: Any = None,
    interval: float = 80.0,
    ax: Any = None,
) -> Any:
    """
    A scatter plot of two orbital elements of the massive bodies, coloured by how each body came to be.

    The colour of a body is its ``origin_type`` in :attr:`~swiftest.Simulation.bodies`: initial conditions, or the
    regime of the collision that made it. A marker's area is proportional to the body's mass; the most massive body at
    the first frame within the axis limits has area ``max_size``.

    Parameters
    ----------
    sim : Simulation
        A simulation that has been run.
    x, y : str, default "a" and "e"
        The elements: ``a``, ``e``, ``inc``, ``capom``, ``omega``, ``capm``, or the pericentre and apocentre distances
        ``q`` and ``Q``. Distances are in the simulation's unit, angles in degrees.
    frame : int, default -1
        The frame to draw, when not animated.
    animate : bool, default False
        Return an animation over the frames instead of the Axes.
    frames : sequence of int, optional
        The frames of the animation. Defaults to all of them.
    colors : dict, optional
        The colour of each origin type. Defaults to :data:`ORIGIN_COLORS`.
    max_size : float, default 60
        The marker area, in points squared, of the most massive body at the first frame within the axis limits.
    xlim, ylim : (float, float), optional
        The axis limits. The title of an animation counts the bodies within them.
    legend : bool, default True
        Show the origin types that occur in the frames drawn in a legend.
    time_unit : astropy unit, optional
        The unit of the time in an animation's title. Defaults to the simulation's.
    interval : float, default 80
        The time between frames of an animation, in milliseconds.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into.

    Returns
    -------
    matplotlib.axes.Axes or matplotlib.animation.FuncAnimation
    """
    for name in (x, y):
        if name not in _ELEMENT_LABELS:
            raise ValueError(f"Unknown element {name!r}: choose from {list(_ELEMENT_LABELS)}")
    colors = dict(ORIGIN_COLORS if colors is None else colors)
    nframe = len(sim.frames)
    if animate:
        index = list(range(nframe)) if frames is None else [int(k) % nframe for k in frames]
    else:
        index = [int(frame) % nframe]
    data = _frame_elements(sim, [0, *index])
    first, data = data[0], data[1:]
    shown = np.ones(len(first["mass"]), dtype=bool)
    for name, lim in ((x, xlim), (y, ylim)):
        if lim is not None:
            shown &= (first[name] >= min(lim)) & (first[name] <= max(lim))
    m_ref = first["mass"][shown].max() if np.any(shown) else 0.0
    m_scale = max_size / m_ref if m_ref > 0 else 1.0
    for d in data:
        for kind in set(d["origin_type"]) - set(colors):
            colors[kind] = f"C{len(colors) % 10}"

    ax = _axes(ax, figsize=(8.0, 4.5))
    artists = {kind: ax.scatter([], [], s=[], color=color, alpha=0.8) for kind, color in colors.items()}
    distance = _unit_label(sim_unit(sim, "distance"))

    def label(name):
        unit = {"distance": distance, "deg": "deg"}.get(_ELEMENT_KINDS.get(name, ""), "")
        return _ELEMENT_LABELS[name] + (f" ({unit})" if unit else "")

    ax.set(xlabel=label(x), ylabel=label(y))
    if xlim is not None:
        ax.set_xlim(xlim)
    if ylim is not None:
        ax.set_ylim(ylim)
    if legend:
        from matplotlib.lines import Line2D

        present = set().union(*(set(d["origin_type"]) for d in data))
        handles = [Line2D([], [], ls="none", marker="o", ms=6, color=c, label=k) for k, c in colors.items() if k in present]
        ax.legend(handles=handles, fontsize="small", loc="upper right")

    def draw(d):
        for kind, scatter in artists.items():
            sel = d["origin_type"] == kind
            scatter.set_offsets(np.column_stack([d[x][sel], d[y][sel]]))
            scatter.set_sizes(np.maximum(m_scale * d["mass"][sel], 2.0))
        return tuple(artists.values())

    if not animate:
        draw(data[0])
        if xlim is None or ylim is None:
            ax.update_datalim(np.column_stack([data[0][x], data[0][y]]))
            ax.autoscale_view()
        return ax

    from matplotlib.animation import FuncAnimation

    tscale, tunit = _factor(sim, "time", time_unit)
    times = tscale * ak.to_numpy(sim.frames.time)[index]
    title = ax.text(0.5, 1.02, "", transform=ax.transAxes, ha="center")
    allx = np.concatenate([d[x] for d in data])
    ally = np.concatenate([d[y] for d in data])
    if xlim is None:
        ax.set_xlim(np.nanmin(allx), np.nanmax(allx))
    if ylim is None:
        ax.set_ylim(np.nanmin(ally), np.nanmax(ally))
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()

    def update(k):
        d = data[k]
        shown = np.count_nonzero((d[x] >= x0) & (d[x] <= x1) & (d[y] >= y0) & (d[y] <= y1))
        title.set_text(f"{times[k]:.4g} {_unit_label(tunit)}, {shown} bodies")
        return (*draw(d), title)

    return FuncAnimation(ax.figure, update, frames=len(data), interval=interval, blit=True)


def _collision_tracks(sim: Any, nframes: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Each body's position, radius and spin orientation at evenly spaced times, centred on the colliding mass."""
    from scipy.spatial.transform import Rotation

    frames = sim.frames
    times = np.linspace(frames.time[0], frames.time[-1], nframes)
    cb_ids = {int(b.id) for b in sim.bodies if str(b.particle_type) == "Central Body"}
    ids = set(frames.pl.id[0].tolist()) - cb_ids
    impacts = {}
    for event in sim.collision_tree:
        ids.update(event.after.id.tolist())
        for body in event.before:
            impacts.setdefault(int(body.id), []).append((event.time, body))

    shape = (nframes, len(ids))
    xy, gm, radius, spin = np.zeros((*shape, 2)), np.zeros(shape), np.zeros(shape), np.zeros((*shape, 3))
    for j, body_id in enumerate(sorted(ids)):
        track = sim.trajectory(body_id, include_encounters=True)
        fields = (track.time, track.rh.x, track.rh.y, track.Gmass, track.radius, track.rot.x, track.rot.y, track.rot.z)
        samples = np.column_stack([np.asarray(field) for field in fields])
        # The encounter output records the state just after an impact: add the state just before it, from the
        # collision tree, so that the interpolation does not smear an impact across the preceding step
        for t, b in impacts.get(body_id, []):
            incoming = [np.nextafter(t, -np.inf), b.rh.x, b.rh.y, b.Gmass, b.radius, b.rot.x, b.rot.y, b.rot.z]
            samples = np.vstack((samples, incoming))
        ts, first = np.unique(samples[:, 0], return_index=True)  # regular frames and encounter steps can coincide
        active = (times >= ts[0]) & (times <= ts[-1])
        values = np.column_stack([np.interp(times[active], ts, col) for col in samples[first, 1:].T])
        xy[active, j] = values[:, :2]
        gm[active, j] = values[:, 2]
        radius[active, j] = values[:, 3]
        spin[active, j] = values[:, 4:]

    # Bodies that do not exist at a time have no mass, and so no weight in the centre
    center = (gm[..., None] * xy).sum(axis=1) / gm.sum(axis=1)[:, None]
    xy -= center[:, None, :]
    # The spin is in degrees per time unit: integrate it for the angle each body has turned through
    angles = np.zeros_like(spin)
    angles[1:] = np.cumsum(spin[:-1] * np.diff(times)[:, None, None], axis=0)
    directions = Rotation.from_rotvec(angles.reshape(-1, 3), degrees=True).apply([0.0, 1.0, 0.0])
    offsets = directions.reshape(angles.shape)[..., :2] * radius[..., None]
    return times, xy, radius, offsets


def collision_movie(
    sim: Any,
    nframes: int = 200,
    *,
    zoom: float = 1.0,
    title: str | None = None,
    fps: float = 30.0,
    ax: Any = None,
) -> Any:
    """
    An animation of the bodies of a collision run, in the plane of the sky, centred on their centre of mass.

    Every body except the central body is drawn to scale, with a line across it that turns with its spin. The tracks
    come from the regular and the encounter output, so fragments that are born and lost between two frames are shown;
    run with ``encounter_save="both"`` (or ``"trajectory"``) to have them. Bodies are followed by id, so a body that
    changes its name in a collision keeps its track.

    Parameters
    ----------
    sim : Simulation
        A simulation that has been run.
    nframes : int, default 200
        The number of frames, evenly spaced in time.
    zoom : float, default 1.0
        The half-width of the view in units of the spread of the bodies at the first frame along :math:`y`.
    title : str, optional
        The title of the plot.
    fps : float, default 30
        Frames per second.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into. Its figure should be square for the bodies to be drawn to scale in both directions.

    Returns
    -------
    matplotlib.animation.FuncAnimation
    """
    from matplotlib.animation import FuncAnimation
    from matplotlib.collections import LineCollection

    _, xy, radius, offsets = _collision_tracks(sim, nframes)
    present = radius[0] > 0
    scale = np.ptp(xy[0, present, 1]) if np.count_nonzero(present) > 1 else 10.0 * radius[0, present].max()
    scale *= zoom
    if ax is None:
        fig = _pyplot().figure(figsize=(4, 4))
        ax = fig.add_axes([0.1, 0.1, 0.8, 0.8])
    fig = ax.figure
    ax.set(xlim=(-scale, scale), ylim=(-scale, scale), xticks=[], yticks=[], xlabel="x", ylabel="y")
    ax.set_aspect("equal")
    if title is not None:
        ax.set_title(title, fontsize=11)
    points_per_unit = fig.get_figwidth() * 72 * ax.get_position().width / (2 * scale)
    bodies = ax.scatter([], [], color="black", linewidths=0)
    diameters = ax.add_collection(LineCollection([], colors="xkcd:beige", linewidths=1))

    def update(frame):
        active = radius[frame] > 0
        pos = xy[frame, active]
        delta = offsets[frame, active]
        bodies.set_offsets(pos)
        bodies.set_sizes((2 * radius[frame, active] * points_per_unit) ** 2)
        diameters.set_segments(np.stack((pos - delta, pos + delta), axis=1))
        return bodies, diameters

    return FuncAnimation(fig, update, frames=nframes, interval=1000 / fps, blit=True)


def _ring_arrays(sim: Any, distance_unit: Any, sigma_unit: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray, Any, Any]:
    """The ring's times, bin radii and surface densities, converted, with the units."""
    import astropy.units as u

    ring = sim.ring
    if ring is None or "sigma" not in ring:
        raise ValueError("The simulation has no ring: run one with ringmoons=True and add_ring")
    rscale, runit = _factor(sim, "distance", distance_unit)
    mass, dist = sim_unit(sim, "mass"), sim_unit(sim, "distance")
    sigma_unit = u.Unit(u.kg / u.m**2 if sigma_unit is None else sigma_unit)
    sscale = float((mass / dist**2).to(sigma_unit))
    r = rscale * np.asarray(ring["r"].values, dtype=np.float64)
    sigma = sscale * np.asarray(ring["sigma"].values, dtype=np.float64)
    if r.ndim == 1:
        r = np.broadcast_to(r, sigma.shape)
    return np.asarray(ring["time"].values, dtype=np.float64), r, sigma, runit, sigma_unit


def ring_mass(sim: Any) -> np.ndarray:
    r"""
    The mass of the ring at each of its frames, in the simulation's mass unit.

    Parameters
    ----------
    sim : Simulation
        A Ringmoons simulation that has been run.

    Returns
    -------
    numpy.ndarray
        :math:`\sum 2 \pi r \Delta r \, \sigma` over the bins, one value per frame of ``sim.ring``.
    """
    r = np.asarray(sim.ring["r"].values, dtype=np.float64)
    sigma = np.asarray(sim.ring["sigma"].values, dtype=np.float64)
    r = np.broadcast_to(r, sigma.shape)
    return np.sum(2 * np.pi * r * np.gradient(r, axis=-1) * sigma, axis=-1)


def ring(
    sim: Any,
    kind: str = "profile",
    *,
    times: Any = 6,
    distance_unit: Any = None,
    sigma_unit: Any = None,
    time_unit: Any = None,
    gamma: float = 0.4,
    cmap: str | None = None,
    ax: Any = None,
) -> Any:
    """
    The surface density of a Ringmoons ring: profiles at a few times, or a map against radius and time.

    Parameters
    ----------
    sim : Simulation
        A Ringmoons simulation that has been run.
    kind : {"profile", "spacetime"}, default "profile"
        Profiles of the surface density at a few times, or a space-time map of it.
    times : int or sequence of int, default 6
        For profiles: the number of evenly spaced frames to draw, or the frames themselves.
    distance_unit : astropy unit, optional
        The unit of radius. Defaults to the simulation's distance unit.
    sigma_unit : astropy unit, optional
        The unit of surface density. Defaults to kg/m².
    time_unit : astropy unit, optional
        The unit of time. Defaults to the simulation's.
    gamma : float, default 0.4
        For the map: the exponent of the colour scale's power law, below one to show the faint wings of the ring.
    cmap : str, optional
        The colour map: by default ``viridis`` for the profiles' times and ``inferno`` for the map.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into.

    Returns
    -------
    matplotlib.axes.Axes
    """
    plt = _pyplot()
    t, r, sigma, runit, sunit = _ring_arrays(sim, distance_unit, sigma_unit)
    tscale, tunit = _factor(sim, "time", time_unit)
    t = tscale * t
    ax = _axes(ax, figsize=(6.4, 4.6))
    rlabel = f"Distance from {sim.init_cond['name'].values[0] if 'name' in sim.init_cond else 'the central body'}"
    slabel = rf"Surface density $\Sigma$ ({sunit.to_string('latex_inline')})"
    if kind == "profile":
        index = np.linspace(0, len(t) - 1, int(times), dtype=int) if np.isscalar(times) else np.asarray(times, int)
        colours = plt.get_cmap(cmap or "viridis")(np.linspace(0, 1, len(index)))
        for colour, k in zip(colours, index, strict=True):
            ax.plot(r[k], sigma[k], color=colour, lw=1.6, label=f"{t[k]:.4g} {_unit_label(tunit)}")
        ax.set(xlabel=f"{rlabel} ({_unit_label(runit)})", ylabel=slabel)
        ax.legend(fontsize="small", frameon=False)
    elif kind == "spacetime":
        from matplotlib.colors import PowerNorm

        mesh = ax.pcolormesh(
            r[0],
            t,
            sigma,
            shading="auto",
            cmap=cmap or "inferno",
            norm=PowerNorm(gamma=gamma, vmin=0.0, vmax=float(np.nanmax(sigma))),
        )
        ax.figure.colorbar(mesh, ax=ax, label=slabel)
        ax.set(xlabel=f"{rlabel} ({_unit_label(runit)})", ylabel=f"Time ({_unit_label(tunit)})")
    else:
        raise ValueError(f"kind must be 'profile' or 'spacetime', not {kind!r}")
    return ax


def ring_animation(
    sim: Any,
    *,
    frames: Any = None,
    markers: dict[str, float] | None = None,
    seed_min_mass: float = 0.0,
    max_size: float = 400.0,
    xlim: Any = None,
    ylim: Any = None,
    distance_unit: Any = None,
    sigma_unit: Any = None,
    time_unit: Any = None,
    interval: float = 50.0,
    ax: Any = None,
) -> Any:
    """
    An animation of a Ringmoons ring's surface density with the moons (seeds) above it.

    A moon is drawn at its semimajor axis with an area proportional to its mass; the most massive moon of the run has
    area ``max_size``.

    Parameters
    ----------
    sim : Simulation
        A Ringmoons simulation that has been run.
    frames : sequence of int, optional
        The frames to show, such as frames spaced evenly in the logarithm of time. Defaults to all of them.
    markers : dict of str to float, optional
        Radii to mark with a dashed line and a label, such as the Roche limits, in ``distance_unit``.
    seed_min_mass : float, default 0
        Moons of this mass or less, in the simulation's mass unit, are left out.
    max_size : float, default 400
        The marker area, in points squared, of the most massive moon.
    xlim, ylim : (float, float), optional
        The axis limits. By default the radii span the ring and the moons, and the surface density spans ten decades
        below its largest value.
    distance_unit : astropy unit, optional
        The unit of radius. Defaults to the simulation's distance unit.
    sigma_unit : astropy unit, optional
        The unit of surface density. Defaults to kg/m².
    time_unit : astropy unit, optional
        The unit of the time shown. Defaults to the simulation's.
    interval : float, default 50
        The time between frames, in milliseconds.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into.

    Returns
    -------
    matplotlib.animation.FuncAnimation
    """
    from matplotlib.animation import FuncAnimation
    from matplotlib.transforms import blended_transform_factory

    t, r, sigma, runit, sunit = _ring_arrays(sim, distance_unit, sigma_unit)
    rscale, _ = _factor(sim, "distance", distance_unit)
    tscale, tunit = _factor(sim, "time", time_unit)
    t = tscale * t
    index = np.arange(len(t)) if frames is None else np.asarray(frames, dtype=int)

    sim_frames = sim.frames
    if "seed" in sim_frames.fields and len(sim_frames) == len(t):
        seeds = sim_frames.seed[sim_frames.seed.mass > seed_min_mass]
        seed_a = [rscale * ak.to_numpy(a) for a in seeds.a]
        seed_m = [ak.to_numpy(m) for m in seeds.mass]
    else:
        seed_a = seed_m = [np.zeros(0)] * len(t)
    m_max = max((m.max() for m in seed_m if len(m)), default=1.0)

    ax = _axes(ax, figsize=(8.0, 4.5))
    floor = np.nanmax(sigma) * 1e-10
    (profile,) = ax.semilogy(r[index[0]], np.maximum(sigma[index[0]], floor), color="#c1440e", lw=2)
    sky = blended_transform_factory(ax.transData, ax.transAxes)
    moons = ax.scatter([], [], s=[], color="#257de0", edgecolor="#142a43", zorder=3, transform=sky)
    label = ax.text(0.98, 0.5, "", transform=ax.transAxes, ha="right", va="center", fontsize=12)
    for name, radius in (markers or {}).items():
        ax.axvline(radius, color="0.4", ls="--", lw=1)
        ax.text(radius, 0.9, name.replace(" ", "\n", 1), transform=sky, ha="center", va="bottom", color="0.3", fontsize=8)
    if xlim is None:
        outer = max([r.max(), *[a.max() for a in seed_a if len(a)], *(markers or {}).values()])
        xlim = (r.min(), 1.05 * outer)
    if ylim is None:
        ylim = (floor, 10.0 * np.nanmax(sigma))
    central = sim.init_cond["name"].values[0] if "name" in sim.init_cond else "the central body"
    ax.set(
        xlabel=f"Distance from {central} ({_unit_label(runit)})",
        ylabel=f"Surface density ({sunit.to_string('latex_inline')})",
        xlim=xlim,
        ylim=ylim,
    )

    def update(k):
        profile.set_data(r[k], np.maximum(sigma[k], floor))
        moons.set_offsets(np.column_stack([seed_a[k], np.full(len(seed_a[k]), 0.8)]))
        moons.set_sizes(np.clip(max_size * seed_m[k] / m_max, 2.0, None))
        label.set_text(f"{t[k]:.4g} {_unit_label(tunit)}")
        return profile, moons, label

    return FuncAnimation(ax.figure, update, frames=index, interval=interval, blit=True)
