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


def _pyvista() -> Any:
    """
    Return ``pyvista``, or raise ``ImportError`` saying how to install it.
    """
    try:
        import pyvista
    except ImportError as exc:
        raise ImportError(
            "The 3D view needs PyVista, which is not installed. Install it with `pip install swiftest[plot]` "
            "(or `pip install pyvista`)."
        ) from exc
    return pyvista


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
"""The color of each ``origin_type`` in :func:`element_scatter`."""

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
# Labels and unit kinds of the per-body columns of the frames that element_scatter knows by name; any other scalar
# column is labeled with its own name
_COLUMN_LABELS = {"mass": "Mass", "Gmass": "G mass", "radius": "Radius", "density": "Density"}


def _column_kind(name: str) -> str:
    """
    What a per-body column measures, from its name: a mass, radius or density (also for the columns an extension adds,
    such as ``mass_ps`` and ``radius_ps``), or nothing known.
    """
    for kind in ("mass", "radius", "density"):
        if name == kind or name.startswith(kind + "_"):
            return kind
    return ""


def _plot_unit(sim: Any, name: str, units: dict[str, Any]) -> tuple[float, Any]:
    """
    The factor from the simulation's unit of an element or column to the unit it is plotted in, and that unit (None if
    it has none). Radii are plotted in km and densities in g/cm^3 unless ``units`` says otherwise; distances and masses
    in the simulation's units; angles in degrees.
    """
    import astropy.units as u

    kind = _ELEMENT_KINDS.get(name, _column_kind(name))
    if kind == "deg":
        return 1.0, u.deg
    native = {
        "distance": sim_unit(sim, "distance"),
        "radius": sim_unit(sim, "distance"),
        "mass": sim_unit(sim, "mass"),
        "density": sim_unit(sim, "mass") / sim_unit(sim, "distance") ** 3,
    }.get(kind)
    if native is None:
        if name in units:
            raise ValueError(f"The unit of {name!r} is not known, so it cannot be plotted in {units[name]}")
        return 1.0, None
    unit = u.Unit(units[name]) if name in units else {"radius": u.km, "density": u.g / u.cm**3}.get(kind, native)
    return float(native.to(unit)), unit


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
    named = {"AU": "AU", "yr": "yr", "M_sun": r"$M_\odot$", "solMass": r"$M_\odot$", "deg": "deg"}
    if text in named:
        return named[text]
    return unit.to_string("latex_inline") if len(getattr(unit, "bases", ())) > 1 else text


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
    colors : sequence of colors, optional
        One color per body. Defaults to Matplotlib's color cycle.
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
        raise ValueError(f"Got {len(colors)} colors for {len(names)} bodies")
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


def _frame_elements(sim: Any, frame_index: Any, columns: Any = ()) -> list[dict[str, np.ndarray]]:
    """
    The osculating elements, mass, id and origin of the orbiting massive bodies at the given frames, with the per-body
    columns of the frames named in ``columns``.
    """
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
        for name in columns:
            if name not in d:
                d[name] = np.asarray(ak.to_numpy(pl[k][name]))
        orbiting = np.isfinite(d["a"]) & (d["a"] > 0) if "a" in d else np.ones(len(d["id"]), bool)
        out.append({key: value[orbiting] for key, value in d.items()})
    return out


def _scalar_columns(sim: Any) -> list[str]:
    """The per-body columns of the frames' massive bodies that hold one value per body (not a vector such as ``rh``)."""
    pl = sim.frames.pl
    return [name for name in ak.fields(pl) if name != "id" and not ak.fields(pl[name])]


def element_scatter(
    sim: Any,
    x: str = "a",
    y: str = "e",
    *,
    color_by: str = "origin_type",
    frame: int = -1,
    animate: bool = False,
    frames: Any = None,
    colors: dict[Any, Any] | None = None,
    cmap: Any = "viridis",
    norm: Any = None,
    color_label: str | None = None,
    max_size: float = 60.0,
    xlim: Any = None,
    ylim: Any = None,
    legend: bool = True,
    time_unit: Any = None,
    interval: float = 80.0,
    units: dict[str, Any] | None = None,
    ax: Any = None,
) -> Any:
    """
    A scatter plot of two orbital elements of the massive bodies, colored by a property of each body.

    By default the color of a body is its ``origin_type`` in :attr:`~swiftest.Simulation.bodies`: initial conditions,
    or the regime of the collision that made it. ``color_by`` names any other per-body column of the frames instead
    (``radius``, ``density``, or a column an extension adds, such as LIPAD's ``radius_ps``), or an orbital element. A
    column of numbers is drawn with the colormap ``cmap`` and a colorbar, with the same color scale in every frame; a
    column of names (or of whole numbers given ``colors``) gets a color for each value and a legend. A marker's area is
    proportional to the body's mass; the most massive body at the first frame within the axis limits has area
    ``max_size``.

    Parameters
    ----------
    sim : Simulation
        A simulation that has been run.
    x, y : str, default "a" and "e"
        What to plot: an element (``a``, ``e``, ``inc``, ``capom``, ``omega``, ``capm``, or the pericenter and apocenter
        distances ``q`` and ``Q``), or a per-body column of the frames that holds one number per body, such as
        ``mass`` or ``radius``. Values are converted to the units they are plotted in (see ``units``).
    color_by : str, default "origin_type"
        What sets the color of a body: ``origin_type``, an element, or a per-body column of the frames, as for ``x``
        and ``y``.
    frame : int, default -1
        The frame to draw, when not animated.
    animate : bool, default False
        Return an animation over the frames instead of the Axes.
    frames : sequence of int, optional
        The frames of the animation. Defaults to all of them.
    colors : dict, optional
        The color of each value of ``color_by``, which is then drawn as categories with a legend. Defaults to
        :data:`ORIGIN_COLORS` for ``origin_type``; values without a color get one from the default color cycle.
    cmap : str or matplotlib.colors.Colormap, default "viridis"
        The colormap of a numeric ``color_by``.
    norm : matplotlib.colors.Normalize or "log", optional
        The color scale of a numeric ``color_by``: a Normalize, or ``"log"`` for a logarithmic scale. Defaults to a
        linear scale from the smallest to the largest value in the frames drawn.
    color_label : str, optional
        The label of the colorbar. Defaults to the name of ``color_by`` and its unit.
    max_size : float, default 60
        The marker area, in points squared, of the most massive body at the first frame within the axis limits.
    xlim, ylim : (float, float), optional
        The axis limits. The title of an animation counts the bodies within them.
    legend : bool, default True
        Show the categories of ``color_by`` that occur in the frames drawn in a legend, or the colorbar of a numeric
        ``color_by``.
    time_unit : astropy unit, optional
        The unit of the time in an animation's title. Defaults to the simulation's.
    interval : float, default 80
        The time between frames of an animation, in milliseconds.
    units : dict, optional
        The astropy unit to plot a quantity in, keyed by its name, as in ``{"a": "km", "radius_ps": "m"}``, whatever the
        units of the simulation. By default radii (``radius``, and columns such as ``radius_ps``) are in km and
        densities in g/cm³, while distances and masses are in the simulation's units and angles in degrees.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into.

    Returns
    -------
    matplotlib.axes.Axes or matplotlib.animation.FuncAnimation
    """
    units = dict(units or {})
    columns = _scalar_columns(sim)
    for name in (x, y):
        if name not in _ELEMENT_LABELS and name not in columns:
            raise ValueError(f"Unknown element or column {name!r}: choose from {[*_ELEMENT_LABELS, *columns]}")
    if color_by != "origin_type" and color_by not in _ELEMENT_LABELS and color_by not in columns:
        raise ValueError(f"Unknown color_by {color_by!r}: choose from {['origin_type', *_ELEMENT_LABELS, *columns]}")
    nframe = len(sim.frames)
    if animate:
        index = list(range(nframe)) if frames is None else [int(k) % nframe for k in frames]
    else:
        index = [int(frame) % nframe]
    extra = [name for name in dict.fromkeys((x, y, color_by)) if name in columns]
    data = _frame_elements(sim, [0, *index], extra)
    first, data = data[0], data[1:]
    plot_units = {name: _plot_unit(sim, name, units) for name in dict.fromkeys((x, y, color_by)) if name != "origin_type"}
    for name, (factor, _) in plot_units.items():
        if factor != 1.0:
            for d in (first, *data):
                d[name] = d[name] * factor
    shown = np.ones(len(first["mass"]), dtype=bool)
    for name, lim in ((x, xlim), (y, ylim)):
        if lim is not None:
            shown &= (first[name] >= min(lim)) & (first[name] <= max(lim))
    m_ref = first["mass"][shown].max() if np.any(shown) else 0.0
    m_scale = max_size / m_ref if m_ref > 0 else 1.0

    values = np.concatenate([d[color_by] for d in data])
    categorical = color_by == "origin_type" or colors is not None or not np.issubdtype(values.dtype, np.number)
    ax = _axes(ax, figsize=(8.0, 4.5))

    def label(name):
        unit = plot_units[name][1]
        text = _ELEMENT_LABELS.get(name, _COLUMN_LABELS.get(name, name))
        return text + (f" ({_unit_label(unit)})" if unit is not None else "")

    palette: dict[Any, Any] = {}
    if categorical:
        palette = dict(ORIGIN_COLORS if colors is None and color_by == "origin_type" else (colors or {}))
        for value in dict.fromkeys(values.tolist()):
            if value not in palette:
                palette[value] = f"C{len(palette) % 10}"
        artists = {value: ax.scatter([], [], s=[], color=color, alpha=0.8) for value, color in palette.items()}
    else:
        from matplotlib.colors import LogNorm, Normalize

        finite = values[np.isfinite(values)]
        lo, hi = (finite.min(), finite.max()) if finite.size else (0.0, 1.0)
        if norm == "log":
            positive = finite[finite > 0]
            norm = LogNorm(positive.min(), positive.max()) if positive.size else LogNorm()
        elif norm is None:
            norm = Normalize(lo, hi)
        scatter = ax.scatter([], [], s=[], c=[], cmap=cmap, norm=norm, alpha=0.8)
        if legend:
            ax.figure.colorbar(scatter, ax=ax, label=label(color_by) if color_label is None else color_label)

    ax.set(xlabel=label(x), ylabel=label(y))
    if xlim is not None:
        ax.set_xlim(xlim)
    if ylim is not None:
        ax.set_ylim(ylim)
    if legend and categorical:
        from matplotlib.lines import Line2D

        present = set(values.tolist())
        handles = [Line2D([], [], ls="none", marker="o", ms=6, color=c, label=str(k)) for k, c in palette.items() if k in present]
        ax.legend(handles=handles, fontsize="small", loc="upper right")

    def draw(d):
        sizes = np.maximum(m_scale * d["mass"], 2.0)
        if not categorical:
            scatter.set_offsets(np.column_stack([d[x], d[y]]))
            scatter.set_sizes(sizes)
            scatter.set_array(d[color_by])
            return (scatter,)
        for value, artist in artists.items():
            sel = d[color_by] == value
            artist.set_offsets(np.column_stack([d[x][sel], d[y][sel]]))
            artist.set_sizes(sizes[sel])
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
    decimals = _time_decimals(times)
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
        title.set_text(f"{times[k]:.{decimals}f} {_unit_label(tunit)}, {shown} bodies")
        return (*draw(d), title)

    return FuncAnimation(ax.figure, update, frames=len(data), interval=interval, blit=True)


def _central_ids(sim: Any) -> set[int]:
    return {int(b.id) for b in sim.bodies if str(b.particle_type) == "Central Body"}


def _massive_ids(sim: Any) -> list[int]:
    """The ids of the massive bodies other than the central body, with those that only collisions show."""
    ids = set(sim.frames.pl.id[0].tolist())
    for event in sim.collision_tree:
        ids.update(event.before.id.tolist(), event.after.id.tolist())
    return sorted(ids - _central_ids(sim))


def _body_tracks(sim: Any, times: np.ndarray, ids: Any) -> dict[str, np.ndarray]:
    """
    Each body's heliocentric position and velocity, ``Gmass``, radius and spin (deg/TU) at the given times.

    The arrays have the shape (time, body) or (time, body, 3). A body has no mass and no radius while it does not exist.

    Positions are interpolated with cubic Hermite splines through the recorded positions and velocities. The samples can
    be far apart (regular frames come once a step, and a body in a shallow encounter is recorded only at the substeps
    of its level), and a straight line between them would draw a body arcing around another as hovering, and then
    jumping to its true speed where the samples become dense.
    """
    from scipy.interpolate import CubicHermiteSpline

    central = _central_ids(sim)
    impacts: dict[int, list] = {}
    births: dict[int, list] = {}
    for event in sim.collision_tree:
        for body in event.before:
            impacts.setdefault(int(body.id), []).append((event.time, body))
        for body in event.after:
            births.setdefault(int(body.id), []).append((event.time, body))

    vectors = ("rh", "vh", "rot")

    def state(t, b):
        return [t, *(b[v][c] for v in vectors for c in "xyz"), b.Gmass, b.radius]

    ids = list(ids)
    shape = (len(times), len(ids))
    tracks = {key: np.zeros((*shape, 3)) for key in vectors} | {key: np.zeros(shape) for key in ("Gmass", "radius")}
    for j, body_id in enumerate(ids):
        if body_id in central:  # at the origin
            track = sim.trajectory(body_id)
            ts = np.asarray(track.time)
            for key in ("Gmass", "radius"):
                tracks[key][:, j] = np.interp(times, ts, np.asarray(track[key]))
            if "rot" in track.fields:
                for k, c in enumerate("xyz"):
                    tracks["rot"][:, j, k] = np.interp(times, ts, np.asarray(track.rot[c]))
            continue
        track = sim.trajectory(body_id, include_encounters=True)
        if len(track) > 0:
            fields = [track.time, *(track[v][c] for v in vectors for c in "xyz"), track.Gmass, track.radius]
            samples = np.column_stack([np.asarray(field) for field in fields])
        else:  # A fragment destroyed in the step it was made in appears only in the collision tree
            samples = np.empty((0, 12))
        # The encounter output records the state just after an impact: add the state just before it, from the
        # collision tree, so that the interpolation does not smear an impact across the preceding step. The state just
        # after it comes from the tree too, after the output, so that the output wins where both exist.
        extra = [state(np.nextafter(t, -np.inf), b) for t, b in impacts.get(body_id, [])]
        extra += [state(t, b) for t, b in births.get(body_id, [])]
        if extra:
            samples = np.vstack((samples, np.asarray(extra, dtype=float)))
        ts, first = np.unique(samples[:, 0], return_index=True)  # regular frames and encounter steps can coincide
        unique = samples[first]
        active = (times >= ts[0]) & (times <= ts[-1])
        if len(ts) > 1:
            path = CubicHermiteSpline(ts, unique[:, 1:4], unique[:, 4:7])
            tracks["rh"][active, j] = path(times[active])
            tracks["vh"][active, j] = path(times[active], 1)
        else:
            tracks["rh"][active, j], tracks["vh"][active, j] = unique[0, 1:4], unique[0, 4:7]
        values = np.column_stack([np.interp(times[active], ts, col) for col in unique[:, 7:].T])
        tracks["rot"][active, j] = values[:, :3]
        tracks["Gmass"][active, j], tracks["radius"][active, j] = values[:, 3], values[:, 4]
    return tracks


def _collision_tracks(sim: Any, times: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Each body's position on the sky, radius and spin orientation at the given times, centred on the colliding mass."""
    from scipy.spatial.transform import Rotation

    tracks = _body_tracks(sim, times, _massive_ids(sim))
    xy, gm, radius, spin = tracks["rh"][..., :2], tracks["Gmass"], tracks["radius"], tracks["rot"]
    # Bodies that do not exist at a time have no mass, and so no weight in the centre
    center = (gm[..., None] * xy).sum(axis=1) / gm.sum(axis=1)[:, None]
    xy = xy - center[:, None, :]
    # The spin is in degrees per time unit: integrate it for the angle each body has turned through
    angles = np.zeros_like(spin)
    angles[1:] = np.cumsum(spin[:-1] * np.diff(times)[:, None, None], axis=0)
    directions = Rotation.from_rotvec(angles.reshape(-1, 3), degrees=True).apply([0.0, 1.0, 0.0])
    offsets = directions.reshape(angles.shape)[..., :2] * radius[..., None]
    return xy, radius, offsets


def _collision_window(sim: Any, zoom: float, exit_fraction: float, nsample: int = 2000) -> tuple[float, float, float]:
    """The half-width of the view and the times the movie starts and ends."""
    frames = sim.frames
    t = np.linspace(float(frames.time[0]), float(frames.time[-1]), nsample)
    xy, radius, _ = _collision_tracks(sim, t)
    present = radius[0] > 0
    spread = np.ptp(xy[0, present, 1]) if np.count_nonzero(present) > 1 else 20.0 * radius[0, present].max()
    scale = zoom * spread
    inside = np.all(np.abs(xy) <= scale, axis=-1) & (radius > 0)
    # Start once every body of the first frame is in view
    entered = np.flatnonzero(np.all(inside[:, present], axis=1))
    k0 = int(entered[0]) if len(entered) else 0
    impacts = [float(event.time) for event in sim.collision_tree]
    if not impacts:
        return scale, t[k0], t[-1]
    first, last = min(impacts), max(impacts)
    # End when most of the bodies have left the view, or, if they stay, a while after the last impact
    k1 = len(t) - 1
    exists = radius > 0
    outside = np.count_nonzero(exists & ~inside, axis=1) / np.maximum(np.count_nonzero(exists, axis=1), 1)
    gone = np.flatnonzero((t > last) & (outside >= exit_fraction))
    if len(gone):
        k1 = int(gone[0])
    t1 = min(t[k1], last + (first - t[k0])) if first > t[k0] else t[k1]
    t1 = max(t1, last)
    # A little more after the end, so that the last fragments are seen leaving
    t1 = min(t1 + 0.1 * (t1 - t[k0]), t[-1])
    return scale, t[k0], t1


def collision_movie(
    sim: Any,
    nframes: int = 240,
    *,
    zoom: float = 0.5,
    exit_fraction: float = 0.9,
    title: str | None = None,
    fps: float = 60.0,
    figsize: float = 5.0,
    ax: Any = None,
) -> Any:
    """
    An animation of the bodies of a collision run, in the plane of the sky, centred on their centre of mass.

    Every body except the central body is drawn to scale, with a line across it that turns with its spin. The tracks
    come from the regular and the encounter output, so fragments that are born and lost between two frames are shown;
    run with ``encounter_save="both"`` (or ``"trajectory"``) to have them. Bodies are followed by id, so a body that
    changes its name in a collision keeps its track.

    The movie starts when every body of the first output frame is in view, and ends soon after ``exit_fraction`` of the
    bodies have left it, or, if they stay, a while after the last impact. Its frames are evenly spaced in that time.

    Parameters
    ----------
    sim : Simulation
        A simulation that has been run.
    nframes : int, default 240
        The number of frames.
    zoom : float, default 0.5
        The half-width of the view in units of the spread of the bodies at the first frame along :math:`y`.
    exit_fraction : float, default 0.9
        The fraction of the bodies that have left the view by the end.
    title : str, optional
        The title of the plot.
    fps : float, default 60
        Frames per second.
    figsize : float, default 5
        The width and height of a new figure, in inches.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into. Its figure should be square for the bodies to be drawn to scale in both directions.

    Returns
    -------
    matplotlib.animation.FuncAnimation
    """
    from matplotlib.animation import FuncAnimation
    from matplotlib.collections import LineCollection

    scale, t0, t1 = _collision_window(sim, zoom, exit_fraction)
    xy, radius, offsets = _collision_tracks(sim, np.linspace(t0, t1, nframes))
    if ax is None:
        fig = _pyplot().figure(figsize=(figsize, figsize))
        ax = fig.add_axes([0.06, 0.06, 0.88, 0.88])
    fig = ax.figure
    ax.set(xlim=(-scale, scale), ylim=(-scale, scale), xticks=[], yticks=[])
    ax.set_aspect("equal")
    if title is not None:
        ax.set_title(title, fontsize=12)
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


def _orientations(sim: Any, body_id: int, times: np.ndarray, spin: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    A body's rotation matrices from the body to the inertial frame at the given times, and where it has an attitude.

    Between two output frames the attitude turns with the body's spin, which counts whole turns, and the small
    difference that is left at the later frame is spread evenly. A body without an attitude starts unrotated and turns
    with its spin.
    """
    from scipy.spatial.transform import Rotation

    from .orientation import rotation_from_attitude

    # A run of turns in the frame of the first time
    matrices = np.empty((len(times), 3, 3))
    matrices[0] = np.eye(3)
    turns = Rotation.from_rotvec(spin[:-1] * np.diff(times)[:, None], degrees=True).as_matrix()
    for i, turn in enumerate(turns):
        matrices[i + 1] = turn @ matrices[i]

    has_attitude = np.zeros(len(times), dtype=bool)
    frames = sim.frames
    if body_id in _central_ids(sim):
        bodies, ts = frames.cb, np.asarray(frames.time)
    else:
        bodies = sim.trajectory(body_id)
        ts = np.asarray(bodies.time) if len(bodies) else np.empty(0)
    if "attitude" not in bodies.fields or "rot" not in bodies.fields or len(ts) == 0:
        return matrices, has_attitude
    q = ak.to_numpy(bodies["attitude"]).astype(float).reshape(-1, 4)
    rot = np.column_stack([ak.to_numpy(bodies["rot"][c]) for c in "xyz"])
    good = np.all(np.isfinite(q), axis=1)
    k = np.clip(np.searchsorted(ts, times, side="right") - 1, 0, len(ts) - 1)
    after = np.minimum(k + 1, len(ts) - 1)
    has_attitude = good[k] & (times >= ts[0]) & (times <= ts[-1])
    if not has_attitude.any():
        return matrices, has_attitude
    k, after, t = k[has_attitude], after[has_attitude], times[has_attitude]
    # The body may have lost its attitude in a collision by the next frame. It then keeps the spin it had.
    after = np.where(good[after], after, k)
    rate = (rot[k] + rot[after]) / 2
    step = ts[after] - ts[k]
    start, end = rotation_from_attitude(q[k]), rotation_from_attitude(q[after])
    miss = (end * (Rotation.from_rotvec(rate * step[:, None], degrees=True) * start).inv()).as_rotvec()
    share = np.divide(t - ts[k], step, out=np.zeros_like(t), where=step > 0)
    turned = Rotation.from_rotvec(rate * (t - ts[k])[:, None], degrees=True) * start
    matrices[has_attitude] = (Rotation.from_rotvec(miss * share[:, None]) * turned).as_matrix()
    return matrices, has_attitude


class Scene3D:
    """
    An interactive 3D view of a run, made by :func:`view3d`.

    Attributes
    ----------
    plotter : pyvista.Plotter
        The scene, to be adjusted further.
    times : numpy.ndarray
        The times of the view's frames, in the simulation's time unit.
    ids : list of int
        The bodies drawn.
    position, velocity : numpy.ndarray
        Their positions and velocities relative to the center of the view, of shape (time, body, 3).
    radius : numpy.ndarray
        Their radii, of shape (time, body), zero while a body does not exist.
    orientation : numpy.ndarray
        Their rotation matrices from the body to the inertial frame, of shape (time, body, 3, 3).
    frame : int
        The frame shown.
    """

    def __init__(self, sim, bodies, times, center, test_particles, tracks, velocities, scale, time_unit, off_screen, window_size):
        pv = _pyvista()
        self._sim = sim
        central = _central_ids(sim)
        massive = _massive_ids(sim)
        center_id = None if center is None else int(sim.body(center).id)
        if bodies is None:
            self.ids = list(massive)
            if center_id in central or not massive:
                self.ids = sorted(central) + self.ids
        else:
            if isinstance(bodies, (str, int, np.integer)):
                bodies = [bodies]
            self.ids = [int(sim.body(b).id) for b in bodies]
            strangers = [b for b, i in zip(bodies, self.ids, strict=True) if i not in central and i not in massive]
            if strangers:
                raise ValueError(f"{strangers} are not massive bodies. Test particles are drawn with test_particles=True")
        if center_id is None and not set(self.ids) - central:
            center_id = next(iter(central))
        if center_id is not None and center_id not in central and center_id not in massive:
            raise ValueError(f"The view can be centered on a massive body or the central body, not on {center!r}")

        span = np.asarray(sim.frames.time)[[0, -1]]
        if isinstance(times, (int, np.integer)):
            if times < 1:
                raise ValueError(f"times must be at least 1, not {times}")
            times = np.linspace(*span, times)
        self.times = np.atleast_1d(np.asarray(times, dtype=float))
        if self.times.size == 0 or np.any(np.diff(self.times) <= 0) or self.times[0] < span[0] or self.times[-1] > span[1]:
            raise ValueError(f"times must increase within the run's output, from {span[0]} to {span[1]}")
        impacts = np.asarray([float(event.time) for event in sim.collision_tree])

        # The spins change at impacts, which can fall between two frames of the view
        inside = impacts[(impacts > self.times[0]) & (impacts < self.times[-1])]
        timeline = np.union1d(self.times, inside)
        shown = np.searchsorted(timeline, self.times)
        every = self.ids if center_id is None or center_id in self.ids else [*self.ids, center_id]
        data = _body_tracks(sim, timeline, every)
        orientation = np.empty((len(timeline), len(every), 3, 3))
        attitude = np.zeros((len(timeline), len(every)), dtype=bool)
        for j, body_id in enumerate(every):
            orientation[:, j], attitude[:, j] = _orientations(sim, body_id, timeline, data["rot"][:, j])
        exists = data["radius"] > 0
        if center_id is None:
            weight = np.where([i in central for i in every], 0.0, data["Gmass"])
            total = weight.sum(axis=1)
            origin, drift = ((weight[..., None] * data[key]).sum(axis=1) for key in ("rh", "vh"))
            with np.errstate(invalid="ignore", divide="ignore"):
                origin, drift = origin / total[:, None], drift / total[:, None]
            present = total > 0
        else:
            j = every.index(center_id)
            origin, drift, present = data["rh"][:, j], data["vh"][:, j], exists[:, j]
        if not present.any():
            raise ValueError("The body or bodies the view is centered on do not exist at the times asked for")
        # Stay where the center was last seen, once it is gone
        last = np.maximum.accumulate(np.where(present, np.arange(len(timeline)), -1))
        last[last < 0] = np.flatnonzero(present)[0]
        self._origin = origin[last][shown]
        n = len(self.ids)
        self.position = data["rh"][shown, :n] - self._origin[:, None]
        self.velocity = data["vh"][shown, :n] - drift[last][shown][:, None]
        self.radius = data["radius"][shown, :n]
        self.orientation = orientation[shown, :n]
        self._attitude = attitude[shown, :n]
        self._scale = np.where([i in central for i in self.ids], 1.0, float(scale))
        self._time_scale, self._time_unit = _factor(sim, "time", time_unit)
        self.first_impact = int(np.clip(np.searchsorted(self.times, impacts.min()), 0, len(self.times) - 1)) if len(impacts) else 0

        # One scale for the whole run, so that the arrows can be compared
        orbiters = np.array([i not in central for i in self.ids])
        sized = orbiters if orbiters.any() else ~orbiters
        there = self.radius > 0
        speeds = np.linalg.norm(self.velocity, axis=2)[there]
        peak = speeds.max() if len(speeds) else 0.0
        self._arrow_scale = 2 * (self._scale * self.radius)[:, sized].max() / peak if peak > 0 else 0.0

        self.plotter = pv.Plotter(off_screen=off_screen, window_size=window_size, title="Swiftest")
        self.plotter.set_background("black")
        self.plotter.enable_lightkit()
        self._bodies: dict[tuple[int, str], Any] = {}
        self._arrows: dict[int, Any] = {}
        self._sphere = self._checker_sphere(pv)
        self._arrow = pv.Arrow(shaft_radius=0.015, tip_radius=0.045, tip_length=0.18)
        self._show_arrows = bool(velocities)
        if tracks:
            for j in range(n):
                path = self.position[there[:, j], j]
                if len(path) > 1:
                    self.plotter.add_mesh(pv.lines_from_points(path), color="steelblue", line_width=1, lighting=False)
        self._particles = None
        if test_particles and "tp" in sim.frames.fields and ak.any(ak.num(sim.frames.tp.id) > 0):
            self._particles = pv.PolyData()
        self._label = self.plotter.add_text("", position="upper_left", font_size=10, color="white")
        self.plotter.clear_events_for_key("b")  # PyVista binds it to picking
        for key, action in (
            ("n", lambda: self.set_frame(self.frame + 1)),
            ("b", lambda: self.set_frame(self.frame - 1)),
            ("c", lambda: self.set_frame(self.first_impact)),
            ("a", self.toggle_velocities),
        ):
            self.plotter.add_key_event(key, action)
        self.frame = 0
        self.set_frame(self.first_impact)
        self.plotter.reset_camera()

    @staticmethod
    def _checker_sphere(pv: Any) -> Any:
        """A unit sphere with a pattern that shows how a body turns."""
        sphere = pv.Sphere(radius=1, theta_resolution=48, phi_resolution=26)
        x, y, z = sphere.cell_centers().points.T
        sphere.cell_data["checker"] = (
            np.floor(np.arctan2(y, x) * 6 / np.pi) + np.floor(np.arctan2(z, np.hypot(x, y)) * 6 / np.pi)
        ) % 2
        return sphere

    def _surface(self, j: int) -> str:
        """How a body is drawn in this frame: with its shape, or as a sphere."""
        shape = self._sim.shapes.get(self.ids[j])
        # A body that a collision made has no attitude, and the solver too then takes it for a sphere
        if shape is None or (self._attitude[:, j].any() and not self._attitude[self.frame, j]):
            return "sphere"
        return "mesh" if shape.mesh is not None else "ellipsoid"

    def _actor(self, j: int, surface: str) -> Any:
        key = (self.ids[j], surface)
        if key not in self._bodies:
            look: dict[str, Any]
            name = f"{surface}_{self.ids[j]}"
            if surface == "mesh":
                mesh = self._sim.shapes[self.ids[j]].mesh
                faces = np.column_stack([np.full(mesh.nface, 3), mesh.faces])
                body, look = _pyvista().PolyData(mesh.vertices, faces), {"color": "tan"}
            else:
                body, look = self._sphere, {"scalars": "checker", "cmap": ["dimgray", "snow"], "show_scalar_bar": False}
            self._bodies[key] = self.plotter.add_mesh(body, name=name, reset_camera=False, render=False, **look)
        return self._bodies[key]

    def set_frame(self, frame: int) -> None:
        """Show a frame, by its index in :attr:`times`. An index out of range shows the first or last frame."""
        from .orientation import rotation_from_attitude

        self.frame = i = int(np.clip(frame, 0, len(self.times) - 1))
        for actor in (*self._bodies.values(), *self._arrows.values()):
            actor.visibility = False
        for j in np.flatnonzero(self.radius[i] > 0):
            surface = self._surface(j)
            axes = np.eye(3)
            if surface == "sphere":
                axes = self.radius[i, j] * axes
            elif surface == "ellipsoid":
                shape = self._sim.shapes[self.ids[j]]
                axes = rotation_from_attitude(shape.ellipsoid_frame).as_matrix() * shape.semi_axes
            matrix = np.eye(4)
            matrix[:3, :3] = self._scale[j] * self.orientation[i, j] @ axes
            matrix[:3, 3] = self.position[i, j]
            actor = self._actor(j, surface)
            actor.user_matrix = matrix
            actor.visibility = True

            speed = np.linalg.norm(self.velocity[i, j])
            if not self._show_arrows or speed == 0:
                continue
            if self.ids[j] not in self._arrows:
                self._arrows[self.ids[j]] = self.plotter.add_mesh(
                    self._arrow, name=f"velocity_{self.ids[j]}", color="chocolate", opacity=0.8, reset_camera=False, render=False
                )
            arrow = self._arrows[self.ids[j]]
            # Axes with x along the velocity
            x = self.velocity[i, j] / speed
            y = np.cross(x, np.eye(3)[np.argmin(np.abs(x))])
            y /= np.linalg.norm(y)
            matrix = np.eye(4)
            matrix[:3, :3] = np.column_stack((x, y, np.cross(x, y))) * (speed * self._arrow_scale)
            matrix[:3, 3] = self.position[i, j] + self._scale[j] * self.radius[i, j] * x
            arrow.user_matrix = matrix
            arrow.visibility = True

        count = f"Bodies {np.count_nonzero(self.radius[i])}"
        if self._particles is not None:
            points = self._particle_positions(self.times[i]) - self._origin[i]
            count += f"   Test particles {len(points)}"
            self.plotter.remove_actor("particles", reset_camera=False, render=False)
            if len(points):
                self.plotter.add_points(
                    points, name="particles", color="lightskyblue", point_size=4, reset_camera=False, render=False
                )
        time = f"{self._time_scale * self.times[i]:.7g} {self._time_unit}"
        self._label.set_text(
            "upper_left",
            f"Frame {i + 1}/{len(self.times)}   t = {time}   {count}\nn/b step   c collision   a velocities   r fit",
        )
        self.plotter.reset_camera_clipping_range()
        self.plotter.render()

    def _particle_positions(self, time: float) -> np.ndarray:
        """The heliocentric positions of the test particles, interpolated between the frames about a time."""
        frames = self._sim.frames
        ts = np.asarray(frames.time)
        k = int(np.clip(np.searchsorted(ts, time, side="right") - 1, 0, len(ts) - 1))

        def states(m):
            tp = frames.tp[m]
            r, v = (np.column_stack([ak.to_numpy(tp[key][c]) for c in "xyz"]).reshape(-1, 3) for key in ("rh", "vh"))
            return ak.to_numpy(tp.id), r, v

        ids, r0, v0 = states(k)
        if time <= ts[k] or k + 1 == len(ts):
            return r0
        later, r1, v1 = states(k + 1)
        _, a, b = np.intersect1d(ids, later, return_indices=True)  # those lost by the next frame disappear now
        h = ts[k + 1] - ts[k]
        s = (time - ts[k]) / h
        return (
            (1 + 2 * s) * (1 - s) ** 2 * r0[a]
            + s * (1 - s) ** 2 * h * v0[a]
            + s**2 * (3 - 2 * s) * r1[b]
            - s**2 * (1 - s) * h * v1[b]
        )

    def toggle_velocities(self) -> None:
        """Show or hide the velocity arrows."""
        self._show_arrows = not self._show_arrows
        self.set_frame(self.frame)

    def show(self, **kwargs: Any) -> Any:
        """Open the window. The arguments are those of :meth:`pyvista.Plotter.show`."""
        return self.plotter.show(**kwargs)

    def screenshot(self, path: Any, frame: int | None = None) -> None:
        """Save a picture of a frame (by default the one shown). Needs ``off_screen=True`` or an open window."""
        if frame is not None:
            self.set_frame(frame)
        self.plotter.screenshot(str(path))

    def movie(self, path: Any, *, fps: float = 30.0) -> None:
        """
        Save every frame to a GIF or, with ``imageio-ffmpeg``, an MP4 file. Needs ``off_screen=True`` or an open window.
        """
        if str(path).lower().endswith(".gif"):
            self.plotter.open_gif(str(path), fps=fps)
        else:
            self.plotter.open_movie(str(path), framerate=fps)
        for i in range(len(self.times)):
            self.set_frame(i)
            self.plotter.write_frame()
        self.plotter.mwriter.close()


def view3d(
    sim: Any,
    bodies: Any = None,
    *,
    times: Any = 1000,
    center: Any = None,
    test_particles: bool = True,
    tracks: bool = False,
    velocities: bool = True,
    scale: float = 1.0,
    time_unit: Any = None,
    off_screen: bool | None = None,
    window_size: tuple[int, int] | None = None,
) -> Scene3D:
    """
    An interactive 3D view of the bodies of a run, to scale, with their shapes and their rotation.

    A body with a shape model or an ellipsoid (see :mod:`swiftest.shape`) is drawn with it, in the attitude the run
    recorded. Any other body is a sphere with a pattern that turns with its spin. The motion includes the encounter
    output, so fragments that are born and lost between two frames are shown; run with ``encounter_save="both"`` (or
    ``"trajectory"``) to have them. Attitudes are recorded only in the regular frames, and between them a body turns at
    a steady rate: write several frames per turn to follow one that tumbles.

    Drag to turn the view and scroll to zoom. The keys ``n`` and ``b`` step forward and back, ``c`` goes to the first
    collision, ``a`` shows or hides the velocities and ``r`` fits the bodies in the window. The view opens at the first
    collision, or at the start of a run without one. It needs PyVista (``pip install swiftest[plot]``).

    Parameters
    ----------
    sim : Simulation
        A simulation that has been run.
    bodies : str, int or sequence of them, optional
        The massive bodies to draw, by name or id. Defaults to all of them, without the central body unless the view is
        centered on it or there are no others.
    times : int or sequence of float, default 1000
        The number of frames, evenly spaced over the run, or their times in the simulation's time unit.
    center : str or int, optional
        The body to center the view on, which can be the central body. Defaults to the centre of mass of the bodies drawn,
        other than the central body. Velocities are relative to the center.
    test_particles : bool, default True
        Draw the test particles as points.
    tracks : bool, default False
        Draw the path of each body over the frames of the view.
    velocities : bool, default True
        Draw the velocities as arrows.
    scale : float, default 1
        Enlarge the bodies other than the central body by this factor, to see planets on their orbits.
    time_unit : astropy unit, optional
        The unit of the time shown. Defaults to the simulation's.
    off_screen : bool, optional
        Draw without a window, to save pictures or movies.
    window_size : (int, int), optional
        The size of the window, in pixels.

    Returns
    -------
    Scene3D
        The view. Call its ``show()`` to open the window, or ``screenshot()`` or ``movie()`` to save it.

    Examples
    --------
    >>> swiftest.visualize.view3d(sim).show()
    >>> swiftest.visualize.view3d(sim, center="Sun", scale=1000, tracks=True, velocities=False).show()
    >>> swiftest.visualize.view3d(sim, times=200, off_screen=True).movie("impact.gif")
    """
    if not scale > 0:
        raise ValueError(f"scale must be positive, not {scale}")
    return Scene3D(sim, bodies, times, center, test_particles, tracks, velocities, scale, time_unit, off_screen, window_size)


def _ring_arrays(sim: Any, distance_unit: Any, sigma_unit: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray, Any, Any]:
    """The ring's times, bin radii and surface densities, converted, with the units."""
    import astropy.units as u

    ring = sim.ring
    if ring is None or "sigma" not in ring:
        raise ValueError("The simulation has no ring: run one with extensions=['ringmoons'] and add_ring")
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
        :math:`\sum \sigma \, \pi X^3 \Delta X / 4` over the bins, one value per frame of ``sim.ring``, with
        :math:`X = 2 \sqrt{r}`: the bins are evenly spaced in :math:`X`, and this is their area exactly as the solver
        counts it (:math:`2 \pi r \Delta r` to first order in the bin width), so the mass agrees with the solver's to
        round-off.
    """
    x = 2 * np.sqrt(np.asarray(sim.ring["r"].values, dtype=np.float64))
    sigma = np.asarray(sim.ring["sigma"].values, dtype=np.float64)
    x = np.broadcast_to(x, sigma.shape)
    dx = x[..., 1:2] - x[..., 0:1]
    return np.sum(sigma * 0.25 * np.pi * x**3 * dx, axis=-1)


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
        For the map: the exponent of the color scale's power law, below one to show the faint wings of the ring.
    cmap : str, optional
        The color map: by default ``viridis`` for the profiles' times and ``inferno`` for the map.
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
        colors = plt.get_cmap(cmap or "viridis")(np.linspace(0, 1, len(index)))
        for color, k in zip(colors, index, strict=True):
            ax.plot(r[k], sigma[k], color=color, lw=1.6, label=f"{t[k]:.4g} {_unit_label(tunit)}")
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


def _time_decimals(times: np.ndarray, most: int = 3) -> int:
    """The decimals that show every time of a sequence exactly, given its smallest step, up to ``most``."""
    steps = np.diff(np.asarray(times, dtype=np.float64))
    steps = np.abs(steps[steps != 0])
    if len(steps) == 0:
        return 0
    step = steps.min()
    for decimals in range(most + 1):
        scaled = step * 10**decimals
        if scaled >= 1.0 and abs(scaled - round(scaled)) <= 1e-6 * scaled:
            return decimals
    return most


def ring_animation(
    sim: Any,
    *,
    frames: Any = None,
    markers: dict[str, float] | None = None,
    seed_min_mass: float = 0.0,
    mass_unit: Any = None,
    mass_ylim: Any = None,
    xlim: Any = None,
    ylim: Any = None,
    yscale: str = "log",
    distance_unit: Any = None,
    sigma_unit: Any = None,
    time_unit: Any = None,
    time_decimals: int | None = None,
    interval: float = 50.0,
    ax: Any = None,
) -> Any:
    """
    An animation of a Ringmoons ring's surface density, with its moons (seeds) against a second axis of mass.

    Each moon is drawn at its semimajor axis and its mass, read on the right-hand axis, which is drawn only if a moon is
    in view. Lines mark given radii, such as the Roche limits, labelled above the plot, and the time is shown above
    them.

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
    mass_unit : astropy unit or Quantity, optional
        The unit of the moons' masses, such as ``u.def_unit("M_Phobos", 1.0659e16 * u.kg)``. Defaults to kg.
    mass_ylim : (float, float), optional
        The limits of the mass axis, in ``mass_unit``. By default they span the moons shown, on a logarithmic scale.
    xlim, ylim : (float, float), optional
        The axis limits. By default the radii span the ring and the moons, and a logarithmic surface density spans ten
        decades below its largest value.
    yscale : {"log", "linear"}, default "log"
        The scale of the surface density.
    distance_unit : astropy unit, optional
        The unit of radius. Defaults to the simulation's distance unit.
    sigma_unit : astropy unit, optional
        The unit of surface density. Defaults to kg/m².
    time_unit : astropy unit, optional
        The unit of the time shown. Defaults to the simulation's.
    time_decimals : int, optional
        The decimals of the time shown, the same in every frame. By default, as many as the step between frames needs.
    interval : float, default 50
        The time between frames, in milliseconds.
    ax : matplotlib.axes.Axes, optional
        The Axes to draw into.

    Returns
    -------
    matplotlib.animation.FuncAnimation
    """
    import astropy.units as u
    from matplotlib.animation import FuncAnimation

    if yscale not in ("log", "linear"):
        raise ValueError(f"yscale must be 'log' or 'linear', not {yscale!r}")
    t, r, sigma, runit, sunit = _ring_arrays(sim, distance_unit, sigma_unit)
    rscale, _ = _factor(sim, "distance", distance_unit)
    tscale, tunit = _factor(sim, "time", time_unit)
    t = tscale * t
    index = np.arange(len(t)) if frames is None else np.asarray(frames, dtype=int)
    decimals = _time_decimals(t[index]) if time_decimals is None else int(time_decimals)

    mass_unit = u.kg if mass_unit is None else u.Unit(mass_unit)
    mscale = float(sim_unit(sim, "mass").to(mass_unit))
    sim_frames = sim.frames
    if "seed" in sim_frames.fields and len(sim_frames) == len(t):
        seeds = sim_frames.seed[sim_frames.seed.mass > seed_min_mass]
        seed_a = [rscale * ak.to_numpy(a) for a in seeds.a]
        seed_m = [mscale * ak.to_numpy(m) for m in seeds.mass]
    else:
        seed_a = seed_m = [np.zeros(0)] * len(t)

    ax = _axes(ax, figsize=(8.0, 4.8))
    floor = np.nanmax(sigma) * 1e-10 if yscale == "log" else -np.inf
    (profile,) = ax.plot(r[index[0]], np.maximum(sigma[index[0]], floor), color="#c1440e", lw=2)
    ax.set_yscale(yscale)
    if xlim is None:
        outer = max([r.max(), *[a.max() for a in seed_a if len(a)], *(markers or {}).values()])
        xlim = (r.min(), 1.05 * outer)
    if ylim is None:
        ylim = (floor, 10.0 * np.nanmax(sigma)) if yscale == "log" else (0.0, 1.1 * np.nanmax(sigma))
    central = sim.init_cond["name"].values[0] if "name" in sim.init_cond else "the central body"
    ax.set(
        xlabel=f"Distance from {central} ({_unit_label(runit)})",
        ylabel=f"Surface density ({sunit.to_string('latex_inline')})",
        xlim=xlim,
        ylim=ylim,
    )
    ax.yaxis.label.set_color("#c1440e")

    # The axis of moon masses, if any moon is in view
    x0, x1 = min(xlim), max(xlim)
    shown = [seed_m[k][(seed_a[k] >= x0) & (seed_a[k] <= x1)] for k in index]
    shown = [m for m in shown if len(m)]
    has_seeds = len(shown) > 0
    artists = [profile]
    if has_seeds:
        mass_ax = ax.twinx()
        mass_ax.set_yscale("log")
        if mass_ylim is None:
            every = np.concatenate(shown)
            mass_ylim = (every.min() / 2.0, every.max() * 2.0)
        mass_ax.set(ylim=mass_ylim, ylabel=f"Moon mass ({_unit_label(mass_unit)})")
        mass_ax.yaxis.label.set_color("#257de0")
        moons = mass_ax.scatter([], [], s=16, color="#257de0", edgecolor="#142a43", linewidths=0.5, zorder=3)
        artists.append(moons)

    # Labels of the marked radii above the plot, and the time above them
    for name, radius in (markers or {}).items():
        ax.axvline(radius, color="0.4", ls="--", lw=1)
        ax.annotate(name.replace(" ", "\n", 1), (radius, 1.0), xycoords=("data", "axes fraction"), xytext=(0, 3),
                    textcoords="offset points", ha="center", va="bottom", color="0.3", fontsize=8)  # fmt: skip
    label = ax.annotate("", (0.5, 1.0), xycoords="axes fraction", xytext=(0, 30 if markers else 6),
                        textcoords="offset points", ha="center", va="bottom", fontsize=12)  # fmt: skip
    artists.append(label)
    unit_text = _unit_label(tunit)

    def update(k):
        profile.set_data(r[k], np.maximum(sigma[k], floor))
        if has_seeds:
            moons.set_offsets(np.column_stack([seed_a[k], seed_m[k]]))
        label.set_text(f"t = {t[k]:.{decimals}f} {unit_text}")
        return tuple(artists)

    # Not blitted: the time is drawn outside the Axes, which blitting would not redraw
    return FuncAnimation(ax.figure, update, frames=index, interval=interval, blit=False)
