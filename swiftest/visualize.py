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
