"""Rheologies of bodies whose figures respond to their spin and the tides (#291), as relaxation modes.

Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
import numpy.typing as npt
from scipy.optimize import nnls

RUBBLE_PILE_RHEOLOGIES = ("rubble_pile", "rubble_pile_excited")
"""The names of the rubble-pile presets of ``add_body`` and ``modify_body`` (``rheology``)."""

_RUBBLE_K2_PER_KM = 1e-5
"""Love number of a rubble pile per km of radius (Goldreich & Sari 2009, ApJ 691, 54, Eq. 26)."""
_RUBBLE_Q_OVER_K2_PER_KM = 3e5
"""Q / k2 of a rubble pile per km of radius, from binaries in which tides balance BYORP (Nimmo & Matsuyama 2019, Icarus
321, 715, Eq. 8)."""
_EXCITED_Q_OVER_K2 = 50.0
"""Q / k2 of a rubble-pile secondary in an excited spin state, the middle of the 20-80 that Burnett et al. (2026, arXiv
2410.09266) find in discrete element models of a Dimorphos-like body."""
_MODES_PER_DECADE = 2
"""Relaxation times per decade of frequency, which keep the ripple of a flat Q below 0.1%."""
_BAND_MARGIN = 0.5
"""Decades of relaxation times beyond each end of the band."""


class RelaxationModes(NamedTuple):
    """The Love numbers of a figure that responds, as ``add_body`` takes them."""

    k2_elastic: float
    """The elastic Love number, the instantaneous response."""
    k2_mode: npt.NDArray[np.float64]
    """The Love number of each relaxation mode."""
    relaxation_time: npt.NDArray[np.float64]
    """The relaxation time of each mode."""


def flat_q_modes(k2_elastic: float, k2_over_q: float, period_min: float, period_max: float) -> RelaxationModes:
    """
    Relaxation modes whose Love number k(s) = k2_elastic + sum of k_i / (1 + s tau_i) has a flat lag over a band of
    forcing periods: -Im k(i w) = k2_over_q for w from 2 pi / period_max to 2 pi / period_min. The relaxation times
    are spaced evenly in log, two per decade, from half a decade beyond each end of the band, and the Love numbers are
    the nonnegative least-squares fit, which is flat to 0.1% across the band. A flat Q is the constant-Q tide of
    Goldreich & Soter (1966), and the frequency independence of granular friction (Nimmo & Matsuyama 2019). Outside
    the band the lag falls off, so the response to a steady forcing, the fluid Love number k2_elastic + sum of k_i, is
    finite.

    Parameters
    ----------
    k2_elastic : float
        The elastic Love number.
    k2_over_q : float
        The lag -Im k across the band, k2 / Q.
    period_min, period_max : float
        The shortest and longest forcing periods of the band, in any time unit, which the relaxation times share.

    Returns
    -------
    RelaxationModes
    """
    if not (k2_elastic >= 0.0):
        raise ValueError("k2_elastic must be nonnegative")
    if not (k2_over_q > 0.0):
        raise ValueError("k2_over_q must be positive")
    if not (0.0 < period_min < period_max):
        raise ValueError("The band needs 0 < period_min < period_max")
    w_lo, w_hi = 2 * np.pi / period_max, 2 * np.pi / period_min
    log_tau = np.arange(np.log10(1 / w_hi) - _BAND_MARGIN, np.log10(1 / w_lo) + _BAND_MARGIN + 1e-9, 1 / _MODES_PER_DECADE)
    tau = 10.0**log_tau
    w = np.geomspace(w_lo, w_hi, 20 * len(tau))
    wt = w[:, np.newaxis] * tau
    love, _ = nnls(wt / (1 + wt**2), np.full(len(w), 1.0))
    keep = love > 0.0
    return RelaxationModes(float(k2_elastic), k2_over_q * love[keep], tau[keep])


def rubble_pile_modes(
    radius: float,
    period_min: float,
    period_max: float,
    q_over_k2: float | None = None,
    excited: bool = False,
) -> RelaxationModes:
    """
    The response of a rubble pile of a given radius, a flat Q over a band of forcing periods (flat_q_modes). Its
    elastic Love number is k2 = 1e-5 (R / 1 km), from the rigidity of a self-gravitating pile of irregular blocks,
    whose stresses gather at their contacts (Goldreich & Sari 2009, Eq. 26). Its lag is that of the binaries in which
    tides balance BYORP, Q / k2 = 3e5 (R / 1 km) (Jacobson & Scheeres 2011 with B = 0.01; Nimmo & Matsuyama 2019,
    Eq. 8), which friction in a regolith layer some 30 m thick explains, or ``excited`` the Q / k2 = 50 of a secondary
    out of its relaxed spin state (Burnett et al. 2026, 20-80). For a body much smaller than 1 km the lag is larger than
    the elastic response, so the response over the band is mostly the relaxation modes.

    Parameters
    ----------
    radius : float
        The radius of the body, in meters.
    period_min, period_max : float
        The shortest and longest forcing periods of the band, in any time unit, which the relaxation times share.
    q_over_k2 : float, optional
        Q / k2 in place of the preset's.
    excited : bool, default False
        Take the Q / k2 of an excited state.

    Returns
    -------
    RelaxationModes
    """
    if not (radius > 0.0):
        raise ValueError("A rubble pile needs a positive radius")
    radius_km = radius / 1000.0
    if q_over_k2 is None:
        q_over_k2 = _EXCITED_Q_OVER_K2 if excited else _RUBBLE_Q_OVER_K2_PER_KM * radius_km
    if not (q_over_k2 > 0.0):
        raise ValueError("q_over_k2 must be positive")
    return flat_q_modes(_RUBBLE_K2_PER_KM * radius_km, 1.0 / q_over_k2, period_min, period_max)
