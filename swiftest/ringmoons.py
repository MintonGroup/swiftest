"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The Ringmoons extension: a 1D Eulerian ring that spawns, feeds and torques satellites.

Its settings describe the ring's domain and particles, and :meth:`swiftest.Simulation.add_ring` fills the domain with
the ring's initial state::

    sim = swiftest.Simulation(integrator="symba", extensions=["ringmoons"])
    sim.ringmoons.set_parameter(nbins=500, particle_radius=1.0 * u.m, particle_density=1.2 * u.g / u.cm**3)
    sim.add_body(name="Mars", ...)
    sim.add_ring(mass_distribution={"type": "gaussian", "sigma0": ..., "mu": ..., "dev": ...})
"""

from __future__ import annotations

import warnings
from typing import Any

from .extensions import Extension

#: The settings that shape the grid and the particles: the ring must be built again when they change
GRID_SETTINGS = ("nbins", "r_inner", "r_outer", "particle_radius", "particle_density")


@Extension.register("ringmoons")
class RingmoonsExtension(Extension):
    """Ringmoons: a 1D Eulerian ring that spawns, feeds and torques satellites (RINGMOONS = T)."""

    integrators = ("symba", "ias15")

    def enable(self) -> None:
        self.check_integrator(self.sim.integrator)
        if self.sim.param.get("CHK_PLPL", True) is False:
            raise ValueError("The Ringmoons extension requires plpl_encounter_check=True")
        self.sim.param[self.switch_param] = True
        self.sim.param.setdefault("YARKOVSKY_SCHACH", False)
        # Ringmoons brings rules with it (tides, rotation, and so on)
        self.sim._apply_parameter_rules()
        if not hasattr(self.sim, "_ring"):
            from .data import _held

            self.sim._ring = _held()
        self.sim.param["RING_FILE"] = self.sim.ring_file.name

    def remove(self, keep_parameters: bool = False) -> None:
        super().remove(keep_parameters=keep_parameters)
        if not keep_parameters:
            self.sim.param.pop("RING_FILE", None)
        self.sim._apply_parameter_rules()

    def set_parameter(
        self,
        conversions: bool | None = None,
        nbins: int | None = None,
        r_inner: Any = None,
        r_outer: Any = None,
        particle_radius: Any = None,
        particle_density: Any = None,
        yarkovsky_schach: bool | None = None,
        albedo: float | None = None,
        emissivity: float | None = None,
        rot_k: float | None = None,
        gamma: Any = None,
        verbose: bool | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Configure Ringmoons: the ring's grid, its particles, and whether seeds and bodies convert into each other.

        These are settings: they hold for the whole run. The ring's initial state is set by
        :meth:`swiftest.Simulation.add_ring`, from them. Values may be astropy Quantities; plain numbers are in the
        simulation's units.

        Parameters
        ----------
        conversions : bool, optional
            Turn seeds that grow past ``fragment_min_gmass`` into massive bodies, and bodies that are too small or
            inside the rigid Roche limit into seeds (RINGMOONS_CONVERSIONS). Left unset, conversions are on whenever
            ``fragment_min_gmass`` is positive.
        nbins : int, optional
            Number of radial bins, evenly spaced in ``sqrt(r)`` (RINGMOONS_NBINS).
        r_inner, r_outer : float or Quantity, optional
            Inner and outer edges of the grid at the start of the run (DU). Left unset, :meth:`add_ring` puts them at
            0.99 times the central body's radius and 1.2 times the fluid Roche limit, and stores them here. The edges
            follow the central body as it accretes ring material during the run.
        particle_radius : float or Quantity, optional
            Radius of the ring particles (DU).
        particle_density : float or Quantity, optional
            Bulk density of the ring particles (MU / DU**3).
        yarkovsky_schach : bool, optional
            Apply the Yarkovsky-Schach (eclipse) torque to the ring (default False). It needs the four thermal properties
            below and a light source other than the central body.
        albedo, emissivity, rot_k : float, optional
            Bond albedo, emissivity and rotational constant K of the ring particles, for the Yarkovsky-Schach torque.
        gamma : float or Quantity, optional
            Thermal inertia of the ring particles, for the Yarkovsky-Schach torque (MU / TU**(5/2), without the kelvin;
            a Quantity in J m^-2 K^-1 s^-1/2 is converted).
        verbose : bool, optional
            Print what was set.
        **kwargs : Any
            Refused: an unknown setting raises ``TypeError``.

        Returns
        -------
        dict
            The parameters that were set.
        """
        given = {
            "conversions": conversions,
            "nbins": nbins,
            "r_inner": r_inner,
            "r_outer": r_outer,
            "particle_radius": particle_radius,
            "particle_density": particle_density,
            "yarkovsky_schach": yarkovsky_schach,
            "albedo": albedo,
            "emissivity": emissivity,
            "rot_k": rot_k,
            "gamma": gamma,
            **kwargs,
        }
        given = {k: v for k, v in given.items() if v is not None}
        out = self.convert_settings(given)
        known = self.settings()
        for name in given:
            value = out[known[name].key]
            if name == "nbins" and value < 1:
                raise ValueError("nbins must be at least 1")
            if known[name].type == "float" and (value < 0.0 or (value == 0.0 and name in GRID_SETTINGS)):
                raise ValueError(f"{name} must be positive")
        self.sim.param.update(out)
        if yarkovsky_schach:
            self.sim._apply_parameter_rules()  # the torque needs rotation
        changed = self._ring_mismatches() if any(k in given for k in GRID_SETTINGS) else []
        if changed:
            warnings.warn(
                f"The ring no longer matches the setting(s) {', '.join(changed)}: build it again with add_ring, or the run will "
                "stop because the ring does not match the settings",
                stacklevel=2,
            )
        self._print_settings(out, verbose)
        return out

    def _ring_mismatches(self) -> list[str]:
        """The grid settings that the ring built by add_ring no longer matches (none without a ring)."""
        import numpy as np

        if not self.sim._has_ring:
            return []
        ring = self.sim.ring
        r_p = float(np.asarray(ring["r_p"]).ravel()[0])
        built = {
            "nbins": ring.sizes["ringbin"],
            "r_inner": float(ring["r_inner"]),
            "r_outer": float(ring["r_outer"]),
            "particle_radius": r_p,
            "particle_density": float(np.asarray(ring["m_p"]).ravel()[0]) / (4.0 / 3.0 * np.pi * r_p**3),
        }
        param = self.sim.param
        keys = {name: p.key for name, p in self.settings().items()}
        return [
            name
            for name in GRID_SETTINGS
            if keys[name] in param and not np.isclose(param[keys[name]], built[name], rtol=1e-6, atol=0.0)
        ]
