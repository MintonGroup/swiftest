"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from ._cpu import install_core_finder

# Before anything imports swiftest.core: load the copy of the extension built for this CPU (see swiftest._cpu)
install_core_finder()

from . import (
    extensions,
    ringmoons,  # registers the ringmoons extension
    spice,
    visualize,  # matplotlib is imported only when a plot is drawn
)
from ._solver import SolverError, SolverWarning
from ._version import version as __version__
from .arrow_data import HAS_ARROW_STACK, SwiftestArrowStore, SwiftestEncounterLog, SwiftestLineage
from .constants import *
from .data import SwiftestDataArray, SwiftestDataset
from .init_cond import get_solar_system_body, get_solar_system_body_mass_rotation
from .legacy import (
    LegacyCodeInfo,
    LegacyConversionResult,
    convert_legacy_simulation,
    detect_legacy_code,
)
from .migrate import (
    LegacySimulationInfo,
    MigrationReport,
    detect_legacy_simulation,
    find_legacy_simulations,
    migrate_simulation,
)
from .orientation import Ip_from_ellipsoid, attitude_from_rotation, rotation_from_attitude
from .physical_properties import CatalogueState, PhysicalProperties, get_catalogue_state, get_physical_properties
from .rheology import RelaxationModes, flat_q_modes, rubble_pile_modes
from .shgrav import clm_from_ellipsoid, clm_from_relief
from .simulation import Simulation
from .tool import yorp_torque_coefficients


def __getattr__(name: str):
    # swiftest.core, the compiled extension, is imported on first use: see swiftest._compiled
    if name == "core":
        from ._compiled import load

        return load()
    raise AttributeError(f"module 'swiftest' has no attribute {name!r}")
