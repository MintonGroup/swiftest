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

__all__ = [
    "GC",
    "AU2M",
    "GMSun",
    "MSun",
    "RSun",
    "GMEarth",
    "MEarth",
    "REarth",
    "L_SUN",
    "SB_SIGMA",
    "JD2S",
    "YR2S",
    "einsteinC",
    "CB_TYPE_NAME",
    "PL_TYPE_NAME",
    "TP_TYPE_NAME",
    "PL_TINY_TYPE_NAME",
    "SEED_TYPE_NAME",
    "INTEGRATOR_FORTRAN_NAMES",
    "IntegratorName",
    "INTEGRATOR_NAMES",
    "SYMBA_FAMILY",
    "RINGMOONS_ALIASES",
    "MINTON_BCL",
]

import datetime
import typing

import numpy as np

# Constants in SI units (IAU 2015 nominal / CODATA 2018 values matching astropy.constants;
# defined directly so importing swiftest on free-threaded Python does not load non-GIL-free C extensions)
GC = 6.6743e-11
AU2M = 149597870700.0
GMSun = 1.3271244e20
MSun = 1.3271244e20 / 6.6743e-11
RSun = 6.957e8
GMEarth = 3.986004e14
MEarth = 3.986004e14 / 6.6743e-11
REarth = 6.3781e6
L_SUN = 3.828e26
SB_SIGMA = 5.670374419e-8  # Stefan-Boltzmann constant (W m**-2 K**-4); CODATA 2018, exact
JD2S = 86400.0
YR2S = 365.25 * JD2S
einsteinC = 299792458.0
CB_TYPE_NAME = "Central Body"
PL_TYPE_NAME = "Massive Body"
TP_TYPE_NAME = "Test Particle"
PL_TINY_TYPE_NAME = "Semi-Interacting Massive Body"
SEED_TYPE_NAME = "Ringmoons Seed"

# The integrator names the Fortran writer puts in metadata.json (the INT_* constants of globals_module.f90.in), keyed
# in lower case, mapped to the names the Python API uses. Datasets written from Python store the Python names.
INTEGRATOR_FORTRAN_NAMES = {
    "symba": "symba",
    "regularized mixed variable symplectic": "rmvs",
    "wisdom-holman method": "whm",
    "democratic heliocentric": "helio",
    "ringmoons": "ringmoons",
    "ringmoons_symba": "ringmoons-symba",
    "t+u 4th order": "tu4",
    "ias15": "ias15",
}

# The integrators built into Swiftest, by the names the Python API uses: "symba" (SyMBA), "rmvs" (Regularized Mixed
# Variable Symplectic), "whm" (Wisdom-Holman Method), "helio" (Democratic Heliocentric), "tu4" (T+U 4th order) and
# "ias15" (IAS15). "ringmoons" and "ringmoons-symba" are aliases of SyMBA with the Ringmoons add-on (RINGMOONS_ALIASES).
# Integrators registered with swiftest.extensions.register_integrator are accepted as well, wherever an integrator name
# is.
IntegratorName = typing.Literal["symba", "rmvs", "whm", "helio", "ringmoons", "ringmoons-symba", "tu", "tu4", "ias15"]
INTEGRATOR_NAMES = typing.get_args(IntegratorName)

# The built-in integrators built on SyMBA: they share its GMTINY split, collision models and conservation tracking
SYMBA_FAMILY = frozenset({"symba", "ringmoons", "ringmoons-symba"})

# The integrator names that stand for SyMBA with the Ringmoons add-on (RINGMOONS), mapped to whether seeds and SyMBA
# bodies convert into each other (RINGMOONS_CONVERSIONS)
RINGMOONS_ALIASES = {"ringmoons": False, "ringmoons-symba": True}

# The default value is Prof. Minton's Brimley/Cocoon line crossing date (aka MBCL)
_mbday = datetime.date.fromisoformat("1976-08-05")
_bcl = datetime.timedelta(days=18530)
MINTON_BCL = (_mbday + _bcl).isoformat()
