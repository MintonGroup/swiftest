# Swiftest 

---
Swiftest is a software package designed to model the long-term dynamics of n-body systems with a dominant central body, 
like the solar system. Swiftest is a re-write of the [Swifter](https://www.boulder.swri.edu/swifter/) software package that 
incorporates modern programming techniques and performance improvements. 

#### Installation

For most users, installing swiftest can be done via pip using the command:

```
pip install swiftest
```

This will install the `swiftest` Python package, which can be incorporated into Python projects using `import swiftest`. It also will install a standalone executable called `swiftest`, which can execute simulations from the command line, provided that initial conditions and configuration files are available in the path. 

Querying JPL Horizons for ephemerides (`add_solar_system_body` for bodies or dates outside the built-in catalogue) and the plotting helpers need optional packages. Install them with:

```
python -m pip install "swiftest[all]"
```

or only one group with `swiftest[horizons]` or `swiftest[plot]`.

#### Migrating Legacy NetCDF4 Simulations

Swiftest (v2026.12.1+) replaces NetCDF4/HDF5 (`.nc`) output with normalized Apache Arrow IPC datasets (`data.swiftest/`). To convert existing NetCDF4 simulation directories (and update `param*.in` for `RESTART = T`), install the optional `legacy` extra and run `swiftest-migrate`:

```bash
python -m pip install "swiftest[legacy]"
swiftest-migrate path/to/simdir --dry-run           # preview without modifying files
swiftest-migrate path/to/simdir --remove-legacy     # convert, verify, and remove old .nc files
swiftest-migrate path/to/runs --recursive --remove-legacy
```

Arrow output written by Swiftest v2026.12.2 and earlier can be brought up to the current layout, in which the energy, angular momentum and mass diagnostics live in `conservation.arrows` and `ledger.arrows` rather than `frames.arrows`, with `swiftest-migrate path/to/simdir --upgrade` (add `--recursive` for a directory tree).

#### Documentation

Please see the [Swiftest documentation](https://swiftest.readthedocs.io/en/latest/) page for more details, including advanced installation instructions, user guides, API documentation, and examples.

#### Licensing Agreement

Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with Swiftest. If not, see <https://www.gnu.org/licenses/>. 
