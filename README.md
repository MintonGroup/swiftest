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

#### Standalone command line

To install the native executable and its Unix manual without the Python extension, use the normal
Swiftest build dependencies and a C++17 compiler. The build uses a Python interpreter to expand
the vendored fypp templates. Preparing, running and inspecting a simulation need no Python at runtime.

```sh
cmake -S . -B build/cli -DCMAKE_BUILD_TYPE=Release -DSWIFTEST_BUILD_PYTHON=OFF -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --build build/cli --parallel
cmake --install build/cli
export PATH="$HOME/.local/bin:$PATH"
```

Run these commands in a fresh simulation directory. See `man 1 swiftest` or the
[manual source](docs/swiftest.1) for a complete example of both input files.

```sh
swiftest --init bodies.csv
swiftest param.yaml quiet
swiftest --list
swiftest --follow "Mars" --output mars.csv
swiftest --left
```

Use the CSV header `name,Gmass,radius,x,y,z,vx,vy,vz`. Put the central body first at the
origin and give the other bodies positions and velocities relative to it. Use zero Gmass and
radius for massless tracers. The defaults are solar masses, AU and Julian years. For other
units pass `--units MU2KG DU2M TU2S` to `--init` and set those same scales in the YAML file.

Repeat `--follow` for additional bodies. Analysis reads `data.swiftest` by default.
Use `--input init_cond.swiftest` to check the initial states before running.
Build with `-DUSE_COARRAY=ON` to run `swiftest --coarray param.yaml` with your coarray runtime.

`swiftest --migrate --param param.in` converts a simple classic parameter file to YAML natively.
Other migration commands use the existing Python migration utility. The older
`swiftest-migrate` and `swiftest_caf` entry points remain available for scripts.

#### Migrating Legacy NetCDF4 Simulations

Swiftest (v2026.12.1+) replaces NetCDF4/HDF5 (`.nc`) output with normalized Apache Arrow IPC datasets (`data.swiftest/`). To convert existing NetCDF4 simulation directories (and update `param*.in` for `RESTART = T`), install the optional `legacy` extra and run `swiftest --migrate`:

```bash
python -m pip install "swiftest[legacy]"
swiftest --migrate path/to/simdir --dry-run           # preview without modifying files
swiftest --migrate path/to/simdir --remove-legacy     # convert, verify, and remove old .nc files
swiftest --migrate path/to/runs --recursive --remove-legacy
```

Arrow output written by Swiftest v2026.12.2 and earlier can be brought up to the current layout, in which the energy, angular momentum and mass diagnostics live in `conservation.arrows` and `ledger.arrows` rather than `frames.arrows`, with `swiftest --migrate path/to/simdir --upgrade` (add `--recursive` for a directory tree).

#### Documentation

Please see the [Swiftest documentation](https://swiftest.readthedocs.io/en/latest/) page for more details, including advanced installation instructions, user guides, API documentation, and examples.

#### Licensing Agreement

Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with Swiftest. If not, see <https://www.gnu.org/licenses/>. 
