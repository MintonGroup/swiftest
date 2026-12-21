.. currentmodule:: swiftest

===============
Getting Started
===============

Swiftest is a re-write of the `Swifter <https://www.boulder.swri.edu/swifter/>`__ software package that incorporates modern programming techniques and performance
improvements.  Swiftest contains the following numerical integrators:

-  **Wisdom-Holman Mapping (WHM)** - A symplectic n-body mapping method.
   See `Wisdom & Holman (1991) <https://ui.adsabs.harvard.edu/abs/1991AJ....102.1528W/abstract>`__.
-  **Regularized Mixed Variable Symplectic (RMVS)** - An extension of WHM that is capable of handling close encounters between test
   particles and massive bodies. See `Levison & Duncan (1994) <https://www.sciencedirect.com/science/article/pii/S0019103584710396?via%3Dihub>`__.
-  **Democratic Heliocentric (HELIO)** - A symplectic integrator that uses the democratic heliocentric coordinate frame. See 
-  `Duncan, Levison, & Lee (1998) <https://iopscience.iop.org/article/10.1086/300541>`__.
-  **Symplectic Massive Body Algorithm (SyMBA)** - An extension of HELIO that is capable of handling close encounters between massive bodies.
   See `Duncan, Levison, & Lee (1998) <https://iopscience.iop.org/article/10.1086/300541>`__.
-  **T+U (TU4)** - A fourth-order symplectic integrator that splits the Hamiltonian into kinetic and potential energy, so
   every body moves along a straight line between kicks from the total acceleration. It does not assume that the central
   body dominates, but its step must resolve the shortest orbit. See `Gladman, Duncan & Candy (1991)
   <https://ui.adsabs.harvard.edu/abs/1991CeMDA..52..221G/abstract>`__.
-  **IAS15** - A fifteenth-order integrator with adaptive step-size control, ported from REBOUND. It covers each step of
   the run with as many sub-steps as it needs to keep its error near round-off, so it suits eccentric orbits and
   velocity-dependent forces. Its sub-steps grow short in a close encounter, so it finds collisions between bodies and
   resolves them with the same collision models as SyMBA. See `Rein & Spiegel (2015) <https://ui.adsabs.harvard.edu/abs/2015MNRAS.446.1424R/abstract>`__
   and `Pham, Rein & Spiegel (2024) <https://ui.adsabs.harvard.edu/abs/2024OJAp....7E...1P/abstract>`__.

Swiftest also includes the collisional fragmentation algorithm *Fraggle*, which can be used to model collisional fragmentation when using the SyMBA or IAS15 integrators. 
Fraggle is designed to resolve collisions between massive bodies by determining the collisional regime, derived from the work of `Leinhardt & Stewart
(2012) <https://iopscience.iop.org/article/10.1088/0004-637X/745/1/79>`__, and generating the appropriate mass distribution of fragments. Swiftest
fully incorporates collisional fragments into the gravitational system, evolving these new bodies along with pre-existing bodies, including
their growth and any future fragmentation events in which they are involved.

Swiftest is written in Modern Fortran and is designed to be run from Python. The Python package provides a set of tools for generating 
initial conditions, running simulations, and processing output data. Swiftest can also be run from the command line using the ``swiftest`` executable,
provided that initial conditions and configuration files are available in the path. 


Installation
------------

For most users, installing Swiftest can be done via ``pip``:

.. code-block:: bash

   pip install swiftest

This installs the ``swiftest`` Python package (imported via ``import swiftest``) along with the standalone ``swiftest`` command-line executable.

Pre-built binary wheels are published for Python 3.11+ (via a single ``cp311-abi3`` Stable ABI wheel per platform for standard GIL-enabled CPython) as well as free-threaded CPython builds (``cp314t``, ``cp315t``) on the following platforms:

- **macOS:** macOS 14 (Sonoma) and newer on Apple Silicon (``arm64``)
- **Linux:** ``manylinux_2_28`` (glibc 2.28+, such as Ubuntu 20.04+, Debian 11+, RHEL/AlmaLinux/Rocky 8+, and Fedora) on ``x86_64`` and ``aarch64``
- **Windows:** Windows 10/11 and Windows Server 2022+ on ``x86_64`` (``win_amd64``)

On unsupported platforms or architectures (such as Intel ``x86_64`` macOS), ``pip install swiftest`` builds from the source distribution using the instructions below.

.. note::

   **CPU-specific solver in the** ``x86_64`` **wheels:** The Linux and Windows ``x86_64`` wheels carry two copies of the solver: one that runs on any ``x86_64`` CPU, and one built for the ``x86-64-v3`` level (AVX2 and FMA, which Intel CPUs have had since Haswell in 2013 and AMD CPUs since Zen). The ``swiftest`` command and :meth:`~swiftest.Simulation.run` run the ``x86-64-v3`` copy on CPUs that support it, which can take 15-45% less time than the generic copy. Set ``SWIFTEST_CPU_TARGET=generic`` to always run the generic copy (``x86-64-v3`` forces the other one, and ``auto``, the default, chooses by the CPU). A run started with ``Simulation.run(in_process=True)`` always uses the generic copy.

.. note::

   **OpenMP runtime coexistence on Windows:** Windows wheels bundle LLVM's OpenMP runtime (``libomp``) with mangled DLL names inside ``swiftest.libs/`` via ``delvewheel``, and work alongside ``scikit-learn`` out of the box. If a workflow loads Swiftest in the same Python process as another package that ships an unmangled Intel/LLVM OpenMP runtime (such as certain MKL or PyTorch distributions) and triggers an ``OMP: Error #15`` duplicate-initialization abort, set ``KMP_DUPLICATE_LIB_OK=TRUE`` in your environment before starting Python.


Building Swiftest from source
-----------------------------

If you are on a platform without pre-built wheels, or wish to compile Swiftest specifically for your host CPU architecture (which can improve performance over the generic-CPU wheels), you can build from source on Linux, macOS, or Windows.

You can obtain the latest version of Swiftest from the GitHub `repository <https://github.com/MintonGroup/swiftest>`__, or as a source tarball from `releases <https://github.com/MintonGroup/swiftest/releases>`__.

Required Dependencies
---------------------

Building Swiftest from source requires:

- **Compilers and build tools:** C, C++, and Modern Fortran compilers (``gfortran`` 12+, LLVM ``flang`` 20+, or Intel Fortran ``ifx``), `CMake <https://cmake.org/>`__ 3.23.1+, and Ninja (recommended) or Make.
- **BLAS and LAPACK:** Apple's built-in Accelerate framework is used automatically on macOS; OpenBLAS (``openblas`` / ``lapack``) is used on Linux and Windows.
- **OpenMP:** Provided by your Fortran compiler (e.g., ``libgomp`` with ``gfortran``, ``libomp`` with LLVM ``flang``, or ``libiomp5`` with Intel ``ifx``) for multi-threaded parallelization.
- **FFTW3 and SHTOOLS:** Central body gravitational harmonics use FFTW3 and the `SHTOOLS library <https://shtools.github.io/SHTOOLS/>`__. If SHTOOLS is not already installed, Swiftest's CMake configuration automatically downloads and builds it from source via ``buildscripts/build_shtools.sh``. Optionally, the ``pyshtools`` Python package (``python -m pip install "swiftest[pyshtools]"``) may be installed to compute spherical harmonic coefficients when generating initial conditions.

Swiftest's Apache Arrow IPC storage engine (vendored C99 ``nanoarrow`` + ``nanoarrow_ipc``) is built directly into the Fortran/C library with no external HDF5 or NetCDF dependencies.


Building Dependencies with ``build_wheel_deps.sh``
--------------------------------------------------

Swiftest provides ``buildscripts/build_wheel_deps.sh``, the same script CI uses to build the official wheels. It downloads, verifies (via SHA-256 checksums), and builds pinned versions of ``FFTW3`` and ``SHTOOLS`` (plus prebuilt ``OpenBLAS`` on Windows) into a prefix directory of your choice.

**Prerequisites:**

- **Linux (Debian/Ubuntu):**

  .. code-block:: bash

     sudo apt-get update
     sudo apt-get install build-essential gfortran cmake ninja-build curl libopenblas-dev liblapack-dev

- **Linux (RHEL/AlmaLinux/Rocky/Fedora):**

  .. code-block:: bash

     sudo dnf install gcc gcc-c++ gcc-gfortran cmake ninja-build curl openblas-devel

- **macOS:** Install the Xcode Command Line Tools (``xcode-select --install``), ``cmake``, and ``gfortran`` 14.2 from `gfortran-for-macOS <https://github.com/fxcoudert/gfortran-for-macOS>`__ (or set ``FC`` to your preferred ``gfortran`` binary). BLAS and LAPACK are provided by macOS's Accelerate framework.

- **Windows (x64):** Open an **x64 Native Tools Command Prompt for VS** (with MSVC ``cl.exe``, ``cmake``, and ``ninja`` on ``PATH``) and launch Git Bash, with conda-forge's ``flang_win-64`` and ``llvm-openmp-fortran`` installed in ``C:/flang`` (or set ``FC`` and ``FLANG_ROOT``). ``build_wheel_deps.sh`` downloads prebuilt OpenBLAS and compiles the C/Fortran dependency stack with MSVC and LLVM Flang.

**Build the native dependencies:**

.. code-block:: bash

   export PREFIX="$PWD/build/deps/prefix"
   # On macOS, specify the minimum macOS version to target (e.g., 14.0 or your current macOS version):
   # export MACOSX_DEPLOYMENT_TARGET="14.0"
   ./buildscripts/build_wheel_deps.sh
   export CMAKE_PREFIX_PATH="$PREFIX"

``build_wheel_deps.sh`` records a build signature in ``$PREFIX/.build-signature`` and skips rebuilding if the script, platform, compiler, and deployment target have not changed.

.. note::

   **Alternative on Linux (system packages):** You can install the system development packages directly instead of running ``build_wheel_deps.sh`` (for example, ``sudo apt-get install gfortran cmake ninja-build pkg-config libopenblas-dev liblapack-dev libfftw3-dev`` on Ubuntu/Debian). CMake will automatically build ``SHTOOLS`` from source when it is not found on the system.

Building the Swiftest Python Package and Executable
---------------------------------------------------

Once dependencies are installed, you can install the Swiftest Python package and the Swiftest executable into an active Python environment by running the following command from the command line:

.. code-block:: bash

   pip install .

Or, alternatively, if you wish to install an editable version, be sure that you have the build dependencies installed in your Python environment:

.. code-block:: bash

   pip install "scikit-build-core>=1.0" "cython>=3.1.0" setuptools setuptools_scm

Then build and install the editable version:

.. code-block:: bash

   pip install --no-build-isolation -ve .

You can test your installation using pytest. Be sure it is first installed into your Python environment:

.. code-block:: bash

   pip install pytest

Then run the tests from the topmost directory in your Swiftest repository:

.. code-block:: bash

   python -m pytest tests

Building the executable using CMake
-----------------------------------

Although Swiftest is designed to be run from Python, it is also possible to run Swiftest simulations from the command line using the ``swiftest`` executable, provided it has 
an initial conditions file and a configuration parameter file, which are typically generated using the Python package. 

The ``swiftest`` is compiled through `CMake <https://cmake.org/>`__. Compiling
with CMake has a number of benefits that provide a streamlined
experience for the Swiftest user and developer. At compilation, CMake
will automatically select the set of flags that are compatible with the
local compiler. CMake also allows a Swiftest developer to re-compile
only the files that have been edited, instead of requiring the developer
to re-compile the entire Swiftest program. Please visit the CMake
website for more information on how to install CMake.

If ``FFTW3`` or ``SHTOOLS`` are installed in a non-standard prefix, pass ``-DCMAKE_PREFIX_PATH=/path/to/prefix`` (or set ``FFTW3_HOME`` / ``SHTOOLS_HOME``) when configuring CMake.

CMake allows the user to specify a set of compiler flags to use during
compilation. We define five sets of compiler flags: release, testing,
profile, math, and debug. To view and/or edit the flags included in each
set, see ``cmake/Modules/SetSwiftestFlags.cmake``.

As a general rule, the release flags are fully optimized and best used
when running Swiftest with the goal of generating results. This is the
default set of flags. When making changes to the Swiftest source code,
it is best to compile Swiftest using the debug set of flags. You may
also define your own set of compiler flags.

Navigate to the topmost directory in your Swiftest repository. It is
best practice to create a ``build`` directory in your topmost directory
from which you will compile Swiftest. This way, temporary CMake files
will not clutter up the ``swiftest/src/`` sub-directories. The commands
to build the source code into a ``build`` directory and compile Swiftest
are

.. code-block:: bash

   cmake -B build -S . -G Ninja
   cmake --build build -j8

You may omit the ``-G Ninja`` flag if you do not have the Ninja build system installed. The ``-j8`` flag is used to specify the number of threads to use during compilation.

The `CMake Fortran template <https://github.com/SethMMorton/cmake_fortran_template>`__
comes with a script that can be used to clean out any build artifacts and start from scratch

.. code-block:: bash

   cmake -P distclean.cmake

The Swiftest CMake configuration comes with several customization options:

.. _gs-cmake-options-table:

+----------------------------------------------+-------------------------------------------------------+---------------+
| Option                                       | CMake command                                         | Default value |
+==============================================+=======================================================+===============+
| Build type                                   | -DCMAKE_BUILD_TYPE=[RELEASE\|DEBUG\|TESTING\|PROFILE] | RELEASE       |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Enable/Disable OpenMP support                | -DUSE_OPENMP=[ON\|OFF]                                | ON            |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Enable/Disable SIMD directives               | -DUSE_SIMD=[ON\|OFF]                                  | ON            |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Enable/Disable Coarray support (experimental)| -DUSE_COARRAY=[ON\|OFF]                               | OFF           |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Set Fortran compiler path                    | -DCMAKE_Fortran_COMPILER=/path/to/fortran/compiler    | ${FC}         |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Set path to make program                     | -DCMAKE_MAKE_PROGRAM=/path/to/make                    | ${PATH}       |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Enable/Disable shared libraries (Intel only) | -DBUILD_SHARED_LIBS=[ON\|OFF]                         | ON            |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Add additional include path                  | -DCMAKE_Fortran_FLAGS="-I/path/to/libraries"          | None          |
+----------------------------------------------+-------------------------------------------------------+---------------+
| Install prefix                               | -DCMAKE_INSTALL_PREFIX=["/path/to/install"\|]         | /usr/local    |
+----------------------------------------------+-------------------------------------------------------+---------------+


To see a list of all possible options available to CMake

.. code-block:: bash

   cmake -B build -S . -LA

The Swiftest executable (``swiftest`` or ``swiftest.exe``) as well as the shared library (``libswiftest.so``, ``libswiftest.dylib``, or ``swiftest.dll``, depending on your platform) should now be created in the ``build/bin/`` directory. You can also install it into your system by running

.. code-block:: bash

   cmake --install build

You may need to run the above command as root or with sudo if you are installing into a system directory.


Passing CMake arguments to pip
------------------------------

If you are installing Swiftest using pip and wish to pass CMake arguments, you can do so by using the ``--config-settings=cmake.args`` option. For example, to set a custom directory location for user-defined forces in an editable install in debug mode, you could do this:

.. code-block:: bash

   pip install --config-settings=cmake.build-type="DEBUG" --config-settings=cmake.args="-DSWIFTEST_USER_DIR='/full/path/to/folder'" --no-build-isolation -ve .


.. toctree::
   :maxdepth: 2
   :hidden:


