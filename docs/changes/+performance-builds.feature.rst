The Linux and Windows ``x86_64`` wheels now carry a second copy of the solver, built for the ``x86-64-v3`` level (AVX2,
FMA, BMI2), and run it on CPUs that support it. The compiled extension ``swiftest.core`` comes in the same two copies, so runs
started in-process with ``swiftest.core.driver`` use the same build as ``Simulation.run``. It is as fast as a build for the host CPU, with identical results: on an
AMD Zen 3 it took 15% less time than the generic copy on two benchmarks and 45% less on a SyMBA one. The environment
variable ``SWIFTEST_CPU_TARGET=generic`` keeps to the generic copy. Builds from source get the second copy with the
CMake option ``SWIFTEST_X86_64_V3=ON``.
