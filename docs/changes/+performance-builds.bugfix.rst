Building with ``MACHINE_CODE_VALUE`` set to an x86-64 level such as ``x86-64-v3`` failed with gfortran, which was passed
the level as ``-mtune``; it now tunes for no CPU in particular. LLVM Flang is now passed ``-march`` for an explicit
``MACHINE_CODE_VALUE``. A generic build with gfortran on macOS no longer passes ``-mtune=generic``, which replaced the
tuning for the Apple M1 that gfortran for Apple silicon uses by default. The compiler flags were tidied without changing
results: gfortran's ``-fsignaling-nans``, ``-frounding-math`` and ``-finline-functions`` (which made no measurable
difference to speed or results) are gone, debug builds use ``-fstack-clash-protection`` instead of the deprecated
``-fstack-check``, and the Intel strict-math flags are reduced to ``-fp-model=precise``, which implies the rest. Flag
changes need a fresh build directory.
