Swiftest builds with Intel's ifx on Linux, with and without Coarrays (tested with oneAPI 2024.1). ``-static-intel``
left ifx's linker in static mode, so linking the system libraries and shared FFTW failed; it, ``-static_mpi`` and
``-ip`` are now kept for the classic ifort, and ``-qmkl`` replaces the deprecated ``-mkl``. ifx 2024.1 also stopped
with an internal compiler error on the generic Coarray collect and clone calls, which now name the specific procedures.
An ifx Coarray build starts its own images: run it directly with ``FOR_COARRAY_NUM_IMAGES`` set, not under
``mpiexec`` (which makes every process start a full set of images).
SyMBA runs with collisions crashed in ifx builds because ifx 2024.1 loses polymorphic associate names (the collider's
impactors and fragments) inside ``DO CONCURRENT`` bodies. The collision and Fraggle code now uses plain loops there.
ifx debug builds leave out ``-check uninit``, which made ifx 2024.1 crash while compiling the collision code.
SHTOOLS builds from source with one make job under the Intel compilers: its Makefile compiles the ``SHTOOLS`` module twice,
and a parallel make failed at random when ifx rewrote the module file while other files were reading it.
