gfortran builds compile the strict-math files without errno and signaling-NaN semantics, which nothing there uses, and
results are unchanged. ``solver_module.f90``, which reads the floating point exception flags, and debug builds, whose
floating point traps need them, keep GCC's default math semantics.
