A gfortran debug build (``CMAKE_BUILD_TYPE=DEBUG``, which turns on ``-fcheck=all``) can run simulations again. The
parameter readers appended strings to an array with a typed array constructor, ``[character(len=STRMAX) :: name]``,
which pads a shorter item and is valid Fortran, but gfortran's bounds check stopped the run on it ("Different CHARACTER
lengths in array constructor"). The strings are now padded through a fixed-length variable first.

The debug build's floating-point traps are now divide-by-zero and overflow, as its comment intended (it trapped
underflow instead of invalid), and three places that tripped them are fixed: a Ringmoons step-size check that
multiplied ``huge()`` and so overflowed, plus the two bug fixes listed with this release.
