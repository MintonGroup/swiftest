A gfortran debug build (``CMAKE_BUILD_TYPE=DEBUG``, which turns on ``-fcheck=all``) can run simulations again. The
parameter readers appended strings to an array with a typed array constructor, ``[character(len=STRMAX) :: name]``,
which pads a shorter item and is valid Fortran, but gfortran's bounds check stopped the run on it ("Different CHARACTER
lengths in array constructor"). The strings are now padded through a fixed-length variable first.
