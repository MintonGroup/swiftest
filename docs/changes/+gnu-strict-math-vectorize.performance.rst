gfortran builds compile the strict-math files without errno, floating point trap and signaling-NaN semantics, which
nothing there reads. That lets the compiler vectorize their branchy loops: a WHM run with 4 planets and 5000 test
particles on the small-system fast path is about 25% faster. Arithmetic is still not reordered (no
``-funsafe-math-optimizations``), but results can change in the last bit from earlier builds: vectorized loops round
some products and sums differently. Debug builds keep the exception semantics their floating point traps need.
