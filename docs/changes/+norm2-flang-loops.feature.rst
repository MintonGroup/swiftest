Vector lengths are computed as ``sqrt(dot_product(v, v))`` instead of with the ``norm2`` intrinsic, which compilers
implement with scaling against overflow that the short vectors of an orbit never need: it took 6 times as long with
gfortran and 60 times as long with LLVM Flang, which calls a library routine for it. Loops that LLVM Flang slowed down by
allocating small arrays on the heap at every pass now use scalars, and the SyMBA encounter checks no longer build an index
array to pack. With LLVM Flang, which builds the Windows wheels, an 8-planet WHM run takes 2.6 s instead of 4.3 s and a
SyMBA run 9.9 s instead of 11.3 s; gfortran gains a few percent. Results change only in the last bits.
