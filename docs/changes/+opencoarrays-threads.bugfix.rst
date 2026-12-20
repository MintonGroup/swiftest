A coarray build finds OpenCoarrays 2.11.0. Its CMake package links its library to ``Threads::Threads`` without finding
the threads library itself, so configuring Swiftest with ``USE_COARRAY=ON`` stopped with "the target was not found";
Swiftest now finds it first.
