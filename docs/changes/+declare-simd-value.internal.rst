The scalar inputs of the procedures that carry an ``omp declare simd`` directive are passed by value. This guards
against a gfortran 16 bug that gives wrong results from the vector version of a procedure whose by-reference inputs
are expressions or loop-private variables. No current build was affected: gfortran and LLVM Flang ignore the directive
where Swiftest puts it, and ifx handles it correctly. The Fortran style guide records the rule.
The unused ``swiftest_kick_getacch_int_one_pl`` and ``swiftest_kick_getacch_int_one_tp`` are removed.
