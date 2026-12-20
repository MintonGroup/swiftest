Swiftest builds with gfortran 12 again. gfortran 12 crashed (an internal compiler error) on the add-on hook that names an
add-on's output streams, because it was a type-bound function returning an allocatable array of strings. It is now a
subroutine, ``call addon%output_streams(names)``; an add-on that overrides it changes its override to match.
