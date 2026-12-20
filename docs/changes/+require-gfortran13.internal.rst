Building Swiftest needs gfortran 13 or newer. gfortran 12 stops with an internal compiler error on Swiftest's
object-oriented code; CMake now says so when it finds an older gfortran, instead of letting the build crash.
