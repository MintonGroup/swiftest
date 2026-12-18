Every dependency now has a tested lower bound (NumPy 1.24.4, SciPy 1.11.1, astropy 6.0, bottleneck 1.4.0; for the
extras, astroquery 0.4.7, requests 2.28, matplotlib 3.7 and netCDF4 1.6.2), so pip no longer installs versions that
import but fail at run time. ``ds.swiftest.rotate(pole=...)`` builds its rotation directly instead of with SciPy's
``align_vectors``, whose result for a single pair of vectors depends on the SciPy version.
