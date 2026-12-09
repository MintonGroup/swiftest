# cython: language_level=3, freethreading_compatible=True
cimport cython
import os
import numpy as np
import threading
import traceback
import warnings

# swiftest_driver mutates process-wide Fortran module state, OpenMP thread counts,
# fixed Fortran I/O unit numbers, CWD-relative paths, and non-threadsafe HDF5/NetCDF4 state.
_driver_lock = threading.Lock()

cdef extern from "core.h":
    void bindings_c_driver(const char* integrator, const char* param_file_name, const char* display_style) nogil
    void bindings_orbel_el2xv(
        int nbody,
        const double *mu, const double *a, const double *e, const double *inc,
        const double *capom, const double *omega, const double *capm,
        double *rx, double *ry, double *rz, double *vx, double *vy, double *vz,
    ) nogil
    void bindings_orbel_xv2el(
        int nbody,
        const double *mu,
        const double *rx, const double *ry, const double *rz,
        const double *vx, const double *vy, const double *vz,
        double *a, double *e, double *inc, double *capom, double *omega, double *capm,
        double *varpi, double *lam, double *f, double *cape, double *capf,
    ) nogil
    double bindings_laplace_coefficient(double alpha, double s, int j, int n) nogil
    int bindings_arrow_io_selftest(const char *dirpath, int mode) nogil
    void swiftest_arrow_last_error(char *out_buf, int buf_len) nogil


def driver(integrator, param_file_name, display_style):
    b_integrator = bytes(integrator, "ascii") + b"\x00"
    b_param_file_name = bytes(param_file_name, "ascii") + b"\x00"
    b_display_style = bytes(display_style, "ascii") + b"\x00"

    cdef:
        const char* c_integrator = b_integrator
        const char* c_param_file_name = b_param_file_name
        const char* c_display_style = b_display_style

    try:
        with _driver_lock:
            with nogil:
                bindings_c_driver(c_integrator, c_param_file_name, c_display_style)
    except Exception as e:
        traceback_details = traceback.format_exc()
        warning_message = f"An unexpected error occurred in bindings_c_driver: {e}\n{traceback_details}"
        warnings.warn(warning_message, RuntimeWarning)

    return


def el2xv(mu, a, e, inc, capom, omega, capm):
    """
    Convert orbital elements to state vectors

    Parameters
    ----------
    mu : (N,) array of floats
        Gravitational parameter
    a : (N,) array of floats
        Semi-major axis
    e : (N,) array of floats
        Eccentricity
    inc : (N,) array of floats
        Inclination (degrees)
    capom : (N,) array of floats
        Longitude of the ascending node (degrees)
    omega : (N,) array of floats
        Argument of periapsis (degrees)
    capm : (N,) array of floats
        Mean anomaly (degrees)

    Returns
    -------
    rh : (N,3) array of floats
        position vector
    vh : (N,3) array of floats
    """
    mu_arr = np.ascontiguousarray(mu, dtype=np.float64)
    a_arr = np.ascontiguousarray(a, dtype=np.float64)
    e_arr = np.ascontiguousarray(e, dtype=np.float64)
    inc_arr = np.ascontiguousarray(inc, dtype=np.float64)
    capom_arr = np.ascontiguousarray(capom, dtype=np.float64)
    omega_arr = np.ascontiguousarray(omega, dtype=np.float64)
    capm_arr = np.ascontiguousarray(capm, dtype=np.float64)

    if not (mu_arr.ndim == a_arr.ndim == e_arr.ndim == inc_arr.ndim == capom_arr.ndim == omega_arr.ndim == capm_arr.ndim == 1):
        raise ValueError("All input arrays must be 1-dimensional")
    if not (mu_arr.size == a_arr.size == e_arr.size == inc_arr.size == capom_arr.size == omega_arr.size == capm_arr.size):
        raise ValueError("All input arrays must have the same length")

    cdef Py_ssize_t nbody_sz = mu_arr.size
    if nbody_sz == 0:
        return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.float64)
    cdef int nbody = <int>nbody_sz

    cdef const double[::1] mu_v = mu_arr
    cdef const double[::1] a_v = a_arr
    cdef const double[::1] e_v = e_arr
    cdef const double[::1] inc_v = inc_arr
    cdef const double[::1] capom_v = capom_arr
    cdef const double[::1] omega_v = omega_arr
    cdef const double[::1] capm_v = capm_arr

    _rx = np.empty(nbody, dtype=np.float64)
    _ry = np.empty(nbody, dtype=np.float64)
    _rz = np.empty(nbody, dtype=np.float64)
    _vx = np.empty(nbody, dtype=np.float64)
    _vy = np.empty(nbody, dtype=np.float64)
    _vz = np.empty(nbody, dtype=np.float64)

    cdef double[::1] rx = _rx
    cdef double[::1] ry = _ry
    cdef double[::1] rz = _rz
    cdef double[::1] vx = _vx
    cdef double[::1] vy = _vy
    cdef double[::1] vz = _vz

    with cython.boundscheck(False), cython.wraparound(False):
        with nogil:
            bindings_orbel_el2xv(
                nbody,
                &mu_v[0], &a_v[0], &e_v[0], &inc_v[0], &capom_v[0], &omega_v[0], &capm_v[0],
                &rx[0], &ry[0], &rz[0], &vx[0], &vy[0], &vz[0],
            )

    rh = np.stack((_rx, _ry, _rz), axis=1)
    vh = np.stack((_vx, _vy, _vz), axis=1)

    return rh, vh


def xv2el(mu, rh, vh):
    """
    Convert state vectors to orbital elements

    Parameters
    ----------
    mu : (N,) array of floats
        Gravitational parameter
    rh : (N,3) array of floats
        position vector
    vh : (N,3) array of floats

    Returns
    -------
    a : (N,) array of floats
        Semi-major axis
    e : (N,) array of floats
        Eccentricity
    inc : (N,) array of floats
        Inclination (degrees)
    capom : (N,) array of floats
        Longitude of the ascending node (degrees)
    omega : (N,) array of floats
        Argument of periapsis (degrees)
    capm : (N,) array of floats
        Mean anomaly (degrees)
    varpi : (N,) array of floats
        Longitude of periapsis (degrees)
    lam : (N,) array of floats
        True longitude (degrees)
    f : (N,) array of floats
        True anomaly (degrees)
    cape : (N,) array of floats
        Eccentric anomaly (degrees)
    capf : (N,) array of floats
        Eccentric true anomaly (degrees)
    """
    mu_arr = np.ascontiguousarray(mu, dtype=np.float64)
    rh_arr = np.asarray(rh, dtype=np.float64)
    vh_arr = np.asarray(vh, dtype=np.float64)

    if mu_arr.ndim != 1 or rh_arr.ndim != 2 or vh_arr.ndim != 2 or rh_arr.shape[1] != 3 or vh_arr.shape[1] != 3:
        raise ValueError("mu, rh, and vh must have compatible dimensions.")
    if not (mu_arr.shape[0] == rh_arr.shape[0] == vh_arr.shape[0]):
        raise ValueError("mu, rh, and vh must have compatible dimensions.")

    cdef Py_ssize_t nbody_sz = mu_arr.shape[0]
    if nbody_sz == 0:
        return tuple(np.empty(0, dtype=np.float64) for _ in range(11))
    cdef int nbody = <int>nbody_sz

    rx_arr = np.ascontiguousarray(rh_arr[:, 0], dtype=np.float64)
    ry_arr = np.ascontiguousarray(rh_arr[:, 1], dtype=np.float64)
    rz_arr = np.ascontiguousarray(rh_arr[:, 2], dtype=np.float64)
    vx_arr = np.ascontiguousarray(vh_arr[:, 0], dtype=np.float64)
    vy_arr = np.ascontiguousarray(vh_arr[:, 1], dtype=np.float64)
    vz_arr = np.ascontiguousarray(vh_arr[:, 2], dtype=np.float64)

    cdef const double[::1] mu_v = mu_arr
    cdef const double[::1] rx_v = rx_arr
    cdef const double[::1] ry_v = ry_arr
    cdef const double[::1] rz_v = rz_arr
    cdef const double[::1] vx_v = vx_arr
    cdef const double[::1] vy_v = vy_arr
    cdef const double[::1] vz_v = vz_arr

    _a = np.empty(nbody, dtype=np.float64)
    _e = np.empty(nbody, dtype=np.float64)
    _inc = np.empty(nbody, dtype=np.float64)
    _capom = np.empty(nbody, dtype=np.float64)
    _omega = np.empty(nbody, dtype=np.float64)
    _capm = np.empty(nbody, dtype=np.float64)
    _varpi = np.empty(nbody, dtype=np.float64)
    _lam = np.empty(nbody, dtype=np.float64)
    _f = np.empty(nbody, dtype=np.float64)
    _cape = np.empty(nbody, dtype=np.float64)
    _capf = np.empty(nbody, dtype=np.float64)

    cdef double[::1] a = _a
    cdef double[::1] e = _e
    cdef double[::1] inc = _inc
    cdef double[::1] capom = _capom
    cdef double[::1] omega = _omega
    cdef double[::1] capm = _capm
    cdef double[::1] varpi = _varpi
    cdef double[::1] lam = _lam
    cdef double[::1] f = _f
    cdef double[::1] cape = _cape
    cdef double[::1] capf = _capf

    cdef int i
    cdef double nan_val = float("nan")
    with cython.boundscheck(False), cython.wraparound(False):
        with nogil:
            bindings_orbel_xv2el(
                nbody, &mu_v[0],
                &rx_v[0], &ry_v[0], &rz_v[0],
                &vx_v[0], &vy_v[0], &vz_v[0],
                &a[0], &e[0], &inc[0], &capom[0], &omega[0], &capm[0], &varpi[0], &lam[0], &f[0], &cape[0], &capf[0],
            )
            for i in range(nbody):
                if rx_v[i] == 0.0 and ry_v[i] == 0.0 and rz_v[i] == 0.0 and vx_v[i] == 0.0 and vy_v[i] == 0.0 and vz_v[i] == 0.0:
                    a[i] = nan_val
                    e[i] = nan_val
                    inc[i] = nan_val
                    capom[i] = nan_val
                    omega[i] = nan_val
                    capm[i] = nan_val
                    varpi[i] = nan_val
                    lam[i] = nan_val
                    f[i] = nan_val
                    cape[i] = nan_val
                    capf[i] = nan_val

    return _a, _e, _inc, _capom, _omega, _capm, _varpi, _lam, _f, _cape, _capf


def laplace_coefficient(double alpha, double s, int j, int n):
    """
    Computes the Laplace coefficient b_s^(j)(alpha) and its derivatives using the recursive relations given in Murray & Dermott (1999), including the case where alpha is close to 1 where the G(y) series solution is used (i.e. the solution to problem 6.2).

    Parameters
    ----------
    alpha : float
        The ratio of the semi-major axes of the two bodies (a_inner/a_outer)
    s : float
        The order of the Laplace coefficient
    j : int
        The index of the Laplace coefficient
    n : int
        The order of the derivative. n=0 returns the Laplace coefficient itself, n=1 returns the first derivative, n=2 returns the second derivative, etc.

    Returns
    -------
    float
        The value of the Laplace coefficient or its derivative as specified by the input parameters
    """
    cdef double ans
    with nogil:
        ans = bindings_laplace_coefficient(alpha, s, j, n)
    return ans


def _arrow_io_selftest(dirpath: str, int mode) -> int:
    """Internal Cython bridge for testing Fortran arrow_io bidirectional IPC round-trips."""
    b_dirpath = os.fsencode(dirpath) + b"\x00"
    cdef const char* c_dirpath = b_dirpath
    cdef int rc
    cdef char err_buf[512]
    with nogil:
        rc = bindings_arrow_io_selftest(c_dirpath, mode)
        if rc != 0:
            swiftest_arrow_last_error(err_buf, 512)
    if rc != 0:
        err_msg = err_buf[:512].decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"bindings_arrow_io_selftest(mode={mode}) failed with rc={rc}: {err_msg}")
    return rc
