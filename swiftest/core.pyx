# cython: language_level=3, freethreading_compatible=True
cimport cython
import os
import numpy as np
import threading

# swiftest_driver mutates process-wide Fortran module state, OpenMP thread counts,
# fixed Fortran I/O unit numbers and CWD-relative paths.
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
    void bindings_coord_h2b(
        int nbody,
        double GMcb,
        const double *Gmass,
        const double *rhx, const double *rhy, const double *rhz,
        const double *vhx, const double *vhy, const double *vhz,
        double *rbcb, double *vbcb,
        double *rbx, double *rby, double *rbz,
        double *vbx, double *vby, double *vbz,
    ) nogil
    void bindings_coord_b2h(
        int nbody,
        const double *rbcb, const double *vbcb,
        const double *rbx, const double *rby, const double *rbz,
        const double *vbx, const double *vby, const double *vbz,
        double *rhx, double *rhy, double *rhz,
        double *vhx, double *vhy, double *vhz,
    ) nogil
    void bindings_drift_kepler(
        int nbody, const double *mu,
        double *rx, double *ry, double *rz,
        double *vx, double *vy, double *vz,
        double dt, int *iflag,
    ) nogil
    double bindings_laplace_coefficient(double alpha, double s, int j, int n) nogil
    void bindings_ext_pert_tidal(int n, double GM, const double *rpert, const double *rbody, double *acc) nogil
    void bindings_radiation_occulted_fraction(int n, const double *alpha_occ, const double *alpha_src,
                                              const double *theta, double *frac) nogil
    void bindings_radiation_shadow_coefficient(int n, const double *rho, const double *sin_beta,
                                               const double *sin_alpha_src, double *c1) nogil
    void bindings_radiation_eclipse_factor(int n, const double *rho, const double *sin_beta,
                                           const double *sin_alpha_src, double *f) nogil
    void bindings_radiation_shadow_orbit_average(int n, const double *rho, const double *sin_eps, double *avg) nogil
    void bindings_radiation_seasonal_lag(int n, double luminosity, double sigma, double emissivity, double gamma,
                                         double albedo, const double *period, const double *distance, double *zeta) nogil
    void bindings_collision_regime(
        const double *mass, const double *radius, const double *Ip, const double *rb, const double *vb,
        const double *Lrot, double Mcb, double min_mfrag, double max_rot,
        int *regime, double *mass_dist, double *Qloss, int *lbelow_min, double *hr_orbit,
    ) nogil
    void bindings_accel_total(const char *integrator, const char *param_file_name, int nmax, int *id, double *acc,
                              double *acb, int *n) nogil
    int bindings_arrow_io_selftest(const char *dirpath, int mode) nogil
    void swiftest_arrow_last_error(char *out_buf, int buf_len) nogil
    void bindings_elliptic_jacobi(int n, const double *u, const double *m, const double *mc, double *sn, double *cn,
                                  double *dn, double *am) nogil
    void bindings_elliptic_integrals(int n, const double *x, const double *y, const double *z, const double *p,
                                     const double *phi, const double *nc, const double *m, const double *mc,
                                     double *rf, double *rj, double *f, double *pi3, double *pic) nogil
    void bindings_rigid_body_free_flow(int n, const double *Ip, double *q, double *omega, const double *dt) nogil
    void bindings_mesh_recoil(int nvert, int nface, const double *vert, const int *face, int nray, int nsun,
                              const double *sun, double *force, double *torque, double *incident, double *view,
                              int *ierr) nogil


def driver(integrator, param_file_name, display_style):
    b_integrator = bytes(integrator, "ascii") + b"\x00"
    b_param_file_name = os.fsencode(param_file_name) + b"\x00"
    b_display_style = bytes(display_style, "ascii") + b"\x00"

    cdef:
        const char* c_integrator = b_integrator
        const char* c_param_file_name = b_param_file_name
        const char* c_display_style = b_display_style

    with _driver_lock:
        with nogil:
            bindings_c_driver(c_integrator, c_param_file_name, c_display_style)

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
        Eccentric anomaly (degrees), for elliptic orbits
    capf : (N,) array of floats
        Hyperbolic anomaly F (dimensionless; it is not an angle), for hyperbolic orbits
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


def h2b(Gmass, rh, vh, double GMcb=0.0, bint return_cb=False):
    """
    Convert heliocentric position and velocity vectors to barycentric coordinates.

    Parameters
    ----------
    Gmass : (N,) array of floats
        Gravitational parameters (or masses) of the bodies. Pass 0.0 (or NaN) for test particles.
        If the central body is included in ``Gmass``, ``rh``, and ``vh`` (with ``rh = 0, vh = 0``),
        leave ``GMcb=0.0``. Otherwise pass the central body's gravitational parameter as ``GMcb``.
    rh : (N, 3) array of floats
        Heliocentric position vectors.
    vh : (N, 3) array of floats
        Heliocentric velocity vectors.
    GMcb : float, default 0.0
        Central body gravitational parameter when the central body is not included in the input arrays.
    return_cb : bool, default False
        If True, also return the central body's barycentric position and velocity vectors ``(rbcb, vbcb)``.

    Returns
    -------
    rb : (N, 3) array of floats
        Barycentric position vectors.
    vb : (N, 3) array of floats
        Barycentric velocity vectors.
    rbcb : (3,) array of floats, optional
        Barycentric position vector of the central body (only returned if ``return_cb=True``).
    vbcb : (3,) array of floats, optional
        Barycentric velocity vector of the central body (only returned if ``return_cb=True``).
    """
    gmass_arr = np.ascontiguousarray(Gmass, dtype=np.float64)
    rh_arr = np.asarray(rh, dtype=np.float64)
    vh_arr = np.asarray(vh, dtype=np.float64)

    if gmass_arr.ndim != 1 or rh_arr.ndim != 2 or vh_arr.ndim != 2 or rh_arr.shape[1] != 3 or vh_arr.shape[1] != 3:
        raise ValueError("Gmass must be 1D (N,) and rh, vh must be 2D (N, 3).")
    if not (gmass_arr.shape[0] == rh_arr.shape[0] == vh_arr.shape[0]):
        raise ValueError("Gmass, rh, and vh must have the same number of bodies.")

    cdef Py_ssize_t nbody_sz = gmass_arr.shape[0]
    if nbody_sz == 0:
        empty_r = np.empty((0, 3), dtype=np.float64)
        empty_v = np.empty((0, 3), dtype=np.float64)
        if return_cb:
            return empty_r, empty_v, np.zeros(3, dtype=np.float64), np.zeros(3, dtype=np.float64)
        return empty_r, empty_v

    cdef int nbody = <int>nbody_sz

    rhx_arr = np.ascontiguousarray(rh_arr[:, 0], dtype=np.float64)
    rhy_arr = np.ascontiguousarray(rh_arr[:, 1], dtype=np.float64)
    rhz_arr = np.ascontiguousarray(rh_arr[:, 2], dtype=np.float64)
    vhx_arr = np.ascontiguousarray(vh_arr[:, 0], dtype=np.float64)
    vhy_arr = np.ascontiguousarray(vh_arr[:, 1], dtype=np.float64)
    vhz_arr = np.ascontiguousarray(vh_arr[:, 2], dtype=np.float64)

    cdef const double[::1] gmass_v = gmass_arr
    cdef const double[::1] rhx_v = rhx_arr
    cdef const double[::1] rhy_v = rhy_arr
    cdef const double[::1] rhz_v = rhz_arr
    cdef const double[::1] vhx_v = vhx_arr
    cdef const double[::1] vhy_v = vhy_arr
    cdef const double[::1] vhz_v = vhz_arr

    _rbcb = np.empty(3, dtype=np.float64)
    _vbcb = np.empty(3, dtype=np.float64)
    _rbx = np.empty(nbody, dtype=np.float64)
    _rby = np.empty(nbody, dtype=np.float64)
    _rbz = np.empty(nbody, dtype=np.float64)
    _vbx = np.empty(nbody, dtype=np.float64)
    _vby = np.empty(nbody, dtype=np.float64)
    _vbz = np.empty(nbody, dtype=np.float64)

    cdef double[::1] rbcb = _rbcb
    cdef double[::1] vbcb = _vbcb
    cdef double[::1] rbx = _rbx
    cdef double[::1] rby = _rby
    cdef double[::1] rbz = _rbz
    cdef double[::1] vbx = _vbx
    cdef double[::1] vby = _vby
    cdef double[::1] vbz = _vbz

    with cython.boundscheck(False), cython.wraparound(False):
        with nogil:
            bindings_coord_h2b(
                nbody, GMcb, &gmass_v[0],
                &rhx_v[0], &rhy_v[0], &rhz_v[0],
                &vhx_v[0], &vhy_v[0], &vhz_v[0],
                &rbcb[0], &vbcb[0],
                &rbx[0], &rby[0], &rbz[0],
                &vbx[0], &vby[0], &vbz[0],
            )

    rb = np.stack((_rbx, _rby, _rbz), axis=1)
    vb = np.stack((_vbx, _vby, _vbz), axis=1)

    if return_cb:
        return rb, vb, _rbcb, _vbcb
    return rb, vb


def drift_kepler(mu, rh, vh, double dt):
    """
    Advance bodies along their two-body (Keplerian) orbits with Swiftest's Kepler solver (the one used in the drift
    step of every integrator).

    Parameters
    ----------
    mu : float or (N,) array of floats
        Gravitational parameter G*(M + m) of each orbit.
    rh : (N, 3) array of floats
        Position vectors relative to the central body.
    vh : (N, 3) array of floats
        Velocity vectors relative to the central body.
    dt : float
        Time to advance; may be negative.

    Returns
    -------
    rh : (N, 3) array of floats
        Advanced position vectors.
    vh : (N, 3) array of floats
        Advanced velocity vectors.
    iflag : (N,) array of ints
        Nonzero where the solver did not converge; that body's state is then returned unchanged.
    """
    rh_arr = np.asarray(rh, dtype=np.float64)
    vh_arr = np.asarray(vh, dtype=np.float64)
    if rh_arr.ndim == 1:
        rh_arr = rh_arr[np.newaxis, :]
    if vh_arr.ndim == 1:
        vh_arr = vh_arr[np.newaxis, :]
    if rh_arr.ndim != 2 or vh_arr.ndim != 2 or rh_arr.shape[1] != 3 or vh_arr.shape != rh_arr.shape:
        raise ValueError("rh and vh must be (N, 3) arrays of the same shape.")
    cdef Py_ssize_t nbody_sz = rh_arr.shape[0]
    mu_arr = np.ascontiguousarray(np.broadcast_to(np.asarray(mu, dtype=np.float64), (nbody_sz,)))

    _rx = np.ascontiguousarray(rh_arr[:, 0], dtype=np.float64).copy()
    _ry = np.ascontiguousarray(rh_arr[:, 1], dtype=np.float64).copy()
    _rz = np.ascontiguousarray(rh_arr[:, 2], dtype=np.float64).copy()
    _vx = np.ascontiguousarray(vh_arr[:, 0], dtype=np.float64).copy()
    _vy = np.ascontiguousarray(vh_arr[:, 1], dtype=np.float64).copy()
    _vz = np.ascontiguousarray(vh_arr[:, 2], dtype=np.float64).copy()
    _iflag = np.zeros(nbody_sz, dtype=np.intc)
    if nbody_sz == 0:
        return np.empty((0, 3)), np.empty((0, 3)), _iflag

    cdef int nbody = <int>nbody_sz
    cdef const double[::1] mu_v = mu_arr
    cdef double[::1] rx = _rx
    cdef double[::1] ry = _ry
    cdef double[::1] rz = _rz
    cdef double[::1] vx = _vx
    cdef double[::1] vy = _vy
    cdef double[::1] vz = _vz
    cdef int[::1] iflag = _iflag

    with nogil:
        bindings_drift_kepler(nbody, &mu_v[0], &rx[0], &ry[0], &rz[0], &vx[0], &vy[0], &vz[0], dt, &iflag[0])

    return np.stack((_rx, _ry, _rz), axis=1), np.stack((_vx, _vy, _vz), axis=1), _iflag


def b2h(rb, vb, rbcb=None, vbcb=None, Py_ssize_t cb_index=0):
    """
    Convert barycentric position and velocity vectors to heliocentric coordinates.

    Parameters
    ----------
    rb : (N, 3) array of floats
        Barycentric position vectors.
    vb : (N, 3) array of floats
        Barycentric velocity vectors.
    rbcb : (3,) array of floats, optional
        Barycentric position vector of the central body. If omitted, ``rb[cb_index]`` is used.
    vbcb : (3,) array of floats, optional
        Barycentric velocity vector of the central body. If omitted, ``vb[cb_index]`` is used.
    cb_index : int, default 0
        Index of the central body in ``rb`` and ``vb`` when ``rbcb``/``vbcb`` are not provided.

    Returns
    -------
    rh : (N, 3) array of floats
        Heliocentric position vectors.
    vh : (N, 3) array of floats
        Heliocentric velocity vectors.
    """
    rb_arr = np.asarray(rb, dtype=np.float64)
    vb_arr = np.asarray(vb, dtype=np.float64)

    if rb_arr.ndim != 2 or vb_arr.ndim != 2 or rb_arr.shape[1] != 3 or vb_arr.shape[1] != 3:
        raise ValueError("rb and vb must be 2D (N, 3) arrays.")
    if rb_arr.shape[0] != vb_arr.shape[0]:
        raise ValueError("rb and vb must have the same number of bodies.")

    cdef Py_ssize_t nbody_sz = rb_arr.shape[0]
    if nbody_sz == 0:
        return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.float64)

    if rbcb is None:
        if cb_index < 0:
            cb_index += nbody_sz
        if cb_index < 0 or cb_index >= nbody_sz:
            raise IndexError(f"cb_index {cb_index} is out of bounds for {nbody_sz} bodies.")
        rbcb_arr = np.ascontiguousarray(rb_arr[cb_index], dtype=np.float64)
    else:
        rbcb_arr = np.ascontiguousarray(rbcb, dtype=np.float64)
        if rbcb_arr.shape != (3,):
            raise ValueError(f"rbcb must have shape (3,), got {rbcb_arr.shape}.")

    if vbcb is None:
        if cb_index < 0:
            cb_index += nbody_sz
        if cb_index < 0 or cb_index >= nbody_sz:
            raise IndexError(f"cb_index {cb_index} is out of bounds for {nbody_sz} bodies.")
        vbcb_arr = np.ascontiguousarray(vb_arr[cb_index], dtype=np.float64)
    else:
        vbcb_arr = np.ascontiguousarray(vbcb, dtype=np.float64)
        if vbcb_arr.shape != (3,):
            raise ValueError(f"vbcb must have shape (3,), got {vbcb_arr.shape}.")

    cdef int nbody = <int>nbody_sz

    rbx_arr = np.ascontiguousarray(rb_arr[:, 0], dtype=np.float64)
    rby_arr = np.ascontiguousarray(rb_arr[:, 1], dtype=np.float64)
    rbz_arr = np.ascontiguousarray(rb_arr[:, 2], dtype=np.float64)
    vbx_arr = np.ascontiguousarray(vb_arr[:, 0], dtype=np.float64)
    vby_arr = np.ascontiguousarray(vb_arr[:, 1], dtype=np.float64)
    vbz_arr = np.ascontiguousarray(vb_arr[:, 2], dtype=np.float64)

    cdef const double[::1] rbcb_v = rbcb_arr
    cdef const double[::1] vbcb_v = vbcb_arr
    cdef const double[::1] rbx_v = rbx_arr
    cdef const double[::1] rby_v = rby_arr
    cdef const double[::1] rbz_v = rbz_arr
    cdef const double[::1] vbx_v = vbx_arr
    cdef const double[::1] vby_v = vby_arr
    cdef const double[::1] vbz_v = vbz_arr

    _rhx = np.empty(nbody, dtype=np.float64)
    _rhy = np.empty(nbody, dtype=np.float64)
    _rhz = np.empty(nbody, dtype=np.float64)
    _vhx = np.empty(nbody, dtype=np.float64)
    _vhy = np.empty(nbody, dtype=np.float64)
    _vhz = np.empty(nbody, dtype=np.float64)

    cdef double[::1] rhx = _rhx
    cdef double[::1] rhy = _rhy
    cdef double[::1] rhz = _rhz
    cdef double[::1] vhx = _vhx
    cdef double[::1] vhy = _vhy
    cdef double[::1] vhz = _vhz

    with cython.boundscheck(False), cython.wraparound(False):
        with nogil:
            bindings_coord_b2h(
                nbody, &rbcb_v[0], &vbcb_v[0],
                &rbx_v[0], &rby_v[0], &rbz_v[0],
                &vbx_v[0], &vby_v[0], &vbz_v[0],
                &rhx[0], &rhy[0], &rhz[0],
                &vhx[0], &vhy[0], &vhz[0],
            )

    rh = np.stack((_rhx, _rhy, _rhz), axis=1)
    vh = np.stack((_vhx, _vhy, _vhz), axis=1)

    return rh, vh


def laplace_coefficient(double alpha, double s, int j, int n):
    """
    Computes the Laplace coefficient b_s^(j)(alpha) and its derivatives using the recursive relations given in Murray & Dermott (1999), including the case where alpha is close to 1 where the G(y) series solution is used (i.e. the solution to problem 6.2).

    Parameters
    ----------
    alpha : float
        The ratio of the semi-major axes of the two bodies (a_inner/a_outer), in 0 <= alpha < 1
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

    Raises
    ------
    ValueError
        If alpha is outside 0 <= alpha < 1 (the series diverges at 1), or n is negative.
    """
    cdef double ans
    if not 0.0 <= alpha < 1.0:
        raise ValueError(f"alpha must be in 0 <= alpha < 1, not {alpha}")
    if n < 0:
        raise ValueError(f"n (the order of the derivative) must not be negative, not {n}")
    with nogil:
        ans = bindings_laplace_coefficient(alpha, s, j, n)
    return ans


def _broadcast_doubles(*values):
    """The arguments as contiguous float64 arrays of one common 1-D shape, and that shape."""
    arrays = np.broadcast_arrays(*(np.asarray(v, dtype=np.float64) for v in values))
    shape = arrays[0].shape
    return [np.ascontiguousarray(a.reshape(-1)) for a in arrays], shape


def radiation_occulted_fraction(alpha_occ, alpha_src, theta):
    """
    Fraction of a uniform source disk hidden by an occulting disk, on a flat sky.

    Parameters
    ----------
    alpha_occ, alpha_src : float or array-like
        Angular radii of the occulting body and of the source, in radians
    theta : float or array-like
        Angular separation of their centres, in radians

    Returns
    -------
    ndarray
        Fraction of the source hidden, between 0 and 1, broadcast over the arguments
    """
    (a, b, t), shape = _broadcast_doubles(alpha_occ, alpha_src, theta)
    cdef int n = <int>a.size
    out = np.empty(n, dtype=np.float64)
    if n == 0:
        return out.reshape(shape)
    cdef const double[::1] a_v = a
    cdef const double[::1] b_v = b
    cdef const double[::1] t_v = t
    cdef double[::1] o_v = out
    with nogil:
        bindings_radiation_occulted_fraction(n, &a_v[0], &b_v[0], &t_v[0], &o_v[0])
    return out.reshape(shape)


def radiation_shadow_coefficient(rho, sin_beta, sin_alpha_src=0.0):
    """
    First Fourier coefficient of the shadow seen from a circular orbit in an occulter's equatorial plane.

    It is the factor of the Yarkovsky-Schach (eclipse) torque that the shadow sets: ``sin(delta/2) / pi`` for a point
    source, with a penumbra for a source disk.

    Parameters
    ----------
    rho : float or array-like
        Occulter radius divided by orbital radius
    sin_beta : float or array-like
        Sine of the source's declination over the orbital plane
    sin_alpha_src : float or array-like, default 0
        Sine of the source's angular radius (0 for a point source)

    Returns
    -------
    ndarray
        The coefficient, broadcast over the arguments
    """
    (q, sb, sa), shape = _broadcast_doubles(rho, sin_beta, sin_alpha_src)
    cdef int n = <int>q.size
    out = np.empty(n, dtype=np.float64)
    if n == 0:
        return out.reshape(shape)
    cdef const double[::1] q_v = q
    cdef const double[::1] sb_v = sb
    cdef const double[::1] sa_v = sa
    cdef double[::1] o_v = out
    with nogil:
        bindings_radiation_shadow_coefficient(n, &q_v[0], &sb_v[0], &sa_v[0], &o_v[0])
    return out.reshape(shape)


def radiation_eclipse_factor(rho, sin_beta, sin_alpha_src=0.0):
    """
    The geometric factor of the Yarkovsky-Schach (eclipse) torque on a circular orbit in an occulter's equatorial plane.

    It is the shadow coefficient (:func:`radiation_shadow_coefficient`) times ``cos(beta)``, the projection of the
    direction to the source onto the orbital plane: ``c1 sin(theta_0)`` of Vokrouhlicky et al. (2007), Eq. 51, the
    average over one orbit around the planet. For a point source it is ``sqrt(max(rho**2 - sin_beta**2, 0)) / pi``. The
    solver's torque uses it, and follows the source over the planet's year step by step rather than averaging over it
    as the paper's Eq. 53 does; the Fortran ``swiftest_radiation_eclipse_factor`` explains why the factor is still
    there.

    Parameters
    ----------
    rho : float or array-like
        Occulter radius divided by orbital radius
    sin_beta : float or array-like
        Sine of the source's declination over the orbital plane
    sin_alpha_src : float or array-like, default 0
        Sine of the source's angular radius (0 for a point source)

    Returns
    -------
    ndarray
        The factor, broadcast over the arguments
    """
    (q, sb, sa), shape = _broadcast_doubles(rho, sin_beta, sin_alpha_src)
    cdef int n = <int>q.size
    out = np.empty(n, dtype=np.float64)
    if n == 0:
        return out.reshape(shape)
    cdef const double[::1] q_v = q
    cdef const double[::1] sb_v = sb
    cdef const double[::1] sa_v = sa
    cdef double[::1] o_v = out
    with nogil:
        bindings_radiation_eclipse_factor(n, &q_v[0], &sb_v[0], &sa_v[0], &o_v[0])
    return out.reshape(shape)


def radiation_shadow_orbit_average(rho, sin_eps):
    """
    Average of ``sin(delta/2)``, the shadow half-width seen from a circular orbit in an occulter's equatorial plane, over a
    circular orbit of the occulter around a point source.

    Parameters
    ----------
    rho : float or array-like
        Occulter radius divided by orbital radius
    sin_eps : float or array-like
        Sine of the occulter's obliquity

    Returns
    -------
    ndarray
        The average, broadcast over the arguments
    """
    (q, se), shape = _broadcast_doubles(rho, sin_eps)
    cdef int n = <int>q.size
    out = np.empty(n, dtype=np.float64)
    if n == 0:
        return out.reshape(shape)
    cdef const double[::1] q_v = q
    cdef const double[::1] se_v = se
    cdef double[::1] o_v = out
    with nogil:
        bindings_radiation_shadow_orbit_average(n, &q_v[0], &se_v[0], &o_v[0])
    return out.reshape(shape)


def radiation_seasonal_lag(double luminosity, double sigma, double emissivity, double gamma, double albedo, period,
                           distance):
    """
    Thermal lag angle of a body heated with a period, at a distance from a source (Veras et al. 2015, Eqs. 19-20).

    All quantities are in one system of units, ``sigma`` being the Stefan-Boltzmann constant in it.

    Parameters
    ----------
    luminosity : float
        Luminosity of the source
    sigma : float
        Stefan-Boltzmann constant
    emissivity, gamma, albedo : float
        Emissivity, thermal inertia, and Bond albedo of the body
    period, distance : float or array-like
        Period of the heating cycle, and distance from the source

    Returns
    -------
    ndarray
        Lag angle in radians, broadcast over ``period`` and ``distance``
    """
    (p, d), shape = _broadcast_doubles(period, distance)
    cdef int n = <int>p.size
    out = np.empty(n, dtype=np.float64)
    if n == 0:
        return out.reshape(shape)
    cdef const double[::1] p_v = p
    cdef const double[::1] d_v = d
    cdef double[::1] o_v = out
    with nogil:
        bindings_radiation_seasonal_lag(n, luminosity, sigma, emissivity, gamma, albedo, &p_v[0], &d_v[0], &o_v[0])
    return out.reshape(shape)


def ext_pert_tidal(double GM, rpert, rbody):
    """
    Acceleration of bodies relative to a central body caused by an external perturber, as the nested simulations of
    :meth:`swiftest.Simulation.add_external_perturbers` compute it: the difference between the perturber's pull on each
    body and on the central body, in a form that keeps full precision for distant perturbers.

    Parameters
    ----------
    GM : float
        G*mass of the perturber
    rpert : (3,) array of floats
        Position of the perturber relative to the central body
    rbody : (N,3) array of floats
        Positions of the bodies relative to the central body

    Returns
    -------
    acc : (N,3) array of floats
        Accelerations of the bodies
    """
    rp = np.ascontiguousarray(rpert, dtype=np.float64).reshape(3)
    rb = np.ascontiguousarray(np.atleast_2d(rbody), dtype=np.float64)
    if rb.ndim != 2 or rb.shape[1] != 3:
        raise ValueError("rbody must have shape (N, 3)")
    cdef int n = <int>rb.shape[0]
    _acc = np.empty((n, 3), dtype=np.float64)
    if n == 0:
        return _acc
    cdef const double[::1] rp_v = rp
    cdef const double[:, ::1] rb_v = rb
    cdef double[:, ::1] acc_v = _acc
    with nogil:
        bindings_ext_pert_tidal(n, GM, &rp_v[0], &rb_v[0, 0], &acc_v[0, 0])
    return _acc



def accel_total(integrator, param_file_name, int nmax):
    """
    Total acceleration of every body at the initial time of a run, as an integrator that integrates the equations of
    motion directly would compute it (the Fortran ``accel_total`` of the system). The run is set up from its parameter
    file as the driver does, in the parameter file's directory, so the files it names are found there.

    Parameters
    ----------
    integrator : str
        Integrator name
    param_file_name : str or path-like
        Parameter file, absolute or relative to the current working directory
    nmax : int
        Most bodies the run can hold (massive bodies and test particles)

    Returns
    -------
    id : (N,) array of ints
        Id of each body: the massive bodies, then the test particles
    acc : (N,3) array of floats
        Acceleration of each body relative to the central body
    acb : (3,) array of floats
        Acceleration of the central body relative to the barycenter
    """
    param_path = os.path.abspath(os.fspath(param_file_name))
    b_integrator = bytes(integrator, "ascii") + b"\x00"
    b_param_file_name = os.fsencode(os.path.basename(param_path)) + b"\x00"
    cdef const char* c_integrator = b_integrator
    cdef const char* c_param_file_name = b_param_file_name
    _id = np.zeros(nmax, dtype=np.intc)
    _acc = np.zeros((nmax, 3), dtype=np.float64)
    _acb = np.zeros(3, dtype=np.float64)
    cdef int[::1] id_v = _id
    cdef double[:, ::1] acc_v = _acc
    cdef double[::1] acb_v = _acb
    cdef int n = 0
    with _driver_lock:
        cwd = os.getcwd()
        os.chdir(os.path.dirname(param_path))
        try:
            with nogil:
                bindings_accel_total(c_integrator, c_param_file_name, nmax, &id_v[0], &acc_v[0, 0], &acb_v[0], &n)
        finally:
            os.chdir(cwd)
    if n < 0:
        raise ValueError("nmax is smaller than the number of bodies")
    return _id[:n], _acc[:n], _acb


COLLISION_REGIME_NAMES = {
    1: "Merge",
    2: "Disruption",
    3: "Supercatastrophic",
    4: "Graze and Merge",
    5: "Hit and Run",
}


def collision_regime(mass, radius, rb, vb, Ip=None, Lrot=None, double Mcb=1.98840987e30, double min_mfrag=0.0,
                     double max_rot=7.108e-4 * 180.0 / np.pi):
    """
    Determines the outcome regime of a collision between two bodies using the same Fortran code that Swiftest uses during a
    run (Leinhardt & Stewart 2012 for projectile to target mass ratios at or above 1:500, Hyodo & Genda 2020 below that).
    Where Leinhardt & Stewart give a merger or a hit and run, the classifier of Cambioni et al. (2019) chooses between them.

    All quantities are in SI units. The bodies may be given in either order: the more massive one is the target.

    Parameters
    ----------
    mass : array_like, shape (2,)
        Masses of the two bodies (kg).
    radius : array_like, shape (2,)
        Radii of the two bodies (m).
    rb : array_like, shape (2, 3)
        Barycentric position vectors of the two bodies (m).
    vb : array_like, shape (2, 3)
        Barycentric velocity vectors of the two bodies (m/s).
    Ip : array_like, shape (2, 3), optional
        Principal moments of inertia, in units of mass * radius**2. Default 0.4 (uniform spheres).
    Lrot : array_like, shape (2, 3), optional
        Spin angular momenta of the two bodies (kg m**2 rad/s). Used for the spin of a merged body, which is checked
        against ``max_rot``, and for the energy lost in a merger. Default: no spin.
    Mcb : float, optional
        Mass of the central body (kg). Default: one solar mass.
    min_mfrag : float, optional
        Minimum fragment mass (kg). Default 0.
    max_rot : float, optional
        Maximum rotation rate of a merged body (deg/s). Default: the cohesionless limit of Holsapple (2007).

    Returns
    -------
    dict
        ``regime`` (int code), ``regime_name``, ``mass_dist`` (largest remnant, second largest remnant, remainder; kg),
        ``Qloss`` (energy lost in the collision; J), ``below_min`` (True if a body is below ``min_mfrag``, forcing a
        merger), and ``hr_orbit``: the relative orbit of the two bodies if they leave as a hit and run, from the model of
        Cambioni et al. (2019). It holds the specific orbital energy in units of half the square of the mutual escape
        speed, the impact parameter (the sine of the angle between the relative velocity and the line of centers at
        contact), and the shift of the pericenter in radians. It is all zeros when no orbit was
        predicted (projectile to target mass ratios below 1:500).
    """
    cdef double[::1] c_mass = np.ascontiguousarray(mass, dtype=np.float64).ravel()
    cdef double[::1] c_radius = np.ascontiguousarray(radius, dtype=np.float64).ravel()
    rb_arr = np.ascontiguousarray(rb, dtype=np.float64).reshape(2, 3)
    vb_arr = np.ascontiguousarray(vb, dtype=np.float64).reshape(2, 3)
    if Ip is None:
        Ip_arr = np.full((2, 3), 0.4)
    else:
        Ip_arr = np.ascontiguousarray(Ip, dtype=np.float64).reshape(2, 3)
    if Lrot is None:
        Lrot_arr = np.zeros((2, 3))
    else:
        Lrot_arr = np.ascontiguousarray(Lrot, dtype=np.float64).reshape(2, 3)
    if c_mass.shape[0] != 2 or c_radius.shape[0] != 2:
        raise ValueError("mass and radius must each have two elements")
    # A C-ordered (2, 3) array has the same memory layout as a Fortran (3, 2) array
    cdef double[::1] c_Ip = Ip_arr.ravel()
    cdef double[::1] c_rb = rb_arr.ravel()
    cdef double[::1] c_vb = vb_arr.ravel()
    cdef double[::1] c_Lrot = Lrot_arr.ravel()
    cdef double[::1] c_mass_dist = np.zeros(3, dtype=np.float64)
    cdef int regime = 0
    cdef int lbelow_min = 0
    cdef double Qloss = 0.0
    cdef double[::1] c_hr_orbit = np.zeros(3, dtype=np.float64)
    with nogil:
        bindings_collision_regime(&c_mass[0], &c_radius[0], &c_Ip[0], &c_rb[0], &c_vb[0], &c_Lrot[0], Mcb, min_mfrag,
                                  max_rot, &regime, &c_mass_dist[0], &Qloss, &lbelow_min, &c_hr_orbit[0])
    return {
        "regime": int(regime),
        "regime_name": COLLISION_REGIME_NAMES.get(int(regime), "Unknown"),
        "mass_dist": np.asarray(c_mass_dist).copy(),
        "Qloss": float(Qloss),
        "below_min": bool(lbelow_min),
        "hr_orbit": np.asarray(c_hr_orbit).copy(),
    }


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


def elliptic_jacobi(u, m, mc=None):
    """
    Jacobi elliptic functions and the amplitude, as computed by the solver.

    Parameters
    ----------
    u : float or array-like
        Argument
    m : float or array-like
        Parameter k**2, in 0 <= m < 1
    mc : float or array-like, optional
        Complementary parameter 1 - m, for full precision near m = 1. Default 1 - m.

    Returns
    -------
    tuple of ndarray
        sn, cn, dn and am, broadcast over the arguments
    """
    if mc is None:
        mc = 1.0 - np.asarray(m, dtype=np.float64)
    (uu, mm, cc), shape = _broadcast_doubles(u, m, mc)
    cdef int n = <int>uu.size
    out = [np.empty(n, dtype=np.float64) for _ in range(4)]
    if n == 0:
        return tuple(o.reshape(shape) for o in out)
    cdef const double[::1] u_v = uu
    cdef const double[::1] m_v = mm
    cdef const double[::1] c_v = cc
    cdef double[::1] sn_v = out[0]
    cdef double[::1] cn_v = out[1]
    cdef double[::1] dn_v = out[2]
    cdef double[::1] am_v = out[3]
    with nogil:
        bindings_elliptic_jacobi(n, &u_v[0], &m_v[0], &c_v[0], &sn_v[0], &cn_v[0], &dn_v[0], &am_v[0])
    return tuple(o.reshape(shape) for o in out)


def elliptic_integrals(x, y, z, p, phi, nc, m, mc=None):
    """
    The solver's elliptic integrals, element by element.

    Parameters
    ----------
    x, y, z, p : float or array-like
        Arguments of Carlson's R_F(x, y, z) and R_J(x, y, z, p)
    phi : float or array-like
        Amplitude of the Legendre forms, |phi| <= pi/2
    nc : float or array-like
        Characteristic n < 1 of the integral of the third kind
    m : float or array-like
        Parameter k**2
    mc : float or array-like, optional
        Complementary parameter 1 - m. Default 1 - m.

    Returns
    -------
    tuple of ndarray
        R_F, R_J, F(phi | m), Pi(phi, n | m) and the complete Pi(n | m)
    """
    if mc is None:
        mc = 1.0 - np.asarray(m, dtype=np.float64)
    (xx, yy, zz, pp, ph, nn, mm, cc), shape = _broadcast_doubles(x, y, z, p, phi, nc, m, mc)
    cdef int n = <int>xx.size
    out = [np.empty(n, dtype=np.float64) for _ in range(5)]
    if n == 0:
        return tuple(o.reshape(shape) for o in out)
    cdef const double[::1] x_v = xx
    cdef const double[::1] y_v = yy
    cdef const double[::1] z_v = zz
    cdef const double[::1] p_v = pp
    cdef const double[::1] ph_v = ph
    cdef const double[::1] n_v = nn
    cdef const double[::1] m_v = mm
    cdef const double[::1] c_v = cc
    cdef double[::1] o0 = out[0]
    cdef double[::1] o1 = out[1]
    cdef double[::1] o2 = out[2]
    cdef double[::1] o3 = out[3]
    cdef double[::1] o4 = out[4]
    with nogil:
        bindings_elliptic_integrals(n, &x_v[0], &y_v[0], &z_v[0], &p_v[0], &ph_v[0], &n_v[0], &m_v[0], &c_v[0],
                                    &o0[0], &o1[0], &o2[0], &o3[0], &o4[0])
    return tuple(o.reshape(shape) for o in out)


def rigid_body_free_flow(Ip, q, omega, dt):
    """
    Advance torque-free rigid bodies exactly, as the solver's free-rotation step does.

    Parameters
    ----------
    Ip : array-like, shape (3,) or (n, 3)
        Principal moments of inertia (only their ratios matter)
    q : array-like, shape (4,) or (n, 4)
        Unit attitude quaternions (q0, q1, q2, q3) taking body-frame vectors to the inertial frame
    omega : array-like, shape (3,) or (n, 3)
        Angular velocities in the body frame
    dt : float or array-like, shape (n,)
        Time steps

    Returns
    -------
    tuple of ndarray
        The quaternions and body-frame angular velocities after dt, with the input shapes
    """
    q_in = np.asarray(q, dtype=np.float64)
    single = q_in.ndim == 1
    qq = np.ascontiguousarray(np.atleast_2d(q_in).copy())
    nb = qq.shape[0]
    ii = np.ascontiguousarray(np.broadcast_to(np.asarray(Ip, dtype=np.float64), (nb, 3)))
    ww = np.ascontiguousarray(np.broadcast_to(np.asarray(omega, dtype=np.float64), (nb, 3)).copy())
    tt = np.ascontiguousarray(np.broadcast_to(np.asarray(dt, dtype=np.float64), (nb,)))
    if qq.shape[1] != 4:
        raise ValueError("q must have 4 components")
    cdef int n = <int>nb
    if n == 0:
        return qq, ww
    cdef const double[:, ::1] i_v = ii
    cdef double[:, ::1] q_v = qq
    cdef double[:, ::1] w_v = ww
    cdef const double[::1] t_v = tt
    with nogil:
        bindings_rigid_body_free_flow(n, &i_v[0, 0], &q_v[0, 0], &w_v[0, 0], &t_v[0])
    if single:
        return qq[0], ww[0]
    return qq, ww


def mesh_recoil(vertices, faces, sun, rays=256):
    """
    Photon forces and torques on a closed mesh without thermal inertia, as the solver's facet radiation applies them.

    Each result covers the choices NONE, SHADOW, RECAPTURE and HEATING of ``facet_self_interaction``, in that order, which
    share their shadow rays.

    Parameters
    ----------
    vertices : array-like, shape (nvert, 3)
        Vertices about the center of mass
    faces : array-like of int, shape (nface, 3)
        Vertices of each face, counted from 0, counter-clockwise seen from outside
    sun : array-like, shape (n, 3)
        Vectors from the body toward the source in the mesh frame
    rays : int
        Rays traced from each face for the view factors

    Returns
    -------
    force, torque : ndarray, shape (n, 4, 3)
        Recoil of the light that leaves, diffuse, for each choice, per F / c with F the flux of the source
    incident_force, incident_torque : ndarray, shape (n, 2, 3)
        The same of the light that lands, without and with shadows
    view : ndarray, shape (nface,)
        Fraction of the light leaving each face that lands on the others
    """
    vv = np.ascontiguousarray(vertices, dtype=np.float64)
    ff = np.ascontiguousarray(faces, dtype=np.intc)
    ss = np.array(sun, dtype=np.float64, ndmin=2, order="C")
    if vv.ndim != 2 or vv.shape[1] != 3 or ff.ndim != 2 or ff.shape[1] != 3 or ss.ndim != 2 or ss.shape[1] != 3:
        raise ValueError("vertices, faces and sun must have three columns")
    if int(rays) != rays or rays < 1:
        raise ValueError("rays must be a whole number of at least 1")
    length = np.linalg.norm(ss, axis=1, keepdims=True)
    if not np.isfinite(ss).all() or np.any(length == 0.0):
        raise ValueError("The directions of the source must be finite and not zero")
    ss /= length
    if vv.shape[0] == 0 or ff.shape[0] == 0 or ss.shape[0] == 0:
        raise ValueError("vertices, faces and sun must not be empty")
    cdef int nv = <int>vv.shape[0], nf = <int>ff.shape[0], ns = <int>ss.shape[0], nr = <int>rays, ierr = 0
    force = np.empty((ns, 4, 3))
    torque = np.empty((ns, 4, 3))
    incident = np.empty((ns, 2, 6))
    view = np.empty(nf)
    cdef const double[:, ::1] v_v = vv
    cdef const int[:, ::1] f_v = ff
    cdef const double[:, ::1] s_v = ss
    cdef double[:, :, ::1] fo_v = force
    cdef double[:, :, ::1] to_v = torque
    cdef double[:, :, ::1] in_v = incident
    cdef double[::1] vi_v = view
    with nogil:
        bindings_mesh_recoil(nv, nf, &v_v[0, 0], &f_v[0, 0], nr, ns, &s_v[0, 0], &fo_v[0, 0, 0], &to_v[0, 0, 0],
                             &in_v[0, 0, 0], &vi_v[0], &ierr)
    if ierr != 0:
        raise ValueError("The mesh must be closed and wound counter-clockwise seen from outside, without degenerate faces")
    return force, torque, incident[:, :, :3].copy(), incident[:, :, 3:].copy(), view
