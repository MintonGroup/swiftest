extern void bindings_c_driver(const char *integrator, const char *param_file_name, const char *display_style);
extern void bindings_orbel_el2xv(int nbody, const double *mu, const double *a, const double *e, const double *inc, const double *capom, const double *omega, const double *capm, double *rx, double *ry, double *rz, double *vx, double *vy, double *vz);
extern void bindings_orbel_xv2el(int nbody, const double *mu, const double *rx, const double *ry, const double *rz, const double *vx, const double *vy, const double *vz, double *a, double *e, double *inc, double *capom, double *omega, double *capm, double *varpi, double *lam, double *f, double *cape, double *capf);
extern void bindings_coord_h2b(int nbody, double GMcb, const double *Gmass, const double *rhx, const double *rhy, const double *rhz, const double *vhx, const double *vhy, const double *vhz, double *rbcb, double *vbcb, double *rbx, double *rby, double *rbz, double *vbx, double *vby, double *vbz);
extern void bindings_coord_b2h(int nbody, const double *rbcb, const double *vbcb, const double *rbx, const double *rby, const double *rbz, const double *vbx, const double *vby, const double *vbz, double *rhx, double *rhy, double *rhz, double *vhx, double *vhy, double *vhz);
extern void bindings_drift_kepler(int nbody, const double *mu, double *rx, double *ry, double *rz, double *vx, double *vy, double *vz, double dt, int *iflag);
double bindings_laplace_coefficient(double alpha, double s, int j, int n);
void bindings_ext_pert_tidal(int n, double GM, const double *rpert, const double *rbody, double *acc);
void bindings_radiation_occulted_fraction(int n, const double *alpha_occ, const double *alpha_src, const double *theta,
    double *frac);
void bindings_radiation_shadow_coefficient(int n, const double *rho, const double *sin_beta, const double *sin_alpha_src,
    double *c1);
void bindings_radiation_eclipse_factor(int n, const double *rho, const double *sin_beta, const double *sin_alpha_src,
    double *f);
void bindings_radiation_shadow_orbit_average(int n, const double *rho, const double *sin_eps, double *avg);
void bindings_radiation_seasonal_lag(int n, double luminosity, double sigma, double emissivity, double gamma,
    double albedo, const double *period, const double *distance, double *zeta);
void bindings_collision_regime(const double *mass, const double *radius, const double *Ip, const double *rb,
    const double *vb, const double *Lrot, double Mcb, double min_mfrag, double max_rot, int *regime, double *mass_dist,
    double *Qloss, int *lbelow_min, double *hr_orbit);
void bindings_accel_total(const char *integrator, const char *param_file_name, int nmax, int *id, double *acc,
    double *acb, int *n);
int bindings_arrow_io_selftest(const char *dirpath, int mode);
void swiftest_arrow_last_error(char *out_buf, int buf_len);
void bindings_elliptic_jacobi(int n, const double *u, const double *m, const double *mc, double *sn, double *cn,
    double *dn, double *am);
void bindings_elliptic_integrals(int n, const double *x, const double *y, const double *z, const double *p,
    const double *phi, const double *nc, const double *m, const double *mc, double *rf, double *rj, double *f,
    double *pi3, double *pic);
void bindings_rigid_body_free_flow(int n, const double *Ip, double *q, double *omega, const double *dt);
void bindings_mesh_recoil(int nvert, int nface, const double *vert, const int *face, int nray, int nsun, const double *sun,
    double *force, double *torque, double *incident, double *view, int *ierr);
