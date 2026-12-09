extern void bindings_c_driver(const char *integrator, const char *param_file_name, const char *display_style);
extern void bindings_orbel_el2xv(int nbody, const double *mu, const double *a, const double *e, const double *inc, const double *capom, const double *omega, const double *capm, double *rx, double *ry, double *rz, double *vx, double *vy, double *vz);
extern void bindings_orbel_xv2el(int nbody, const double *mu, const double *rx, const double *ry, const double *rz, const double *vx, const double *vy, const double *vz, double *a, double *e, double *inc, double *capom, double *omega, double *capm, double *varpi, double *lam, double *f, double *cape, double *capf);
double bindings_laplace_coefficient(double alpha, double s, int j, int n);
int bindings_arrow_io_selftest(const char *dirpath, int mode);
void swiftest_arrow_last_error(char *out_buf, int buf_len);
