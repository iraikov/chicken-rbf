
void daxpy ( int n, double da, double dx[], int incx, double dy[], int incy );
double ddot ( int n, double dx[], int incx, double dy[], int incy );
double dnrm2 ( int n, double x[], int incx );
void drot ( int n, double x[], int incx, double y[], int incy, double c,
  double s );
void drotg ( double *sa, double *sb, double *c, double *s );
void dscal ( int n, double sa, double x[], int incx );
int dsvdc ( double a[], int lda, int m, int n, double s[], double e[], 
  double u[], int ldu, double v[], int ldv, double work[], int job );
void dswap ( int n, double x[], int incx, double y[], int incy );
double *r8mat_solve_svd ( int m, int n, double a[], double b[], int *info );
extern "C" {
  typedef void rbf_basis_fn ( int n, double r[], double r0, double v[] );
  void phi1 ( int n, double r[], double r0, double v[] );
  void phi2 ( int n, double r[], double r0, double v[] );
  void phi3 ( int n, double r[], double r0, double v[] );
  void phi4 ( int n, double r[], double r0, double v[] );
  void rbf_interp_nd ( int m, int nd, double xd[], double r0, 
                       rbf_basis_fn *phi, double w[], 
                       int ni, double xi[], double fi[] );
  int rbf_weight ( int m, int nd, double xd[], double r0, 
                   rbf_basis_fn *phi, 
                   double fd[], double w[] );
}
