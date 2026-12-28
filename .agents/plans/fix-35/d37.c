#include <stdio.h>
#include <string.h>
#include "api.h"
int main(void) {
  double bb[] = {1e5, 1e6, 1e7};
  for (int k = 0; k < 3; k++) {
    double b3 = bb[k];
    double A[9] = {1, 0, 0, 4, 1, 0, 8, 4, 1};
    double bu[6] = {1, DAQP_INF, b3, 5, 25, b3};
    double bl[6] = {0, 0, 0, -DAQP_INF, -DAQP_INF, -DAQP_INF};
    double H[9] = {0, 0, 0, 0, 1, 0, 0, 0, 0};
    double f[3] = {-4, -2, -1}, x[3], lam[6];
    int sense[6] = {16, 0, 0, 0, 0, 0};
    DAQPProblem qp = {3, 6, 3, H, f, A, bu, bl, sense, NULL, 0, 0};
    DAQPResult res; memset(&res, 0, sizeof res); res.x = x; res.lam = lam;
    fprintf(stderr, "=== b3 = %g\n", b3);
    daqp_quadprog(&res, &qp, NULL);
    printf("b3=%g flag %d x = (%.6g, %.6g, %.10g)\n", b3, res.exitflag, x[0], x[1], x[2]);
  }
  return 0;
}
