/*
 * Regression test for issue #128: the beam spot at a correlation, a size or a divergence of exactly 0.
 *
 * Sample_particle draws a proton's position and angle from a 2x2 covariance matrix, which diagonalize splits into its
 * eigenvalues and eigenvectors. A correlation of 0 (the beam's waist at the nozzle exit) gave 0/0, and every proton
 * started at NaN: an empty dose, with exit code 0.
 *
 * 1. diagonalize: T B T' gives the matrix back, and T is orthonormal, over sizes, divergences and correlations.
 * 2. Drawn positions and angles have the size, divergence and correlation that were asked for.
 * 3. The beam model's reader refuses a correlation outside -1 to 1, unless that Gaussian has weight 0.
 *
 * Built by `make test_beam_spot`. Run it from the repository root: it reads BDL/.
 */
#include "include/compute_beam_model.h"
#include "include/data_beam_model.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void fail(const char *what, double s, double d, double r, double got, double expected) {
  printf("FAIL: %s, size %g, divergence %g, correlation %g: %g, expected %g\n", what, s, d, r, got, expected);
  failures++;
}

static void covariance(double A[2][2], double s, double d, double r) {
  A[0][0] = s * s;
  A[1][1] = d * d;
  A[0][1] = A[1][0] = r * s * d;
}

static const double SIZES[] = {0, 1e-3, 1, 3, 40}, DIVERGENCES[] = {0, 1e-6, 0.004, 1, 3},
                    CORRELATIONS[] = {-1, -0.99, -0.2, -1e-9, 0, 1e-9, 0.001, 0.5, 1};
#define COUNT(a) ((int)(sizeof(a) / sizeof((a)[0])))

static void test_diagonalize(double s, double d, double r) {
  double A[2][2], B[2], T[2][2];
  covariance(A, s, d, r);
  diagonalize(A, B, T);
  if (!(B[0] >= B[1] && B[1] >= 0)) fail("eigenvalues, largest first and not negative", s, d, r, B[1], 0);
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      double back = T[i][0] * B[0] * T[j][0] + T[i][1] * B[1] * T[j][1], unit = T[0][i] * T[0][j] + T[1][i] * T[1][j];
      // One part in 1e9 of the element's own size. If the size or the divergence is 0, only the matrix's rounding is left.
      double limit = s > 0 && d > 0 ? 1e-9 * sqrt(A[i][i] * A[j][j]) : 1e-15 * (A[0][0] + A[1][1]);
      if (!(fabs(back - A[i][j]) <= limit)) fail("the matrix given back", s, d, r, back, A[i][j]);
      if (!(fabs(unit - (i == j)) < 1e-12)) fail("orthonormal eigenvectors", s, d, r, unit, i == j);
    }
  }
}

static void test_draws(VSLStreamStatePtr stream, double s, double d, double r) {
  enum { N = 200000 };
  double A[2][2], B[2], T[2][2], x[2], xx = 0, tt = 0, xt = 0;
  covariance(A, s, d, r);
  diagonalize(A, B, T);
  B[0] = sqrt(B[0]);
  B[1] = sqrt(B[1]);
  for (int i = 0; i < N; i++) {
    deviates(T, B, x, stream);
    xx += x[0] * x[0];
    tt += x[1] * x[1];
    xt += x[0] * x[1];
  }
  // The standard error of a standard deviation is 0.16% here, and of a correlation at most 0.0023: allow six of them.
  double size = sqrt(xx / N), divergence = sqrt(tt / N);
  double rounding = 1e-15 * (s + d);
  if (!(fabs(size - s) <= 0.01 * s + rounding)) fail("size drawn", s, d, r, size, s);
  if (!(fabs(divergence - d) <= 0.01 * d + rounding)) fail("divergence drawn", s, d, r, divergence, d);
  if (s > 0 && d > 0) {
    double correlation = xt / sqrt(xx * tt);
    if (!(fabs(correlation - r) < 0.0135)) fail("correlation drawn", s, d, r, correlation, r);
  }
}

// Copy the sample beam model with one field (counted from 1) of its first energy replaced, and read it. Returns 1 if refused.
static int refused(int field, const char *value, const char *weight2) {
  char name[] = "/tmp/test_beam_spot_XXXXXX", line[1000];
  int handle = mkstemp(name);
  FILE *in = fopen("BDL/BDL_default_DN.txt", "r"), *out = handle < 0 ? NULL : fdopen(handle, "w");
  if (in == NULL || out == NULL) { printf("FAIL: cannot copy the sample beam model\n"); exit(1); }
  int table = 0;
  while (fgets(line, sizeof line, in)) {
    if (table == 1) {
      int column = 0;
      for (char *t = strtok(line, " \t\r\n"); t != NULL; t = strtok(NULL, " \t\r\n")) {
        column++;
        fprintf(out, "%s ", column == field ? value : column == 12 && weight2 ? weight2 : t);
      }
      fprintf(out, "\n");
    } else {
      fputs(line, out);
    }
    if (table == 1 || strstr(line, "NominalEnergy")) table++;
  }
  fclose(in);
  fclose(out);
  machine_parameters machine;
  memset(&machine, 0, sizeof machine);  // a refused file leaves some lists unset
  int result = read_machine_parameters(name, &machine);
  remove(name);
  Free_Machine_Parameters(&machine);
  return result != 0;
}

static void check_refusal(int field, const char *value, const char *weight2, int expected) {
  if (refused(field, value, weight2) != expected) {
    printf("FAIL: correlation %s in column %d%s should be %s\n", value, field, weight2 ? ", weight 0" : "", expected ? "refused" : "accepted");
    failures++;
  }
}

int main(void) {
  for (int i = 0; i < COUNT(SIZES); i++)
    for (int j = 0; j < COUNT(DIVERGENCES); j++)
      for (int k = 0; k < COUNT(CORRELATIONS); k++) test_diagonalize(SIZES[i], DIVERGENCES[j], CORRELATIONS[k]);

  pcg32_random_t stream;
  pcg32_srandom_r(&stream, 128u, 0u);
  const double drawn[][3] = {{3, 0.004, 0}, {3, 0.004, -0.2}, {3, 0.004, 1}, {3, 0, 0}, {0, 0.004, 0}, {2, 2, 0}, {1, 3, 0}, {3, 1e-6, 0.001}};
  for (int i = 0; i < COUNT(drawn); i++) test_draws(&stream, drawn[i][0], drawn[i][1], drawn[i][2]);

  const int columns[] = {8, 11, 15, 18};
  for (int i = 0; i < COUNT(columns); i++) {
    check_refusal(columns[i], "0", NULL, 0);
    check_refusal(columns[i], "1", NULL, 0);
    check_refusal(columns[i], "-1", NULL, 0);
    check_refusal(columns[i], "1.01", NULL, 1);
    check_refusal(columns[i], "-1.01", NULL, 1);
  }
  check_refusal(15, "7", "0", 0);

  printf(failures ? "%d failures\n" : "The beam spot is right at a correlation, a size and a divergence of 0.\n", failures);
  return failures != 0;
}
