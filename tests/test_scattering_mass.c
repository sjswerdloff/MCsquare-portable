/*
 * Regression test for issue #136: multiple scattering used the proton's mass for every particle.
 *
 * The standard deviation of the scattering angle is proportional to charge / (beta p c), and beta p c is
 * beta^2 gamma m c^2 with the particle's own mass. Particles with the same energy per nucleon have the same beta and
 * gamma, so there the expected ratios to a proton are simply charge / mass number: 1/2 for a deuteron, 2/4 for an alpha.
 *
 * Built by `make test_scattering_mass`.
 */
#include "include/compute_EM_interaction.h"
#include "include/define.h"
#include "include/struct.h"
#include <math.h>
#include <stdio.h>

int main(void) {
  const double per_nucleon = 50.0;  // MeV
  const double charge[3] = {1, 1, 2}, mass[3] = {1, 2, 4}, expected[3] = {1.0, 0.5, 0.5};
  const char *name[3] = {"proton", "deuteron", "alpha"};
  const enum Hadron_type type[3] = {Proton, Deuteron, Alpha};
  Hadron h;
  Init_particles(&h);
  ALIGNED_(64) VAR_COMPUTE step[VLENGTH], X0[VLENGTH], sigma[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
    int k = i % 3;
    h.v_type[i] = type[k]; h.v_charge[i] = charge[k]; h.v_mass[i] = mass[k]; h.v_M[i] = 1;
    h.v_T[i] = per_nucleon * mass[k] * UMeV;
    step[i] = 0.1; X0[i] = 36.0;
  }
  Update_Hadron(&h);
  Compute_MS_Fippel(&h, step, X0, sigma);

  // The proton by hand, so that the ratios below stand on a right value: beta and gamma from its energy.
  double gamma = 1 + per_nucleon * UMeV / MC2_PRO, beta2 = 1 - 1 / (gamma * gamma);
  double proton = CONST_MS_Fippel * UMeV / (beta2 * gamma * MC2_PRO) * sqrt(0.1 / 36.0);
  int failures = 0;
  for (int i = 0; i < VLENGTH; i++) {
    int k = i % 3;
    double ratio = sigma[i] / proton;
    if (i < 3) printf("%s, %g MeV per nucleon: %.4f of the proton's angle, expected %.4f\n", name[k], per_nucleon, ratio, expected[k]);
    if (!(fabs(ratio - expected[k]) < 1e-4)) failures++;
  }
  if (failures) { printf("FAIL: %d of %d lanes have the wrong scattering angle\n", failures, VLENGTH); return 1; }
  printf("PASS: scattering uses each particle's own mass\n");
  return 0;
}
