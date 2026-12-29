/*
 * Regression test for issue #136: two formulas used the proton's mass for every particle.
 *
 * 1. Multiple scattering. The standard deviation of the angle is proportional to charge / (beta p c), and beta p c is
 *    beta^2 gamma m c^2 with the particle's own mass. At the same energy per nucleon beta and gamma are the same, so the
 *    ratio to a proton is charge / mass number: 1/2 for a deuteron, 2/4 for an alpha.
 * 2. Mean energy loss of a long step (Compute_dE2). At the same energy per nucleon a deuteron has a proton's stopping
 *    power, so over twice the path it loses twice the energy. The formula depends on T / (m c^2): with the proton's mass
 *    the deuteron's loss came out too small.
 *
 * Built by `make test_ion_mass`. Run it from the repository root: it reads Materials/.
 */
#include "include/compute_EM_interaction.h"
#include "include/data_config.h"
#include "include/data_materials.h"
#include "include/define.h"
#include "include/struct.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int failures = 0;

static void check(const char *what, double got, double expected, double tolerance) {
  int ok = fabs(got - expected) < tolerance;
  printf("%s: %.5f, expected %.5f%s\n", what, got, expected, ok ? "" : "  FAIL");
  if (!ok) failures++;
}

// Lane 0 a proton, lane 1 a deuteron, lane 2 an alpha, the rest protons, all with the same energy per nucleon.
static void set_up(Hadron *h, double MeV_per_nucleon) {
  Init_particles(h);
  for (int i = 0; i < VLENGTH; i++) {
    h->v_type[i] = i == 1 ? Deuteron : i == 2 ? Alpha : Proton;
    h->v_charge[i] = i == 2 ? 2 : 1;
    h->v_mass[i] = i == 1 ? 2 : i == 2 ? 4 : 1;
    h->v_M[i] = 1;
    h->v_T[i] = MeV_per_nucleon * h->v_mass[i] * UMeV;
  }
  Update_Hadron(h);
}

static void test_scattering(void) {
  Hadron h;
  set_up(&h, 50.0);
  ALIGNED_(64) VAR_COMPUTE step[VLENGTH], X0[VLENGTH], sigma[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) { step[i] = 0.1; X0[i] = 36.0; }
  Compute_MS_Fippel(&h, step, X0, sigma);
  double gamma = 1 + 50.0 * UMeV / MC2_PRO, beta2 = 1 - 1 / (gamma * gamma);
  double proton = CONST_MS_Fippel * UMeV / (beta2 * gamma * MC2_PRO) * sqrt(0.1 / 36.0);  // by hand
  check("scattering angle, proton / by hand", sigma[0] / proton, 1.0, 1e-4);
  check("scattering angle, deuteron / proton", sigma[1] / proton, 0.5, 1e-4);
  check("scattering angle, alpha / proton", sigma[2] / proton, 0.5, 1e-4);
}

static void test_energy_loss(void) {
  DATA_config config;
  free(Init_Config(&config));
  Materials *material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); exit(1); }
  Hadron h;
  set_up(&h, 100.0);
  ALIGNED_(64) VAR_COMPUTE N_el[VLENGTH], density[VLENGTH], step[VLENGTH], loss[VLENGTH];
  ALIGNED_(64) int label[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
    label[i] = WATER_LABEL; density[i] = 1.0; N_el[i] = material[WATER_LABEL].N_el;
    step[i] = i == 1 ? 6.0 : 3.0;  // cm; a proton loses about a quarter of its energy, where the correction is large
  }
  Compute_dE2(&h, N_el, density, material, 1000 * UMeV, label, step, loss);  // no hard collisions: the full loss
  printf("proton of 100 MeV over 3 cm of water: loses %.2f MeV\n", loss[0] / UMeV);
  check("energy loss, deuteron over twice the path / proton", loss[1] / loss[0], 2.0, 1e-3);
}

int main(void) {
  test_scattering();
  test_energy_loss();
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: scattering and energy loss use each particle's own mass\n");
  return 0;
}
