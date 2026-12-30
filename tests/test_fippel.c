/*
 * Regression test for issue #156, and the only build of the EM_FIPPEL option: Fippel's stopping-power correction takes the
 * energy per nucleon. It was given the whole energy of deuterons and alphas.
 *
 * Built by `make test_fippel`, with every source file compiled with -DEM_Method=EM_FIPPEL. Run it from the repository
 * root: it reads Materials/.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_Fippel.h"
#include "include/compute_hadron.h"
#include "include/data_config.h"
#include "include/data_ct.h"
#include "include/data_materials.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if EM_Method != EM_FIPPEL
  #error "build this test with -DEM_Method=EM_FIPPEL"
#endif

enum { N = 3, NVOX = N * N * N };

static int failures = 0;
static void check(const char *what, double got, double want, double tolerance) {
  int ok = fabs(got - want) <= tolerance;
  printf("%s: %s: %.5f, expected %.5f\n", ok ? "ok" : "FAIL", what, got, want);
  failures += !ok;
}

// Lanes 0, 1, 2: a proton, a deuteron and an alpha of the same speed, T MeV per nucleon.
static void three_ions(Hadron *h, double T) {
  static const int type[3] = {Proton, Deuteron, Alpha}, mass[3] = {1, 2, 4}, charge[3] = {1, 1, 2};
  Init_particles(h);
  for (int i = 0; i < 3; i++) {
    h->v_type[i] = type[i]; h->v_mass[i] = mass[i]; h->v_charge[i] = charge[i];
    h->v_T[i] = T * mass[i] * UMeV;
    h->v_x[i] = h->v_y[i] = h->v_z[i] = 1.5; h->v_w[i] = 1;
  }
  for (int i = 3; i < VLENGTH; i++) h->v_T[i] = UMeV;
  Update_Hadron(h);
}

static void test_correction(void) {
  // Worked out apart from the engine, for T = 25 MeV per nucleon: a point in each range of densities. The correction is
  // 1.0123 - 3.386e-5 T + 0.291 (1 + T^-0.3421) (rho^-0.7 - 1) from 0.9 g/cm3, a line from 0.9925 to
  // 1.0123 - 3.386e-5 T + 0.291 (1 + T^-0.3421) 0.0765 between 0.26 and 0.9, and no energy below.
  static const double density[5] = {1.85, 1.0, 0.5, 0.2, 0.001}, expected[5] = {0.87578, 1.01145, 1.01073, 0.96677, 0.8815};
  static const char *ion[3] = {"proton", "deuteron", "alpha"};
  Hadron h;
  three_ions(&h, 25);
  for (int k = 0; k < 5; k++) {
    ALIGNED_(64) VAR_COMPUTE rho[VLENGTH], correction[VLENGTH];
    for (int i = 0; i < VLENGTH; i++) rho[i] = density[k];
    Fippel_Stop_Pow_correction(&h, rho, correction);
    for (int i = 0; i < 3; i++) {
      char what[80];
      snprintf(what, sizeof what, "correction, %s of 25 MeV per nucleon, %g g/cm3", ion[i], density[k]);
      check(what, correction[i], expected[k], 2e-5);
    }
  }
}

// At the same speed the loss per cm goes with the charge squared, whatever the mass.
static void test_energy_loss(Materials *material) {
  Hadron h;
  three_ions(&h, 100);
  ALIGNED_(64) VAR_COMPUTE N_el[VLENGTH], rho[VLENGTH], step[VLENGTH], loss[VLENGTH];
  ALIGNED_(64) int label[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
    label[i] = WATER_LABEL; rho[i] = 1.85; N_el[i] = material[WATER_LABEL].N_el * 1.85;
    step[i] = i == 1 ? 2.0 : 1.0;
  }
  Compute_dE2_Fippel(&h, N_el, rho, material, 1000 * UMeV, label, step, loss);  // no hard collisions: the full loss
  check("energy loss, deuteron over twice the path / proton", loss[1] / loss[0], 2.0, 4e-4);
  check("energy loss, alpha / proton", loss[2] / loss[0], 4.0, 8e-4);
}

// The transport step takes the option's own branch: it runs, and each ion loses energy.
static void test_step(DATA_config *config, Materials *material) {
  static Hadron_buffer secondary[150];
  DATA_CT ct;
  memset(&ct, 0, sizeof ct);
  Init_CT_DATA(&ct, N, N, N, N, N, N);
  for (int i = 0; i < NVOX; i++) { ct.material[i] = WATER_LABEL; ct.density[i] = 1.85; }
  DATA_Scoring scoring = Init_Scoring(config, &ct, 1);
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, 156u, 0u);
  Hadron h;
  three_ions(&h, 100);
  int n = 0;
  hadron_step(&h, &scoring, material, &ct, secondary, &n, &rng, config);
  double left = h.v_T[0] + h.v_T[1] + h.v_T[2], scored = 0;
  for (int i = 0; i < NVOX; i++) scored += scoring.energy[i];
  int ok = h.v_T[0] < 100 * UMeV && h.v_T[1] < 200 * UMeV && h.v_T[2] < 400 * UMeV && scored > 0;
  printf("%s: one step of the three ions in the Fippel build: %.3f MeV scored\n", ok ? "ok" : "FAIL", scored / UMeV);
  failures += !ok;
  check("energy left + scored, of 700 MeV", (left + scored) / UMeV, 700, 1e-3);
  Free_Scoring(&scoring);
}

int main(void) {
  DATA_config config;
  memset(&config, 0, sizeof config);
  free(Init_Config(&config));
  config.Water_Material_ID = WATER_LABEL;
  config.Simulate_Nuclear_Interactions = 0;
  config.Score_Energy = 1;
  Materials *material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); return 1; }
  test_correction();
  test_energy_loss(material);
  test_step(&config, material);
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: Fippel's correction uses the energy per nucleon\n");
  return 0;
}
