/*
 * Regression test for issue #141: a particle that has finished must not score again.
 *
 * A particle stopped by a hard or nuclear interaction leaves its remaining energy in v_T. When the primaries have run
 * out its lane is not refilled, and the next hadron_step used to score that energy a second time, in voxel 0.
 *
 * Built by `make test_finished_lane`. Run it from the repository root: it reads Materials/.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_hadron.h"
#include "include/data_config.h"
#include "include/data_ct.h"
#include "include/data_materials.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { NX = 5, NY = 60, NZ = 5, NVOX = NX * NY * NZ, MIDDLE = 2 + NX * (30 + NY * 2), BATCHES = 3000 };

static int failures = 0;
#define CHECK(cond, msg) do { if (!(cond)) { printf("FAIL: %s (%s:%d)\n", msg, __FILE__, __LINE__); failures++; } } while (0)

static DATA_config config;
static Materials *material;
static DATA_CT *ct;
static DATA_Scoring scoring;
static pcg32_random_t rng;

// A water phantom of 1 mm voxels, with the materials loaded as a run loads them.
static void set_up(void) {
  free(Init_Config(&config));
  config.Water_Material_ID = WATER_LABEL;
  config.Ecut_Pro = 0.5; config.D_Max = 0.2; config.Epsilon_Max = 0.25; config.Te_Min = 0.05;
  config.Simulate_Nuclear_Interactions = 1;
  material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); exit(1); }
  ct = calloc(1, sizeof *ct);
  Init_CT_DATA(ct, NX, NY, NZ, NX * 0.1f, NY * 0.1f, NZ * 0.1f);
  for (int i = 0; i < NVOX; i++) { ct->material[i] = WATER_LABEL; ct->density[i] = 1.0f; }
  scoring.Nbr_voxels = NVOX;
  scoring.dose = calloc(NVOX, sizeof *scoring.dose);
  pcg32_srandom_r(&rng, 141u, 0u);
}

// A proton in the middle voxel column, travelling along -y.
static void put_proton(Hadron *h, int lane, double y_cm, double T_MeV) {
  h->v_x[lane] = 0.25f; h->v_y[lane] = y_cm; h->v_z[lane] = 0.25f;
  h->v_u[lane] = 0.0f; h->v_v[lane] = -1.0f; h->v_w[lane] = 0.0f;
  h->v_T[lane] = T_MeV * UMeV;
  h->v_M[lane] = 1.0f; h->v_charge[lane] = 1.0f; h->v_mass[lane] = 1.0f;
  h->v_type[lane] = Proton;
}

static void step(Hadron *h) {
  static Hadron_buffer secondary[150];
  int nsec = 0;  // secondaries are not followed here
  hadron_step(h, &scoring, material, ct, secondary, &nsec, &rng, &config);
}

static double total(void) {
  double sum = 0;
  for (int i = 0; i < NVOX; i++) sum += scoring.dose[i];
  return sum;
}

static void test_a_finished_particle_scores_nothing(void) {
  Hadron h;
  Init_particles(&h);
  put_proton(&h, 0, 3.05, 0.3);
  h.v_type[0] = Unknown;  // finished, with energy left in v_T
  memset(scoring.dose, 0, NVOX * sizeof *scoring.dose);
  step(&h);
  CHECK(total() == 0.0, "a finished particle scores nothing, in voxel 0 or anywhere");
  CHECK(h.v_type[0] == Unknown, "and stays finished");
}

static void test_a_live_particle_beside_it_still_scores(void) {
  Hadron h;
  Init_particles(&h);
  put_proton(&h, 0, 3.05, 0.3);
  h.v_type[0] = Unknown;
  put_proton(&h, 1, 3.05, 0.4);  // live, below the cut-off: it must stop here and leave everything
  memset(scoring.dose, 0, NVOX * sizeof *scoring.dose);
  step(&h);
  CHECK(scoring.dose[MIDDLE] == h.v_M[1] * (VAR_SCORING)(0.4 * UMeV) && total() == scoring.dose[MIDDLE],
        "a live particle at the cut-off leaves all its energy in its own voxel");
  CHECK(h.v_type[1] == Unknown && h.v_T[1] == 0.0f, "and is then finished");
}

// The end of a thread's work, many times over: 16 protons, no refilling, until all have finished.
static void test_many_short_batches_leave_voxel_0_empty(void) {
  memset(scoring.dose, 0, NVOX * sizeof *scoring.dose);
  for (int b = 0; b < BATCHES; b++) {
    Hadron h;
    Init_particles(&h);
    for (int i = 0; i < VLENGTH; i++) put_proton(&h, i, 5.95, 60.0);
    int live = 1;
    while (live) {
      step(&h);
      live = 0;
      for (int i = 0; i < VLENGTH; i++) live += h.v_type[i] != Unknown;
    }
  }
  printf("%d batches: voxel 0 holds %.4g MeV of %.4g MeV\n", BATCHES, scoring.dose[0] / UMeV, total() / UMeV);
  CHECK(total() > 0.5 * BATCHES * VLENGTH * 60.0 * UMeV, "the batches scored their energy");
  CHECK(scoring.dose[0] == 0.0f, "and none of it in voxel 0");
}

int main(void) {
  set_up();
  test_a_finished_particle_scores_nothing();
  test_a_live_particle_beside_it_still_scores();
  test_many_short_batches_leave_voxel_0_empty();
  if (failures) return 1;
  printf("PASS: finished particles score nothing more\n");
  return 0;
}
