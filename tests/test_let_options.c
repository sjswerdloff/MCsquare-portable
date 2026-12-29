/*
 * Tests for the LET options LET_In_Water and LET_Protons_Only, and for the settings the LET refuses.
 *
 * Each option is tested against the same case with the option off, so a test cannot pass because nothing was scored.
 * Built by `make test_let_options`. Run it from the repository root: it reads Materials/.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_hadron.h"
#include "include/compute_scoring.h"
#include "include/data_config.h"
#include "include/data_ct.h"
#include "include/data_materials.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { NX = 5, NY = 60, NZ = 5, NVOX = NX * NY * NZ, BONE = 38 };

static int failures = 0;
#define CHECK(cond, msg) do { if (!(cond)) { printf("FAIL: %s (%s:%d)\n", msg, __FILE__, __LINE__); failures++; } } while (0)

static DATA_config config;
static Materials *material;
static DATA_CT *ct;
static DATA_Scoring scoring;
static pcg32_random_t rng;

static void set_up(void) {
  free(Init_Config(&config));
  config.Water_Material_ID = WATER_LABEL;
  config.Ecut_Pro = 0.5; config.D_Max = 0.2; config.Epsilon_Max = 0.25; config.Te_Min = 0.05;
  config.Simulate_Nuclear_Interactions = 0;
  config.Score_LET = 1; config.LET_Calculation_Method = 1;  // StopPow
  material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); exit(1); }
  ct = calloc(1, sizeof *ct);
  Init_CT_DATA(ct, NX, NY, NZ, NX * 0.1f, NY * 0.1f, NZ * 0.1f);
  for (int i = 0; i < NVOX; i++) { ct->material[i] = BONE; ct->density[i] = 1.85f; }
  scoring.Nbr_voxels = NVOX;
  scoring.GridSize[0] = NX; scoring.GridSize[1] = NY; scoring.GridSize[2] = NZ;
  for (int a = 0; a < 3; a++) {
    scoring.VoxelLength[a] = 0.1f; scoring.Offset[a] = 0.0f;
    scoring.Length[a] = scoring.GridSize[a] * 0.1f; scoring.Grid_end[a] = scoring.Length[a];
  }
  scoring.dose = calloc(NVOX, sizeof *scoring.dose);
  scoring.LET = calloc(NVOX, sizeof *scoring.LET);
  scoring.LET_denominator = calloc(NVOX, sizeof *scoring.LET_denominator);
  pcg32_srandom_r(&rng, 150u, 0u);
}

static double sum(const VAR_SCORING *grid) {
  double s = 0;
  for (int i = 0; i < NVOX; i++) s += grid[i];
  return s;
}

// One step of one particle in bone of 1.85 g/cm3; returns the LET of the step in keV/um, 0 if nothing was scored.
static double one_step(enum Hadron_type type, double T_MeV, float charge, float mass) {
  static Hadron_buffer secondary[150];
  int nsec = 0;
  Hadron h;
  Init_particles(&h);
  h.v_x[0] = 0.25f; h.v_y[0] = 3.05f; h.v_z[0] = 0.25f;
  h.v_u[0] = 0.0f; h.v_v[0] = -1.0f; h.v_w[0] = 0.0f;
  h.v_T[0] = T_MeV * UMeV;
  h.v_M[0] = 1.0f; h.v_charge[0] = charge; h.v_mass[0] = mass;
  h.v_type[0] = type;
  memset(scoring.LET, 0, NVOX * sizeof *scoring.LET);
  memset(scoring.LET_denominator, 0, NVOX * sizeof *scoring.LET_denominator);
  hadron_step(&h, &scoring, material, ct, secondary, &nsec, &rng, &config);
  double den = sum(scoring.LET_denominator);
  return den != 0.0 ? sum(scoring.LET) / (den * 1e7) : 0.0;
}

// Tabulated stopping power at 100 MeV (row 200 of the 0.5 MeV table), keV/um at unit density.
static double table_100(int label) { return material[label].Stop_Pow[200] / 1e7; }

static void test_in_water(void) {
  double water = table_100(WATER_LABEL), bone = 1.85 * table_100(BONE);
  config.LET_In_Water = 0;
  double medium_step = one_step(Proton, 100.0, 1, 1), medium_stop = one_step(Proton, 0.4, 1, 1);
  config.LET_In_Water = 1;
  double water_step = one_step(Proton, 100.0, 1, 1), water_stop = one_step(Proton, 0.4, 1, 1);
  config.LET_In_Water = 0;
  printf("100 MeV proton in bone 1.85: off %.4f (table %.4f), LET_In_Water %.4f (table %.4f) keV/um\n", medium_step, bone, water_step, water);
  printf("0.4 MeV proton stopping in bone 1.85: off %.2f, LET_In_Water %.2f keV/um\n", medium_stop, water_stop);
  CHECK(fabs(medium_step - bone) < 0.005 * bone, "off: a step in bone has bone's stopping power times its density");
  CHECK(fabs(water_step - water) < 0.005 * water, "LET_In_Water: the same step has water's stopping power at unit density");
  CHECK(fabs(water_stop - 63.45) < 0.01 * 63.45, "LET_In_Water: a 0.4 MeV proton stopping in bone has water's 63.45 keV/um");
  CHECK(medium_stop > 1.3 * water_stop, "off: the same stop has the medium's, which bone's density makes larger");
}

static void test_protons_only(void) {
  config.LET_Protons_Only = 0;
  double alpha_all = one_step(Alpha, 0.4, 2, 4), alpha_far = one_step(Alpha, 100.0, 2, 4), deuteron_all = one_step(Deuteron, 50.0, 1, 2);
  config.LET_Protons_Only = 1;
  double alpha_stop = one_step(Alpha, 0.4, 2, 4), alpha_step = one_step(Alpha, 100.0, 2, 4), deuteron = one_step(Deuteron, 50.0, 1, 2);
  double proton_stop = one_step(Proton, 0.4, 1, 1), proton_step = one_step(Proton, 100.0, 1, 1);
  config.LET_Protons_Only = 0;
  printf("LET_Protons_Only: alpha %.2f and %.2f, deuteron %.2f, proton %.2f and %.4f keV/um (off: alpha %.2f and %.2f, deuteron %.2f)\n",
         alpha_stop, alpha_step, deuteron, proton_stop, proton_step, alpha_all, alpha_far, deuteron_all);
  CHECK(alpha_all > 0 && alpha_far > 0 && deuteron_all > 0, "off: alphas and deuterons are scored");
  CHECK(alpha_stop == 0 && alpha_step == 0 && deuteron == 0, "LET_Protons_Only: alphas and deuterons are not scored, stopping or not");
  CHECK(proton_stop > 0 && proton_step > 0, "LET_Protons_Only: protons are");
}

// The end-of-track table stops at 2 MeV per nucleon. With a cut-off near 2 MeV a stopping proton can start above it; the
// part above is taken from the material tables. NIST PSTAR, water: 158.6 MeV cm2/g at 2 MeV,
// 134.4 at 2.5 MeV (Materials/Water/PSTAR_Stop_Pow.dat; the engine reads G4_Stop_Pow.dat), so 146.5 between them.
static void test_track_end_above_the_table(void) {
  Materials *water = &material[WATER_LABEL];
  double part = (LET_Track_End(2.5 * UMeV, 1, 1, 1.0, water, water, 0) - LET_Track_End(2.0 * UMeV, 1, 1, 1.0, water, water, 0)) / (0.5 * UMeV) / UMeV;
  printf("mean stopping power between 2 and 2.5 MeV: %.1f MeV cm2/g\n", part);
  CHECK(fabs(part - 146.5) < 0.02 * 146.5, "a track end that starts above 2 MeV per nucleon has the energy above it at the tables' stopping power");
}

static void test_refused_settings(void) {
  DATA_config c = config;
  CHECK(Check_LET_Config(&c) == 0, "StopPow with the default cut-off is accepted");
  c.Ecut_Pro = 2.5;
  CHECK(Check_LET_Config(&c) != 0, "StopPow with a cut-off above the end-of-track table is refused");
  c.Ecut_Pro = 0.1;
  CHECK(Check_LET_Config(&c) != 0, "StopPow with a cut-off below the first row of the stopping-power table is refused");
  c.Score_LET = 0;
  CHECK(Check_LET_Config(&c) == 0, "the same cut-off without LET is accepted");
  c = config; c.LET_Calculation_Method = 0;
  CHECK(Check_LET_Config(&c) == 0, "DepositedEnergy is accepted (with a warning)");
  c.LET_In_Water = 1;
  CHECK(Check_LET_Config(&c) != 0, "LET_In_Water with DepositedEnergy is refused");
}

int main(void) {
  set_up();
  test_in_water();
  test_protons_only();
  test_track_end_above_the_table();
  test_refused_settings();
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: LET_In_Water, LET_Protons_Only and the refused LET settings\n");
  return 0;
}
