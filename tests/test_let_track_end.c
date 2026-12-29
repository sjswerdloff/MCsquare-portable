/*
 * Regression tests for the dose-averaged LET (StopPow), validation/let/REPORT.md defects 1, 4 and 5.
 *
 *  1. The step in which a particle stops was never given to the LET scorer. It must add all the particle had, with the
 *     mean stopping power of the end of the track. Expected values are worked out away from the engine: the integral
 *     of NIST PSTAR's stopping power of water from 0 to T, divided by T (log-log interpolation, validation/let):
 *       proton 0.4 MeV 63.45 keV/um, proton 0.6 MeV 56.13 keV/um. An alpha has NIST ASTAR's: 0.4 MeV 145.67 keV/um.
 *  4. A step that ends in a nuclear interaction was not scored either. Its continuous loss must be.
 *     The energy the interaction itself leaves there must not be; what is left of a proton that an elastic event takes
 *     below the cut-off must.
 *  5. A point on the far z face of the scoring grid, in the first row, was given the index one past the last voxel.
 *
 * Built by `make test_let_track_end`. Run it from the repository root: it reads Materials/. It uses nothing that the
 * source before the fix lacks, so it can be built against that source to see each test fail.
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

enum { NX = 5, NY = 60, NZ = 5, NVOX = NX * NY * NZ, BONE = 38, NUCLEAR_TRIALS = 300000, ELASTIC_TRIALS = 1000000 };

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
  config.Simulate_Nuclear_Interactions = 1;
  config.Score_LET = 1; config.LET_Calculation_Method = 1;  // StopPow
  material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); exit(1); }
  ct = calloc(1, sizeof *ct);
  Init_CT_DATA(ct, NX, NY, NZ, NX * 0.1f, NY * 0.1f, NZ * 0.1f);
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

static void fill(int label, float density) {
  for (int i = 0; i < NVOX; i++) { ct->material[i] = label; ct->density[i] = density; }
}

static void clear(void) {
  memset(scoring.dose, 0, NVOX * sizeof *scoring.dose);
  memset(scoring.LET, 0, NVOX * sizeof *scoring.LET);
  memset(scoring.LET_denominator, 0, NVOX * sizeof *scoring.LET_denominator);
}

// A particle in the middle of the phantom and of a voxel, travelling along -y.
static void put(Hadron *h, int lane, enum Hadron_type type, double T_MeV, float charge, float mass) {
  h->v_x[lane] = 0.25f; h->v_y[lane] = 3.05f; h->v_z[lane] = 0.25f;
  h->v_u[lane] = 0.0f; h->v_v[lane] = -1.0f; h->v_w[lane] = 0.0f;
  h->v_T[lane] = T_MeV * UMeV;
  h->v_M[lane] = 1.0f; h->v_charge[lane] = charge; h->v_mass[lane] = mass;
  h->v_type[lane] = type;
}

static int step(Hadron *h) {
  static Hadron_buffer secondary[150];
  int nsec = 0;
  hadron_step(h, &scoring, material, ct, secondary, &nsec, &rng, &config);
  return nsec;
}

static double sum(const VAR_SCORING *grid) {
  double s = 0;
  for (int i = 0; i < NVOX; i++) s += grid[i];
  return s;
}

// The LET the engine would write for everything scored so far, in keV/um (the division of Post_processing).
static double let(void) { return sum(scoring.LET) / (sum(scoring.LET_denominator) * 1e7); }

// One particle that must stop in its first step; returns the LET of that step and checks the energy it was given.
static double stop_one(enum Hadron_type type, double T_MeV, float charge, float mass, const char *what) {
  Hadron h;
  Init_particles(&h);
  put(&h, 0, type, T_MeV, charge, mass);
  clear();
  step(&h);
  double den = sum(scoring.LET_denominator) / UMeV, value = den > 0 ? let() : 0.0;
  double dose = sum(scoring.dose) * ct->density[0] / UMeV;  // the dose grid holds energy / density
  printf("%s: stopped %d, energy in the dose %.4f MeV, in the LET %.4f MeV, LET %.2f keV/um\n", what, h.v_type[0] == Unknown, dose, den, value);
  CHECK(h.v_type[0] == Unknown && fabs(dose - T_MeV) < 1e-4 * T_MeV, "the particle stops in this step and leaves all its energy");
  CHECK(fabs(den - T_MeV) < 1e-4 * T_MeV, "defect 1: the stopping step gives the LET all the energy the particle had");
  return value;
}

static void test_stopping_step_in_water(void) {
  fill(WATER_LABEL, 1.0f);
  double below = stop_one(Proton, 0.4, 1, 1, "proton 0.4 MeV, water");
  CHECK(fabs(below - 63.45) < 0.01 * 63.45, "defect 1: a 0.4 MeV proton stopping in water has LET 63.45 keV/um");
  double above = stop_one(Proton, 0.6, 1, 1, "proton 0.6 MeV, water");
  CHECK(fabs(above - 56.13) < 0.01 * 56.13, "defect 1: a 0.6 MeV proton stopping in water has LET 56.13 keV/um");
}

// Bone at 1.85 g/cm3: water's value x density x the tables' bone / water stopping power at 0.5 MeV.
static void test_stopping_step_in_bone(void) {
  fill(BONE, 1.85f);
  double expected = 63.45 * 1.85 * material[BONE].Stop_Pow[1] / material[WATER_LABEL].Stop_Pow[1];
  double got = stop_one(Proton, 0.4, 1, 1, "proton 0.4 MeV, bone 1.85");
  printf("  expected %.2f keV/um\n", expected);
  CHECK(fabs(got - expected) < 0.01 * expected, "defect 1: in bone the stopping step has the medium's stopping power at the voxel's density");
}

// An alpha of 0.4 MeV. Expected: the integral of NIST ASTAR's electronic stopping power of water from 0 to 0.4 MeV,
// divided by 0.4 MeV: 1456.7 MeV cm2/g = 145.67 keV/um (worked out away from the engine from the rows in
// validation/let/astar_water_nist.txt). This test used to expect the engine's old rule, charge^2 x the proton's mean
// stopping power below 0.1 MeV per nucleon = 4 x 69.16 = 276.6 keV/um. That rule is wrong for a slow alpha, which holds
// electrons: it was 90% too high here (issue #147).
static void test_stopping_alpha(void) {
  fill(WATER_LABEL, 1.0f);
  double got = stop_one(Alpha, 0.4, 2, 4, "alpha 0.4 MeV, water");
  CHECK(fabs(got - 145.67) < 0.01 * 145.67, "a 0.4 MeV alpha stopping in water has ASTAR's mean stopping power, 145.67 keV/um");
}

// 150 MeV protons, one step each. A proton that is alive before the step has lost energy in it, so the LET must have
// been given some. Before the fix the steps that ended in a nuclear interaction gave none.
static void test_step_ending_in_nuclear_interaction(void) {
  fill(WATER_LABEL, 1.0f);
  int unscored = 0, inelastic = 0, inelastic_ok = 0;
  double most = 0;
  for (int k = 0; k < NUCLEAR_TRIALS; k++) {
    Hadron h;
    Init_particles(&h);
    put(&h, 0, Proton, 150.0, 1, 1);
    clear();
    step(&h);
    double den = sum(scoring.LET_denominator);
    unscored += den == 0.0;
    if (h.v_type[0] == Unknown) {  // at 150 MeV only an inelastic interaction ends the proton
      inelastic++;
      double value = den != 0.0 ? let() : 0.0;
      most = fmax(most, den / UMeV);
      inelastic_ok += value > 0.53 && value < 0.56;  // the stopping power of water at 150 MeV is 0.544 keV/um
    }
  }
  printf("%d steps of a 150 MeV proton: %d ended in an inelastic interaction, %d of those scored 0.53-0.56 keV/um, %d steps gave the LET nothing\n",
         NUCLEAR_TRIALS, inelastic, inelastic_ok, unscored);
  CHECK(inelastic > 50, "the trials contain nuclear interactions");
  CHECK(unscored == 0, "defect 4: every step of a live proton gives the LET its continuous loss");
  CHECK(inelastic_ok == inelastic, "defect 4: a step ending in a nuclear interaction is scored at the proton's stopping power");
  // A step is at most D_Max long, so its continuous loss is at most 0.544 keV/um x 2 mm = 1.09 MeV before
  // straggling. An inelastic interaction leaves several MeV on the spot.
  printf("  most energy given to the LET by one of those steps: %.3f MeV\n", most);
  CHECK(most < 1.5, "defect 4: the energy the interaction leaves on the spot is not in the LET");
}

// 10.2 MeV protons. Now and then one hits a hydrogen nucleus nearly head-on and is left below the cut-off. That event
// conserves energy: what the step deposits and what the recoil proton carries away are all the proton had. Everything
// deposited then belongs to the proton (its continuous loss and what was left of it) and must be in the LET.
// The cut-off is 2 MeV here, the highest the LET accepts, because more of the events then end the proton.
static void test_elastic_event_ending_the_proton(void) {
  static Hadron_buffer secondary[150];
  const double T = 10.2;
  int found = 0, complete = 0;
  const VAR_DATA cut_off = config.Ecut_Pro;
  config.Ecut_Pro = 2.0;
  fill(WATER_LABEL, 1.0f);
  for (int k = 0; k < ELASTIC_TRIALS; k++) {
    Hadron h;
    Init_particles(&h);
    put(&h, 0, Proton, T, 1, 1);
    clear();
    int nsec = 0;
    hadron_step(&h, &scoring, material, ct, secondary, &nsec, &rng, &config);
    if (h.v_type[0] != Unknown || nsec != 1 || secondary[0].type != Proton) continue;
    double dose = sum(scoring.dose) * ct->density[0] / UMeV;
    if (fabs(dose + secondary[0].T / UMeV - T) > 1e-4 * T) continue;  // an inelastic interaction: energy went elsewhere
    found++;
    double den = sum(scoring.LET_denominator) / UMeV;
    complete += fabs(den - dose) < 1e-4 * T;
  }
  config.Ecut_Pro = cut_off;
  printf("%d of %d protons of %.1f MeV ended by an elastic event, %d with all their deposited energy in the LET\n", found, ELASTIC_TRIALS, T, complete);
  CHECK(found >= 5, "the trials contain elastic events that end the proton");
  CHECK(complete == found, "what is left of a proton that an elastic event takes below the cut-off is in the LET");
}

// x on the high face is column 0, y = 0 is row 0, z on the far face is one slice too far: no voxel.
static void test_far_face_has_no_voxel(void) {
  int index = get_single_scoring_index(&scoring, scoring.Grid_end[0], 0.0f, scoring.Grid_end[2]);
  printf("far z face, first row: index %d of %d voxels\n", index, NVOX);
  CHECK(index == -1, "defect 5: a point on the far z face is outside the grid, not voxel Nbr_voxels");
  CHECK(get_single_scoring_index(&scoring, 0.25f, 3.05f, 0.25f) == 2 + NX * (30 + NY * 2), "a point inside keeps its voxel");
}

int main(void) {
  set_up();
  test_stopping_step_in_water();
  test_stopping_step_in_bone();
  test_stopping_alpha();
  test_step_ending_in_nuclear_interaction();
  test_elastic_event_ending_the_proton();
  test_far_face_has_no_voxel();
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: the LET scores the stopping step, the step that ends in a nuclear interaction, and no voxel past the grid\n");
  return 0;
}
