/*
 * Tests for the dose-averaged LET (StopPow) of slow particles, issue #147 and validation/let/REPORT.md section 8.
 *
 * A step with an end below 2 MeV per nucleon must add the integral of the particle's stopping power between its two
 * energies: NIST PSTAR for protons and deuterons (at the same energy per nucleon), NIST ASTAR for alphas. Before, such
 * a step read the engine's 0.5 MeV table: a straight line to zero below 0.5 MeV per nucleon (far too low), straight
 * lines between 0.5 and 2 (1-3% too high), and charge 2 for an alpha that holds electrons (too high).
 *
 * The expected values are worked out here from rows typed in from the two NIST pages (electronic stopping power of
 * liquid water, MeV cm2/g), not from the engine's copy of them. 10 MeV cm2/g is 1 keV/um in water.
 *
 * Built by `make test_let_slow_ions`. Run it from the repository root: it reads Materials/.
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

// NIST PSTAR, protons, energy in MeV.
static const double P_T[] = { 0.25, 0.275, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.25, 1.5, 1.75, 2.0 };
static const double P_S[] = { 599.9, 573.7, 549.7, 507.5, 471.4, 440.1, 412.8, 388.8, 367.6, 348.9, 332.2, 317.2, 303.7, 291.4, 280.3, 270.0, 260.6, 222.8, 195.5, 174.8, 158.5 };
// NIST ASTAR, alphas, energy in MeV (the alpha's whole energy).
static const double A_T[] = { 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0 };
static const double A_S[] = { 2190, 2050, 1896, 1752, 1624, 1511, 1414, 1329, 1255, 1132, 1034, 952.7, 884.8, 826.9, 777.1, 733.4, 694.9, 660.7, 630.1 };
#define ROWS(t) ((int)(sizeof(t) / sizeof(t[0])))

// The table's stopping power at t, by a straight line between two rows.
static double row_value(const double *T, const double *S, int n, double t) {
  for (int i = 1; i < n; i++)
    if (t <= T[i]) return S[i - 1] + (S[i] - S[i - 1]) * (t - T[i - 1]) / (T[i] - T[i - 1]);
  return S[n - 1];
}

// Mean of the table's stopping power between the energies lo and hi (both inside the table): 2000 midpoint slices.
static double row_mean(const double *T, const double *S, int n, double lo, double hi) {
  double sum = 0;
  for (int k = 0; k < 2000; k++) sum += row_value(T, S, n, lo + (hi - lo) * (k + 0.5) / 2000);
  return sum / 2000;
}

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
  scoring.Nbr_voxels = NVOX;
  scoring.GridSize[0] = NX; scoring.GridSize[1] = NY; scoring.GridSize[2] = NZ;
  for (int a = 0; a < 3; a++) {
    scoring.VoxelLength[a] = 0.1f; scoring.Offset[a] = 0.0f;
    scoring.Length[a] = scoring.GridSize[a] * 0.1f; scoring.Grid_end[a] = scoring.Length[a];
  }
  scoring.dose = calloc(NVOX, sizeof *scoring.dose);
  scoring.LET = calloc(NVOX, sizeof *scoring.LET);
  scoring.LET_denominator = calloc(NVOX, sizeof *scoring.LET_denominator);
  pcg32_srandom_r(&rng, 147u, 0u);
}

static void fill(int label, float density) {
  for (int i = 0; i < NVOX; i++) { ct->material[i] = label; ct->density[i] = density; }
}

static double sum(const VAR_SCORING *grid) {
  double s = 0;
  for (int i = 0; i < NVOX; i++) s += grid[i];
  return s;
}

// One step of one particle in the middle of the phantom, which must not end it. Returns the LET the engine would write
// for that step, in keV/um (0 if the LET was given nothing), and the energy after the step in *T_after (MeV).
static double one_step(enum Hadron_type type, double T_MeV, float charge, float mass, double *T_after, const char *what) {
  static Hadron_buffer secondary[150];
  Hadron h;
  int nsec = 0;
  Init_particles(&h);
  h.v_x[0] = 0.25f; h.v_y[0] = 3.05f; h.v_z[0] = 0.25f;
  h.v_u[0] = 0.0f; h.v_v[0] = -1.0f; h.v_w[0] = 0.0f;
  h.v_T[0] = T_MeV * UMeV; h.v_M[0] = 1.0f; h.v_charge[0] = charge; h.v_mass[0] = mass; h.v_type[0] = type;
  memset(scoring.dose, 0, NVOX * sizeof *scoring.dose);
  memset(scoring.LET, 0, NVOX * sizeof *scoring.LET);
  memset(scoring.LET_denominator, 0, NVOX * sizeof *scoring.LET_denominator);
  hadron_step(&h, &scoring, material, ct, secondary, &nsec, &rng, &config);
  *T_after = h.v_T[0] / UMeV;
  double den = sum(scoring.LET_denominator), value = den != 0.0 ? sum(scoring.LET) / (den * 1e7) : 0.0;
  printf("%s: %.3f -> %.3f MeV, LET %.2f keV/um", what, T_MeV, *T_after, value);
  CHECK(h.v_type[0] == type && *T_after < T_MeV, "the particle loses energy in the step and goes on");
  return value;
}

static void expect(double got, double expected, const char *msg) {
  printf(", expected %.2f\n", expected);
  CHECK(fabs(got - expected) < 0.005 * expected, msg);
}

// A deuteron of 0.9 MeV is at 0.45 MeV per nucleon, where the engine's table is a straight line to zero: it gave at
// most 0.9 x 409.4 = 368 MeV cm2/g where PSTAR has 440.1 and more.
static void test_slow_deuteron_step(void) {
  double T1, got;
  fill(WATER_LABEL, 1.0f);
  got = one_step(Deuteron, 0.9, 1, 2, &T1, "deuteron, water");
  expect(got, row_mean(P_T, P_S, ROWS(P_T), T1 / 2, 0.45) / 10, "a slow deuteron's step has PSTAR's stopping power at its energy per nucleon");
}

// An alpha of 1.6 MeV is at 0.4 MeV per nucleon: the engine gave 4 x 0.8 x 409.4 = 1310 MeV cm2/g at most; ASTAR has 1838.
// An alpha of 5 MeV is at 1.25 MeV per nucleon: the engine gave 4 x 228.8 = 915 at the start of the step; ASTAR has 884.8.
static void test_slow_alpha_steps(void) {
  double T1, got;
  fill(WATER_LABEL, 1.0f);
  got = one_step(Alpha, 1.6, 2, 4, &T1, "alpha, water");
  expect(got, row_mean(A_T, A_S, ROWS(A_T), T1, 1.6) / 10, "a slow alpha's step has ASTAR's stopping power (below 0.5 MeV per nucleon)");
  got = one_step(Alpha, 5.0, 2, 4, &T1, "alpha, water");
  expect(got, row_mean(A_T, A_S, ROWS(A_T), T1, 5.0) / 10, "a slow alpha's step has ASTAR's stopping power (0.5 to 2 MeV per nucleon)");
}

// A proton of 0.9 MeV: the engine's straight line between its 0.5 and 1 MeV rows gave 291.0 MeV cm2/g at the start of
// the step where PSTAR has 280.3, 3.8% more.
static void test_slow_proton_step(void) {
  double T1, got;
  fill(WATER_LABEL, 1.0f);
  got = one_step(Proton, 0.9, 1, 1, &T1, "proton, water");
  expect(got, row_mean(P_T, P_S, ROWS(P_T), T1, 0.9) / 10, "a slow proton's step has PSTAR's stopping power");
}

// Other media: water's value x the voxel's density x the tables' medium / water stopping power at the energy per nucleon
// of the start of the step, not below 0.5 MeV. LET_In_Water: water's value whatever the medium.
static void test_slow_alpha_step_in_bone(void) {
  double T1, got;
  fill(BONE, 1.85f);
  got = one_step(Alpha, 1.6, 2, 4, &T1, "alpha, bone 1.85");
  double water = row_mean(A_T, A_S, ROWS(A_T), T1, 1.6) / 10;
  expect(got, water * 1.85 * material[BONE].Stop_Pow[1] / material[WATER_LABEL].Stop_Pow[1], "in bone a slow step has the medium's stopping power at the voxel's density");
  config.LET_In_Water = 1;
  got = one_step(Alpha, 1.6, 2, 4, &T1, "alpha, bone 1.85, LET_In_Water");
  expect(got, row_mean(A_T, A_S, ROWS(A_T), T1, 1.6) / 10, "LET_In_Water: a slow step in bone has water's stopping power");
  config.LET_In_Water = 0;
}

// LET_Protons_Only: a slow alpha's step gives the LET nothing; the same step without the option gives it something.
static void test_protons_only(void) {
  double T1, got;
  fill(WATER_LABEL, 1.0f);
  config.LET_Protons_Only = 1;
  got = one_step(Alpha, 1.6, 2, 4, &T1, "alpha, water, LET_Protons_Only");
  printf("\n");
  CHECK(got == 0.0 && sum(scoring.LET_denominator) == 0.0, "LET_Protons_Only: a slow alpha's step is not in the LET");
  CHECK(sum(scoring.dose) > 0.0, "LET_Protons_Only: the alpha's step is still in the dose");
  config.LET_Protons_Only = 0;
}

// The join at 2 MeV per nucleon. A step that crosses it is the sum of its two parts, the part above read from the
// ordinary table (158.87 MeV cm2/g for water at 2 MeV) and the part below from PSTAR (158.5) or ASTAR (630.1).
// The same call with both ends at 2 MeV and above is the ordinary rule; it is the control for the part above.
static void test_join(void) {
  Materials *water = &material[WATER_LABEL];
  const double table_2 = water->Stop_Pow[4] / UMeV, table_25 = water->Stop_Pow[5] / UMeV;  // MeV cm2/g at 2 and 2.5 MeV
  printf("join at 2 MeV per nucleon: ordinary table %.2f, PSTAR 158.5 (%.2f%%), 4 x table %.1f, ASTAR 630.1 (%.2f%%)\n",
         table_2, 100 * (158.5 / table_2 - 1), 4 * table_2, 100 * (630.1 / (4 * table_2) - 1));
  CHECK(fabs(table_2 - 158.5) < 0.005 * 158.5, "protons: the ordinary table and PSTAR agree within 0.5% at 2 MeV");
  CHECK(fabs(4 * table_2 - 630.1) < 0.01 * 630.1, "alphas: 4 x the ordinary table and ASTAR agree within 1% at 8 MeV");

  // proton, 2.5 -> 1.5 MeV: 0.5 MeV at the mean of the two table rows, and PSTAR from 2 down to 1.5.
  double above = 0.5 * 0.5 * (table_2 + table_25), below = 0.5 * row_mean(P_T, P_S, ROWS(P_T), 1.5, 2.0);
  double got = LET_Step_Integral(2.5 * UMeV, 1.5 * UMeV, 1, 1, 1.0, water, water, 0) / UMeV / UMeV;
  printf("proton 2.5 -> 1.5 MeV: integral %.3f MeV x MeV cm2/g, expected %.3f + %.3f\n", got, above, below);
  CHECK(fabs(got - (above + below)) < 0.002 * (above + below), "a step across 2 MeV per nucleon is the table part above plus the PSTAR part below");
  double high = LET_Step_Integral(2.5 * UMeV, 2.0 * UMeV, 1, 1, 1.0, water, water, 0) / UMeV / UMeV;
  CHECK(fabs(high - above) < 0.002 * above, "a step that ends at 2 MeV per nucleon is the ordinary rule");

  // alpha, 10 -> 6 MeV (2.5 -> 1.5 MeV per nucleon): 2 MeV at 4 x the table, and ASTAR from 8 down to 6 MeV.
  above = 2.0 * 4 * 0.5 * (table_2 + table_25); below = 2.0 * row_mean(A_T, A_S, ROWS(A_T), 6.0, 8.0);
  got = LET_Step_Integral(10 * UMeV, 6 * UMeV, 4, 2, 1.0, water, water, 0) / UMeV / UMeV;
  printf("alpha 10 -> 6 MeV: integral %.2f MeV x MeV cm2/g, expected %.2f + %.2f\n", got, above, below);
  CHECK(fabs(got - (above + below)) < 0.002 * (above + below), "an alpha's step across 2 MeV per nucleon is the table part above plus the ASTAR part below");
}

int main(void) {
  set_up();
  test_slow_deuteron_step();
  test_slow_alpha_steps();
  test_slow_proton_step();
  test_slow_alpha_step_in_bone();
  test_protons_only();
  test_join();
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: steps below 2 MeV per nucleon are scored with PSTAR (protons, deuterons) and ASTAR (alphas)\n");
  return 0;
}
