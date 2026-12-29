/*
 * Tests for the LET of several 4D phases or fractions (issue #148): numerators and denominators are summed and divided
 * once, each run weighted as its dose is, and in 4D what is deformed to the reference phase is energy per mass.
 *
 * Every expected value is worked out by hand in the test, and each case is built so that the wrong rules (the mean of
 * the finished LET maps; deforming energy instead of energy per mass; ignoring the weight) give a different number.
 * Built by `make test_let_accumulation` with the address and undefined-behaviour sanitizers.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_LET_accumulation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { NX = 3, NY = 6, NZ = 3, NVOX = NX * NY * NZ };

static int failures = 0;
#define CHECK(cond, msg) do { if (!(cond)) { printf("FAIL: %s (%s:%d)\n", msg, __FILE__, __LINE__); failures++; } } while (0)

static int close_to(double got, double want) { return fabs(got - want) <= 1e-5 * fabs(want); }

static int voxel(int x, int y, int z) { return x + NX * (y + NY * z); }

// A scoring grid and a CT on the same 3 x 6 x 3 grid of 1 mm voxels, of one density.
static DATA_config config;
static DATA_Scoring scoring;
static DATA_CT ct;
static DATA_4D_Fields fields;
static VAR_DATA identity[3 * NVOX], shift_y[3 * NVOX];	// deformation fields, in voxels: x, then y, then z

static void set_up(void) {
  memset(&config, 0, sizeof config);
  memset(&scoring, 0, sizeof scoring);
  memset(&ct, 0, sizeof ct);
  scoring.Nbr_voxels = NVOX; ct.Nbr_voxels = NVOX;
  scoring.GridSize[0] = NX; scoring.GridSize[1] = NY; scoring.GridSize[2] = NZ;
  ct.GridSize[0] = NX; ct.GridSize[1] = NY; ct.GridSize[2] = NZ;
  for (int a = 0; a < 3; a++) {
    scoring.VoxelLength[a] = 0.1f; ct.VoxelLength[a] = 0.1f;
    scoring.Length[a] = scoring.GridSize[a] * 0.1f; ct.Length[a] = scoring.Length[a];
    scoring.Grid_end[a] = scoring.Length[a];
    fields.Spacing[a] = 0.1f; fields.Origin[a] = 0.0f;
  }
  fields.GridSize[0] = 3; fields.GridSize[1] = NX; fields.GridSize[2] = NY; fields.GridSize[3] = NZ;
  scoring.LET = calloc(NVOX, sizeof *scoring.LET);
  scoring.LET_denominator = calloc(NVOX, sizeof *scoring.LET_denominator);
  ct.density = calloc(NVOX, sizeof *ct.density);
  for (int i = 0; i < NVOX; i++) shift_y[NVOX + i] = 1.0f;	// reference voxel (x, y, z) is at (x, y+1, z) in the phase
}

// One run: energy E (eV) left in voxel v at a LET of `let` keV/um. The voxel has the given density and every other
// voxel has density 7, so reading the density of the wrong voxel changes the answer.
static void one_run(int v, double E, double let, float density) {
  memset(scoring.LET, 0, NVOX * sizeof *scoring.LET);
  memset(scoring.LET_denominator, 0, NVOX * sizeof *scoring.LET_denominator);
  scoring.LET[v] = (VAR_SCORING)(E * let * 1e7);	// the numerator is in eV x eV/cm
  scoring.LET_denominator[v] = (VAR_SCORING)E;
  for (int i = 0; i < NVOX; i++) ct.density[i] = 7.0f;
  ct.density[v] = density;
}

static void test_is_accumulated(void) {
  config.Simu_4D_Mode = 0; config.Dose_4D_Accumulation = 0; config.Fraction_accumulation = 0;
  CHECK(LET_Is_Accumulated(&config) == 0, "a plain run is not accumulated");
  config.Simu_4D_Mode = 1;
  CHECK(LET_Is_Accumulated(&config) == 0, "4D phases written one by one are not accumulated");
  config.Dose_4D_Accumulation = 1;
  CHECK(LET_Is_Accumulated(&config) == 1, "4D with accumulation is accumulated");
  config.Simu_4D_Mode = 0;
  CHECK(LET_Is_Accumulated(&config) == 0, "the accumulation switch without 4D does nothing");
  config.Dose_4D_Accumulation = 0; config.Fraction_accumulation = 1;
  CHECK(LET_Is_Accumulated(&config) == 1, "fractions are accumulated");
  config.Fraction_accumulation = 0;
}

// Two fractions on one CT. The voxel gets 9 MeV at 2 keV/um, then 1 MeV at 12 keV/um.
// Dose-averaged: (9 x 2 + 1 x 12) / 10 = 3. The mean of the two LET maps would be 7.
static void test_two_fractions(void) {
  VAR_SCORING *num = calloc(NVOX, sizeof *num), *den = calloc(NVOX, sizeof *den);
  int v = voxel(1, 2, 1);
  one_run(v, 9e6, 2.0, 1.0f);  LET_Accumulate(num, den, &scoring, &ct, 1.0f, NULL, NULL, &config);
  one_run(v, 1e6, 12.0, 1.0f); LET_Accumulate(num, den, &scoring, &ct, 1.0f, NULL, NULL, &config);
  LET_Divide(num, den, NVOX);
  printf("two fractions: LET %.4f (dose-averaged 3, mean of the maps 7)\n", num[v]);
  CHECK(close_to(num[v], 3.0), "two fractions give the dose-averaged LET");
  CHECK(num[voxel(0, 0, 0)] == 0, "a voxel nothing was scored in has LET 0");
  free(num); free(den);
}

// The same two fractions, but one simulated particle of the second stands for 4 times as much dose (as a phase that
// delivers more of the plan does). (9 x 2 + 4 x 1 x 12) / (9 + 4) = 66 / 13.
static void test_weight(void) {
  VAR_SCORING *num = calloc(NVOX, sizeof *num), *den = calloc(NVOX, sizeof *den);
  int v = voxel(1, 2, 1);
  one_run(v, 9e6, 2.0, 1.0f);  LET_Accumulate(num, den, &scoring, &ct, 1.0f, NULL, NULL, &config);
  one_run(v, 1e6, 12.0, 1.0f); LET_Accumulate(num, den, &scoring, &ct, 4.0f, NULL, NULL, &config);
  LET_Divide(num, den, NVOX);
  printf("weighted fractions: LET %.4f (expected %.4f, unweighted 3)\n", num[v], 66.0 / 13.0);
  CHECK(close_to(num[v], 66.0 / 13.0), "a run counts in proportion to its weight");
  free(num); free(den);
}

// One fraction with weight 1 must give, to the last bit, what the plain division gives.
static void test_single_run_is_unchanged(void) {
  VAR_SCORING *num = calloc(NVOX, sizeof *num), *den = calloc(NVOX, sizeof *den);
  one_run(voxel(1, 2, 1), 1234567.0, 3.3333333, 1.0f);
  scoring.LET[voxel(2, 5, 2)] = 7.7e12f; scoring.LET_denominator[voxel(2, 5, 2)] = 123.456f;
  LET_Accumulate(num, den, &scoring, &ct, 1.0f, NULL, NULL, &config);
  LET_Divide(num, den, NVOX);
  LET_Divide(scoring.LET, scoring.LET_denominator, NVOX);
  CHECK(scoring.LET[voxel(1, 2, 1)] > 3.3f && scoring.LET[voxel(2, 5, 2)] > 0, "the plain division gave a LET");
  CHECK(memcmp(num, scoring.LET, NVOX * sizeof *num) == 0, "a single run is byte-identical to the plain division");
  free(num); free(den);
}

// Two phases. Phase 1 is the reference phase (no deformation, density 1). In phase 2 the tissue of reference voxel
// (0,2,1) sits in voxel (0,3,1) and is compressed to density 2.
//   phase 1: 1 MeV in the voxel at 2 keV/um.            energy per mass 1 (MeV per unit of mass)
//   phase 2: 6 MeV in the voxel at 12 keV/um, density 2. energy per mass 3
// The tissue got 3 times the dose in phase 2: (1 x 2 + 3 x 12) / 4 = 9.5.
// Deforming energy instead would give (1 x 2 + 6 x 12) / 7 = 10.571; the mean of the two LET maps 7.
static void test_two_phases(int independent_grid) {
  VAR_SCORING *num = calloc(NVOX, sizeof *num), *den = calloc(NVOX, sizeof *den);
  config.Independent_scoring_grid = independent_grid;
  one_run(voxel(0, 2, 1), 1e6, 2.0, 1.0f);  LET_Accumulate(num, den, &scoring, &ct, 1.0f, identity, &fields, &config);
  one_run(voxel(0, 3, 1), 6e6, 12.0, 2.0f); LET_Accumulate(num, den, &scoring, &ct, 1.0f, shift_y, &fields, &config);
  LET_Divide(num, den, NVOX);
  printf("two phases%s: LET %.4f (energy per mass 9.5, energy 10.571, mean of the maps 7)\n", independent_grid ? ", independent scoring grid" : "", num[voxel(0, 2, 1)]);
  CHECK(close_to(num[voxel(0, 2, 1)], 9.5), "two phases give the dose-averaged LET of the tissue");
  CHECK(num[voxel(0, 4, 1)] == 0, "a reference voxel whose tissue got nothing has LET 0");
  config.Independent_scoring_grid = 0;
  free(num); free(den);
}

// A voxel of density 0 has no mass: it adds nothing, and no infinity or NaN reaches the sums.
static void test_zero_density(void) {
  VAR_SCORING *num = calloc(NVOX, sizeof *num), *den = calloc(NVOX, sizeof *den);
  int v = voxel(1, 2, 1);
  one_run(v, 1e6, 2.0, 1.0f);
  scoring.LET[voxel(0, 0, 0)] = 5e13f; scoring.LET_denominator[voxel(0, 0, 0)] = 1e6f;
  ct.density[voxel(0, 0, 0)] = 0.0f;
  LET_Accumulate(num, den, &scoring, &ct, 1.0f, identity, &fields, &config);
  LET_Divide(num, den, NVOX);
  int finite = 1;
  for (int i = 0; i < NVOX; i++) finite = finite && isfinite(num[i]);
  CHECK(finite, "no infinity or NaN from a voxel of density 0");
  CHECK(num[voxel(0, 0, 0)] == 0, "a voxel of density 0 adds nothing");
  CHECK(close_to(num[v], 2.0), "the other voxels are not disturbed");
  free(num); free(den);
}

int main(void) {
  set_up();
  test_is_accumulated();
  test_two_fractions();
  test_weight();
  test_single_run_is_unchanged();
  test_two_phases(0);
  test_two_phases(1);
  test_zero_density();
  free(scoring.LET); free(scoring.LET_denominator); free(ct.density);
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: the LET of several phases or fractions is dose-averaged\n");
  return 0;
}
