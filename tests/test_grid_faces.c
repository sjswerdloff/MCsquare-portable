/*
 * Regression test for issue #206: a position on a face of the CT gets a voxel of its own row, column and slice.
 *
 * - A live particle at x = 0, or so close to a far face that the division rounds up, is in the last voxel of that axis.
 *   It used to get the first voxel of the next row.
 * - The CT voxel for a scoring voxel is the nearest one. On a far face it used to be of another row, or one past the end.
 * - Trilinear_Interpolation compares a position with the grid before it converts it to int.
 *
 * Built by `make test_grid_faces`, with the address sanitizer. Run it from the repository root.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_geometry.h"
#include "include/compute_math.h"
#include "include/compute_scoring.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { NX = 4, NY = 5, NZ = 6 };
static int failures = 0;

static int voxel(int column, int row, int slice) { return column + NX * (row + NY * slice); }

static DATA_CT make_ct(float spacing) {
  DATA_CT ct;
  memset(&ct, 0, sizeof(ct));
  const int size[3] = {NX, NY, NZ};
  for (int a = 0; a < 3; a++) { ct.GridSize[a] = size[a]; ct.VoxelLength[a] = spacing; ct.Length[a] = spacing * size[a]; }
  ct.Nbr_voxels = NX * NY * NZ;
  return ct;
}

// The particle in every lane; `expected` is -1 for one that must be finished.
static void check_particle(DATA_CT *ct, float x, float y, float z, int expected, const char *name) {
  ALIGNED_(64) Hadron h;
  ALIGNED_(64) int v_index[VLENGTH];
  memset(&h, 0, sizeof(h));
  for (int i = 0; i < VLENGTH; i++) { h.v_x[i] = x; h.v_y[i] = y; h.v_z[i] = z; h.v_type[i] = Proton; }
  get_CT_Offset(&h, ct, v_index);
  for (int i = 0; i < VLENGTH; i++) {
    int got = h.v_type[i] == Unknown ? -1 : v_index[i];
    if (got != expected) { printf("FAIL: particle %s: voxel %d, expected %d\n", name, got, expected); failures++; return; }
  }
}

static void test_particles(void) {
  DATA_CT ct = make_ct(0.25f);  // every face is an exact float
  const float lx = ct.Length[0], ly = ct.Length[1], lz = ct.Length[2], x = 0.375f, y = 0.625f, z = 0.625f;
  const int c = 2, r = 2, s = 2;  // the columns run backwards in x
  check_particle(&ct, x, y, z, voxel(c, r, s), "in the middle");
  check_particle(&ct, 0.0f, y, z, voxel(NX - 1, r, s), "on the low x face");
  check_particle(&ct, 1e-12f, y, z, voxel(NX - 1, r, s), "just inside the low x face");
  check_particle(&ct, 0.0f, nextafterf(ly, 0), nextafterf(lz, 0), voxel(NX - 1, NY - 1, NZ - 1), "in the last corner");
  check_particle(&ct, nextafterf(lx, 0), 0.0f, 0.0f, voxel(0, 0, 0), "in the first corner");
  check_particle(&ct, 0.25f, 0.25f, 0.25f, voxel(3, 1, 1), "on inner faces");
  check_particle(&ct, -1e-6f, y, z, -1, "outside the low x face");
  check_particle(&ct, lx, y, z, -1, "on the high x face");
  check_particle(&ct, x, ly, z, -1, "on the high y face");
  check_particle(&ct, x, y, lz, -1, "on the high z face");
  check_particle(&ct, NAN, y, z, -1, "without a position");

  // Spacings that are not exact: the last position inside the CT is in the last voxel, whatever the division gives.
  for (int k = 1; k <= 400; k++) {
    DATA_CT t = make_ct(0.01f * k);
    const float in = 1.5f * t.VoxelLength[0];  // the middle of row 1, slice 1 and column NX-2
    check_particle(&t, in, nextafterf(t.Length[1], 0), in, voxel(NX - 2, NY - 1, 1), "at the end of y");
    check_particle(&t, in, in, nextafterf(t.Length[2], 0), voxel(NX - 2, 1, NZ - 1), "at the end of z");
    check_particle(&t, nextafterf(0, 1), in, in, voxel(NX - 1, 1, 1), "at the start of x");
  }
}

// One scoring voxel with its centre at a chosen point. The density map has exactly one value for each voxel.
static void check_scoring(DATA_CT *ct, float x, float y, float z, int expected, const char *name) {
  DATA_Scoring grid;
  memset(&grid, 0, sizeof(grid));
  const float at[3] = {x, y, z};
  for (int a = 0; a < 3; a++) { grid.GridSize[a] = 1; grid.VoxelLength[a] = grid.Length[a] = 0.25f; grid.Offset[a] = at[a] - 0.125f; }
  grid.Nbr_voxels = 1;
  int got = Scoring_to_CT_index(0, &grid, ct);
  if (got != expected) { printf("FAIL: scoring voxel %s: CT voxel %d, expected %d\n", name, got, expected); failures++; }
}

static void test_scoring_voxels(void) {
  DATA_CT ct = make_ct(0.25f);
  const float lx = ct.Length[0], ly = ct.Length[1], lz = ct.Length[2], x = 0.375f, y = 0.625f, z = 0.625f;
  check_scoring(&ct, x, y, z, voxel(2, 2, 2), "in the middle");
  check_scoring(&ct, 0.0f, y, z, voxel(3, 2, 2), "on the low x face");
  check_scoring(&ct, lx, y, z, voxel(0, 2, 2), "on the high x face");
  check_scoring(&ct, x, ly, z, voxel(2, 4, 2), "on the high y face");
  check_scoring(&ct, x, y, lz, voxel(2, 2, 5), "on the high z face");
  check_scoring(&ct, 0.0f, ly, lz, voxel(3, 4, 5), "on the last corner");
  check_scoring(&ct, -9.0f, -9.0f, -9.0f, voxel(3, 0, 0), "outside, low");
  check_scoring(&ct, 9.0f, 9.0f, 9.0f, voxel(0, 4, 5), "outside, high");

  // A scoring voxel that covers the whole CT looks at every corner: only voxel 7 has a low density.
  ct.density = malloc(ct.Nbr_voxels * sizeof(*ct.density));  // the address sanitizer reports a read past its end
  for (int low = 0; low < 2; low++) {
    for (int i = 0; i < ct.Nbr_voxels; i++) ct.density[i] = low && i == voxel(3, 4, 5) ? 0.001 : 1.0;
    DATA_Scoring grid;
    memset(&grid, 0, sizeof(grid));
    for (int a = 0; a < 3; a++) { grid.GridSize[a] = 1; grid.VoxelLength[a] = grid.Length[a] = ct.Length[a]; }
    grid.Nbr_voxels = 1;
    int got = Voxel_contains_low_density(0, &grid, &ct);
    if (got != low) { printf("FAIL: low density in the last voxel: %d, expected %d\n", got, low); failures++; }
  }
  free(ct.density);
}

static void test_interpolation(void) {
  int size[3] = {NX, NY, NZ};
  VAR_DATA *image = malloc(NX * NY * NZ * sizeof(*image));
  for (int s = 0; s < NZ; s++) for (int r = 0; r < NY; r++) for (int c = 0; c < NX; c++) image[voxel(c, r, s)] = c + 10 * r + 100 * s;
  const struct { VAR_DATA at[3]; float expected; const char *name; } cases[] = {
    {{1.5f, 2.25f, 3.5f}, 374.0f, "inside"}, {{0, 0, 0}, 0.0f, "first voxel"}, {{3, 4, 5}, 543.0f, "last voxel"},
    {{2.5f, 3.5f, 4.5f}, 487.5f, "in the last cell"}, {{-0.5f, 1, 1}, 110.0f, "just before the start"},
    {{3.5f, 4.5f, 5.5f}, 543.0f, "just past the end"}, {{1e30f, 1, 1}, 113.0f, "far past the end"},
    {{-1e30f, 1, 1}, 110.0f, "far before the start"}, {{INFINITY, -INFINITY, 1}, 103.0f, "infinite"},
    {{NAN, 1, 1}, 110.0f, "not a number"},
  };
  for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); k++) {
    VAR_DATA at[3] = {cases[k].at[0], cases[k].at[1], cases[k].at[2]};
    float got = Trilinear_Interpolation(at, image, size);
    if (!(fabsf(got - cases[k].expected) < 1e-3f)) { printf("FAIL: interpolation %s: %f, expected %f\n", cases[k].name, got, cases[k].expected); failures++; }
  }
  free(image);
}

int main(void) {
  test_particles();
  test_scoring_voxels();
  test_interpolation();
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: positions on the faces of the grid\n");
  return 0;
}
