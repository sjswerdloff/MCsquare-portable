/*
 * Regression test for issue #188: a point gets its own voxel of a separate scoring grid, or none.
 *
 * In y and z a voxel holds its low face and not its high one. In x the columns run backwards, so there it is the other
 * way round. So a point on the low x face, the high y face or the high z face of the grid is in no voxel.
 *
 * Built by `make test_scoring_grid`. Run it from the repository root: it reads Materials/.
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

static int failures = 0;
#define CHECK(cond, msg) do { if (!(cond)) { printf("FAIL: %s (%s:%d)\n", msg, __FILE__, __LINE__); failures++; } } while (0)

static DATA_Scoring make_grid(int nx, int ny, int nz, float ox, float oy, float oz, float spacing) {
  static DATA_config config;
  static DATA_CT ct;  // its origin is 0
  config.Independent_scoring_grid = 1;
  config.Scoring_grid_size[0] = nx; config.Scoring_grid_size[1] = ny; config.Scoring_grid_size[2] = nz;
  config.Scoring_origin[0] = ox; config.Scoring_origin[1] = oy; config.Scoring_origin[2] = oz;
  for (int a = 0; a < 3; a++) config.Scoring_voxel_spacing[a] = spacing;
  return Init_Scoring(&config, &ct, 0);
}

// The point in every lane of get_scoring_index, and in get_single_scoring_index: all must give the same voxel.
static void check_point(DATA_Scoring *grid, float x, float y, float z, int expected, const char *name) {
  ALIGNED_(64) VAR_COMPUTE v_x[VLENGTH], v_y[VLENGTH], v_z[VLENGTH];
  ALIGNED_(64) int v_index[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) { v_x[i] = x; v_y[i] = y; v_z[i] = z; }
  get_scoring_index(grid, v_x, v_y, v_z, v_index);
  int wrong = 0;
  for (int i = 0; i < VLENGTH; i++) wrong += v_index[i] != expected;
  int single = get_single_scoring_index(grid, x, y, z);
  if (wrong || single != expected) {
    printf("FAIL: %s: expected %d, get_scoring_index gave %d, get_single_scoring_index gave %d (grid of %d voxels)\n",
           name, expected, v_index[0], single, grid->Nbr_voxels);
    failures++;
  }
}

// 4 x 5 x 6 voxels of 0.25 cm from (1, 2, 3) to (2, 3.25, 4.5): every face is an exact float.
static void test_faces(void) {
  DATA_Scoring g = make_grid(4, 5, 6, 1.0f, 2.0f, 3.0f, 0.25f);
  const float x = 1.375f, y = 2.625f, z = 3.625f;  // the middle of column 2, row 2, slice 2
  const float up = 100.0f, down = -100.0f;
  #define VOXEL(c, r, s) ((c) + 4 * ((r) + 5 * (s)))
  check_point(&g, x, y, z, VOXEL(2, 2, 2), "the middle of a voxel");

  check_point(&g, 1.0f, y, z, -1, "on the low x face");
  check_point(&g, nextafterf(1.0f, down), y, z, -1, "just outside the low x face");
  check_point(&g, nextafterf(1.0f, up), y, z, VOXEL(3, 2, 2), "just inside the low x face");
  check_point(&g, 2.0f, y, z, VOXEL(0, 2, 2), "on the high x face");
  check_point(&g, nextafterf(2.0f, up), y, z, -1, "just outside the high x face");
  check_point(&g, nextafterf(2.0f, down), y, z, VOXEL(0, 2, 2), "just inside the high x face");

  check_point(&g, x, 2.0f, z, VOXEL(2, 0, 2), "on the low y face");
  check_point(&g, x, nextafterf(2.0f, down), z, -1, "just outside the low y face");
  check_point(&g, x, nextafterf(2.0f, up), z, VOXEL(2, 0, 2), "just inside the low y face");
  check_point(&g, x, 3.25f, z, -1, "on the high y face");
  check_point(&g, x, nextafterf(3.25f, up), z, -1, "just outside the high y face");
  check_point(&g, x, nextafterf(3.25f, down), z, VOXEL(2, 4, 2), "just inside the high y face");

  check_point(&g, x, y, 3.0f, VOXEL(2, 2, 0), "on the low z face");
  check_point(&g, x, y, nextafterf(3.0f, down), -1, "just outside the low z face");
  check_point(&g, x, y, nextafterf(3.0f, up), VOXEL(2, 2, 0), "just inside the low z face");
  check_point(&g, x, y, 4.5f, -1, "on the high z face");
  check_point(&g, x, y, nextafterf(4.5f, up), -1, "just outside the high z face");
  check_point(&g, x, y, nextafterf(4.5f, down), VOXEL(2, 2, 5), "just inside the high z face");

  check_point(&g, 2.0f, 2.0f, 4.5f, -1, "on the high z face, first column and row (one past the last voxel)");
  check_point(&g, nextafterf(1.0f, up), nextafterf(3.25f, down), nextafterf(4.5f, down), g.Nbr_voxels - 1, "just inside the last voxel");
  check_point(&g, 2.0f, 2.0f, 3.0f, 0, "the corner of voxel 0");
  Free_Scoring(&g);
}

// 0.15 cm is not an exact float, so a point just inside a face can round onto it. It must never come out in another
// row or slice than its own.
static void test_rounding_at_the_faces(void) {
  const int n = 100;
  DATA_Scoring g = make_grid(n, n, n, 0.1f, 0.1f, 0.1f, 0.15f);
  int wrong = 0, points = 0;
  for (int axis = 0; axis < 3; axis++) {
    for (int side = 0; side < 2; side++) {
      float p[3] = {7.0f, 7.0f, 7.0f};
      const int middle = get_single_scoring_index(&g, p[0], p[1], p[2]);
      const int at[3] = {middle % n, (middle / n) % n, middle / (n * n)};
      p[axis] = side ? g.Grid_end[axis] : g.Offset[axis];
      for (int k = 0; k < 50; k++) {
        int index = get_single_scoring_index(&g, p[0], p[1], p[2]);
        points++;
        if (index != -1) {
          const int got[3] = {index % n, (index / n) % n, index / (n * n)};
          const int edge = (side == (axis != 0)) ? n - 1 : 0;
          for (int a = 0; a < 3; a++) wrong += got[a] != (a == axis ? edge : at[a]);
        }
        p[axis] = nextafterf(p[axis], 7.0f);
      }
    }
  }
  printf("%d points within 50 floats of a face: %d in a wrong voxel\n", points, wrong);
  CHECK(points == 300 && wrong == 0, "a point near a face is in the voxel at that face, or in none");
  Free_Scoring(&g);
}

// The engine with a grid equal to the CT's: once a lane has finished, its position is not a number.
static void test_engine_with_finished_lanes(void) {
  enum { NX = 5, NY = 60, NZ = 5, NVOX = NX * NY * NZ };
  static DATA_config config;
  static Hadron_buffer secondary[150];
  pcg32_random_t rng;
  free(Init_Config(&config));
  config.Water_Material_ID = WATER_LABEL;
  config.Ecut_Pro = 0.5; config.D_Max = 0.2; config.Epsilon_Max = 0.25; config.Te_Min = 0.05;
  config.Independent_scoring_grid = 1;
  Materials *material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); exit(1); }
  DATA_CT *ct = calloc(1, sizeof *ct);
  Init_CT_DATA(ct, NX, NY, NZ, NX * 0.1f, NY * 0.1f, NZ * 0.1f);
  for (int i = 0; i < NVOX; i++) { ct->material[i] = WATER_LABEL; ct->density[i] = 1.0f; }
  DATA_Scoring g = make_grid(NX, NY, NZ, 0.0f, 0.0f, 0.0f, 0.1f);
  pcg32_srandom_r(&rng, 188u, 0u);

  // One proton along -y in lane 0; the other lanes never held a particle.
  Hadron h;
  Init_particles(&h);
  h.v_x[0] = 0.25f; h.v_y[0] = 3.05f; h.v_z[0] = 0.25f;
  h.v_u[0] = 0.0f; h.v_v[0] = -1.0f; h.v_w[0] = 0.0f;
  h.v_T[0] = 30.0 * UMeV; h.v_M[0] = 1.0f; h.v_charge[0] = 1.0f; h.v_mass[0] = 1.0f;
  h.v_type[0] = Proton;
  int steps = 0, not_a_number = 0;
  while (h.v_type[0] != Unknown && steps < 1000) {
    int nsec = 0;
    hadron_step(&h, &g, material, ct, secondary, &nsec, &rng, &config);
    steps++;
    for (int i = 1; i < VLENGTH; i++) not_a_number += isnan(h.v_x[i]) != 0;
  }
  double sum = 0;
  for (int i = 0; i < NVOX; i++) sum += g.dose[i] / UMeV;
  printf("engine: %d steps, %d positions not a number, %.3f MeV of 30 scored, voxel 0 holds %g\n", steps, not_a_number, sum, g.dose[0]);
  CHECK(not_a_number > 0, "the finished lanes have positions that are not a number");
  CHECK(fabs(sum - 30.0) < 0.01, "the proton's energy is in the separate grid");
  CHECK(g.dose[0] == 0.0f, "and none of it in voxel 0");
  Free_Scoring(&g);
  Free_CT_DATA(ct);
  Free_Materials_DATA(material, config.Num_Materials);
}

// After the tests above: if such a point is converted to int, the sanitizer ends the program.
static void test_not_a_number(void) {
  DATA_Scoring g = make_grid(4, 5, 6, 1.0f, 2.0f, 3.0f, 0.25f);
  const float bad[] = {NAN, INFINITY, -INFINITY, 1e30f, -1e30f};
  const char *names[] = {"not a number", "infinity", "-infinity", "1e30", "-1e30"};
  for (int k = 0; k < 5; k++) {
    check_point(&g, bad[k], 2.625f, 3.625f, -1, names[k]);
    check_point(&g, 1.375f, bad[k], 3.625f, -1, names[k]);
    check_point(&g, 1.375f, 2.625f, bad[k], -1, names[k]);
    check_point(&g, bad[k], bad[k], bad[k], -1, names[k]);
  }
  Free_Scoring(&g);
}

int main(void) {
  setvbuf(stdout, NULL, _IONBF, 0);  // the sanitizer's exit would lose buffered lines
  test_faces();
  test_rounding_at_the_faces();
  printf("%d failures before the points that are not numbers\n", failures);
  test_not_a_number();
  test_engine_with_finished_lanes();
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: every point gets its own voxel of the separate grid, or none\n");
  return 0;
}
