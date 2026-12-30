/*
 * Regression test for issue #152: Simulate_Secondary_Protons False also stops the recoil protons from hydrogen.
 *
 * Compute_Elastic_PP did not read the switch, so those protons were still transported. A secondary that is not
 * transported leaves its energy where it was produced: that is what the inelastic interaction does, by returning the
 * energy to be scored. The recoil must follow the same rule, and no energy may be lost.
 *
 * Built by `make test_secondary_protons_off`. Run it from the repository root: it reads Materials/.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_hadron.h"
#include "include/compute_nuclear_interaction.h"
#include "include/data_config.h"
#include "include/data_ct.h"
#include "include/data_materials.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { N = 14, NVOX = N * N * N, HYDROGEN = 1, PROTONS = 2000, SAMPLES = 20000 };

static int failures = 0;
#define CHECK(cond, msg) do { if (!(cond)) { printf("FAIL: %s (%s:%d)\n", msg, __FILE__, __LINE__); failures++; } } while (0)

static DATA_config config;
static Materials *material;

// One hydrogen collision at a time, with the switch on and off, from the same random numbers.
static void test_one_collision(void) {
  static Hadron_buffer out_on[4], out_off[4];
  int transported = 0, still_transported = 0, below_cut = 0;
  double worst_deposit = 0, worst_proton = 0;
  for (int k = 0; k < SAMPLES; k++) {
    Hadron on, off;
    Init_particles(&on);
    on.v_type[0] = Proton; on.v_T[0] = 100 * UMeV; on.v_w[0] = 1; on.v_M[0] = 0.25;  // a weight that is not 1
    off = on;
    int n_on = 0, n_off = 0;
    pcg32_random_t r_on, r_off;
    pcg32_srandom_r(&r_on, 152u + k, 0u);
    r_off = r_on;
    config.Simulate_Secondary_Protons = 1;
    double dE_on = Compute_Nuclear_interaction(0, &on, material, HYDROGEN, out_on, &n_on, NULL, &r_on, &config);
    config.Simulate_Secondary_Protons = 0;
    double dE_off = Compute_Nuclear_interaction(0, &off, material, HYDROGEN, out_off, &n_off, NULL, &r_off, &config);
    transported += n_on;
    still_transported += n_off;
    below_cut += n_on == 0;
    // Per unit of weight, as hadron_step scores it: what was transported with the switch on is deposited with it off.
    double recoil = n_on ? out_on[0].T * out_on[0].M / on.v_M[0] : dE_on;
    worst_deposit = fmax(worst_deposit, fabs(dE_off - recoil));
    worst_proton = fmax(worst_proton, fabs(off.v_T[0] - on.v_T[0]) + fabs(off.v_u[0] - on.v_u[0]) + fabs(off.v_w[0] - on.v_w[0]));
  }
  config.Simulate_Secondary_Protons = 1;
  printf("%d collisions on hydrogen: %d recoils transported with the switch on (%d below the cut-off), %d with it off\n",
         SAMPLES, transported, below_cut, still_transported);
  CHECK(transported > 0.9 * SAMPLES && below_cut > 0, "switch on: recoils above the cut-off are transported, those below are not");
  CHECK(still_transported == 0, "switch off: no recoil proton from hydrogen is transported");
  CHECK(worst_deposit == 0, "switch off: the energy of the recoil is deposited on the spot");
  CHECK(worst_proton == 0, "the incident proton is the same with the switch on and off");
}

// Protons stopped in pure hydrogen, where elastic collisions are the only nuclear interaction: all their energy is scored.
static double transport(unsigned int secondaries, int *recoils) {
  static Hadron_buffer waiting[150];
  static DATA_CT ct;
  if (ct.density == NULL) {
    Init_CT_DATA(&ct, N, N, N, N, N, N);  // voxels of 1 cm
    for (int i = 0; i < NVOX; i++) { ct.material[i] = HYDROGEN; ct.density[i] = 1; }
  }
  config.Simulate_Secondary_Protons = secondaries;
  DATA_Scoring scoring = Init_Scoring(&config, &ct, 1);
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, 152u, 0u);
  Hadron h;
  Init_particles(&h);
  int started = 0, n = 0, busy = 1;
  *recoils = 0;
  while (busy) {
    busy = 0;
    for (int i = 0; i < VLENGTH; i++) {
      if (h.v_type[i] == Unknown && n > 0) Insert_particle(&h, i, &waiting[--n]);
      else if (h.v_type[i] == Unknown && started < PROTONS) {
        Hadron_buffer p = {0};
        p.type = Proton; p.T = 100 * UMeV; p.M = 1; p.charge = 1; p.mass = 1;
        p.x = 0.5 * N + 0.1; p.y = 3.1; p.z = 0.5 * N + 0.1; p.v = 1;
        Insert_particle(&h, i, &p);
        started++;
      }
      busy |= h.v_type[i] != Unknown;
    }
    int before = n;
    if (busy) hadron_step(&h, &scoring, material, &ct, waiting, &n, &rng, &config);
    *recoils += n - before;
  }
  double total = 0;
  for (int i = 0; i < NVOX; i++) total += scoring.energy[i];
  Free_Scoring(&scoring);
  config.Simulate_Secondary_Protons = 1;
  return total / (PROTONS * 100.0 * UMeV);
}

static void test_energy_is_kept(void) {
  int recoils_on, recoils_off;
  double on = transport(1, &recoils_on), off = transport(0, &recoils_off);
  printf("%d protons of 100 MeV in hydrogen: scored / incident energy %.6f with %d recoils transported; switch off %.6f with %d\n",
         PROTONS, on, recoils_on, off, recoils_off);
  CHECK(recoils_on > 50, "switch on: recoils are transported");
  CHECK(recoils_off == 0, "switch off: hadron_step produces no recoil to transport");
  CHECK(fabs(on - 1) < 1e-4, "switch on: all the energy is scored");
  CHECK(fabs(off - 1) < 1e-4, "switch off: all the energy is scored");
}

int main(void) {
  free(Init_Config(&config));
  config.Water_Material_ID = WATER_LABEL;
  config.Score_Energy = 1;
  config.Score_LET = 0;
  material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); return 1; }
  if (material[HYDROGEN].Nuclear_data_type != Proton_Proton) { printf("FAIL: material %d is not hydrogen\n", HYDROGEN); return 1; }
  test_one_collision();
  test_energy_is_kept();
  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: Simulate_Secondary_Protons False deposits hydrogen recoils on the spot\n");
  return 0;
}
