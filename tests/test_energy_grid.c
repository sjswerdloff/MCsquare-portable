/*
 * Regression test for issue #137: the energy grid receives each particle's multiplicity * dE exactly
 * once, whatever the density.
 *
 * The deposit loop used to reuse the counter of the simd loop around it, so every value was deposited
 * several times, and some of those deposits were still the dose value (energy / density).
 *
 * Every number here is exactly representable in float, so the comparisons are exact.
 *
 * Built by `make test_energy_grid`.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_scoring.h"
#include <stdio.h>
#include <string.h>

// One particle per voxel, except that the last particle is outside the grid and must score nothing.
static int check(VAR_COMPUTE density, int dose_weighting, int score_energy) {
  VAR_SCORING energy[VLENGTH] = {0}, dose[VLENGTH] = {0};
  DATA_Scoring scoring;
  DATA_config config;
  memset(&scoring, 0, sizeof scoring);
  memset(&config, 0, sizeof config);
  scoring.Nbr_voxels = VLENGTH;
  scoring.dose = dose;
  scoring.energy = score_energy ? energy : NULL;  // as Init_Scoring leaves it
  config.Score_Energy = score_energy;
  config.Dose_weighting_algorithm = dose_weighting;

  ALIGNED_(64) int index[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE multiplicity[VLENGTH], dE[VLENGTH], v_density[VLENGTH], SPR[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
    index[i] = (i == VLENGTH - 1) ? -1 : i;
    multiplicity[i] = 2;
    dE[i] = 1 + i;
    v_density[i] = density;
    SPR[i] = 1;
  }
  Energy_Scoring_from_index(&scoring, index, multiplicity, dE, v_density, SPR, &config);

  int failures = 0;
  for (int i = 0; i < VLENGTH; i++) {
    double deposited = (i == VLENGTH - 1) ? 0 : 2.0 * (1 + i);
    double want_dose = dose_weighting == 0 ? deposited / density : deposited;
    double want_energy = score_energy ? deposited : 0;
    if (energy[i] != want_energy || dose[i] != want_dose) {
      printf("FAIL density %g, weighting %d, energy output %d, voxel %d: energy %g (expected %g), dose %g (expected %g)\n",
             (double)density, dose_weighting, score_energy, i, (double)energy[i], want_energy, (double)dose[i], want_dose);
      failures++;
    }
  }
  return failures;
}

// Every particle in the same voxel: a deposit loop that is vectorised would lose some of them (issue #139).
static int check_shared_voxel(void) {
  VAR_SCORING energy[1] = {0}, dose[1] = {0};
  DATA_Scoring scoring;
  DATA_config config;
  memset(&scoring, 0, sizeof scoring);
  memset(&config, 0, sizeof config);
  scoring.Nbr_voxels = 1;
  scoring.dose = dose;
  scoring.energy = energy;
  config.Score_Energy = 1;

  ALIGNED_(64) int index[VLENGTH] = {0};
  ALIGNED_(64) VAR_COMPUTE multiplicity[VLENGTH], dE[VLENGTH], density[VLENGTH], SPR[VLENGTH];
  double want = 0;
  for (int i = 0; i < VLENGTH; i++) {
    multiplicity[i] = 2;
    dE[i] = 1 + i;
    density[i] = 0.25;
    SPR[i] = 1;
    want += 2.0 * (1 + i);
  }
  Energy_Scoring_from_index(&scoring, index, multiplicity, dE, density, SPR, &config);
  if (energy[0] == want && dose[0] == want / 0.25) return 0;
  printf("FAIL shared voxel: energy %g (expected %g), dose %g (expected %g)\n",
         (double)energy[0], want, (double)dose[0], want / 0.25);
  return 1;
}

int main(void) {
  const VAR_COMPUTE densities[] = {0.25, 1, 2};
  int failures = 0;
  for (int d = 0; d < 3; d++)
    for (int weighting = 0; weighting < 2; weighting++)
      for (int score_energy = 0; score_energy < 2; score_energy++) failures += check(densities[d], weighting, score_energy);
  failures += check_shared_voxel();
  if (failures) return 1;
  printf("PASS: each deposit reaches the energy grid once, independent of density\n");
  return 0;
}
