/*
 * Regression test for issue #169: the energy of a prompt gamma.
 *
 * A gamma in the first row of its table got its energy from memory before the table, and every other gamma came out
 * half a row too low, because the rows were read as the upper edges of their energy bins. They are the centres: known
 * gamma lines are in the row nearest to them (checked here for nitrogen's 2.313 MeV line).
 *
 * What is checked:
 *   1. a small table with answers worked out by hand, its two ends, empty rows, an empty table and a table of one row;
 *   2. every table in Materials/: energies stay inside the table, and their mean is the mean of the rows;
 *   3. nitrogen's 2.313 MeV line comes out around 2.313 MeV;
 *   4. the whole way through Compute_PromptGamma: all gammas are counted, and the spectrum's mean is right.
 * With the address sanitizer, so a read outside a table fails by itself.
 *
 * Built by `make test_prompt_gamma`. Run it from the repository root: it reads Materials/.
 */
#include "include/compute_nuclear_interaction.h"
#include "include/data_config.h"
#include "include/data_materials.h"
#include "include/define.h"
#include "include/struct.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void check(const char *what, double got, double expected, double tolerance) {
  int ok = fabs(got - expected) <= tolerance;
  printf("%s: %.6g, expected %.6g%s\n", what, got, expected, ok ? "" : "  FAIL");
  if (!ok) failures++;
}

static void test_small_table(void) {
  // Rows at 1, 2, 3 and 4 MeV with weights 1, 0, 2 and 1. The bins are 0.5-1.5, (empty), 2.5-3.5 and 3.5-4.5 MeV.
  VAR_DATA energy[] = {1, 2, 3, 4}, weight[] = {1, 0, 2, 1};
  DATA_PG table = {.Multiplicity = 1, .Nbr_data = 4, .Energy_list = energy, .Diff_Cross_section = weight};
  check("start of the first row", PromptGamma_energy(&table, 0.0), 0.5, 1e-6);
  check("middle of the first row", PromptGamma_energy(&table, 0.125), 1.0, 1e-6);
  check("the empty row is skipped", PromptGamma_energy(&table, 0.25), 2.5, 1e-6);
  check("middle of the third row", PromptGamma_energy(&table, 0.5), 3.0, 1e-6);
  check("middle of the last row", PromptGamma_energy(&table, 0.875), 4.0, 1e-6);
  check("end of the table", PromptGamma_energy(&table, 1.0), 4.5, 1e-6);

  // First row at zero: its bin starts at zero, not below. Rows of unequal width: the bin ends halfway to each neighbour.
  VAR_DATA from_zero[] = {0, 1, 3}, equal[] = {1, 1, 1};
  DATA_PG uneven = {.Multiplicity = 1, .Nbr_data = 3, .Energy_list = from_zero, .Diff_Cross_section = equal};
  check("first row at zero, start", PromptGamma_energy(&uneven, 0.0), 0.0, 1e-6);
  check("first row at zero, middle", PromptGamma_energy(&uneven, 1.0 / 6), 0.25, 1e-6);
  check("uneven rows, middle of the bin from 0.5 to 2", PromptGamma_energy(&uneven, 0.5), 1.25, 1e-6);
  check("uneven rows, end", PromptGamma_energy(&uneven, 1.0), 4.0, 1e-6);

  VAR_DATA zeros[] = {0, 0, 0};
  DATA_PG empty = {.Multiplicity = 1, .Nbr_data = 3, .Energy_list = from_zero, .Diff_Cross_section = zeros};
  check("a table of zeros gives no gamma", PromptGamma_energy(&empty, 0.5), -1, 0);
  DATA_PG none = {.Multiplicity = 1, .Nbr_data = 0, .Energy_list = NULL, .Diff_Cross_section = NULL};
  check("a table without rows gives no gamma", PromptGamma_energy(&none, 0.5), -1, 0);
  DATA_PG one = {.Multiplicity = 1, .Nbr_data = 1, .Energy_list = energy, .Diff_Cross_section = weight};
  check("a table of one row", PromptGamma_energy(&one, 0.5), 1, 0);
}

static double mean_of_rows(const DATA_PG *t) {
  double sum = 0, weighted = 0;
  for (int i = 0; i < t->Nbr_data; i++) {
    double E = t->Energy_list[i];
    if (i == 0 && t->Nbr_data > 1) {  // the first bin is cut at zero: its mean is not its row's energy
      double half = (t->Energy_list[1] - E) / 2;
      E = (fmax(0.0, E - half) + E + half) / 2;
    }
    sum += t->Diff_Cross_section[i];
    weighted += t->Diff_Cross_section[i] * E;
  }
  return weighted / sum;
}

static void test_shipped_tables(const Materials *material, unsigned int count) {
  const int samples = 20000;
  int tables = 0, outside = 0, wrong_mean = 0;
  for (unsigned int m = 1; m < count; m++) {
    for (int k = 0; material[m].PG_data != NULL && k < material[m].Nbr_PG_Energy; k++) {
      const DATA_PG *t = &material[m].PG_data[k];
      const int n = t->Nbr_data;
      const double top = n == 1 ? t->Energy_list[0] : t->Energy_list[n - 1] + (t->Energy_list[n - 1] - t->Energy_list[n - 2]) / 2;
      double mean = 0;
      for (int s = 0; s < samples; s++) {
        double E = PromptGamma_energy(t, (s + 0.5) / samples);
        if (!(E >= 0 && E <= top)) outside++;
        mean += E / samples;
      }
      double expected = mean_of_rows(t);
      if (fabs(mean - expected) > 0.002 * expected) {
        wrong_mean++;
        printf("%s, protons of %g MeV: mean %g MeV, expected %g\n", material[m].Name, material[m].PG_Energy_List[k], mean, expected);
      }
      tables++;
    }
  }
  check("shipped tables read", tables > 500, 1, 0);
  check("energies outside their table", outside, 0, 0);
  check("tables whose mean energy is not that of their rows", wrong_mean, 0, 0);
}

static const Materials *find(const Materials *material, unsigned int count, const char *name) {
  for (unsigned int m = 1; m < count; m++) if (strcmp(material[m].Name, name) == 0) return &material[m];
  printf("FAIL: no %s\n", name);
  exit(1);
}

// Protons of 3 MeV on nitrogen give almost only the 2.313 MeV line. Read as upper edges, its row covered 2 to 2.25 MeV.
static void test_nitrogen_line(const Materials *nitrogen) {
  const DATA_PG *t = &nitrogen->PG_data[0];
  check("nitrogen: first proton energy", nitrogen->PG_Energy_List[0], 3, 0);
  check("nitrogen: the middle of the table's gammas, MeV", PromptGamma_energy(t, 0.5), 2.313, 0.07);
}

// Copper at 150 MeV: about half of its gammas are in the first row, which was read from memory before the table.
static void test_whole_way(Materials *copper, DATA_config *config) {
  static Hadron h;
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, 169u, 0u);
  VAR_SCORING particles[1] = {0}, *spectrum = calloc(config->PG_Spectrum_NumBin, sizeof(VAR_SCORING));
  DATA_Scoring scoring;
  memset(&scoring, 0, sizeof scoring);
  scoring.Nbr_voxels = 1;
  for (int i = 0; i < 3; i++) { scoring.VoxelLength[i] = 2; scoring.GridSize[i] = 1; scoring.Length[i] = 2; scoring.Grid_end[i] = 2; }
  scoring.PG_particles = particles;
  scoring.PG_spectrum = spectrum;

  int row = -1;
  for (int k = 0; k < copper->Nbr_PG_Energy; k++) if (copper->PG_Energy_List[k] == 150) row = k;
  if (row < 0 || row + 1 >= copper->Nbr_PG_Energy) { printf("FAIL: copper has no 150 MeV row\n"); failures++; return; }

  Init_particles(&h);
  for (int i = 0; i < VLENGTH; i++) {
    h.v_type[i] = Proton; h.v_charge[i] = 1; h.v_mass[i] = 1; h.v_M[i] = 1; h.v_T[i] = 150 * UMeV;
    h.v_x[i] = h.v_y[i] = h.v_z[i] = 1; h.v_w[i] = 1;
  }
  const int samples = 20000;  // the voxel's sum is in single precision: with 200000 it drifts by 0.14%
  for (int s = 0; s < samples; s++) Compute_PromptGamma(0, &h, copper, &scoring, &rng, config);

  const double multiplicity = copper->PG_data[row].Multiplicity;
  check("copper: gammas counted per interaction", particles[0] / samples, multiplicity, 1e-3 * multiplicity);
  double sum = 0, mean = 0, last = spectrum[config->PG_Spectrum_NumBin - 1];
  for (unsigned int b = 0; b < config->PG_Spectrum_NumBin; b++) { sum += spectrum[b]; mean += spectrum[b] * (b + 0.5) * config->PG_Spectrum_Binning; }
  check("copper: gammas in the spectrum per interaction", sum / samples, multiplicity, 1e-3 * multiplicity);
  // The spectrum's last bin also holds everything above it (15 MeV), so the mean is compared below that only.
  const DATA_PG *t = &copper->PG_data[row];
  double expected = 0;
  const int fine = 1000000;
  int below = 0;
  for (int s = 0; s < fine; s++) {
    double E = PromptGamma_energy(t, (s + 0.5) / fine);
    if (E < (config->PG_Spectrum_NumBin - 1) * config->PG_Spectrum_Binning) { expected += E; below++; }
  }
  mean -= last * (config->PG_Spectrum_NumBin - 0.5) * config->PG_Spectrum_Binning;
  check("copper: mean gamma energy below 14.9 MeV", mean / (sum - last), expected / below, 0.03);
  free(spectrum);
}

int main(void) {
  static DATA_config config;
  free(Init_Config(&config));
  config.Score_PromptGammas = 1;  // before the materials are read: their gamma tables are read only then
  Materials *material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); return 1; }

  test_small_table();
  test_shipped_tables(material, config.Num_Materials);
  test_nitrogen_line(find(material, config.Num_Materials, "nitrogen"));
  test_whole_way((Materials *)find(material, config.Num_Materials, "copper"), &config);
  Free_Materials_DATA(material, config.Num_Materials);

  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: prompt gammas get their energy from their own row\n");
  return 0;
}
