/*
 * Regression test for issue #165: elastic scattering on copper above 150 MeV.
 *
 * Copper's elastic table ends at 150 MeV; every other nuclear table goes to 250 MeV. Above 150 MeV the sampling read
 * the row after the last one, for the cross section (Compute_Nuclear_interaction) and for the angles
 * (Compute_Elastic_ICRU). Brass is copper and lead.
 *
 * What is checked, with expected values worked out here from the numbers in Materials/ (barn):
 *   1. the row function stays inside a list at, below and above its ends;
 *   2. copper's elastic cross section above 150 MeV is the straight line through the last two points, never negative;
 *   3. in brass at 200 MeV the kinds of interaction come out in the proportions of those cross sections, so the
 *      sampling agrees with the table (inelastic interactions had disappeared);
 *   4. the angles at 200 MeV are those of the 150 MeV distribution.
 * With the address sanitizer, so a read outside a table fails by itself.
 *
 * Built by `make test_copper_elastic`. Run it from the repository root: it reads Materials/.
 */
#include "include/compute_nuclear_interaction.h"
#include "include/data_config.h"
#include "include/data_materials.h"
#include "include/data_nuclear.h"
#include "include/define.h"
#include "include/struct.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define COPPER_LABEL 10
#define LEAD_LABEL 12
#define BRASS_LABEL 78

// Cross sections in barn, copied from Materials/<element>/ICRU_Nuclear_{elastic,inelastic}.dat. They are ICRU 63's, except
// copper's elastic ones: those are the sums of its angular table from 5 degrees (Materials/copper/README.txt, issue #177).
static const double CU_A = 63.546, PB_A = 207.22;
static const double CU_EL_130 = 0.622030, CU_EL_140 = 0.539317, CU_EL_150 = 0.474909, CU_INEL_200 = 0.739000;
static const double PB_EL_200 = 1.284401, PB_INEL_200 = 1.685000, PB_EL_250 = 1.063106, PB_INEL_250 = 1.702000, CU_INEL_250 = 0.739000;
// Brass by mass, Materials/Brass/Material_Properties.dat.
static const double BRASS_CU = 0.8637729, BRASS_PB = 0.1362271;

static int failures = 0;
static Materials *material;
static DATA_config config;

static void check(const char *what, double got, double expected, double tolerance) {
  int ok = fabs(got - expected) <= tolerance;
  printf("%s: %.6g, expected %.6g%s\n", what, got, expected, ok ? "" : "  FAIL");
  if (!ok) failures++;
}

static double barn_to_cm2_per_g(double barn, double atomic_weight) { return N_AVO * 1e-24 * barn / atomic_weight; }

// Copper's elastic cross section above 150 MeV as the fix defines it, in barn: the line through 140 and 150 MeV, not
// below zero. It reaches zero at 223.7 MeV.
static double copper_line(double MeV) { return fmax(0.0, CU_EL_150 + (MeV - 150) * (CU_EL_150 - CU_EL_140) / 10); }

static void test_row_stays_inside(void) {
  VAR_DATA list[4] = {10, 20, 30, 40};
  const double energy[] = {-5, 0, 5, 10, 15, 20, 25, 35, 40, 45, 1e6};
  const int row[] = {0, 0, 0, 0, 0, 0, 1, 2, 2, 2, 2};
  char what[80];
  for (unsigned k = 0; k < sizeof energy / sizeof energy[0]; k++) {
    snprintf(what, sizeof what, "row: energy %g in a list of 10, 20, 30, 40", energy[k]);
    check(what, Nuclear_energy_row(energy[k], list, 4), row[k], 0);
  }
  VAR_DATA two[2] = {10, 20};
  check("row: below a list of two", Nuclear_energy_row(5, two, 2), 0, 0);
  check("row: above a list of two", Nuclear_energy_row(500, two, 2), 0, 0);
}

static void test_copper_cross_section(void) {
  Materials *cu = &material[COPPER_LABEL];
  check("copper: last elastic energy in the table, MeV", cu->Elastic_Energy_List[cu->Nbr_Elastic_Energy - 1], 150, 0);
  char what[100];
  // Inside the table: plain interpolation (the control on the units).
  double at_135 = barn_to_cm2_per_g(0.5 * (CU_EL_130 + CU_EL_140), CU_A);
  check("copper: elastic at 135 MeV, inside the table", Nuclear_elastic_cross_section(cu, 135), at_135, 1e-5 * at_135);
  const double above[] = {150, 160, 180, 200, 210, 223, 224, 240, 249, 249.5, 250};
  for (unsigned k = 0; k < sizeof above / sizeof above[0]; k++) {
    double expected = barn_to_cm2_per_g(copper_line(above[k]), CU_A);
    snprintf(what, sizeof what, "copper: elastic at %g MeV (%.4f barn)", above[k], copper_line(above[k]));
    check(what, Nuclear_elastic_cross_section(cu, above[k]), expected, 1e-4 * barn_to_cm2_per_g(CU_EL_150, CU_A));
  }
  // The mixture's table holds the same value: brass at 200 MeV is its four parts.
  double brass_200 = BRASS_CU * barn_to_cm2_per_g(copper_line(200) + CU_INEL_200, CU_A) + BRASS_PB * barn_to_cm2_per_g(PB_EL_200 + PB_INEL_200, PB_A);
  check("brass: table at 200 MeV is the sum of its parts", material[BRASS_LABEL].Interp_Total_Nuclear_Cross_Section[200], brass_200, 1e-4 * brass_200);
  // Where copper's line has reached zero the table must not go below copper's inelastic part plus lead.
  int negative = 0;
  for (int row = 8; row <= NUCLEAR_LAST_ROW; row++) if (material[BRASS_LABEL].Interp_Total_Nuclear_Cross_Section[row] <= 0) negative++;
  check("brass: table rows from 8 to 250 MeV that are zero or negative", negative, 0, 0);
  // The last row, at 250 MeV (issue #154): copper's elastic part is zero there, the other three parts are data.
  double brass_250 = BRASS_CU * barn_to_cm2_per_g(CU_INEL_250, CU_A) + BRASS_PB * barn_to_cm2_per_g(PB_EL_250 + PB_INEL_250, PB_A);
  check("brass: table at 250 MeV is the sum of its parts", material[BRASS_LABEL].Interp_Total_Nuclear_Cross_Section[NUCLEAR_LAST_ROW], brass_250, 1e-4 * brass_250);
}

static void set_up(Hadron *h, double MeV) {
  Init_particles(h);
  for (int i = 0; i < VLENGTH; i++) {
    h->v_type[i] = Proton; h->v_charge[i] = 1; h->v_mass[i] = 1; h->v_M[i] = 1; h->v_T[i] = MeV * UMeV;
    h->v_x[i] = h->v_y[i] = h->v_z[i] = 1; h->v_u[i] = 0; h->v_v[i] = 0; h->v_w[i] = 1;
  }
  Update_Hadron(h);
}

// Brass at 200 MeV: of the interactions selected, the share that is inelastic (the particle is removed) and the share
// that is elastic (it goes on, deflected) must be those of the cross sections. Lead and copper are not told apart.
static void test_brass_proportions(double MeV, double cu_el, double cu_inel, double pb_el, double pb_inel) {
  static Hadron h;
  static Hadron_buffer secondary[8];
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, 165u, 0u);
  const int samples = 100000;
  int inelastic = 0, elastic = 0, none = 0, bad = 0;
  for (int n = 0; n < samples; n++) {
    set_up(&h, MeV);
    const VAR_COMPUTE T_before = h.v_T[0];
    int Nbr_secondaries = 0;
    VAR_COMPUTE local = Compute_Nuclear_interaction(0, &h, material, BRASS_LABEL, secondary, &Nbr_secondaries, NULL, &rng, &config);
    if (h.v_type[0] == Unknown) inelastic++;
    else if (!isfinite(h.v_T[0]) || !isfinite(h.v_w[0]) || !isfinite(local) || h.v_T[0] > T_before) bad++;
    else if (h.v_T[0] == T_before && h.v_w[0] == 1) none++;
    else elastic++;
  }
  double el = BRASS_CU * cu_el / CU_A + BRASS_PB * pb_el / PB_A;
  double inel = BRASS_CU * cu_inel / CU_A + BRASS_PB * pb_inel / PB_A;
  char what[100];
  snprintf(what, sizeof what, "brass at %g MeV: share of selected interactions that are inelastic", MeV);
  check(what, (double)inelastic / samples, inel / (el + inel), 0.006);
  snprintf(what, sizeof what, "brass at %g MeV: share that are elastic", MeV);
  check(what, (double)elastic / samples, el / (el + inel), 0.006);
  snprintf(what, sizeof what, "brass at %g MeV: selected and nothing happened", MeV);
  check(what, (double)none / samples, 0, 0.002);
  snprintf(what, sizeof what, "brass at %g MeV: results that are not finite or gained energy", MeV);
  check(what, bad, 0, 0);
}

// Angles in copper. The table is a cumulative distribution over 36 angles; above 150 MeV the 150 MeV row is held. With
// the same random numbers the centre-of-mass angle is then the same at 150 and at 200 MeV, and for a nucleus this
// heavy the angle in the laboratory differs from it by about 1%. A distribution extrapolated from 140 and 150 MeV to
// 200 MeV is not the same one.
static void angles(double MeV, double *mean, double *beyond_20_deg, int *bad) {
  static Hadron h;
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, 150u, 0u);
  const int samples = 100000;
  double sum = 0;
  int wide = 0;
  *bad = 0;
  for (int n = 0; n < samples; n++) {
    set_up(&h, MeV);
    VAR_COMPUTE local = Compute_Elastic_ICRU(0, &h, &material[COPPER_LABEL], &rng);
    if (!isfinite(h.v_w[0]) || !isfinite(h.v_T[0]) || !isfinite(local) || local < 0) { (*bad)++; continue; }
    double deg = acos(fmax(-1.0, fmin(1.0, h.v_w[0]))) * 180 / M_PI;
    sum += deg;
    if (deg > 20) wide++;
  }
  *mean = sum / samples;
  *beyond_20_deg = (double)wide / samples;
}

static void test_copper_angles(void) {
  double mean_150, wide_150, mean_200, wide_200, mean_249, wide_249;
  int bad_150, bad_200, bad_249;
  angles(150, &mean_150, &wide_150, &bad_150);
  angles(200, &mean_200, &wide_200, &bad_200);
  angles(250, &mean_249, &wide_249, &bad_249);
  check("copper angles: results not finite at 150, 200 or 250 MeV", bad_150 + bad_200 + bad_249, 0, 0);
  check("copper angles: mean angle at 200 MeV over that at 150 MeV", mean_200 / mean_150, 1.0, 0.02);
  check("copper angles: share beyond 20 degrees at 200 MeV over that at 150 MeV", wide_200 / wide_150, 1.0, 0.03);
  check("copper angles: mean angle at 250 MeV over that at 150 MeV", mean_249 / mean_150, 1.0, 0.02);
}

int main(void) {
  test_row_stays_inside();  // before the materials are read, which uses it
  free(Init_Config(&config));
  material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); return 1; }
  if (strcmp(material[COPPER_LABEL].Name, "copper") != 0 || strcmp(material[LEAD_LABEL].Name, "lead") != 0 ||
      strcmp(material[BRASS_LABEL].Name, "Brass") != 0) {
    printf("FAIL: material labels moved: %s, %s, %s\n", material[COPPER_LABEL].Name, material[LEAD_LABEL].Name, material[BRASS_LABEL].Name);
    return 1;
  }

  test_copper_cross_section();
  test_brass_proportions(200.0, copper_line(200), CU_INEL_200, PB_EL_200, PB_INEL_200);
  // Between 249 and 250 MeV, which interacts since issue #154: copper has no elastic part left, lead's is data. The
  // values at 250 MeV stand for 249.5 MeV; lead's elastic part is 2% higher there, well inside the tolerance.
  test_brass_proportions(249.5, 0.0, CU_INEL_250, PB_EL_250, PB_INEL_250);
  test_copper_angles();

  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: elastic scattering on copper above 150 MeV stays inside its table\n");
  return 0;
}
