/*
 * Regression tests for the ends of the nuclear energy range (issue #154).
 *
 * The expected cross sections are worked out here from the numbers in Materials/oxygen and Materials/carbon
 * (ICRU 63, in barn) and from the proton-proton formula, not read back from the engine's table:
 *
 *   mass cross section (cm2/g) = fraction by mass x N_AVO x 1e-24 x (elastic + inelastic, barn) / atomic weight
 *
 * Top of the range. The data go to 250 MeV. The engine used none of it from 249 MeV up: in water the cross section was
 * zero there, and in a pure element it was a straight line extrapolated from the element's lowest energies.
 *
 * Bottom of the range. Interactions on oxygen are allowed above 7 MeV and the data start at 7 MeV, but a mixture's
 * table row at 7 MeV was left empty, so between 7 and 8 MeV the cross section climbed from zero.
 *
 * Deuterons and alphas (issue #146). The tables are for protons; a secondary deuteron or alpha was given the proton's
 * cross section at its total kinetic energy and then the proton's interaction. It now has none.
 *
 * Built by `make test_nuclear_range`. Run it from the repository root: it reads Materials/.
 */
#include "include/compute_nuclear_interaction.h"
#include "include/data_beam_model.h"
#include "include/data_config.h"
#include "include/data_materials.h"
#include "include/define.h"
#include "include/struct.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CARBON_LABEL 2
#define OXYGEN_LABEL 4

// ICRU 63 total cross sections in barn, copied from Materials/<element>/ICRU_Nuclear_{elastic,inelastic}.dat.
static const double O_A = 15.9994, C_A = 12.0111;
static const double O_EL_220 = 0.074238, O_EL_250 = 0.082246, O_INEL_220 = 0.295000, O_INEL_250 = 0.295000;
static const double C_EL_220 = 0.064160, C_EL_250 = 0.074442, C_INEL_220 = 0.209000, C_INEL_250 = 0.209500;
static const double O_EL_7 = 23.703780, O_EL_8 = 18.197520, O_EL_9 = 14.424980, O_INEL_7 = 0.208300, O_INEL_8 = 0.307500, O_INEL_9 = 0.380600;
static const double C_EL_7 = 13.585610, C_EL_8 = 10.443380, C_INEL_7 = 0.320200, C_INEL_8 = 0.357800;
// Water by mass, Materials/Water/Material_Properties.dat.
static const double WATER_H = 0.111894, WATER_O = 0.888106;

static int failures = 0;
static Materials *material;
static DATA_config config;

// Relative to the expected value, or absolute when zero is expected.
static void check(const char *what, double got, double expected, double tolerance) {
  int ok = expected == 0 ? got == 0 : fabs(got / expected - 1) < tolerance;
  printf("%s: %.6g, expected %.6g%s\n", what, got, expected, ok ? "" : "  FAIL");
  if (!ok) failures++;
}

static double barn_to_cm2_per_g(double barn, double atomic_weight) { return N_AVO * 1e-24 * barn / atomic_weight; }

// Proton-proton elastic scattering per gram of hydrogen, the engine's formula (compute_nuclear_interaction.c).
static double pp(double MeV) { return (0.315 * pow(MeV, -1.126) + 3.78e-6 * MeV) / 0.1119; }

static double line(double x, double x1, double x2, double y1, double y2) { return y1 + (y2 - y1) * (x - x1) / (x2 - x1); }

// The engine's cross section for a particle of this type and kinetic energy, in a material at 1 g/cm3. The particle is
// in lane 3; the other lanes hold protons of 100 MeV.
static double cross_section(int label, enum Hadron_type type, double MeV) {
  static Hadron h;
  Init_particles(&h);
  ALIGNED_(64) VAR_COMPUTE density[VLENGTH], result[VLENGTH];
  ALIGNED_(64) int labels[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
    h.v_type[i] = Proton; h.v_charge[i] = 1; h.v_mass[i] = 1; h.v_M[i] = 1; h.v_T[i] = 100 * UMeV;
    density[i] = 1.0; labels[i] = label; result[i] = -1;
  }
  h.v_type[3] = type;
  h.v_charge[3] = type == Alpha ? 2 : 1;
  h.v_mass[3] = type == Alpha ? 4 : type == Deuteron ? 2 : 1;
  h.v_T[3] = MeV * UMeV;
  Update_Hadron(&h);
  total_Nuclear_cross_section(&h, material, labels, density, result);
  return result[3];
}

// Issue #154, item 1.
static void test_top_of_range(void) {
  double o250 = barn_to_cm2_per_g(O_EL_250 + O_INEL_250, O_A);
  double o249_5 = barn_to_cm2_per_g(line(249.5, 220, 250, O_EL_220 + O_INEL_220, O_EL_250 + O_INEL_250), O_A);
  double o248_5 = barn_to_cm2_per_g(line(248.5, 220, 250, O_EL_220 + O_INEL_220, O_EL_250 + O_INEL_250), O_A);
  double c249_5 = barn_to_cm2_per_g(line(249.5, 220, 250, C_EL_220 + C_INEL_220, C_EL_250 + C_INEL_250), C_A);

  // Below 249 MeV nothing changed; this is the control that the expected values are worked out the right way.
  check("top: water at 248.5 MeV (unchanged)", cross_section(WATER_LABEL, Proton, 248.5),
        WATER_H * 0.5 * (pp(248) + pp(249)) + WATER_O * o248_5, 1e-4);
  check("top: water at 249.5 MeV is the ICRU value", cross_section(WATER_LABEL, Proton, 249.5),
        WATER_H * 0.5 * (pp(249) + pp(250)) + WATER_O * o249_5, 1e-4);
  check("top: water at 250 MeV is the ICRU value", cross_section(WATER_LABEL, Proton, 250.0), WATER_H * pp(250) + WATER_O * o250, 1e-4);
  check("top: oxygen at 249.5 MeV is the ICRU value", cross_section(OXYGEN_LABEL, Proton, 249.5), o249_5, 1e-4);
  check("top: carbon at 249.5 MeV is the ICRU value", cross_section(CARBON_LABEL, Proton, 249.5), c249_5, 1e-4);

  // No data above 250 MeV: zero, in a mixture and in a pure element, and well past the table.
  const double above[] = {250.5, 251.0, 300.0, 399.0, 1000.0};
  char what[100];
  for (unsigned k = 0; k < sizeof above / sizeof above[0]; k++) {
    snprintf(what, sizeof what, "top: water at %.1f MeV has no data", above[k]);
    check(what, cross_section(WATER_LABEL, Proton, above[k]), 0, 0);
    snprintf(what, sizeof what, "top: carbon at %.1f MeV has no data", above[k]);
    check(what, cross_section(CARBON_LABEL, Proton, above[k]), 0, 0);
  }
}

// Issue #154, item 2. Hydrogen adds nothing below 10 MeV, so water is its oxygen here.
static void test_bottom_of_range(void) {
  char what[100];
  // Above 8 MeV nothing changed; this is the control on the expected values.
  check("bottom: water at 8.5 MeV (unchanged)", cross_section(WATER_LABEL, Proton, 8.5),
        WATER_O * barn_to_cm2_per_g(line(8.5, 8, 9, O_EL_8 + O_INEL_8, O_EL_9 + O_INEL_9), O_A), 1e-4);
  const double between[] = {7.25, 7.5, 7.75};
  for (unsigned k = 0; k < sizeof between / sizeof between[0]; k++) {
    snprintf(what, sizeof what, "bottom: water at %.2f MeV is the ICRU value", between[k]);
    check(what, cross_section(WATER_LABEL, Proton, between[k]),
          WATER_O * barn_to_cm2_per_g(line(between[k], 7, 8, O_EL_7 + O_INEL_7, O_EL_8 + O_INEL_8), O_A), 1e-4);
  }
  // A pure element always had its row at 7 MeV.
  check("bottom: carbon at 7.5 MeV (unchanged)", cross_section(CARBON_LABEL, Proton, 7.5),
        barn_to_cm2_per_g(line(7.5, 7, 8, C_EL_7 + C_INEL_7, C_EL_8 + C_INEL_8), C_A), 1e-4);
  // At or below 7 MeV no interaction can happen, so the cross section must be zero, not a line down to the next row.
  const double below[] = {7.0, 6.99, 6.5, 6.0, 3.0, 0.6};
  for (unsigned k = 0; k < sizeof below / sizeof below[0]; k++) {
    snprintf(what, sizeof what, "bottom: water at %.2f MeV, no interaction", below[k]);
    check(what, cross_section(WATER_LABEL, Proton, below[k]), 0, 0);
    snprintf(what, sizeof what, "bottom: carbon at %.2f MeV, no interaction", below[k]);
    check(what, cross_section(CARBON_LABEL, Proton, below[k]), 0, 0);
  }
}

// The row at 7 MeV is data only if every element's tables start at or below 7 MeV. Guards against a new element whose
// data start higher: its row at 7 MeV would be an extrapolation.
static void test_data_start_by_7_MeV(void) {
  int elements = 0;
  for (unsigned i = 0; i < config.Num_Materials; i++) {
    if (material[i].Nuclear_data_type != ICRU) continue;
    elements++;
    if (material[i].Nbr_Elastic_Energy < 2 || material[i].Nbr_Inelastic_Energy < 2 ||
        material[i].Elastic_Energy_List[0] > NUCLEAR_ICRU_MIN_MEV || material[i].Inelastic_Energy_List[0] > NUCLEAR_ICRU_MIN_MEV) {
      printf("bottom: %s has no data at 7 MeV  FAIL\n", material[i].Name);
      failures++;
    }
  }
  check("bottom: elements with ICRU tables checked for data at 7 MeV", elements, 13, 1e-12);
}

// Issue #146. 100 MeV is the control on the proton; 30 and 14 MeV are near the mean birth energies of deuterons and
// of energetic alphas; 249.5 and 7.5 MeV are the ends of the range.
static void test_ions_have_no_nuclear_interaction(void) {
  const double energies[] = {7.5, 14.0, 30.0, 100.0, 249.5};
  char what[100];
  for (unsigned k = 0; k < sizeof energies / sizeof energies[0]; k++) {
    double proton = cross_section(WATER_LABEL, Proton, energies[k]);
    snprintf(what, sizeof what, "ions: a proton of %.1f MeV in water does interact", energies[k]);
    int ok = proton > 0;
    printf("%s: %.6g%s\n", what, proton, ok ? "" : "  FAIL");
    if (!ok) failures++;
    snprintf(what, sizeof what, "ions: deuteron of %.1f MeV in water", energies[k]);
    check(what, cross_section(WATER_LABEL, Deuteron, energies[k]), 0, 0);
    snprintf(what, sizeof what, "ions: alpha of %.1f MeV in water", energies[k]);
    check(what, cross_section(WATER_LABEL, Alpha, energies[k]), 0, 0);
    snprintf(what, sizeof what, "ions: alpha of %.1f MeV in carbon", energies[k]);
    check(what, cross_section(CARBON_LABEL, Alpha, energies[k]), 0, 0);
  }
}

// Even if one were selected, the interaction itself refuses anything but a proton: the particle is left as it was,
// nothing is drawn from the random stream and no secondary is made.
static void test_ion_interaction_refused(enum Hadron_type type, const char *what) {
  static Hadron h;
  static Hadron_buffer secondary[8];
  pcg32_random_t rng, untouched;
  pcg32_srandom_r(&rng, 146u, 0u);
  untouched = rng;
  int changed = 0, secondaries = 0;
  for (int n = 0; n < 500; n++) {
    int Nbr_secondaries = 0;  // per call: the buffer holds one interaction's secondaries
    Init_particles(&h);
    for (int i = 0; i < VLENGTH; i++) {
      h.v_type[i] = type; h.v_charge[i] = type == Alpha ? 2 : 1; h.v_mass[i] = type == Alpha ? 4 : 2; h.v_M[i] = 1;
      h.v_T[i] = 100 * UMeV; h.v_x[i] = h.v_y[i] = h.v_z[i] = 1; h.v_u[i] = 0; h.v_v[i] = 0; h.v_w[i] = 1;
    }
    Update_Hadron(&h);
    const VAR_COMPUTE T_before = h.v_T[0];
    VAR_COMPUTE local = Compute_Nuclear_interaction(0, &h, material, WATER_LABEL, secondary, &Nbr_secondaries, NULL, &rng, &config);
    if (h.v_type[0] != type || h.v_T[0] != T_before || h.v_w[0] != 1 || local != 0) changed++;
    secondaries += Nbr_secondaries;
  }
  int ok = changed == 0 && secondaries == 0 && rng.state == untouched.state;
  printf("%s: changed in %d of 500 calls, %d secondaries, random stream %s; expected 0, 0, untouched%s\n", what, changed,
         secondaries, rng.state == untouched.state ? "untouched" : "advanced", ok ? "" : "  FAIL");
  if (!ok) failures++;
}

// An interaction selected at 249.5 MeV must happen: the sampling has to accept the same energies as the cross section.
static void test_top_interaction_happens(int label, const char *what) {
  static Hadron h;
  static Hadron_buffer secondary[8];
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, 154u, 0u);
  const int samples = 2000;
  int happened = 0;
  for (int n = 0; n < samples; n++) {
    Init_particles(&h);
    for (int i = 0; i < VLENGTH; i++) {
      h.v_type[i] = Proton; h.v_charge[i] = 1; h.v_mass[i] = 1; h.v_M[i] = 1; h.v_T[i] = 249.5 * UMeV;
      h.v_x[i] = h.v_y[i] = h.v_z[i] = 1; h.v_u[i] = 0; h.v_v[i] = 0; h.v_w[i] = 1;
    }
    Update_Hadron(&h);
    const VAR_COMPUTE T_before = h.v_T[0];
    int Nbr_secondaries = 0;
    Compute_Nuclear_interaction(0, &h, material, label, secondary, &Nbr_secondaries, NULL, &rng, &config);
    if (h.v_type[0] == Unknown || h.v_T[0] != T_before) happened++;
  }
  // The table is linear between rows and the sampling between data energies, so the two can differ a little.
  int ok = happened >= samples * 0.99;
  printf("%s: %d of %d selected interactions happened, expected at least 99%%%s\n", what, happened, samples, ok ? "" : "  FAIL");
  if (!ok) failures++;
}

static void test_plan_max_energy(void) {
  ControlPoint_parameters first[2] = {{.Energy = 120.0}, {.Energy = 251.5}}, second[1] = {{.Energy = 200.0}};
  field_parameters fields[2] = {{.NumberOfControlPoints = 2, .ControlPoints = first}, {.NumberOfControlPoints = 1, .ControlPoints = second}};
  plan_parameters plan = {.NumberOfFields = 2, .fields = fields};
  check("plan: highest energy of any control point", Plan_max_energy(&plan), 251.5, 1e-12);
  plan.NumberOfFields = 0;
  check("plan: no field", Plan_max_energy(&plan), 0, 0);
}

int main(void) {
  free(Init_Config(&config));
  material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); return 1; }
  if (strcmp(material[WATER_LABEL].Name, "Water") != 0 || strcmp(material[OXYGEN_LABEL].Name, "oxygen") != 0 ||
      strcmp(material[CARBON_LABEL].Name, "carbon") != 0) {
    printf("FAIL: material labels moved: %s, %s, %s\n", material[WATER_LABEL].Name, material[OXYGEN_LABEL].Name, material[CARBON_LABEL].Name);
    return 1;
  }

  test_top_of_range();
  test_top_interaction_happens(WATER_LABEL, "top: water at 249.5 MeV");
  test_top_interaction_happens(CARBON_LABEL, "top: carbon at 249.5 MeV");
  test_plan_max_energy();
  test_bottom_of_range();
  test_data_start_by_7_MeV();
  test_ions_have_no_nuclear_interaction();
  test_ion_interaction_refused(Deuteron, "ions: deuteron of 100 MeV, interaction called directly");
  test_ion_interaction_refused(Alpha, "ions: alpha of 100 MeV, interaction called directly");

  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: nuclear cross sections at the ends of the energy range\n");
  return 0;
}
