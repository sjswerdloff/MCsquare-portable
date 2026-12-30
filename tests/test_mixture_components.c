/*
 * Regression test for issue #170: the titanium in the alloy Ti-6Al-4V had iron's label, so it used iron's nuclear data.
 *
 * What is checked:
 *   1. the check of a component's label against its name: agrees, disagrees, not in the list, no name;
 *   2. the shipped alloy: its components are the elements their names say, titanium's nuclear cross section is made
 *      from calcium's and iron's as stated below, and the alloy's is the sum of its elements';
 *   3. a mixture with a label after the end of the list is refused when the materials are read.
 * With the address sanitizer: before the fix, 3 read past the end of the materials.
 *
 * Built by `make test_mixture_components`. Run it from the repository root: it reads Materials/.
 */
#include "include/data_config.h"
#include "include/data_materials.h"
#include "include/define.h"
#include "include/struct.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#define TITANIUM_LABEL 73
#define ALLOY_LABEL 74

static int failures = 0;

static void check(const char *what, double got, double expected, double tolerance) {
  int ok = fabs(got - expected) <= tolerance;
  printf("%s: %.6g, expected %.6g%s\n", what, got, expected, ok ? "" : "  FAIL");
  if (!ok) failures++;
}

static void test_label_check(const Materials *material, unsigned int count) {
  check("label 9 named iron", Check_Mixture_Component(9, "iron", material, count, "test"), 0, 0);
  check("label 9 named Iron, as OpenTPS writes it", Check_Mixture_Component(9, "Iron", material, count, "test"), 0, 0);
  check("label 9 named titanium", Check_Mixture_Component(9, "titanium", material, count, "test"), 1, 0);
  check("label 73 named titanium", Check_Mixture_Component(73, "titanium", material, count, "test"), 0, 0);
  check("label 0, the engine's own copy of water, named hydrogen", Check_Mixture_Component(0, "hydrogen", material, count, "test"), 1, 0);
  check("negative label", Check_Mixture_Component(-1, "iron", material, count, "test"), -1, 0);
  check("last label", Check_Mixture_Component(count - 1, material[count - 1].Name, material, count, "test"), 0, 0);
  check("label after the last one", Check_Mixture_Component(count, "iron", material, count, "test"), -1, 0);
  check("no name", Check_Mixture_Component(9, NULL, material, count, "test"), -1, 0);
}

static void test_alloy(const Materials *material) {
  // The alloy's lines in order, with the label of each element in Materials/list.dat.
  static const char *name[] = {"hydrogen", "carbon", "nitrogen", "oxygen", "aluminium", "titanium", "iron"};
  const Materials *alloy = &material[ALLOY_LABEL];
  check("alloy: number of components", alloy->NbrComponents, 7, 0);
  if (alloy->NbrComponents != 7) return;
  for (int k = 0; k < 7; k++) {
    const char *got = material[alloy->Mixture_Components_label[k]].Name;
    printf("alloy: component %d is %s, expected %s%s\n", k + 1, got, name[k], strcmp(got, name[k]) == 0 ? "" : "  FAIL");
    if (strcmp(got, name[k]) != 0) failures++;
  }

  // Titanium from the cross sections in Materials/calcium and Materials/iron (barn): inelastic calcium's x
  // (47.867 / 40.078)^(2/3); elastic between calcium's and iron's, on a straight line of log against log(A).
  static const struct { int MeV; double elastic, iron_elastic, inelastic; } calcium[] = {
    {100, 0.573427, 0.837963, 0.583}, {150, 0.252727, 0.365090, 0.5372}, {200, 0.173011, 0.243160, 0.529}};
  const double area = pow(47.867 / 40.078, 2.0 / 3.0), per_gram = 6.02214e23 * 1e-24 / 47.867;
  const double weight = log(47.867 / 40.078) / log(55.845 / 40.078);
  for (int k = 0; k < 3; k++) {
    int MeV = calcium[k].MeV;
    char what[100];
    double elastic = calcium[k].elastic * pow(calcium[k].iron_elastic / calcium[k].elastic, weight);
    double expected = (elastic + area * calcium[k].inelastic) * per_gram;
    snprintf(what, sizeof what, "titanium at %d MeV: nuclear cross section, cm2/g", MeV);
    check(what, material[TITANIUM_LABEL].Interp_Total_Nuclear_Cross_Section[MeV], expected, 1e-3 * expected);
    // The alloy: the sum over its elements, found by name and not by label.
    double sum = 0;
    static const double percent[] = {0.005214, 0.025026, 0.006257, 0.187696, 6.256517, 93.501564, 0.017727};
    for (int c = 0; c < 7; c++)
      for (int label = 1; label <= TITANIUM_LABEL; label++)
        if (strcmp(material[label].Name, name[c]) == 0) sum += percent[c] / 100 * material[label].Interp_Total_Nuclear_Cross_Section[MeV];
    snprintf(what, sizeof what, "alloy at %d MeV: nuclear cross section, cm2/g", MeV);
    check(what, alloy->Interp_Total_Nuclear_Cross_Section[MeV], sum, 1e-3 * sum);
  }
}

// A database of two materials, hydrogen and a mixture whose only component has label 3: one after the last.
static void test_label_after_the_list_is_refused(DATA_config *config) {
  char folder[] = "/tmp/mixture_components_XXXXXX", here[4096], from[5000];
  static const char *stopping_power[] = {"G4_Stop_Pow.dat", "PSTAR_Stop_Pow.dat"};
  if (getcwd(here, sizeof here) == NULL || mkdtemp(folder) == NULL || chdir(folder) != 0) { printf("FAIL: no temporary folder\n"); failures++; return; }
  int bad = mkdir("Materials", 0700) != 0 || mkdir("Materials/Mix", 0700) != 0;
  snprintf(from, sizeof from, "%s/Materials/hydrogen", here);
  bad |= symlink(from, "Materials/hydrogen") != 0;
  for (int k = 0; k < 2; k++) {
    char to[100];
    snprintf(from, sizeof from, "%s/Materials/titanium/%s", here, stopping_power[k]);
    snprintf(to, sizeof to, "Materials/Mix/%s", stopping_power[k]);
    bad |= symlink(from, to) != 0;
  }
  FILE *list = fopen("Materials/list.dat", "w");
  FILE *mix = fopen("Materials/Mix/Material_Properties.dat", "w");
  if (bad || list == NULL || mix == NULL) { printf("FAIL: could not write the test database\n"); failures++; return; }
  fprintf(list, "1 hydrogen\n2 Mix\n");
  fclose(list);
  fprintf(mix, "Name Mix\nDensity 4.5\nElectron_Density 1.2e24\nRadiation_Length 16\nNuclear_Data Mixture 1\nMixture_Component 3 iron 100.0\n");
  fclose(mix);

  unsigned int count = 0, components = 0;
  Materials *material = Init_materials(&count, &components, config);
  check("materials in the test database", count, 3, 0);  // labels 0 to 2: the list was read
  check("a component label after the end of the list is refused", material == NULL, 1, 0);

  unlink("Materials/Mix/Material_Properties.dat");
  unlink("Materials/Mix/G4_Stop_Pow.dat");
  unlink("Materials/Mix/PSTAR_Stop_Pow.dat");
  rmdir("Materials/Mix");
  unlink("Materials/hydrogen");
  unlink("Materials/list.dat");
  rmdir("Materials");
  if (chdir(here) != 0 || rmdir(folder) != 0) printf("note: %s was not removed\n", folder);
}

int main(void) {
  static DATA_config config;
  free(Init_Config(&config));
  Materials *material = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (material == NULL) { printf("FAIL: no materials; run this from the repository root\n"); return 1; }
  if (strcmp(material[ALLOY_LABEL].Name, "Ti-6Al-4V") != 0) { printf("FAIL: label %d is %s\n", ALLOY_LABEL, material[ALLOY_LABEL].Name); return 1; }

  test_label_check(material, config.Num_Materials);
  test_alloy(material);
  test_label_after_the_list_is_refused(&config);
  Free_Materials_DATA(material, config.Num_Materials);

  if (failures) { printf("%d checks failed\n", failures); return 1; }
  printf("PASS: the components of a mixture are the materials their names say\n");
  return 0;
}
