/*
 * Regression test for issue #194: the three readers of nuclear data close their file on every way out.
 * One damaged file for each refusal, and carbon's shipped files, which are accepted. The leak report cannot see an open
 * file, so the test looks at the number the system gives to the next file opened: it goes up when one stays open.
 *
 * Built by `make test_nuclear_files_closed`. Run it from the repository root: it reads Materials/, and writes the damaged
 * files in a new folder in test_engine_memory_modes_output/.
 */
#include "include/data_materials.h"
#include "include/data_nuclear.h"
#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

typedef int reader(Materials *material, DATA_config *config);

static int failures = 0;

static int next_file_number(void) {
  int number = open("/dev/null", O_RDONLY);
  close(number);
  return number;
}

static void check(reader *read_file, DATA_config *config, const char *name, const char *what, int expected) {
  Materials *material = (Materials *)calloc(2, sizeof(Materials));  // the release starts at label 1
  strcpy(material[1].Name, name);
  material[1].A = 12;
  int before = next_file_number();
  int got = read_file(&material[1], config);
  int left_open = next_file_number() - before;
  int ok = got == expected && left_open == 0;
  printf("%s: %s: returns %d, expected %d; files left open: %d\n", ok ? "ok" : "FAIL", what, got, expected, left_open);
  if (!ok) failures++;
  Free_Materials_DATA(material, 2);
}

#define E "Energy 5\n"
#define PROTON "Differential_cross_section proton 1\n"
#define GAMMA "Differential_cross_section PromptGamma 1\n"

// One text for each refusal, in the order of the reader's code.
static const char *elastic[] = {
  "Energy x\n", "Cross_section 1\n", E "Cross_section x\n", E "Differential_cross_section\n7 1\n",
  E "Differential_cross_section\n5 x\n", NULL};
static const char *inelastic[] = {
  "Energy x\n", "Cross_section 1\n", E "Cross_section x\n", "Multiplicity proton 1\n", E "Multiplicity proton x\n",
  E "Multiplicity alpha x\n", E "Multiplicity deuteron x\n", E "Multiplicity neutron 1\n", "Energy_fraction_recoils 1\n",
  E "Energy_fraction_recoils x\n", PROTON, E "Differential_cross_section proton x\n",
  E "Differential_cross_section neutron 1\n", E PROTON "x 1\n", E PROTON "1 x\n", E PROTON "1 1 x\n", NULL};
static const char *gammas[] = {
  "Energy x\n", "Multiplicity PromptGamma 1\n", E "Multiplicity proton 1\n", E "Multiplicity PromptGamma x\n", GAMMA,
  E "Differential_cross_section PromptGamma x\n", E "Differential_cross_section proton 1\n", E GAMMA "x 1\n",
  E GAMMA "1 x\n", NULL};

int main(void) {
  static const struct { reader *read_file; const char *file; const char **texts; } readers[] = {
    {read_Nuclear_Elastic_ICRU, "ICRU_Nuclear_elastic.dat", elastic},
    {read_Nuclear_Inelastic_ICRU, "ICRU_Nuclear_inelastic.dat", inelastic},
    {read_PromptGamma_ICRU, "ICRU_PromptGamma.dat", gammas}};
  static DATA_config config;
  char folder[] = "test_engine_memory_modes_output/nuclear_XXXXXX", path[200], what[300];
  if (mkdir("test_engine_memory_modes_output", 0755) != 0 && errno != EEXIST) { printf("FAIL: no output folder\n"); return 1; }
  if (mkdtemp(folder) == NULL) { printf("FAIL: no new folder\n"); return 1; }

  for (int r = 0; r < 3; r++) {
    strcpy(config.Materials_Dir, "Materials/");
    snprintf(what, sizeof what, "%s of carbon", readers[r].file);
    check(readers[r].read_file, &config, "carbon", what, 0);

    // The damaged files are those of a material called damaged_1, damaged_2 and so on.
    snprintf(config.Materials_Dir, sizeof config.Materials_Dir, "%s/", folder);
    for (int k = 0; readers[r].texts[k] != NULL; k++) {
      char name[30];
      snprintf(name, sizeof name, "damaged_%d", k + 1);
      snprintf(path, sizeof path, "%s/%s", folder, name);
      if (mkdir(path, 0755) != 0 && errno != EEXIST) { printf("FAIL: could not make %s\n", path); return 1; }
      snprintf(path, sizeof path, "%s/%s/%s", folder, name, readers[r].file);
      FILE *file = fopen(path, "w");
      if (file == NULL) { printf("FAIL: could not write %s\n", path); return 1; }
      fputs(readers[r].texts[k], file);
      fclose(file);
      snprintf(what, sizeof what, "%s, %s", readers[r].file, name);
      check(readers[r].read_file, &config, name, what, -1);
    }
  }

  printf("the damaged files are in %s\n", folder);
  if (failures) { printf("FAIL: %d checks failed\n", failures); return 1; }
  printf("PASS: the readers of nuclear data leave no file open\n");
  return 0;
}
