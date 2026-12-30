// compute_DVH: how voxels are counted (issue #223).
//
// 1. A structure of more than 2^24 voxels. The counts were floats, which stop at 2^24: adding 1 changes nothing there.
// 2. A dose that is not a number, or negative, has no bin. It was written before the start of the counts, or counted as 0.
// 3. A dose far above the last bin, up to infinity, is counted in the last bin.
//
// 4. A file with a write that failed is reported, even if closing it goes well. With a full disk, whether fclose fails as
//    well depends on the system, so here the write fails for another reason: the file is open for reading.
//
// Run by `make test_dvh`. Exit 0: pass.

#include "../src/include/compute_DVH.h"
#include "../src/include/File_process.h"
#include <math.h>
#include <string.h>

static int Failed = 0;

static void check(int ok, const char *what){
  printf("%s: %s\n", ok ? "ok" : "FAIL", what);
  if(!ok) Failed = 1;
}

// Reads the volume in % of the first and the last bin. Returns the number of lines that hold a bin.
static int read_dvh(const char *path, double *first, double *last){
  char line[500];
  double dose, volume;
  int bins = 0;
  FILE *file = fopen(path, "r");
  if(file == NULL) return -1;
  while(fgets(line, sizeof(line), file) != NULL){
    if(line[0] == '#' || sscanf(line, "%lf %lf", &dose, &volume) != 2) continue;
    if(bins == 0) *first = volume;
    *last = volume;
    bins++;
  }
  fclose(file);
  return bins;
}

int main(void){

  char path[] = "test_dvh_output.txt";
  double first = -1, last = -1;
  int i, bins;

  // Three quarters of the voxels get no dose, and a quarter gets a dose above the last bin.
  int Size = 4 * ((1 << 24) + 1000);
  int *List = (int*)calloc(Size, sizeof(int));
  if(List == NULL){
    printf("FAIL: no memory for the test\n");
    return 1;
  }
  VAR_SCORING dose[2] = {0, 1000};
  for(i=0; i<Size/4; i++) List[i] = 1;
  compute_DVH(List, Size, dose, 1, path);
  bins = read_dvh(path, &first, &last);
  printf("      %d voxels: %d bins, %.6f %% in the first, %.6f %% in the last\n", Size, bins, first, last);
  check(bins == 4096 && fabs(first - 100) < 1e-4 && fabs(last - 25) < 1e-4, "a quarter of 67 million voxels is 25 %");
  free(List);

  int Four[4] = {0, 1, 2, 3};
  VAR_SCORING huge[4] = {1, 1, 1e30, INFINITY};
  compute_DVH(Four, 4, huge, 1, path);
  bins = read_dvh(path, &first, &last);
  check(bins == 4096 && fabs(last - 50) < 1e-4, "a dose that no int can hold is in the last bin");

  check(Count_output_failures() == 0, "none of these is a failure");
  VAR_SCORING undefined[2][4] = {{1, NAN, 1, 1}, {1, 1, -5, 1}};
  const char *names[2] = {"a dose that is not a number: no curve", "a negative dose: no curve"};
  for(i=0; i<2; i++){
    compute_DVH(Four, 4, undefined[i], 1, path);
    check(read_dvh(path, &first, &last) == 0 && Count_output_failures() == i+1, names[i]);
  }

  FILE *file = Open_output_file(path, "r");
  int c = file == NULL ? 0 : fputc('x', file);
  check(file != NULL && c == EOF && Close_output_file(file, path) == -1, "a failed write is reported when the file is closed");
  check(Count_output_failures() == 3 && Check_output_files() == 1, "and the run then ends with an error");

  printf(Failed ? "FAILED\n" : "PASS: DVH counts\n");
  return Failed;
}
