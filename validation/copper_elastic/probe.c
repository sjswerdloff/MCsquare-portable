// probe.c: what the ordinary build reads past the end of copper's elastic table, and what brass then does at an
// energy given on the command line. Links the engine's sources (not main.c); run from the repository root.
#include "include/compute_nuclear_interaction.h"
#include "include/data_config.h"
#include "include/data_materials.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#define COPPER 10
#define LEAD 12
#define BRASS 78
int main(int argc, char **argv) {
  double MeV = argc > 1 ? atof(argv[1]) : 200.0;
  static DATA_config config;
  free(Init_Config(&config));
  Materials *m = Init_materials(&config.Num_Materials, &config.Num_Components, &config);
  if (m == NULL) return 1;
  Materials *cu = &m[COPPER];
  int n = cu->Nbr_Elastic_Energy;
  printf("material %d %s, %d elastic energies, last %.1f MeV, cross section there %.6g cm2/g\n", COPPER, cu->Name, n, cu->Elastic_Energy_List[n - 1], cu->Nuclear_Elastic[n - 1].Cross_section);
#ifdef READ_PAST_END
  printf("PAST THE END: energy[%d] = %g, cross section = %g, last cumulative angle value = %g\n", n, cu->Elastic_Energy_List[n], cu->Nuclear_Elastic[n].Cross_section, cu->Nuclear_Elastic[n].Diff_Cross_section[35]);
#endif
  int row = (int)floor(MeV);
  printf("brass table at %.0f MeV: %.6g ; at %.0f MeV %.6g cm2/g\n", (double)row, m[BRASS].Interp_Total_Nuclear_Cross_Section[row], (double)row + 1, m[BRASS].Interp_Total_Nuclear_Cross_Section[row + 1]);
  static Hadron h; static Hadron_buffer sec[8];
  pcg32_random_t rng; pcg32_srandom_r(&rng, 165u, 0u);
  long N = 200000, none = 0, inel = 0, el = 0, bad = 0; double sum_dE = 0, sum_theta = 0, max_theta = 0, min_T = 1e30;
  for (long k = 0; k < N; k++) {
    Init_particles(&h);
    for (int i = 0; i < VLENGTH; i++) { h.v_type[i] = Proton; h.v_charge[i] = 1; h.v_mass[i] = 1; h.v_M[i] = 1; h.v_T[i] = MeV * UMeV; h.v_x[i] = h.v_y[i] = h.v_z[i] = 1; h.v_u[i] = 0; h.v_v[i] = 0; h.v_w[i] = 1; }
    Update_Hadron(&h);
    int ns = 0; VAR_COMPUTE T0 = h.v_T[0];
    VAR_COMPUTE dE = Compute_Nuclear_interaction(0, &h, m, BRASS, sec, &ns, NULL, &rng, &config);
    if (h.v_type[0] == Unknown) { inel++; continue; }
    if (!isfinite(h.v_T[0]) || !isfinite(h.v_w[0]) || !isfinite(dE) || h.v_T[0] > T0 || h.v_T[0] < 0) { bad++; continue; }
    if (h.v_T[0] == T0 && h.v_w[0] == 1) { none++; continue; }
    el++; sum_dE += dE / UMeV; double th = acos(fmax(-1, fmin(1, h.v_w[0]))) * 180 / M_PI; sum_theta += th; if (th > max_theta) max_theta = th; if (h.v_T[0] < min_T) min_T = h.v_T[0];
  }
  printf("%ld selected interactions in brass at %.1f MeV: inelastic %.4f, elastic %.4f, none %.4f, not finite or energy gained/negative %.4f\n", N, MeV, (double)inel / N, (double)el / N, (double)none / N, (double)bad / N);
  if (el) printf("elastic: mean angle %.3f deg, largest %.2f deg, mean energy lost %.5f MeV, lowest energy after %.3f MeV\n", sum_theta / el, max_theta, sum_dE / el, min_T / UMeV);
  return 0;
}
