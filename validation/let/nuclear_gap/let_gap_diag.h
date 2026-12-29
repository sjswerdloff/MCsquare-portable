// let_gap_diag.h: a diagnostic tally for validation/let/nuclear_gap. NOT part of the engine: it is compiled only into the
// copy built by build_diag.sh (see diag.patch), and only for the study's water phantom (400 x 350 x 400 mm, beam along -y
// at x = z = 200 mm). It changes nothing the engine computes; it only records, for every step of a PROTON that the LET
// scorer is given:
//   W[region][depth][energy bin]   the energy the proton lost, spread over the energies it had while losing it
//   NUM, DEN[region][depth]        exactly what the engine added to its LET numerator and denominator
// Regions as validation/let/reduce_c.py: 0 = the four 1 mm columns touching the axis; 1..5 = rings with edges 0, 2, 5, 10,
// 20, 40 mm, columns placed by their centre; 6 = everywhere. Depth in 1 mm bins from the entry face.
// Energy bins as TOPAS writes them (mk_topas_gap.py): 0 below 1 keV, 1..159 logarithmic, 30 a decade, 160 above.
// Written to the file named by the environment variable LET_GAP_DIAG_OUT when the program ends: W, NUM, DEN as doubles.
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define GAP_NREG 7
#define GAP_NDEPTH 350
#define GAP_NE 161

static double gap_W[GAP_NREG][GAP_NDEPTH][GAP_NE], gap_NUM[GAP_NREG][GAP_NDEPTH], gap_DEN[GAP_NREG][GAP_NDEPTH];

// The bin of an energy in MeV.
static int gap_bin(double t){
  if(t < 0.001) return 0;
  int b = 1 + (int)floor(30.0 * log10(t / 0.001));
  return b > GAP_NE-1 ? GAP_NE-1 : b;
}

// Lower edge, in MeV, of bin b >= 1.
static double gap_edge(int b){ return 0.001 * pow(10.0, (b-1) / 30.0); }

// One scored step. x, y, z in cm; the beam enters at y = 35 cm and travels towards -y, so the depth is 35 - y. M: statistical weight. The proton went from t_hi to t_lo (eV) by its continuous loss,
// then lost e_point (eV) at t_lo in one collision. numerator: what the engine adds to the LET numerator, weight included.
static void gap_diag(double x, double y, double z, double M, double t_hi, double t_lo, double e_point, double numerator){
  int depth = (int)floor((35.0 - y) * 10.0);
  if(depth < 0 || depth >= GAP_NDEPTH) return;
  double cx = floor((x - 20.0) * 10.0) + 0.5, cz = floor((z - 20.0) * 10.0) + 0.5;	// centre of the 1 mm column, mm from the axis
  double r = sqrt(cx*cx + cz*cz);
  int ring = r < 2 ? 1 : r < 5 ? 2 : r < 10 ? 3 : r < 20 ? 4 : r < 40 ? 5 : -1;
  int on_axis = (fabs(cx) < 1 && fabs(cz) < 1);
  if(t_lo < 0) t_lo = 0;
  double hi = t_hi * 1e-6, lo = t_lo * 1e-6, point = e_point * 1e-6;	// MeV
  int b_lo = gap_bin(lo), b_hi = gap_bin(hi);

  #pragma omp critical(gap_diag_tally)
  {
    for(int k = 0; k < 3; k++){
      int reg = (k == 0) ? 6 : (k == 1) ? ring : (on_axis ? 0 : -1);
      if(reg < 0) continue;
      gap_NUM[reg][depth] += numerator * 1e-12;	// MeV x MeV/cm
      gap_DEN[reg][depth] += M * (hi - lo + point);
      gap_W[reg][depth][b_lo] += M * point;
      for(int b = b_lo; b <= b_hi; b++){	// the part of [lo, hi] that lies in bin b
        double a = (b == 0) ? 0.0 : gap_edge(b), c = (b == GAP_NE-1) ? 1e9 : gap_edge(b+1);
        if(a < lo) a = lo;
        if(c > hi) c = hi;
        if(c > a) gap_W[reg][depth][b] += M * (c - a);
      }
    }
  }
}

__attribute__((destructor)) static void gap_diag_write(void){
  const char *name = getenv("LET_GAP_DIAG_OUT");
  if(name == NULL) return;
  FILE *f = fopen(name, "wb");
  if(f == NULL){ perror(name); return; }
  size_t n = fwrite(gap_W, sizeof(double), GAP_NREG*GAP_NDEPTH*GAP_NE, f) + fwrite(gap_NUM, sizeof(double), GAP_NREG*GAP_NDEPTH, f)
           + fwrite(gap_DEN, sizeof(double), GAP_NREG*GAP_NDEPTH, f);
  if(fclose(f) != 0 || n != GAP_NREG*GAP_NDEPTH*(GAP_NE+2)) fprintf(stderr, "let_gap_diag: short write to %s\n", name);
}
