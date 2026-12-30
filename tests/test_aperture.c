/*
 * Tests of the fixed-aperture absorber (src/compute_beam_model.c: Point_in_aperture, Passes_aperture_face,
 * Apply_Aperture) and of its plan tags (src/data_beam_model.c: ###ApertureIsocenterDistance, ###ApertureThickness,
 * ####ApertureVertices).
 *
 * Built by `make test_aperture` with UBSan, as the other C tests.
 */
#include "include/define.h"
#include "include/struct.h"
#include "include/compute_beam_model.h"
#include "include/data_beam_model.h"
#include "include/compute_aperture.h"
#include "include/compute_treatment_uncertainties.h"
#include "include/data_config.h"
#include "include/data_materials.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

static int failures = 0;

#define CHECK(cond, msg) do { if (!(cond)) { printf("FAIL: %s (%s:%d)\n", msg, __FILE__, __LINE__); failures++; } } while (0)

static double SQ_X[] = {-30, 30, 30, -30}, SQ_Y[] = {-20, -20, 20, 20};
static aperture_parameters square = {4, SQ_X, SQ_Y};

// An L: the square [0,40]x[0,40] without its top-right quarter [20,40]x[20,40].
static double L_X[] = {0, 40, 40, 20, 20, 0}, L_Y[] = {0, 0, 20, 20, 40, 40};
static aperture_parameters ell = {6, L_X, L_Y};

static machine_parameters machine(void) {
  machine_parameters m;
  memset(&m, 0, sizeof m);
  m.mDistanceSourcePatient = 410.0;  // mm
  m.mDistanceSMXToIsocenter = 1850.0;
  m.mDistanceSMYToIsocenter = 1850.0;
  m.Aperture_Material = -1;  // as read_machine_parameters leaves it without Aperture parameters: a black absorber
  return m;
}

// A proton at the nozzle exit (41 cm) aimed from the virtual source at the isocentre-plane point (X, Y) mm.
static Hadron_buffer aimed_at(double X, double Y) {
  Hadron_buffer h;
  memset(&h, 0, sizeof h);
  double z = 410.0, sad = 1850.0;
  h.x = X * (sad - z) / sad / 10.0;
  h.y = Y * (sad - z) / sad / 10.0;
  h.z = z / 10.0;
  double u = X / sad, v = Y / sad, n = sqrt(u * u + v * v + 1.0);
  h.u = u / n; h.v = v / n; h.w = -1.0 / n;
  h.T = 100.0f * UMeV; h.M = 1; h.charge = 1; h.mass = 1;
  h.type = Proton;
  return h;
}

static void test_point_in_polygon(void) {
  CHECK(Point_in_aperture(0, 0, &square), "centre of the square is inside");
  CHECK(Point_in_aperture(29.9, 19.9, &square), "near a corner, inside");
  CHECK(!Point_in_aperture(30.1, 0, &square), "just past the right edge is outside");
  CHECK(!Point_in_aperture(0, -20.1, &square), "just below the bottom edge is outside");
  CHECK(Point_in_aperture(10, 30, &ell), "the L's upper arm is inside");
  CHECK(Point_in_aperture(30, 10, &ell), "the L's right arm is inside");
  CHECK(!Point_in_aperture(30, 30, &ell), "the L's missing quarter is outside");
  CHECK(!Point_in_aperture(-1, 10, &ell), "left of the L is outside");
}

// A ray from the virtual source is at the same isocentre-plane point at every face, so the faces agree.
static void test_rays_from_the_source_project_to_their_isocentre_point(void) {
  machine_parameters m = machine();
  Hadron_buffer in = aimed_at(29.0, 0.0), out = aimed_at(31.0, 0.0);
  for (double face = 17.4; face <= 27.4 + 1e-9; face += 5.0) {
    CHECK(Passes_aperture_face(&in, &square, face, &m), "aimed 1 mm inside the edge passes every face");
    CHECK(!Passes_aperture_face(&out, &square, face, &m), "aimed 1 mm outside the edge passes no face");
  }
}

// A ray parallel to the axis is not from the source: its isocentre-plane projection grows upstream, so the two faces
// disagree near the edge, and a black absorber needs both.
static void test_the_faces_disagree_for_a_ray_not_from_the_source(void) {
  machine_parameters m = machine();
  Hadron_buffer h = aimed_at(0.0, 0.0);
  h.x = 3.0;  // 30 mm off axis, moving along -z
  // At 174 mm: 30 * 1850 / 1676 = 33.1 mm; at 274 mm: 30 * 1850 / 1576 = 35.2 mm. A 34 mm half-width splits them.
  double X[] = {-34, 34, 34, -34}, Y[] = {-34, -34, 34, 34};
  aperture_parameters a = {4, X, Y};
  CHECK(Passes_aperture_face(&h, &a, 17.4, &m), "inside at the downstream face");
  CHECK(!Passes_aperture_face(&h, &a, 27.4, &m), "outside at the upstream face");

  ControlPoint_parameters cp;
  memset(&cp, 0, sizeof cp);
  cp.Aperture = &a;
  field_parameters f;
  memset(&f, 0, sizeof f);
  f.Aperture_IsocenterDist = 17.4;
  f.Aperture_Thickness = 10.0;
  ControlPoint_parameters *layer[1] = {&cp};
  field_parameters *field[1] = {&f};
  CHECK(Apply_Aperture(&h, layer, field, 1, &m) == 1 && h.type == Unknown, "outside at the upstream face is absorbed");

  // The other way round: steeper than the divergence, inside at the upstream face (projects to 30 mm) and outside at
  // the downstream face (40 mm). Only the downstream check catches it.
  double slope = (40.0 * 1676.0 / 1850.0 - 30.0 * 1576.0 / 1850.0) / 100.0;  // dx/dz, mm per mm
  Hadron_buffer g = aimed_at(0.0, 0.0);
  g.x = (30.0 * 1576.0 / 1850.0 - slope * (410.0 - 274.0)) / 10.0;
  g.u = slope / sqrt(1 + slope * slope); g.v = 0; g.w = -1 / sqrt(1 + slope * slope);
  CHECK(Passes_aperture_face(&g, &a, 27.4, &m), "inside at the upstream face");
  CHECK(!Passes_aperture_face(&g, &a, 17.4, &m), "outside at the downstream face");
  CHECK(Apply_Aperture(&g, layer, field, 1, &m) == 1 && g.type == Unknown, "outside at the downstream face is absorbed");
}

static void test_apply_removes_only_what_is_outside(void) {
  machine_parameters m = machine();
  Hadron_buffer h[4] = {aimed_at(0, 0), aimed_at(40, 0), aimed_at(40, 0), aimed_at(40, 0)};
  h[3].type = Unknown;
  ControlPoint_parameters with, without;
  memset(&with, 0, sizeof with);
  memset(&without, 0, sizeof without);
  with.Aperture = &square;
  without.Aperture = NULL;
  field_parameters f;
  memset(&f, 0, sizeof f);
  f.Aperture_IsocenterDist = 17.4;
  f.Aperture_Thickness = 10.0;
  ControlPoint_parameters *layer[4] = {&with, &with, &without, &with};
  field_parameters *field[4] = {&f, &f, &f, &f};
  int removed = Apply_Aperture(h, layer, field, 4, &m);
  CHECK(removed == 1, "one particle removed");
  CHECK(h[0].type == Proton, "inside: kept");
  CHECK(h[1].type == Unknown, "outside: removed");
  CHECK(h[2].type == Proton, "a layer without an aperture: kept, wherever it is");
  CHECK(h[3].type == Unknown, "already unknown: not counted again");
}

// A particle moving away from the isocentre, or across the beam, never reaches the face: it does not pass.
static void test_a_particle_not_moving_toward_the_isocentre_does_not_pass(void) {
  machine_parameters m = machine();
  Hadron_buffer back = aimed_at(0, 0), across = aimed_at(0, 0);
  back.u = 0; back.v = 0; back.w = 1;
  across.u = 1; across.v = 0; across.w = 0;
  CHECK(!Passes_aperture_face(&back, &square, 17.4, &m), "moving upstream: does not pass");
  CHECK(!Passes_aperture_face(&across, &square, 17.4, &m), "moving across the beam: does not pass");
}

// A particle already past the face cannot be checked; the absorber refuses rather than guess.
static void test_a_particle_past_the_face_stops_the_run(void) {
  machine_parameters m = machine();
  Hadron_buffer h = aimed_at(0, 0);
  h.z = 10.0;
  fflush(stdout);
  pid_t pid = fork();
  if (pid == 0) {
    freopen("/dev/null", "w", stdout);
    Passes_aperture_face(&h, &square, 17.4, &m);
    _exit(0);
  }
  int status = 0;
  waitpid(pid, &status, 0);
  CHECK(WIFEXITED(status) && WEXITSTATUS(status) == 1, "past the face: exit 1");
}

/* ---- plan tags ---- */

static const char *PLAN_HEAD =
    "#TREATMENT-PLAN-DESCRIPTION\n#PlanName\nt\n#NumberOfFractions\n1\n##FractionID\n1\n##NumberOfFields\n1\n"
    "###FieldsID\n1\n#TotalMetersetWeightOfAllFields\n1.0\n\n#FIELD-DESCRIPTION\n###FieldID\n1\n"
    "###FinalCumulativeMeterSetWeight\n1.0\n###GantryAngle\n0\n###PatientSupportAngle\n0\n###IsocenterPosition\n0 0 0\n";

// The plan file is `text`; what the engine prints about it is not shown.
static plan_parameters *read_plan_text(const char *text, int dynamic_delivery) {
  char path[] = "/tmp/test_aperture_plan_XXXXXX";
  int fd = mkstemp(path);
  FILE *f = fdopen(fd, "w");
  fputs(text, f);
  fclose(f);
  static DATA_config config;
  memset(&config, 0, sizeof config);
  config.Dynamic_delivery = dynamic_delivery;
  machine_parameters m = machine();
  m.Beam_Model = UPenn;
  static VAR_DATA E[2] = {90, 110}, P[2] = {1e8, 1e8};
  m.Number_Energies = 2;
  m.Nominal_Energies = E;
  m.Proton_Per_MU = P;
  fflush(stdout);
  int saved = dup(1), devnull = open("/dev/null", O_WRONLY);
  dup2(devnull, 1);
  plan_parameters *plan = read_plan_parameters(path, &config, &m);
  fflush(stdout);
  dup2(saved, 1);
  close(saved);
  close(devnull);
  unlink(path);
  return plan;
}

static plan_parameters *read_plan(const char *field_tags, const char *cp_tags) {
  char text[4000];
  snprintf(text, sizeof text,
           "%s%s###NumberOfControlPoints\n1\n\n#SPOTS-DESCRIPTION\n####ControlPointIndex\n1\n####SpotTunnedID\n1\n"
           "####CumulativeMetersetWeight\n0\n####Energy (MeV)\n100\n%s####NbOfScannedSpots\n1\n####X Y Weight\n0 0 1\n",
           PLAN_HEAD, field_tags, cp_tags);
  return read_plan_text(text, 0);
}

static const char *GEOMETRY = "###ApertureIsocenterDistance\n174\n###ApertureThickness\n100\n";
static const char *SQUARE = "####ApertureVertices\n4\n-30 -20\n30 -20\n30 20\n-30 20\n";

static void test_plan_tags(void) {
  plan_parameters *p = read_plan(GEOMETRY, SQUARE);
  CHECK(p != NULL, "a plan with an aperture is read");
  if (p) {
    aperture_parameters *a = p->fields[0].ControlPoints[0].Aperture;
    CHECK(a != NULL && a->NbVertices == 4 && a->X[1] == 30 && a->Y[3] == 20, "vertices as written, in mm");
    CHECK(fabs(p->fields[0].Aperture_IsocenterDist - 17.4) < 1e-12 && fabs(p->fields[0].Aperture_Thickness - 10.0) < 1e-12,
          "geometry in cm");
    CHECK(p->NumberOfApertures == 1 && p->Apertures[0] == a, "the plan owns it");

    plan_parameters *beam = Select_beam(p, 0);
    CHECK(beam->fields[0].ControlPoints[0].Aperture == a && beam->Apertures == NULL && beam->NumberOfApertures == 0,
          "a beam sub-plan borrows the aperture");
    CHECK(beam->fields[0].Aperture_IsocenterDist == p->fields[0].Aperture_IsocenterDist
          && beam->fields[0].Aperture_Thickness == p->fields[0].Aperture_Thickness, "and its geometry");
    Free_Plan_Parameters(beam);

    plan_parameters *spot = Init_single_spot_plan(p);
    CHECK(spot->fields[0].ControlPoints[0].Aperture == NULL && spot->Apertures == NULL, "a beamlet starts without one");
    Select_spot(p, spot, 0, 0, 0);
    CHECK(spot->fields[0].ControlPoints[0].Aperture == a && spot->fields[0].Aperture_Thickness == p->fields[0].Aperture_Thickness,
          "and borrows its spot's");
    Free_Plan_Parameters(spot);

    // The interplay simulation's per-phase plan (a malloc'd struct: every field it does not set is garbage).
    static DATA_config config;
    memset(&config, 0, sizeof config);
    config.Num_4DCT_phases = 1;
    config.Current_Breathing_period = 4.0;
    plan_parameters *phase = Spot_Sorting(&config, 0, p);
    CHECK(phase->Apertures == NULL && phase->NumberOfApertures == 0, "a phase's plan owns no apertures");
    CHECK(phase->fields[0].ControlPoints[0].Aperture == a
          && phase->fields[0].Aperture_IsocenterDist == p->fields[0].Aperture_IsocenterDist, "and borrows the plan's");
    Free_Plan_Parameters(phase);
    CHECK(p->fields[0].ControlPoints[0].Aperture->NbVertices == 4, "freeing the sub-plans left the aperture alone");
    Free_Plan_Parameters(p);
  }

  plan_parameters *none = read_plan("", "");
  CHECK(none != NULL && none->fields[0].ControlPoints[0].Aperture == NULL && none->NumberOfApertures == 0,
        "a plan without aperture tags has none");
  if (none) Free_Plan_Parameters(none);

  struct { const char *field, *cp, *why; } bad[] = {
      {GEOMETRY, "####ApertureVertices\n2\n0 0\n1 1\n", "two vertices"},
      {GEOMETRY, "####ApertureVertices\n3\n0 0\n1 nan\n1 0\n", "a NaN vertex"},
      {GEOMETRY, "####ApertureVertices\n3\n0 0\n1 1e999\n1 0\n", "an infinite vertex"},
      {GEOMETRY, "####ApertureVertices\n3\n0 0\n1 1 1\n1 0\n", "a vertex with three numbers"},
      {GEOMETRY, "####ApertureVertices\n3\n0 0\n1 1\n", "too few vertex lines"},
      {GEOMETRY, "####ApertureVertices\n3\n0 0\n1 1\n1 0\n####ApertureVertices\n3\n0 0\n1 1\n1 0\n", "two apertures on one control point"},
      {"", SQUARE, "vertices without the field's geometry"},
      {"###ApertureIsocenterDistance\n174\n###ApertureThickness\n0\n", SQUARE, "zero thickness"},
      {"###ApertureIsocenterDistance\n-1\n###ApertureThickness\n100\n", SQUARE, "a negative distance"},
      {"###ApertureIsocenterDistance\n350\n###ApertureThickness\n100\n", SQUARE, "upstream of the nozzle exit"},
      {GEOMETRY, "####RangeShifterSetting\nIN\n####IsocenterToRangeShifterDistance\n200\n####RangeShifterWaterEquivalentThickness\n50\n####ApertureVertices\n4\n-30 -20\n30 -20\n30 20\n-30 20\n",
       "a range shifter downstream of the aperture's upstream face"},
  };
  for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) {
    char msg[160];
    snprintf(msg, sizeof msg, "refused: %s", bad[i].why);
    CHECK(read_plan(bad[i].field, bad[i].cp) == NULL, msg);
  }

  // The same range shifter upstream of the aperture is accepted (positive control for the refusal above).
  plan_parameters *ok = read_plan(GEOMETRY, "####RangeShifterSetting\nIN\n####IsocenterToRangeShifterDistance\n300\n"
                                            "####RangeShifterWaterEquivalentThickness\n50\n####ApertureVertices\n4\n-30 -20\n30 -20\n30 20\n-30 20\n");
  CHECK(ok != NULL, "a range shifter upstream of the aperture is accepted");
  if (ok) Free_Plan_Parameters(ok);
}

// A refused plan is freed as far as it was read (issue #191). Three fields of two layers, refused in the first field's
// description, in its first layer, and in its first spot, which has no time for a dynamic delivery: the address
// sanitizer stops the test if something that was never read is freed, and on Linux if something is not freed.
static void test_a_plan_refused_halfway_is_freed(void) {
  static const char *HEAD = "#NumberOfFractions\n1\n##NumberOfFields\n3\n###FieldsID\n1\n###FieldsID\n2\n###FieldsID\n3\n"
                            "#FIELD-DESCRIPTION\n###FieldID\n1\n";
  static const char *LAYER = "###NumberOfControlPoints\n2\n#SPOTS-DESCRIPTION\n####ControlPointIndex\n1\n####Energy (MeV)\n100\n";
  static const char *SPOT = "####NbOfScannedSpots\n1\n####X Y Weight\n0 0 1\n";
  char text[2000];
  snprintf(text, sizeof text, "%s###ApertureThickness\n0\n", HEAD);
  CHECK(read_plan_text(text, 0) == NULL, "refused in the first of three fields");
  snprintf(text, sizeof text, "%s%s####ApertureVertices\n2\n", HEAD, LAYER);
  CHECK(read_plan_text(text, 0) == NULL, "refused in the first of two layers");
  snprintf(text, sizeof text, "%s%s%s", HEAD, LAYER, SPOT);
  CHECK(read_plan_text(text, 1) == NULL, "refused at a spot without a time");
}

// The opening at plane z is the isocentre polygon scaled by (SAD - z) / SAD.
static void test_the_opening_shrinks_toward_the_source(void) {
  machine_parameters m = machine();
  double z = 20.0, k = (1850.0 - 200.0) / 1850.0;  // cm; the plane's scale
  CHECK(Point_in_aperture_at(2.9 * k, 0, z, &square, &m), "just inside the scaled right edge");
  CHECK(!Point_in_aperture_at(3.01 * k, 0, z, &square, &m), "just outside the scaled right edge");
  CHECK(!Point_in_aperture_at(2.95, 0, z, &square, &m), "inside at the isocentre, outside up here");
}

static void test_the_safety_is_the_distance_to_the_nearest_wall(void) {
  machine_parameters m = machine();
  double cos_tilt = 1850.0 / hypot(1850.0, hypot(30.0, 20.0));
  CHECK(fabs(Aperture_wall_safety(0, 0, 0, &square, &m) - 2.0 * cos_tilt) < 1e-9, "centre: the long edges, 20 mm away");
  CHECK(fabs(Aperture_wall_safety(4.0, 0, 0, &square, &m) - 1.0 * cos_tilt) < 1e-9, "outside: 10 mm from the right edge");
  CHECK(fabs(Aperture_wall_safety(4.0, 3.0, 0, &square, &m) - hypot(1.0, 1.0) * cos_tilt) < 1e-9, "past a corner: to the vertex");
  double k = (1850.0 - 200.0) / 1850.0;
  CHECK(fabs(Aperture_wall_safety(0, 0, 20.0, &square, &m) - 2.0 * k * cos_tilt) < 1e-9, "the distance scales with the plane");
  double cos_tilt_ell = 1850.0 / hypot(1850.0, hypot(40.0, 20.0));  // its farthest vertex
  CHECK(fabs(Aperture_wall_safety(1.0, 3.0, 0, &ell, &m) - 1.0 * cos_tilt_ell) < 1e-9, "in the L's upper arm: 10 mm to its sides");
}

// The property the stepper relies on: no straight segment shorter than the safety crosses a wall. Sampled densely along
// segments in random directions from random points in and around the L, through the aperture's whole depth.
static void test_no_step_within_the_safety_crosses_a_wall(void) {
  machine_parameters m = machine();
  unsigned int seed = 12345;
  int crossings = 0, tried = 0;
  for (int n = 0; n < 20000; n++) {
    seed = seed * 1103515245u + 12345u; double x = -1.0 + 6.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double y = -1.0 + 6.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double z = 17.4 + 10.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double ct = -1.0 + 2.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double ph = 2 * M_PI * (seed >> 8) / 16777216.0;
    double st = sqrt(1 - ct * ct), u = st * cos(ph), v = st * sin(ph), w = ct;
    double s = Aperture_wall_safety(x, y, z, &ell, &m);
    int inside = Point_in_aperture_at(x, y, z, &ell, &m);
    tried++;
    for (int k = 1; k <= 200; k++) {
      double t = s * k / 200.0 * 0.999999;
      if (Point_in_aperture_at(x + u * t, y + v * t, z + w * t, &ell, &m) != inside) { crossings++; break; }
    }
  }
  CHECK(tried == 20000 && crossings == 0, "a step within the safety never changes inside/outside");

  // Positive control: the same search with the safety doubled must find crossings, or it could not see one.
  crossings = 0; seed = 12345;
  for (int n = 0; n < 2000; n++) {
    seed = seed * 1103515245u + 12345u; double x = -1.0 + 6.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double y = -1.0 + 6.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double z = 17.4 + 10.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double ct = -1.0 + 2.0 * (seed >> 8) / 16777216.0;
    seed = seed * 1103515245u + 12345u; double ph = 2 * M_PI * (seed >> 8) / 16777216.0;
    double st = sqrt(1 - ct * ct), u = st * cos(ph), v = st * sin(ph), w = ct;
    double s = 2.0 * Aperture_wall_safety(x, y, z, &ell, &m);
    int inside = Point_in_aperture_at(x, y, z, &ell, &m);
    for (int k = 1; k <= 200; k++) {
      double t = s * k / 200.0;
      if (Point_in_aperture_at(x + u * t, y + v * t, z + w * t, &ell, &m) != inside) { crossings++; break; }
    }
  }
  CHECK(crossings > 100, "with twice the safety, the search finds crossings");
}

// Simulate_Aperture itself, through copper at nickel's stopping density, with the materials loaded as a run loads them.
static Materials *materials;
static DATA_config transport_config;

static void load_materials(void) {
  memset(&transport_config, 0, sizeof transport_config);
  free(Init_Config(&transport_config));
  transport_config.Water_Material_ID = 17;
  materials = Init_materials(&transport_config.Num_Materials, &transport_config.Num_Components, &transport_config);
}

// One proton through the square aperture (faces at 17.4 and 27.4 cm); returns the number lost, and the list after.
static int transport(Hadron_buffer *list, int *n, int capacity) {
  machine_parameters m = machine();
  m.Aperture_Material = 10;  // copper
  m.Aperture_Density = 9.356;
  static ControlPoint_parameters cp;
  static field_parameters field;
  memset(&cp, 0, sizeof cp);
  memset(&field, 0, sizeof field);
  cp.Aperture = &square;
  field.Aperture_IsocenterDist = 17.4;
  field.Aperture_Thickness = 10.0;
  ControlPoint_parameters *layers[1024];
  field_parameters *fields[1024];
  for (int i = 0; i < capacity; i++) { layers[i] = &cp; fields[i] = &field; }
  pcg32_random_t state;
  pcg32_srandom_r(&state, 7, 0);
  return Simulate_Aperture(list, layers, fields, n, capacity, &transport_config, &m, materials, &state);
}

// A proton at z cm, aimed from the virtual source at the isocentre-plane point (X, Y) mm.
static Hadron_buffer from_source(double X, double Y, double z_cm, double T_MeV) {
  Hadron_buffer h = aimed_at(X, Y);
  double sad = 185.0, scale = (sad - z_cm) / (sad - h.z);
  h.x *= scale; h.y *= scale; h.z = z_cm;
  h.T = T_MeV * UMeV;
  return h;
}

static void test_a_proton_through_the_opening_drifts_and_loses_only_air(void) {
  Hadron_buffer list[1024];
  int n = 1;
  list[0] = from_source(5.0, -3.0, 30.0, 100.0);
  Hadron_buffer in = list[0];
  int lost = transport(list, &n, 1024);
  Hadron_buffer *out = &list[0];
  CHECK(lost == 0 && n == 1 && out->type == Proton, "through the opening, nothing is lost or made");
  CHECK(out->z <= 17.4 && out->z > 17.4 - 3e-4, "it leaves at the downstream face");
  double path = (in.z - out->z) / fabs(in.w);
  CHECK(fabs(out->x - (in.x + in.u * path)) < 1e-5 && fabs(out->y - (in.y + in.v * path)) < 1e-5, "on its straight line");
  CHECK(out->u == in.u && out->v == in.v && out->w == in.w, "with no scatter");
  double want = Air_stopping_power(in.T, 1, 1) * path;  // the loss over ~13 cm of air, far below the energy's scale
  double got = in.T - out->T;
  CHECK(fabs(got - want) < 1e-3 * want, "losing the air's energy over the whole path, the drift above the aperture included");
}

static void test_a_proton_into_the_metal_far_from_a_wall_is_lost(void) {
  Hadron_buffer list[1024];
  int n = 1;
  list[0] = from_source(0.0, 150.0, 30.0, 50.0);  // 13 cm outside the opening; 50 MeV stops in a few mm of copper
  int lost = transport(list, &n, 1024);
  int out = 0;
  for (int i = 0; i < n; i++) out += list[i].type != Unknown;
  CHECK(lost >= 1 && list[0].type == Unknown, "the proton is lost in the metal, and counted");
  CHECK(out == 0, "and nothing it made leaves");
}

static void test_a_proton_above_the_aperture_not_heading_down_is_lost_untransported(void) {
  Hadron_buffer list[1024];
  int n = 1;
  list[0] = from_source(0.0, 0.0, 30.0, 100.0);
  list[0].w = -list[0].w;  // heading away from the isocentre
  Hadron_buffer in = list[0];
  int lost = transport(list, &n, 1024);
  CHECK(lost == 1 && list[0].type == Unknown && list[0].z == in.z && list[0].T == in.T, "lost where it was");
}

int main(void) {
  test_point_in_polygon();
  test_rays_from_the_source_project_to_their_isocentre_point();
  test_the_faces_disagree_for_a_ray_not_from_the_source();
  test_apply_removes_only_what_is_outside();
  test_a_particle_not_moving_toward_the_isocentre_does_not_pass();
  test_a_particle_past_the_face_stops_the_run();
  test_plan_tags();
  test_a_plan_refused_halfway_is_freed();
  test_the_opening_shrinks_toward_the_source();
  test_the_safety_is_the_distance_to_the_nearest_wall();
  test_no_step_within_the_safety_crosses_a_wall();
  load_materials();
  test_a_proton_through_the_opening_drifts_and_loses_only_air();
  test_a_proton_into_the_metal_far_from_a_wall_is_lost();
  test_a_proton_above_the_aperture_not_heading_down_is_lost_untransported();
  if (failures) {
    printf("%d check(s) failed\n", failures);
    return 1;
  }
  printf("test_aperture: all checks passed\n");
  return 0;
}
