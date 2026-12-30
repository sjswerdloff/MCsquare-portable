/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


// Transport through a fixed aperture of real material: a slab between the aperture's two faces, unbounded laterally,
// with a focused opening. The opening at a plane z is the isocentre-plane polygon scaled by that plane's distance to the
// virtual sources, so its walls point back at them (the frame Passes_aperture_face projects through). In the metal the
// particle is stepped with the range shifter's physics (SemiInfiniteSlab_step); in the opening it drifts, losing the energy
// MCsquare charges for air (Air_stopping_power), so a particle that misses the metal arrives as it would without it.
//
// Steps are bounded by a safety distance: no wall is nearer than it in any direction, so a step no longer than it
// cannot cross one unseen. Near a wall the step is APERTURE_CROSSING, which is the boundary's resolution.

#include "include/compute_aperture.h"

#ifdef APERTURE_PHASE_SPACE
// Validation only (build with -DAPERTURE_PHASE_SPACE; the file is $MCSQUARE_APERTURE_PS). For every proton entering the
// aperture from upstream, a record of where a black absorber would let it reach the isocentre plane; for every proton
// leaving through the downstream face, a record of where it does. Both drift to z = 0 in vacuum, so the two arms come
// from the same incoming protons (the pairing of Clement's TOPAS vacuum test). A record is four floats: arm (0 black,
// 1 transported), x and y at z = 0 (mm, beam's eye view), kinetic energy (MeV), and the direction cosines u and v; only
// |y| < 10 and 0 <= x < 40 mm.
#include <stdlib.h>
static void Record_at_isocentre_plane(float arm, double x, double y, double z, double u, double v, double w, double T, double charge, double mass){
  if(!(w < 0) || charge != 1 || mass != 1) return;
  double path = z / -w;
  float rec[6] = {arm, (float)((x + u * path) * 10.0), (float)((y + v * path) * 10.0), (float)(T / UMeV), (float)u, (float)v};
  if(fabsf(rec[2]) >= 10.0f || rec[1] < 0.0f || rec[1] >= 40.0f) return;
  #pragma omp critical(aperture_phase_space)
  {
    static FILE *ps = NULL;
    if(ps == NULL){
      const char *name = getenv("MCSQUARE_APERTURE_PS");
      ps = fopen(name != NULL ? name : "aperture_ps.bin", "wb");
      if(ps == NULL){ printf("\n Error: cannot open the aperture phase-space file\n"); exit(1); }
    }
    if(fwrite(rec, sizeof rec, 1, ps) != 1){ printf("\n Error: writing the aperture phase-space file failed\n"); exit(1); }
    fflush(ps);
  }
}
#endif

// 1 when the point (cm, beam's eye view, z from the isocentre) lies in the opening's cross-section at its own plane.
int Point_in_aperture_at(double x, double y, double z, const aperture_parameters *a, const machine_parameters *mac){
  double x_iso = x * 10.0 * mac->mDistanceSMXToIsocenter / (mac->mDistanceSMXToIsocenter - 10.0 * z);
  double y_iso = y * 10.0 * mac->mDistanceSMYToIsocenter / (mac->mDistanceSMYToIsocenter - 10.0 * z);
  return Point_in_aperture(x_iso, y_iso, a);
}

// A lower bound (cm) on the distance from the point to the opening's walls. The lateral distance to the polygon at the
// point's plane is shortened by the cosine of the steepest wall's tilt from the beam axis, since the point's distance to
// a plane tilted by t is its lateral distance times cos t. The walls are planes when SMX = SMY; otherwise they bend
// slightly and the bound is approximate to the same order as the difference.
double Aperture_wall_safety(double x, double y, double z, const aperture_parameters *a, const machine_parameters *mac){
  double sx = (mac->mDistanceSMXToIsocenter - 10.0 * z) / mac->mDistanceSMXToIsocenter / 10.0;  // iso mm -> cm here
  double sy = (mac->mDistanceSMYToIsocenter - 10.0 * z) / mac->mDistanceSMYToIsocenter / 10.0;
  double best = INFINITY, r_max = 0.0;
  for(int i = 0, j = a->NbVertices - 1; i < a->NbVertices; j = i++){
    double ax = a->X[j] * sx, ay = a->Y[j] * sy;
    double ex = a->X[i] * sx - ax, ey = a->Y[i] * sy - ay;
    double len2 = ex * ex + ey * ey;
    double t = len2 > 0.0 ? ((x - ax) * ex + (y - ay) * ey) / len2 : 0.0;
    if(t < 0.0) t = 0.0;
    if(t > 1.0) t = 1.0;
    double dx = x - (ax + t * ex), dy = y - (ay + t * ey);
    double d2 = dx * dx + dy * dy;
    if(d2 < best) best = d2;
    double r = hypot(a->X[i], a->Y[i]);
    if(r > r_max) r_max = r;
  }
  double sm = fmin(mac->mDistanceSMXToIsocenter, mac->mDistanceSMYToIsocenter);
  return sqrt(best) * sm / hypot(sm, r_max);
}


// One step for every lane. v_zd and v_zu are the downstream and upstream faces (cm from the isocentre).
static void Aperture_step(Hadron *hadron, Materials *material, Hadron_buffer *hadron_list, ControlPoint_parameters **layer_data, field_parameters **field_data, int *Hadron_ID, int *Nbr_hadrons, VAR_COMPUTE *v_zd, VAR_COMPUTE *v_zu, DATA_config *config, machine_parameters *machine, VSLStreamStatePtr RNG_Stream){

  Update_Hadron(hadron);

  int i, j;
  const int label = machine->Aperture_Material;
  const VAR_COMPUTE density = machine->Aperture_Density;

  ALIGNED_(64) int v_material_label[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_init_density[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_N_el[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_X0[VLENGTH];
  ALIGNED_(64) int v_in_opening[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_geometry_max[VLENGTH];  // the longest step the geometry allows

  for(i=0; i<VLENGTH; i++){
    v_material_label[i] = label;
    v_init_density[i] = density;
    v_N_el[i] = material[label].N_el * density;
    v_X0[i] = material[label].X0 / density;
    v_in_opening[i] = 0;
    v_geometry_max[i] = APERTURE_CROSSING;
    if(hadron->v_type[i] == Unknown){
      hadron->v_T[i] = 100 * UMeV;  // an idle lane: any finite energy keeps its (discarded) arithmetic finite
      continue;
    }

    const aperture_parameters *a = layer_data[Hadron_ID[i]]->Aperture;
    double x = hadron->v_x[i], y = hadron->v_y[i], z = hadron->v_z[i];
    double safety = Aperture_wall_safety(x, y, z, a, machine);
    // The path to the face the particle is heading for. The step moves it along its direction before scattering.
    double w = hadron->v_w[i], to_face = INFINITY;
    if(w < 0) to_face = (z - v_zd[i]) / -w;
    else if(w > 0) to_face = (v_zu[i] - z) / w;
    if(to_face < 0) to_face = 0;
    v_in_opening[i] = Point_in_aperture_at(x, y, z, a, machine);
    if(v_in_opening[i]) v_geometry_max[i] = fmin(fmax(safety, APERTURE_CROSSING), to_face + APERTURE_CROSSING);
    else v_geometry_max[i] = fmin(to_face, safety) + APERTURE_CROSSING;
  }

  ALIGNED_(64) VAR_COMPUTE v_stop_pow[VLENGTH];
  Total_Stop_Pow(hadron, material, v_material_label, v_stop_pow);
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_stop_pow[i] = v_init_density[i] * hadron->v_charge[i]*hadron->v_charge[i] * v_stop_pow[i];
  }

  ALIGNED_(64) VAR_COMPUTE v_step_max[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
    if(v_in_opening[i]) v_step_max[i] = v_geometry_max[i];
    else v_step_max[i] = fmin(fmin(v_geometry_max[i], config->D_Max), (config->Epsilon_Max * hadron->v_T[i] / v_stop_pow[i]));
  }

  ALIGNED_(64) VAR_COMPUTE v_dE_max[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_dE_max[i] = v_step_max[i] * v_stop_pow[i];
  }

  ALIGNED_(64) VAR_COMPUTE v_section[VLENGTH];
  Total_Hard_Cross_Section(hadron, material, v_material_label, v_N_el, v_init_density, (config->Te_Min*UMeV), v_dE_max, config, v_section);
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_section[i] = (v_section[i] + 1e-10) * 1.017;
  }

  ALIGNED_(64) VAR_COMPUTE v_rnd[VLENGTH];
  rand_uniform(RNG_Stream, v_rnd);

  ALIGNED_(64) VAR_COMPUTE v_step[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
    v_step[i] = -log(v_rnd[i])/v_section[i];
    if(v_step[i] > v_step_max[i] || v_in_opening[i]) v_step[i] = v_step_max[i];
  }

  // CSDA + MS
  ALIGNED_(64) VAR_COMPUTE v_mean_dE[VLENGTH];
  Compute_dE2(hadron, v_N_el, v_init_density, material, (config->Te_Min*UMeV), v_material_label, v_step, v_mean_dE);

  ALIGNED_(64) VAR_COMPUTE v_straggling[VLENGTH];
  Compute_Energy_straggling(hadron, v_N_el, (config->Te_Min*UMeV), v_step, v_straggling);
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_straggling[i] = sqrt(v_straggling[i]);
  }

  ALIGNED_(64) VAR_COMPUTE v_dE[VLENGTH];
  rand_normal(RNG_Stream, v_dE, v_mean_dE, v_straggling);

  ALIGNED_(64) VAR_COMPUTE v_MS[VLENGTH];
  Compute_MS_Fippel(hadron, v_step, v_X0, v_MS);

  ALIGNED_(64) VAR_COMPUTE v_theta[VLENGTH];
  rand_normal_zero(RNG_Stream, v_theta, v_MS);

  ALIGNED_(64) VAR_COMPUTE v_phi[VLENGTH];
  rand_uniform(RNG_Stream, v_phi);
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_phi[i] = 2*M_PI*v_phi[i];
  }

  // The opening is air as MCsquare treats air: its energy loss, and no scattering.
  for (int i = 0; i < VLENGTH; i++) {
    if(hadron->v_type[i] == Unknown) v_dE[i] = 0;
    else if(v_in_opening[i]) v_dE[i] = Air_stopping_power(hadron->v_T[i], hadron->v_charge[i], hadron->v_mass[i]) * v_step[i];
    if(hadron->v_type[i] == Unknown || v_in_opening[i]) v_theta[i] = 0;
  }

  for (int i = 0; i < VLENGTH; i++) {
    hadron->v_T[i] = hadron->v_T[i] - v_dE[i];
    if(hadron->v_type[i] != Unknown && hadron->v_T[i] <= (config->Ecut_Pro * UMeV)){
      hadron->v_type[i] = Unknown;
      hadron_list[Hadron_ID[i]].type = Unknown;
    }
  }
  Update_Hadron(hadron);

  Update_position(hadron, v_step);
  Update_direction(hadron, v_theta, v_phi);

  // Hard interactions, in the metal only
  ALIGNED_(64) int v_interaction_type[VLENGTH];
  get_interaction_type(hadron, material, v_material_label, v_N_el, v_init_density, (config->Te_Min*UMeV), v_dE_max, v_section, RNG_Stream, config, v_interaction_type);
  for (int i = 0; i < VLENGTH; i++) {
    if(v_step[i] == v_step_max[i] || v_in_opening[i]) v_interaction_type[i] = 0;
  }

  ALIGNED_(64) VAR_COMPUTE v_dE_hard[VLENGTH];
  Compute_Ionization_Energy(hadron, (config->Te_Min*UMeV), RNG_Stream, v_dE_hard);
  for (int i = 0; i < VLENGTH; i++) {
    if(hadron->v_type[i] != Unknown && v_interaction_type[i] == 1) hadron->v_T[i] = hadron->v_T[i] - v_dE_hard[i];
  }

  DATA_Scoring tmp;
  int previous_Nbr_hadrons;
  for(i=0; i<VLENGTH; i++){
    if(hadron->v_type[i] != Unknown && v_interaction_type[i] == 2){
      previous_Nbr_hadrons = *Nbr_hadrons;
      Compute_Nuclear_interaction(i, hadron, material, v_material_label[i], hadron_list, Nbr_hadrons, &tmp, RNG_Stream, config);
      if(hadron->v_type[i] == Unknown) hadron_list[Hadron_ID[i]].type = Unknown;
      for(j=previous_Nbr_hadrons; j<*Nbr_hadrons; j++){
        layer_data[j] = layer_data[Hadron_ID[i]];
        field_data[j] = field_data[Hadron_ID[i]];
      }
    }
  }

  for (int i = 0; i < VLENGTH; i++) {
    if(hadron->v_type[i] != Unknown && hadron->v_T[i] <= (config->Ecut_Pro * UMeV)){
      hadron->v_type[i] = Unknown;
      hadron_list[Hadron_ID[i]].type = Unknown;
    }
  }
}


// Transports every particle of the list that has an aperture through it. A particle arriving above the upstream face is
// drifted down to it (or lost, if it is not heading down); a secondary made inside the aperture starts where it is. A
// particle leaves through the downstream face with its new state, or is lost: stopped, absorbed, or back out of the
// upstream face. capacity is the list's size; the run stops rather than overrun it. Returns the number lost.
int Simulate_Aperture(Hadron_buffer *hadron_list, ControlPoint_parameters **layer_data, field_parameters **field_data, int *Nbr_hadrons, int capacity, DATA_config *config, machine_parameters *machine, Materials *material, VSLStreamStatePtr RNG_Stream){

  Hadron hadron;
  Init_particles(&hadron);

  int next = 0, lost = 0, i, j, count;
  ALIGNED_(64) VAR_COMPUTE v_zd[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_zu[VLENGTH];
  ALIGNED_(64) int Hadron_ID[VLENGTH] = {0};
  int v_active[VLENGTH] = {0};

  while(1){
    for(i=0; i<VLENGTH; i++){
      if(v_active[i]){
        if(hadron.v_type[i] == Unknown){  // stopped or absorbed during the step
          v_active[i] = 0;
          lost++;
        }
        else if(hadron.v_z[i] <= v_zd[i]){  // through
          Extract_particle(&hadron_list[Hadron_ID[i]], i, &hadron);
#ifdef APERTURE_PHASE_SPACE
          Hadron_buffer *o = &hadron_list[Hadron_ID[i]];
          Record_at_isocentre_plane(1, o->x, o->y, o->z, o->u, o->v, o->w, o->T, o->charge, o->mass);
#endif
          hadron.v_type[i] = Unknown;
          v_active[i] = 0;
        }
        else if(hadron.v_z[i] > v_zu[i]){  // back out of the upstream face
          hadron_list[Hadron_ID[i]].type = Unknown;
          hadron.v_type[i] = Unknown;
          v_active[i] = 0;
          lost++;
        }
      }

      while(!v_active[i] && next < *Nbr_hadrons){
        j = next++;
        Hadron_buffer *h = &hadron_list[j];
        if(layer_data[j]->Aperture == NULL || h->type == Unknown) continue;
        double zd = field_data[j]->Aperture_IsocenterDist, zu = zd + field_data[j]->Aperture_Thickness;
        // A secondary made by a step's last interaction can start up to one crossing past either face. Past the
        // downstream face it is through; anything farther past it never came through the aperture, so it is refused.
        if(h->z < zd - 2 * APERTURE_CROSSING){
          printf("\n Error: a particle reached the aperture at z = %f cm, past its downstream face at %f cm\n", h->z, zd);
          exit(1);
        }
        if(h->z <= zd) continue;
        if(h->z > zu){
          if(!(h->w < 0)){
            h->type = Unknown;
            lost++;
            continue;
          }
          double path = (h->z - zu) / fabs(h->w);
          h->x += h->u * path;
          h->y += h->v * path;
          h->z = zu;
          h->T -= Air_stopping_power(h->T, h->charge, h->mass) * path;
          if(h->T <= config->Ecut_Pro * UMeV){
            h->type = Unknown;
            lost++;
            continue;
          }
#ifdef APERTURE_PHASE_SPACE
          // The black arm: through the opening at both faces in a straight line, with the opening's air loss.
          if(Passes_aperture_face(h, layer_data[j]->Aperture, h->z, machine) &&  // h->z is zu, as stored (float)
              Passes_aperture_face(h, layer_data[j]->Aperture, zd, machine)){
            double through = (zu - zd) / fabs(h->w);
            double T_out = h->T - Air_stopping_power(h->T, h->charge, h->mass) * through;
            Record_at_isocentre_plane(0, h->x, h->y, h->z, h->u, h->v, h->w, T_out, h->charge, h->mass);
          }
#endif
        }
        Insert_particle(&hadron, i, h);
        v_zd[i] = zd;
        v_zu[i] = zu;
        Hadron_ID[i] = j;
        v_active[i] = 1;
      }
    }

    count = 0;
    for(i=0; i<VLENGTH; i++) count += v_active[i];
    if(count == 0) break;

    if(*Nbr_hadrons + APERTURE_SECONDARIES_PER_STEP * VLENGTH > capacity){
      printf("\n Error: the aperture's secondaries would overrun the particle buffer (%d of %d)\n", *Nbr_hadrons, capacity);
      exit(1);
    }

    Aperture_step(&hadron, material, hadron_list, layer_data, field_data, Hadron_ID, Nbr_hadrons, v_zd, v_zu, config, machine, RNG_Stream);
  }

  return lost;
}
