/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/compute_hadron.h"


// LET (StopPow): what the particle in lane i adds to the numerator when it comes to rest with energy T (eV) in a voxel
// of this density and medium. See LET_Track_End in compute_scoring.c.
static VAR_COMPUTE lane_track_end(Hadron *hadron, int i, VAR_COMPUTE T, VAR_COMPUTE density, Materials *medium, Materials *material, DATA_config *config){
  return LET_Track_End(T, hadron->v_mass[i], hadron->v_charge[i], density, medium, &material[config->Water_Material_ID], config->LET_In_Water);
}


// LET (StopPow): scores the energy dE that the particle in lane i lost while going from T0 to T1 (eV), without coming
// to rest. Above LET_END_TMAX per nucleon: with stop_pow, the mean of the tabulated stopping power at the two ends.
// A step with an end below it: with the integral of the slow-particle tables between the two ends (LET_Step_Integral),
// because the ordinary tables are wrong there (too high for protons by 1-2%, a straight line to zero below 0.5 MeV per
// nucleon, and charge 2 for an alpha that holds electrons).
static void lane_let_step(Hadron *hadron, int i, DATA_Scoring *scoring, VAR_COMPUTE x, VAR_COMPUTE y, VAR_COMPUTE z, VAR_COMPUTE M, VAR_COMPUTE dE, VAR_COMPUTE step, VAR_COMPUTE stop_pow, VAR_COMPUTE T0, VAR_COMPUTE T1, VAR_COMPUTE density, Materials *medium, Materials *material, DATA_config *config){
  if(fmin(T0, T1) >= LET_END_TMAX * hadron->v_mass[i] * UMeV) LET_Scoring(scoring, x, y, z, M, dE, step, stop_pow, config);
  else LET_Scoring_Integral(scoring, x, y, z, M, dE, LET_Step_Integral(T0, T1, hadron->v_mass[i], hadron->v_charge[i], density, medium, &material[config->Water_Material_ID], config->LET_In_Water));
}


void hadron_step(Hadron *hadron, DATA_Scoring *scoring, Materials *material, DATA_CT *ct, Hadron_buffer *secondary_hadron, int *Nbr_secondaries, VSLStreamStatePtr RNG_Stream, DATA_config *config){
  
  __assume_aligned(&hadron->v_x, 64);
  __assume_aligned(&hadron->v_y, 64);
  __assume_aligned(&hadron->v_z, 64);

  __assume_aligned(&hadron->v_u, 64);
  __assume_aligned(&hadron->v_v, 64);
  __assume_aligned(&hadron->v_w, 64);

  __assume_aligned(&hadron->v_T, 64);
  __assume_aligned(&hadron->v_M, 64);
  __assume_aligned(&hadron->v_charge, 64);
  __assume_aligned(&hadron->v_mass, 64);

  __assume_aligned(&hadron->v_type, 64);

  __assume_aligned(&hadron->v_E, 64);
  __assume_aligned(&hadron->v_gamma, 64);
  __assume_aligned(&hadron->v_beta2, 64);
  __assume_aligned(&hadron->v_Te_max, 64);
  


  Update_Hadron(hadron);
  // Init variables
  int i;

  // Compute CT index and remove particles out of geometry
  ALIGNED_(64) int v_index[VLENGTH];
  get_CT_Offset(hadron, ct, v_index);

  ALIGNED_(64) int v_material_label[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_material_label[i] = ct->material[v_index[i]];
  }

  ALIGNED_(64) VAR_COMPUTE v_init_density[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_init_density[i] = ct->density[v_index[i]];
  }
  
  ALIGNED_(64) VAR_COMPUTE v_N_el[VLENGTH];
  //v_N_el[vALL] = material[v_material_label[vALL]].N_el * v_init_density[vALL];
  for(i=0; i<VLENGTH; i++){
    v_N_el[i] = material[v_material_label[i]].N_el * v_init_density[i];
  }



  // calcul de la section efficace

  ALIGNED_(64) VAR_COMPUTE v_stop_pow[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_step_max[VLENGTH];

  #if EM_Method==EM_FIPPEL
    ALIGNED_(64) int v_water_label[VLENGTH];
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_water_label[i] = WATER_LABEL;
    }

    ALIGNED_(64) VAR_COMPUTE v_N_el_water[VLENGTH];
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_N_el_water[i] = material[v_water_label[i]].N_el * v_init_density[i];
    }

    ALIGNED_(64) VAR_COMPUTE v_StpCorr[VLENGTH];
    Fippel_Stop_Pow_correction(hadron, v_init_density, v_StpCorr);

    Total_Stop_Pow(hadron, material, v_water_label, v_stop_pow);
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_stop_pow[i] = v_init_density[i] * hadron->v_charge[i]*hadron->v_charge[i] * v_StpCorr[i] * v_stop_pow[i];
    }

  #else	// full PSTAR
    Total_Stop_Pow(hadron, material, v_material_label, v_stop_pow);
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_stop_pow[i] = v_init_density[i] * hadron->v_charge[i]*hadron->v_charge[i] * v_stop_pow[i];
    }
  #endif


  // LET. What the scorer needs from the start of the step: the energy and kind of each particle, and for StopPow the
  // stopping power the LET is made of (v_let_sp), kept apart from the one that moves the particle (v_stop_pow).
  // LET_In_Water: water at unit density at the particle's energy. Otherwise the medium at the voxel's density.
  // Nothing here draws a random number or changes the transport.
  const int let_stop_pow = (config->Score_LET == 1 && config->LET_Calculation_Method == 1);
  ALIGNED_(64) VAR_COMPUTE v_T0[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_let_sp[VLENGTH];
  ALIGNED_(64) int v_type0[VLENGTH];
  ALIGNED_(64) int v_soft_stop[VLENGTH];
  ALIGNED_(64) int v_let_water_ID[VLENGTH];
  for (int i = 0; i < VLENGTH; i++) {
      v_T0[i] = hadron->v_T[i];
      v_type0[i] = hadron->v_type[i];
      v_soft_stop[i] = 0;
      v_let_water_ID[i] = config->Water_Material_ID;
      v_let_sp[i] = v_stop_pow[i];
  }
  if(let_stop_pow && config->LET_In_Water == 1){
    Total_Stop_Pow(hadron, material, v_let_water_ID, v_let_sp);
    for (int i = 0; i < VLENGTH; i++) {
        v_let_sp[i] = hadron->v_charge[i]*hadron->v_charge[i] * v_let_sp[i];
    }
  }

  #if InterfaceCrossing==FictitiousInteraction
    ALIGNED_(64) VAR_COMPUTE v_Dist_Interface[VLENGTH];
    Dist_To_Material_Interface(hadron, ct, config->D_Max, v_index, v_init_density, v_Dist_Interface);

        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_step_max[i] = fmin(fmin(v_Dist_Interface[i], config->D_Max), (config->Epsilon_Max * hadron->v_T[i] / v_stop_pow[i]));
    }

  #elif InterfaceCrossing==VoxelInterface
    ALIGNED_(64) VAR_COMPUTE v_Dist_Interface[VLENGTH];
    Dist_To_Interface(hadron, ct, v_Dist_Interface);

        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_step_max[i] = fmin(fmin(v_Dist_Interface[i], config->D_Max), (config->Epsilon_Max * hadron->v_T[i] / v_stop_pow[i]));
    }

  #else	// No interface or Random Hinge or Fippel Transport
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_step_max[i] = fmin(config->D_Max, (config->Epsilon_Max * hadron->v_T[i] / v_stop_pow[i]));
    }
  #endif

  ALIGNED_(64) VAR_COMPUTE v_dE_max[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_dE_max[i] = v_step_max[i] * v_stop_pow[i];
  }

  ALIGNED_(64) VAR_COMPUTE v_section[VLENGTH];
  Total_Hard_Cross_Section(hadron, material, v_material_label, v_N_el, v_init_density, (config->Te_Min*UMeV), v_dE_max, config, v_section); 
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_section[i] += 1e-10;
  }
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_section[i] *= 1.017;
  }  // facteur pour palier l'approximation.


  // calcul du SPR pour la conversion dose to water
  ALIGNED_(64) VAR_COMPUTE v_SPR[VLENGTH];
  if(config->DoseToWater == 2){
    // FIX: v_water_ID must be fully initialized BEFORE passing to Total_Stop_Pow
    ALIGNED_(64) int v_water_ID[VLENGTH];
    for (int i = 0; i < VLENGTH; i++) {
        v_water_ID[i] = config->Water_Material_ID;
    }
    Total_Stop_Pow(hadron, material, v_water_ID, v_SPR);
    for (int i = 0; i < VLENGTH; i++) {
        v_SPR[i] = v_stop_pow[i] / (v_init_density[i] * hadron->v_charge[i]*hadron->v_charge[i] * v_SPR[i]);
        if(hadron->v_type[i] == Unknown) v_SPR[i] = 1.0;
    }
  }
  else {
    for (int i = 0; i < VLENGTH; i++) {
        v_SPR[i] = 1.0;
    }
  }

  // calcul de la distance pour arriver au prochain step

  ALIGNED_(64) VAR_COMPUTE v_rnd[VLENGTH];
  rand_uniform(RNG_Stream, v_rnd);

  ALIGNED_(64) VAR_COMPUTE v_step[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_step[i] = -log(v_rnd[i])/v_section[i];
  }

    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
    if(v_step[i] > v_step_max[i]) v_step[i] = v_step_max[i];
  }  // on se limite à une distance step_max

  
  // Compute CSDA + MS

  ALIGNED_(64) VAR_COMPUTE v_mean_dE[VLENGTH];					// mean energy loss
  #if EM_Method==EM_FIPPEL
    Compute_dE2_Fippel(hadron, v_N_el_water, v_init_density, material, (config->Te_Min*UMeV), v_water_label, v_step, v_mean_dE);  
  #else
    Compute_dE2(hadron, v_N_el, v_init_density, material, (config->Te_Min*UMeV), v_material_label, v_step, v_mean_dE);
  #endif

  ALIGNED_(64) VAR_COMPUTE v_straggling[VLENGTH];
  Compute_Energy_straggling(hadron, v_N_el, (config->Te_Min*UMeV), v_step, v_straggling);		// energy straggling
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_straggling[i] = sqrt(v_straggling[i]);
  }

  ALIGNED_(64) VAR_COMPUTE v_dE[VLENGTH];
  rand_normal(RNG_Stream, v_dE, v_mean_dE, v_straggling);					// energie perdue

  ALIGNED_(64) VAR_COMPUTE v_X0[VLENGTH];
  //v_X0[vALL] = material[v_material_label[vALL]].X0 / v_init_density[vALL];			// longueur de radiation
  for(i=0; i<VLENGTH; i++){
    v_X0[i] = material[v_material_label[i]].X0 / v_init_density[i];
  }

  ALIGNED_(64) VAR_COMPUTE v_MS[VLENGTH];
  Compute_MS_Fippel(hadron, v_step, v_X0, v_MS);						// MS
  //v_MS[vALL] = (config->MCS_const*UMeV * hadron->v_charge[vALL] / (hadron->v_beta2[vALL]*hadron->v_gamma[vALL]*MC2_PRO)) * sqrt(v_step[vALL]/v_X0[vALL]);

  ALIGNED_(64) VAR_COMPUTE v_theta[VLENGTH];
  rand_normal_zero(RNG_Stream, v_theta, v_MS);							// deviation angle (theta)

  ALIGNED_(64) VAR_COMPUTE v_phi[VLENGTH];					// déviation angle (phi)
  rand_uniform(RNG_Stream, v_phi);
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_phi[i] = 2*M_PI*v_phi[i];
  }


  // Dépot de l'énergie à un point choisi aléatoirement dans le step

  rand_uniform(RNG_Stream, v_rnd);

  ALIGNED_(64) VAR_COMPUTE v_tau[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_tau[i] = v_rnd[i] * v_step[i];
  }

  ALIGNED_(64) VAR_COMPUTE scoring_x[VLENGTH], scoring_y[VLENGTH], scoring_z[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      scoring_x[i] = hadron->v_x[i] + v_tau[i] * hadron->v_u[i];
  }
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      scoring_y[i] = hadron->v_y[i] + v_tau[i] * hadron->v_v[i];
  }
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      scoring_z[i] = hadron->v_z[i] + v_tau[i] * hadron->v_w[i];
  }

  ALIGNED_(64) int v_hinge_index[VLENGTH];

  #if InterfaceCrossing==RandomHinge
	// Gestion des interfaces par la méthode du Random Hinge
    ALIGNED_(64) VAR_COMPUTE v_mask[VLENGTH];
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_mask[i] = 1.0;
    }
    CT_Transport_Random_Hinge(hadron, ct, v_step, v_tau, v_index, v_hinge_index, v_init_density, v_mask);
  #elif InterfaceCrossing==FictitiousInteraction
	// Gestion des interfaces par interaction fictives
    CT_Transport(hadron, ct, v_step, v_tau, v_index, v_hinge_index, v_init_density);
  #elif InterfaceCrossing==VoxelInterface
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_hinge_index[i] = v_index[i];
    }
    Update_position(hadron, v_step);
  #else
        // NoInterface
    CT_Transport_SPR(hadron, ct, material, v_step, v_tau, v_index, v_hinge_index, v_init_density);
  #endif


  // scoring de la perte d'énergie

    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
    if(hadron->v_type[i] == Unknown) v_dE[i] = 0;
  }
  #if InterfaceCrossing==RandomHinge
        #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
    if(v_hinge_index[i] == -1){	// si on croise une interface, on ne continue pas le step.
          v_theta[i] = 0.0;
          v_dE[i] = 0;
        }
    }
  #endif
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
    // A finished lane can still hold its last energy, already scored, in v_T (#141).
    if(hadron->v_type[i] != Unknown && (hadron->v_T[i] - v_dE[i]) <= (config->Ecut_Pro * UMeV)){
        v_dE[i] = hadron->v_T[i];
        hadron->v_type[i] = Unknown;
        v_soft_stop[i] = 1;	// for the LET, below: this step's energy is all the particle had
      }
  }
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      hadron->v_T[i] = hadron->v_T[i] - v_dE[i];
  }

  if(config->Independent_scoring_grid == 0) Energy_Scoring_from_index(scoring, v_hinge_index, hadron->v_M, v_dE, v_init_density, v_SPR, config);
  else Energy_Scoring_from_coordinates(scoring, scoring_x, scoring_y, scoring_z, hadron->v_M, v_dE, v_init_density, v_SPR, config);

/*
  for(i=0; i<VLENGTH; i++){
    if(hadron->v_type[i] == Unknown) continue;
    #if InterfaceCrossing==RandomHinge
      if(v_hinge_index[i] == -1){	// si on croise une interface, on ne continue pas le step.
	v_theta[i] = 0.0;
	continue;
      }
    #endif

    if((hadron->v_T[i] - v_dE[i]) <= (config->Ecut_Pro * UMeV)){
      v_dE[i] = hadron->v_T[i];
      hadron->v_type[i] = Unknown;
    }
    else{
      hadron->v_T[i] = hadron->v_T[i] - v_dE[i];
    }
    Energy_Scoring_from_index(scoring, v_hinge_index[i], hadron->v_M[i], v_dE[i], v_init_density[i], v_SPR[i], config);
  }
*/

  Update_Hadron(hadron);

  // Compute CT index and remove particles out of geometry
  get_CT_Offset(hadron, ct, v_index);

  // Changement de direction (Multiple scattering)
  Update_direction(hadron, v_theta, v_phi);



  // Interaction HARD
  ALIGNED_(64) VAR_COMPUTE v_dE_hard[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_dE_hard[i] = 0.0;
  }

  ALIGNED_(64) int v_interaction_type[VLENGTH];
  ALIGNED_(64) VAR_COMPUTE v_dE_tmp[VLENGTH];

  get_interaction_type(hadron, material, v_material_label, v_N_el, v_init_density, (config->Te_Min*UMeV), v_dE_max, v_section, RNG_Stream, config, v_interaction_type);
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
    if(v_step[i] == v_step_max[i]) v_interaction_type[i] = 0;
  }
  // Si step > step_max : step = step_max et force interaction fictive
  // Sinon, on détermine aléatoirement le type d'interaction

  // interaction discrète d'ionisation
  Compute_Ionization_Energy(hadron, (config->Te_Min*UMeV), RNG_Stream, v_dE_tmp);
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
    if(v_interaction_type[i] == 1) v_dE_hard[i] = v_dE_tmp[i];
  }
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      hadron->v_T[i] = hadron->v_T[i] - v_dE_hard[i];
  }

  ALIGNED_(64) VAR_COMPUTE v_stop_pow2[VLENGTH];
  // Once for all lanes, as upstream; it was recomputed inside the lane loop.
  // The mean of the stopping power at the two ends of the step. For a step that ends in a nuclear interaction this is
  // still the energy before the interaction, which is what its continuous loss needs.
  if(let_stop_pow && config->LET_In_Water == 1){
    Total_Stop_Pow(hadron, material, v_let_water_ID, v_stop_pow2);
      #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_let_sp[i] = 0.5 * (v_let_sp[i] + hadron->v_charge[i]*hadron->v_charge[i] * v_stop_pow2[i]);
    }
  }
  else if(let_stop_pow){
    Total_Stop_Pow(hadron, material, v_material_label, v_stop_pow2);
      #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) {
        v_let_sp[i] = 0.5 * (v_let_sp[i] + v_init_density[i] * hadron->v_charge[i]*hadron->v_charge[i] * v_stop_pow2[i]);
    }
  }

  // interaction delta
  // if(v_interaction_type[vALL] == 0){
    		// on fait rien
  // }

  // Interaction Nucléaire et Scoring de la perte d'énergie
  for(i=0; i<VLENGTH; i++){
    #if InterfaceCrossing==RandomHinge
      if(v_mask[i] == 0.0) continue;	// si on croise une interface, on ne continue pas le step.
    #endif

    // LET of this lane: on, and of a particle the scorer is asked for.
    const int let_lane = (config->Score_LET == 1 && (config->LET_Protons_Only == 0 || v_type0[i] == Proton));
    if(hadron->v_type[i] == Unknown){
      v_dE_hard[i] = 0;
      // Stopped by its continuous loss in this step: everything it had went into the dose, and into the LET here.
      if(v_soft_stop[i] == 1 && let_lane && let_stop_pow) LET_Scoring_Integral(scoring, scoring_x[i], scoring_y[i], scoring_z[i], hadron->v_M[i], v_T0[i], lane_track_end(hadron, i, v_T0[i], v_init_density[i], &material[v_material_label[i]], material, config));
    }
    else{

      // Nuclear interactions
      if(v_interaction_type[i] == 2){
        const VAR_COMPUTE M_before = hadron->v_M[i];
        VAR_COMPUTE T_left = 0;
        v_dE_hard[i] = Compute_Nuclear_interaction(i, hadron, material, v_material_label[i], secondary_hadron, Nbr_secondaries, scoring, RNG_Stream, config);

        if(hadron->v_T[i] <= (config->Ecut_Pro * UMeV)){
	      hadron->v_type[i] = Unknown;
	      v_dE_hard[i] += hadron->v_T[i];
	      T_left = hadron->v_T[i];
        }
        
        v_SPR[i] = 1.0; //SPR not use for dose-to-water conversion of nuclear interaction

        // LET (StopPow): the continuous loss of the step, and the end of the track if the interaction left the
        // particle below the cut-off. What the interaction itself leaves here (recoils, slow secondaries) is not scored.
        if(let_lane && let_stop_pow){
          lane_let_step(hadron, i, scoring, scoring_x[i], scoring_y[i], scoring_z[i], M_before, v_dE[i], v_step[i], v_let_sp[i], v_T0[i], v_T0[i]-v_dE[i], v_init_density[i], &material[v_material_label[i]], material, config);
          if(T_left > 0) LET_Scoring_Integral(scoring, scoring_x[i], scoring_y[i], scoring_z[i], M_before, T_left, lane_track_end(hadron, i, T_left, v_init_density[i], &material[v_material_label[i]], material, config));
        }
      }

      // Scoring for EM interactions
      else if(v_interaction_type[i] == 1 || v_interaction_type[i] == 0){
        int ended = 0;
        if(hadron->v_T[i] <= (config->Ecut_Pro * UMeV)){
          v_dE_hard[i] += hadron->v_T[i];
          hadron->v_type[i] = Unknown;
          ended = 1;
        }

        // A hard collision that takes the particle below the cut-off ends the track: the step holds all it had.
        if(let_lane && let_stop_pow && ended == 1) LET_Scoring_Integral(scoring, scoring_x[i], scoring_y[i], scoring_z[i], hadron->v_M[i], v_dE[i]+v_dE_hard[i], lane_track_end(hadron, i, v_T0[i], v_init_density[i], &material[v_material_label[i]], material, config));
        else if(let_lane && let_stop_pow) lane_let_step(hadron, i, scoring, scoring_x[i], scoring_y[i], scoring_z[i], hadron->v_M[i], v_dE[i]+v_dE_hard[i], v_step[i], v_let_sp[i], v_T0[i], hadron->v_T[i], v_init_density[i], &material[v_material_label[i]], material, config);
        else if(let_lane) LET_Scoring(scoring, scoring_x[i], scoring_y[i], scoring_z[i], hadron->v_M[i], v_dE[i]+v_dE_hard[i], v_step[i], v_let_sp[i], config);
      }

    }

  }
    
  ALIGNED_(64) VAR_COMPUTE v_density[VLENGTH];
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_density[i] = ct->density[v_index[i]];
  }
  
  if(config->Independent_scoring_grid == 0) Energy_Scoring_from_index(scoring, v_index, hadron->v_M, v_dE_hard, v_density, v_SPR, config);
  else Energy_Scoring_from_coordinates(scoring, hadron->v_x, hadron->v_y, hadron->v_z, hadron->v_M, v_dE_hard, v_density, v_SPR, config);

  return;
}








