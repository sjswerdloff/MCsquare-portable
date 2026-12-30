/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/compute_scoring.h"
#include "include/compute_LET_accumulation.h"

DATA_Scoring Init_Scoring(DATA_config *config, DATA_CT *ct, int init_dose_squared){

  DATA_Scoring scoring;

  if(config->Independent_scoring_grid == 0){
    scoring.Nbr_voxels = ct->Nbr_voxels;
    scoring.Origin[0] = ct->Origin[0];
    scoring.Origin[1] = ct->Origin[1];
    scoring.Origin[2] = ct->Origin[2];
    scoring.Offset[0] = 0.0;
    scoring.Offset[1] = 0.0;
    scoring.Offset[2] = 0.0;
    scoring.Length[0] = ct->Length[0];
    scoring.Length[1] = ct->Length[1];
    scoring.Length[2] = ct->Length[2];
    scoring.Grid_end[0] = ct->Length[0];
    scoring.Grid_end[1] = ct->Length[1];
    scoring.Grid_end[2] = ct->Length[2];
    scoring.GridSize[0] = ct->GridSize[0];
    scoring.GridSize[1] = ct->GridSize[1];
    scoring.GridSize[2] = ct->GridSize[2];
    scoring.VoxelLength[0] = ct->VoxelLength[0];
    scoring.VoxelLength[1] = ct->VoxelLength[1];
    scoring.VoxelLength[2] = ct->VoxelLength[2];
  }
  else{
    scoring.Nbr_voxels = config->Scoring_grid_size[0] * config->Scoring_grid_size[1] * config->Scoring_grid_size[2];
    scoring.Origin[0] = config->Scoring_origin[0];
    scoring.Origin[1] = config->Scoring_origin[1];
    scoring.Origin[2] = config->Scoring_origin[2];
    scoring.Offset[0] = config->Scoring_origin[0] - ct->Origin[0];
    scoring.Offset[1] = config->Scoring_origin[1] - ct->Origin[1];
    scoring.Offset[2] = config->Scoring_origin[2] - ct->Origin[2];
    scoring.Length[0] = config->Scoring_grid_size[0] * config->Scoring_voxel_spacing[0];
    scoring.Length[1] = config->Scoring_grid_size[1] * config->Scoring_voxel_spacing[1];
    scoring.Length[2] = config->Scoring_grid_size[2] * config->Scoring_voxel_spacing[2];
    scoring.Grid_end[0] = scoring.Offset[0] + scoring.Length[0];
    scoring.Grid_end[1] = scoring.Offset[1] + scoring.Length[1];
    scoring.Grid_end[2] = scoring.Offset[2] + scoring.Length[2];
    scoring.GridSize[0] = config->Scoring_grid_size[0];
    scoring.GridSize[1] = config->Scoring_grid_size[1];
    scoring.GridSize[2] = config->Scoring_grid_size[2];
    scoring.VoxelLength[0] = config->Scoring_voxel_spacing[0];
    scoring.VoxelLength[1] = config->Scoring_voxel_spacing[1];
    scoring.VoxelLength[2] = config->Scoring_voxel_spacing[2];
  }

  scoring.dose = (VAR_SCORING*)calloc(scoring.Nbr_voxels, sizeof(VAR_SCORING));

  if(config->Score_Energy == 1) scoring.energy = (VAR_SCORING*)calloc(scoring.Nbr_voxels, sizeof(VAR_SCORING));
  else scoring.energy = NULL;

  if(init_dose_squared > 0) scoring.dose_squared = (VAR_SCORING*)calloc(scoring.Nbr_voxels, sizeof(VAR_SCORING));
  else scoring.dose_squared = NULL;

  if(config->Score_PromptGammas == 1){
    scoring.PG_particles = (VAR_SCORING*)calloc(scoring.Nbr_voxels, sizeof(VAR_SCORING));
    scoring.PG_spectrum = (VAR_SCORING*)calloc(config->PG_Spectrum_NumBin, sizeof(VAR_SCORING));
  }
  else{
    scoring.PG_particles = NULL;
    scoring.PG_spectrum = NULL;
  }

  if(config->Score_LET == 1){
    scoring.LET = (VAR_SCORING*)calloc(scoring.Nbr_voxels, sizeof(VAR_SCORING));
    scoring.LET_denominator = (VAR_SCORING*)calloc(scoring.Nbr_voxels, sizeof(VAR_SCORING));
  }
  else{
    scoring.LET = NULL;
    scoring.LET_denominator = NULL;
  }


  return scoring;

}


void get_scoring_index(DATA_Scoring *scoring, VAR_COMPUTE *v_x, VAR_COMPUTE *v_y, VAR_COMPUTE *v_z, int *v_index){
  
  __assume_aligned(v_x, 64);
  __assume_aligned(v_y, 64);
  __assume_aligned(v_z, 64);
  __assume_aligned(v_index, 64);

    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
      v_index[i] = 	(int)floor( (scoring->Length[0]-v_x[i]+scoring->Offset[0]) / scoring->VoxelLength[0] ) 
			+ scoring->GridSize[0] * (int)floor( (v_y[i]-scoring->Offset[1]) / scoring->VoxelLength[1] ) 
			+ scoring->GridSize[0] * scoring->GridSize[1] * (int)floor( (v_z[i]-scoring->Offset[2]) / scoring->VoxelLength[2] );
  }

    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
    if(v_x[i] < scoring->Offset[0] || v_y[i] < scoring->Offset[1] || v_z[i] < scoring->Offset[2] || 
    	 v_x[i] > scoring->Grid_end[0] || v_y[i] > scoring->Grid_end[1] || v_z[i] > scoring->Grid_end[2] ||
    	 v_index[i] < 0 || v_index[i] > scoring->Nbr_voxels) v_index[i] = -1;
  }
  
}


int get_single_scoring_index(DATA_Scoring *scoring, VAR_COMPUTE position_x, VAR_COMPUTE position_y, VAR_COMPUTE position_z){
  
  if(position_x < scoring->Offset[0] || position_y < scoring->Offset[1] || position_z < scoring->Offset[2] || position_x > scoring->Grid_end[0] || position_y > scoring->Grid_end[1] || position_z > scoring->Grid_end[2]) return -1;

   int index = 	(int)floor( (scoring->Length[0]-position_x+scoring->Offset[0]) / scoring->VoxelLength[0] ) 
			+ scoring->GridSize[0] * (int)floor( (position_y-scoring->Offset[1]) / scoring->VoxelLength[1] ) 
			+ scoring->GridSize[0] * scoring->GridSize[1] * (int)floor( (position_z-scoring->Offset[2]) / scoring->VoxelLength[2] );

  if(index >= scoring->Nbr_voxels) return -1;	// >=: a point on the far z face must not reach one past the last voxel

  return index;
  
}


int Scoring_to_CT_index(int Scoring_ID, DATA_Scoring *scoring, DATA_CT *ct){

  int IDz = (int) floor( Scoring_ID / (scoring->GridSize[0]*scoring->GridSize[1]) );
  int IDy = (int) floor( (Scoring_ID-IDz*scoring->GridSize[0]*scoring->GridSize[1]) / scoring->GridSize[0] );
  int IDx = Scoring_ID - IDz*scoring->GridSize[0]*scoring->GridSize[1] - IDy*scoring->GridSize[0];
  
  VAR_COMPUTE x = scoring->Length[0] + scoring->Offset[0] - (0.5+IDx) * scoring->VoxelLength[0];
  VAR_COMPUTE y = scoring->Offset[1] + (0.5+IDy) * scoring->VoxelLength[1];
  VAR_COMPUTE z = scoring->Offset[2] + (0.5+IDz) * scoring->VoxelLength[2];
  
  if(x < 0) x = ct->VoxelLength[0]/2;
  if(y < 0) y = ct->VoxelLength[1]/2;
  if(z < 0) z = ct->VoxelLength[2]/2;
  if(x > ct->Length[0]) x = ct->Length[0] - ct->VoxelLength[0]/2;
  if(y > ct->Length[1]) y = ct->Length[1] - ct->VoxelLength[1]/2;
  if(z > ct->Length[2]) z = ct->Length[2] - ct->VoxelLength[2]/2;
  
  
  int CT_ID = (int)floor( (-x + ct->Length[0]) / ct->VoxelLength[0] ) 
			+ ct->GridSize[0] * (int)floor( y / ct->VoxelLength[1] ) 
			+ ct->GridSize[0] * ct->GridSize[1] * (int)floor( z / ct->VoxelLength[2] );
			
  if(CT_ID < 0) CT_ID = 0;
  if(CT_ID > ct->Nbr_voxels) CT_ID = ct->Nbr_voxels - 1;
			
  return CT_ID;

}


int Voxel_contains_low_density(int Scoring_ID, DATA_Scoring *scoring, DATA_CT *ct){

  int IDz = (int) floor( Scoring_ID / (scoring->GridSize[0]*scoring->GridSize[1]) );
  int IDy = (int) floor( (Scoring_ID-IDz*scoring->GridSize[0]*scoring->GridSize[1]) / scoring->GridSize[0] );
  int IDx = Scoring_ID - IDz*scoring->GridSize[0]*scoring->GridSize[1] - IDy*scoring->GridSize[0];
  
  int CT_ID, dx, dy, dz;  
  VAR_COMPUTE x, y, z;
  
  for(dx=0; dx<=ceil(scoring->VoxelLength[0]/ct->VoxelLength[0]); dx++){
    for(dy=0; dy<=ceil(scoring->VoxelLength[1]/ct->VoxelLength[1]); dy++){
      for(dz=0; dz<=ceil(scoring->VoxelLength[2]/ct->VoxelLength[2]); dz++){
        
        x = scoring->Length[0] + scoring->Offset[0] - IDx*scoring->VoxelLength[0] - dx*ct->VoxelLength[0];
        y = scoring->Offset[1] + IDy*scoring->VoxelLength[1] + dy*ct->VoxelLength[1];
        z = scoring->Offset[2] + IDz*scoring->VoxelLength[2] + dz*ct->VoxelLength[2];
        
        if(x < 0) x = ct->VoxelLength[0]/2;
        if(y < 0) y = ct->VoxelLength[1]/2;
        if(z < 0) z = ct->VoxelLength[2]/2;
        if(x > ct->Length[0]) x = ct->Length[0] - ct->VoxelLength[0]/2;
        if(y > ct->Length[1]) y = ct->Length[1] - ct->VoxelLength[1]/2;
        if(z > ct->Length[2]) z = ct->Length[2] - ct->VoxelLength[2]/2;

        CT_ID = (int)floor( (-x + ct->Length[0]) / ct->VoxelLength[0] ) 
			+ ct->GridSize[0] * (int)floor( y / ct->VoxelLength[1] ) 
			+ ct->GridSize[0] * ct->GridSize[1] * (int)floor( z / ct->VoxelLength[2] );
			
        if(CT_ID < 0) CT_ID = 0;
        if(CT_ID > ct->Nbr_voxels) CT_ID = ct->Nbr_voxels - 1;
        
        if(ct->density[CT_ID] <= 0.2) return 1;
      }
    }
  }
  
  return 0;        
        
}


void Energy_Scoring_from_index(DATA_Scoring *scoring, int *v_index, VAR_COMPUTE *v_multiplicity, VAR_COMPUTE *v_dE, VAR_COMPUTE *v_density, VAR_COMPUTE *v_SPR, DATA_config *config){

  __assume_aligned(v_index, 64);
  __assume_aligned(v_multiplicity, 64);
  __assume_aligned(v_dE, 64);
  __assume_aligned(v_density, 64);
  __assume_aligned(v_SPR, 64);
  
  ALIGNED_(64) VAR_COMPUTE v_scored_value[VLENGTH];
 
  // SPR is used when online dose-to-water conversion is enabled
    #pragma omp simd
  for (int i = 0; i < VLENGTH; i++) {
    if(config->Dose_weighting_algorithm == 0) v_scored_value[i] = v_multiplicity[i] * v_dE[i] / (v_density[i] * v_SPR[i]); // Volume weighting
      else v_scored_value[i] = v_multiplicity[i] * v_dE[i] / v_SPR[i];
  }  // Mass weighting
    
  int i;
  for(i=0; i<VLENGTH; i++){
    if(v_scored_value[i] != 0.0 && v_index[i] >= 0) scoring->dose[v_index[i]] += v_scored_value[i];
  }

  if(config->Score_Energy == 1){
    #pragma omp simd
    for (int i = 0; i < VLENGTH; i++) v_scored_value[i] = v_multiplicity[i] * v_dE[i];

    for(i=0; i<VLENGTH; i++){
      if(v_scored_value[i] != 0.0 && v_index[i] >= 0) scoring->energy[v_index[i]] += v_scored_value[i];
    }
  }

}

void Energy_Scoring_from_coordinates(DATA_Scoring *scoring, VAR_COMPUTE *v_x, VAR_COMPUTE *v_y, VAR_COMPUTE *v_z, VAR_COMPUTE *v_multiplicity, VAR_COMPUTE *v_dE, VAR_COMPUTE *v_density, VAR_COMPUTE *v_SPR, DATA_config *config){

  __assume_aligned(v_x, 64);
  __assume_aligned(v_y, 64);
  __assume_aligned(v_z, 64);
  __assume_aligned(v_multiplicity, 64);
  __assume_aligned(v_dE, 64);
  __assume_aligned(v_density, 64);
  __assume_aligned(v_SPR, 64);

  ALIGNED_(64) int v_index[VLENGTH];

  get_scoring_index(scoring, v_x, v_y, v_z, v_index);  
  Energy_Scoring_from_index(scoring, v_index, v_multiplicity, v_dE, v_density, v_SPR, config);

}


void LET_Scoring(DATA_Scoring *scoring, VAR_COMPUTE position_x, VAR_COMPUTE position_y, VAR_COMPUTE position_z, VAR_COMPUTE multiplicity, VAR_COMPUTE dE, VAR_COMPUTE step, VAR_COMPUTE stop_pow, DATA_config *config){

  int index = get_single_scoring_index(scoring, position_x, position_y, position_z);
  if(index < 0) return;

  if(config->LET_Calculation_Method == 0){			// 0 = DepositedEnergy
    scoring->LET[index] += multiplicity * dE * dE / step;
  }
  else{				
    scoring->LET[index] += multiplicity * dE * stop_pow;
  }

  scoring->LET_denominator[index] += multiplicity * dE;

}


// Adds an energy and its ready-made numerator (the integral of the stopping power over that energy) to the LET grids.
void LET_Scoring_Integral(DATA_Scoring *scoring, VAR_COMPUTE position_x, VAR_COMPUTE position_y, VAR_COMPUTE position_z, VAR_COMPUTE multiplicity, VAR_COMPUTE dE, VAR_COMPUTE numerator){

  int index = get_single_scoring_index(scoring, position_x, position_y, position_z);
  if(index < 0) return;

  scoring->LET[index] += multiplicity * numerator;
  scoring->LET_denominator[index] += multiplicity * dE;

}


// Slow particles. The stopping-power tables have one row every PSTAR_BIN (0.5 MeV) and the first row is a straight line
// to zero, so they cannot describe a particle below LET_END_TMAX (2 MeV per nucleon). There the LET numerator of a step,
// the integral of the stopping power over the energy the step takes away, is taken from the two NIST tables below.
// Both are the electronic stopping power of liquid water, MeV and MeV cm2/g.
//
// Protons: NIST PSTAR (https://physics.nist.gov/PhysRefData/Star/Text/PSTAR.html), the 60 values up to 2 MeV that
// Geant4 11.3.2 carries for G4_WATER (G4PSTARStopping.cc, e71). Deuterons use it at the same energy per nucleon.
#define LET_END_ROWS 60
static const double LET_End_T[LET_END_ROWS] = { 0.001, 0.0015, 0.002, 0.0025, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.0125, 0.015, 0.0175, 0.02, 0.0225, 0.025, 0.0275, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06, 0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.125, 0.15, 0.175, 0.2, 0.225, 0.25, 0.275, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1, 1.25, 1.5, 1.75, 2 };
static const double LET_End_S[LET_END_ROWS] = { 133.7, 163.8, 189.1, 211.4, 231.6, 267.5, 299, 327.6, 353.8, 378.2, 401.2, 422.9, 466, 503.6, 537.2, 567.3, 594.6, 619.5, 642.1, 662.8, 698.9, 729, 753.8, 774, 790.1, 802.6, 811.9, 818.3, 822.3, 824.1, 823.9, 822.2, 819, 814.5, 780.1, 736, 695.9, 660.4, 628.6, 599.9, 573.7, 549.7, 507.5, 471.4, 440.1, 412.8, 388.8, 367.6, 348.9, 332.2, 317.2, 303.7, 291.4, 280.3, 270, 260.6, 222.8, 195.5, 174.8, 158.5 };

// Alphas: NIST ASTAR, WATER, LIQUID (https://physics.nist.gov/PhysRefData/Star/Text/ASTAR.html; the rows as fetched are
// in validation/let/astar_water_nist.txt), the 74 values up to 8 MeV. The energy is the alpha's whole energy, not per
// nucleon. A slow alpha holds electrons, so this is well below 4 x the proton's value at the same speed: at 0.4 MeV,
// 2062 against 4 x 814.5.
#define LET_ALPHA_ROWS 74
static const double LET_Alpha_T[LET_ALPHA_ROWS] = { 0.001, 0.0015, 0.002, 0.0025, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.0125, 0.015, 0.0175, 0.02, 0.0225, 0.025, 0.0275, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06, 0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.125, 0.15, 0.175, 0.2, 0.225, 0.25, 0.275, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8 };
static const double LET_Alpha_S[LET_ALPHA_ROWS] = { 98.91, 122.7, 143.1, 161.1, 177.5, 206.9, 233, 256.8, 278.8, 299.3, 318.6, 337, 379.5, 418.1, 453.8, 487.1, 518.6, 548.3, 576.7, 603.9, 655.2, 703, 748, 790.5, 831, 869.6, 906.6, 942.2, 976.4, 1009, 1041, 1072, 1102, 1131, 1265, 1383, 1488, 1582, 1666, 1743, 1811, 1873, 1978, 2062, 2128, 2178, 2215, 2240, 2255, 2262, 2262, 2256, 2245, 2230, 2211, 2190, 2050, 1896, 1752, 1624, 1511, 1414, 1329, 1255, 1132, 1034, 952.7, 884.8, 826.9, 777.1, 733.4, 694.9, 660.7, 630.1 };


// Integral of a tabulated stopping power from 0 to t (same unit as the table's energies; t at most the last row).
// Trapezoids between the rows; below the first row (1 keV) the stopping power is taken as proportional to velocity.
static double Table_Integral(const double *table_T, const double *table_S, int rows, double t){

  if(t <= 0.0) return 0.0;
  if(t > table_T[rows-1]) t = table_T[rows-1];
  if(t <= table_T[0]) return (2.0/3.0) * table_S[0] * table_T[0] * pow(t/table_T[0], 1.5);

  double G = (2.0/3.0) * table_S[0] * table_T[0];
  for(int i=1; i<rows; i++){
    if(t >= table_T[i]) G += 0.5 * (table_S[i] + table_S[i-1]) * (table_T[i] - table_T[i-1]);
    else{
      double S = table_S[i-1] + (table_S[i] - table_S[i-1]) * (t - table_T[i-1]) / (table_T[i] - table_T[i-1]);
      G += 0.5 * (S + table_S[i-1]) * (t - table_T[i-1]);
      break;
    }
  }
  return G;
}


// Integral of the proton stopping power of water from 0 to t, in MeV x MeV cm2/g. t in MeV per nucleon, at most LET_END_TMAX.
double LET_Water_Track_End_Integral(double t){
  return Table_Integral(LET_End_T, LET_End_S, LET_END_ROWS, t);
}


// Integral of the stopping power of water from 0 to t for a particle of charge z and mass number A, in MeV x MeV cm2/g.
// t in MeV per nucleon, at most LET_END_TMAX. An alpha has its own table; any other particle has z^2 times the proton's
// stopping power at the same energy per nucleon, which is right for a deuteron.
double LET_Water_Slow_Integral(double t, double mass, double charge){
  // The alpha table is in the alpha's whole energy: t x mass. Its integral over whole energy needs no further factor.
  if(charge == 2 && mass == 4) return Table_Integral(LET_Alpha_T, LET_Alpha_S, LET_ALPHA_ROWS, fmin(t, LET_END_TMAX) * mass);
  return charge * charge * mass * LET_Water_Track_End_Integral(t);
}


// A material's tabulated mass stopping power (eV cm2/g) at t (eV per nucleon), read as Total_Stop_Pow reads it.
static double Table_Stop_Pow(Materials *material, double t){
  double x = t / (UMeV*PSTAR_BIN);
  int i = (int)floor(x);
  return material->Stop_Pow[i] + (material->Stop_Pow[i+1] - material->Stop_Pow[i]) * (x - i);
}


// What a particle adds to the LET numerator while it goes from T0 down to T1 (eV): the integral of its stopping power
// between the two energies, in eV x eV/cm. Used for every step that has an end below LET_END_TMAX per nucleon.
// in_water = 1: water at unit density. Otherwise the medium at `density`: water's integral scaled by the medium's
// tabulated stopping power over water's, at the energy per nucleon the step starts with, but not below the first table
// row that means anything (PSTAR_BIN). The part of the step above LET_END_TMAX per nucleon is a trapezoid on the
// ordinary tables with charge^2, as everywhere in this engine. At the join the two differ a little: in water at
// 2 MeV per nucleon the ordinary table has 158.87 against PSTAR's 158.5 (0.2%), and 4 x 158.87 against ASTAR's 630.1 (0.9%).
VAR_COMPUTE LET_Step_Integral(VAR_COMPUTE T0, VAR_COMPUTE T1, VAR_COMPUTE mass, VAR_COMPUTE charge, VAR_COMPUTE density, Materials *medium, Materials *water, int in_water){

  Materials *table = (in_water == 1) ? water : medium;
  double rho = (in_water == 1) ? 1.0 : density;
  double t0 = T0 / (mass * UMeV);			// MeV per nucleon
  double t1 = T1 / (mass * UMeV);
  double low0 = fmin(t0, LET_END_TMAX), low1 = fmin(t1, LET_END_TMAX);

  double scale = 1.0;
  if(in_water == 0){
    double t_ratio = fmax(low0, PSTAR_BIN) * UMeV;
    scale = Table_Stop_Pow(medium, t_ratio) / Table_Stop_Pow(water, t_ratio);
  }

  double integral = rho * scale * (LET_Water_Slow_Integral(low0, mass, charge) - LET_Water_Slow_Integral(low1, mass, charge)) * UMeV * UMeV;
  if(t0 > LET_END_TMAX || t1 > LET_END_TMAX){
    double high0 = fmax(t0, LET_END_TMAX), high1 = fmax(t1, LET_END_TMAX);
    integral += rho * charge * charge * (high0 - high1) * mass * UMeV * 0.5 * (Table_Stop_Pow(table, high0*UMeV) + Table_Stop_Pow(table, high1*UMeV));
  }

  return (VAR_COMPUTE)integral;
}


// The end of a track: what a particle that comes to rest with energy T (eV) adds to the LET numerator.
VAR_COMPUTE LET_Track_End(VAR_COMPUTE T, VAR_COMPUTE mass, VAR_COMPUTE charge, VAR_COMPUTE density, Materials *medium, Materials *water, int in_water){

  if(T <= 0) return 0;
  return LET_Step_Integral(T, 0, mass, charge, density, medium, water, in_water);
}


void PG_Scoring(DATA_Scoring *scoring, VAR_COMPUTE position_x, VAR_COMPUTE position_y, VAR_COMPUTE position_z, VAR_COMPUTE multiplicity, VAR_COMPUTE PG_energy, DATA_config *config){

  int index = get_single_scoring_index(scoring, position_x, position_y, position_z);
  if(index < 0) return;

  if(PG_energy >= config->PG_LowEnergyCut && PG_energy <= config->PG_HighEnergyCut){
    scoring->PG_particles[index] += multiplicity;
    if(PG_energy >= config->PG_Spectrum_Binning*config->PG_Spectrum_NumBin) scoring->PG_spectrum[config->PG_Spectrum_NumBin-1] += multiplicity;
    else scoring->PG_spectrum[(int)floor(PG_energy / config->PG_Spectrum_Binning)] += multiplicity;
  }

}


void PostProcess_Scoring(DATA_Scoring *scoring, DATA_CT *ct, Materials *material, VAR_COMPUTE normalization, unsigned long Nbr_simulated_primaries, DATA_config *config){

  double voxel_volume = scoring->VoxelLength[0]*scoring->VoxelLength[1]*scoring->VoxelLength[2];
  int ii,j,k,CT_ID,index=0;


  if(config->DoseToWater == 1){ // dose-to-water conversion by post-processing
    if(config->Independent_scoring_grid == 0){
      for(ii=0; ii<scoring->Nbr_voxels; ii++) scoring->dose[ii] /= material[ct->material[ii]].SPR;
    }
    else{ // independent scoring grid
      for(ii=0; ii<scoring->Nbr_voxels; ii++){
        CT_ID = Scoring_to_CT_index(ii, scoring, ct);
        scoring->dose[ii] /= material[ct->material[CT_ID]].SPR;
      }
    }
  }

  double scored_dose = 0;
  for(ii=0; ii<scoring->Nbr_voxels; ii++){
    scoring->dose[ii] = scoring->dose[ii] * normalization / Nbr_simulated_primaries;
    scoring->dose[ii] *= (scoring->dose[ii] > 0);
    scoring->dose[ii] = scoring->dose[ii] / voxel_volume; // Volume weighting
    scored_dose += scoring->dose[ii];
  }
  #pragma omp atomic
  config->Scored_dose += scored_dose;	// beamlets come here in parallel

  if(config->Dose_Segmentation != 0){
    if(config->Independent_scoring_grid == 0){
      for(ii=0; ii<scoring->Nbr_voxels; ii++) scoring->dose[ii] *= (ct->density[ii] > config->Segmentation_Density_Threshold);
    }
    else{ // independent scoring grid
      for(ii=0; ii<scoring->Nbr_voxels; ii++){
        CT_ID = Scoring_to_CT_index(ii, scoring, ct);
        scoring->dose[ii] *= (ct->density[CT_ID] > config->Segmentation_Density_Threshold);
      }
    }
  }

  if(config->Score_Energy == 1){
    for(ii=0; ii<scoring->Nbr_voxels; ii++){
      scoring->energy[ii] = scoring->energy[ii] * normalization / Nbr_simulated_primaries;
      scoring->energy[ii] *= (scoring->energy[ii] > 0);
    }
  }

  if(config->Score_PromptGammas == 1){
    for(ii=0; ii<scoring->Nbr_voxels; ii++){
      scoring->PG_particles[ii] = scoring->PG_particles[ii] * normalization / Nbr_simulated_primaries;
    }
  }

  // One of several phases or fractions: the numerator and the denominator stay apart until the last one (issue #148).
  if(config->Score_LET == 1 && LET_Is_Accumulated(config) == 0) LET_Divide(scoring->LET, scoring->LET_denominator, scoring->Nbr_voxels);
  
}


VAR_SCORING Process_batch(DATA_Scoring *Tot_scoring, DATA_Scoring *batch, Materials *material, DATA_CT *ct, int Num_batch, DATA_config *config){

  //double voxel_volume = Tot_scoring->VoxelLength[0]*Tot_scoring->VoxelLength[1]*Tot_scoring->VoxelLength[2];
  VAR_SCORING tmp, sigma=0, max_dose=0;
  int CT_ID,count=0;
  
  #pragma omp declare reduction(my_max : VAR_SCORING : omp_out = omp_out > omp_in ? omp_out : omp_in) initializer(omp_priv=0)

  if(config->Independent_scoring_grid == 0){
    #pragma omp parallel for reduction(my_max: max_dose)
    for(int j=0; j<Tot_scoring->Nbr_voxels; j++){
      //batch->dose[j] = batch->dose[j] / voxel_volume; // Volume weighting
      Tot_scoring->dose[j] += batch->dose[j];
      Tot_scoring->dose_squared[j] += batch->dose[j] * batch->dose[j];
      if(ct->density[j] > 0.2 && max_dose < Tot_scoring->dose[j]) max_dose = (4*max_dose + Tot_scoring->dose[j])/5; // slow increase of max_dose to avoid noise bias
    }
  }
  else{ // independent scoring grid
    #pragma omp parallel for reduction(my_max: max_dose) private(CT_ID)
    for(int j=0; j<Tot_scoring->Nbr_voxels; j++){
      Tot_scoring->dose[j] += batch->dose[j];
      Tot_scoring->dose_squared[j] += batch->dose[j] * batch->dose[j];
      if(max_dose < Tot_scoring->dose[j] && Voxel_contains_low_density(j, Tot_scoring, ct) == 0) max_dose = (4*max_dose + Tot_scoring->dose[j])/5; // slow increase of max_dose to avoid noise bias
    }
  }

  if(config->Score_Energy == 1){
    #pragma omp parallel for
    for(int j=0; j<Tot_scoring->Nbr_voxels; j++){
      Tot_scoring->energy[j] += batch->energy[j];
    }
  }

  if(config->Score_LET == 1){
    #pragma omp parallel for
    for(int j=0; j<Tot_scoring->Nbr_voxels; j++){
      Tot_scoring->LET[j] += batch->LET[j];
      Tot_scoring->LET_denominator[j] += batch->LET_denominator[j];
    }
  }

  if(config->Score_PromptGammas == 1){
    #pragma omp parallel for
    for(int j=0; j<Tot_scoring->Nbr_voxels; j++){
      Tot_scoring->PG_particles[j] += batch->PG_particles[j];
    }

    #pragma omp parallel for
    for(int j=0; j<config->PG_Spectrum_NumBin; j++) Tot_scoring->PG_spectrum[j] += batch->PG_spectrum[j];
  }

  // compute statistical uncertainty
  count = 0;
  if(config->Independent_scoring_grid == 0){
    for(int j=0; j<Tot_scoring->Nbr_voxels; j++){
      if(Tot_scoring->dose[j] > 0.5*max_dose && (config->Ignore_low_density_voxels == 0 || ct->density[j] > 0.2)){
        sigma += sqrt(Num_batch * (Tot_scoring->dose_squared[j]*Num_batch/(Tot_scoring->dose[j]*Tot_scoring->dose[j]) - 1.0) );
        count++;
      }
    }
  }
  else{ // independent scoring grid
    for(int j=0; j<Tot_scoring->Nbr_voxels; j++){
      CT_ID = Scoring_to_CT_index(j, Tot_scoring, ct);
      if(Tot_scoring->dose[j] > 0.5*max_dose && (config->Ignore_low_density_voxels == 0 || Voxel_contains_low_density(j, Tot_scoring, ct) == 0)){
        sigma += sqrt(Num_batch * (Tot_scoring->dose_squared[j]*Num_batch/(Tot_scoring->dose[j]*Tot_scoring->dose[j]) - 1.0) );
        count++;
      }
    }
  }

  sigma = sigma / ((long)count*(long)Num_batch);



  VAR_SCORING *batch_dose = NULL;

  if(config->Export_batch_dose == 1){
    batch_dose = (VAR_SCORING*)calloc(Tot_scoring->Nbr_voxels, sizeof(VAR_SCORING));

    double voxel_volume = Tot_scoring->VoxelLength[0]*Tot_scoring->VoxelLength[1]*Tot_scoring->VoxelLength[2];

    int ii;
    if(config->Independent_scoring_grid == 0){
      for(ii=0; ii<Tot_scoring->Nbr_voxels; ii++){
        batch_dose[ii] = Tot_scoring->dose[ii] / (Num_batch*config->Num_Primaries/MIN_NUM_BATCH);
        if(config->DoseToWater == 1) batch_dose[ii] /= material[ct->material[ii]].SPR; // dose to water conversion by post-processing
        batch_dose[ii] *= (batch_dose[ii] > 0);
        batch_dose[ii] = batch_dose[ii] / voxel_volume; // Volume weighting
        if(config->Dose_Segmentation != 0) batch_dose[ii] *= (ct->density[ii] > config->Segmentation_Density_Threshold);
      }
    }
    else{ // independent scoring grid
      for(ii=0; ii<Tot_scoring->Nbr_voxels; ii++){
        CT_ID = Scoring_to_CT_index(ii, Tot_scoring, ct);
        batch_dose[ii] = Tot_scoring->dose[ii] / (Num_batch*config->Num_Primaries/MIN_NUM_BATCH);
        if(config->DoseToWater == 1) batch_dose[ii] /= material[ct->material[CT_ID]].SPR; // dose to water conversion by post-processing
        batch_dose[ii] *= (batch_dose[ii] > 0);
        batch_dose[ii] = batch_dose[ii] / voxel_volume; // Volume weighting
        if(config->Dose_Segmentation != 0) batch_dose[ii] *= (ct->density[CT_ID] > config->Segmentation_Density_Threshold);
      }
    }

    char file_path[PATH_SIZE];
    strcpy(file_path, config->Output_Directory);
    strcat(file_path, "Batch_Dose");
    strcat(file_path, config->output_robustness_suffix);
    strcat(file_path, config->output_beamlet_suffix);
    strcat(file_path, config->output_4D_suffix);
    strcat(file_path, config->output_beams_suffix);
    strcat(file_path, ".mhd");
    export_MHD_image(file_path, Tot_scoring->GridSize, Tot_scoring->VoxelLength, Tot_scoring->Origin, batch_dose);

    if(batch_dose != NULL) free(batch_dose);

    file_path[strlen(file_path)-4] = '\0';
    strcat(file_path, "_stat.txt");
    FILE *file = NULL;
    file = fopen(file_path, "w");
    fprintf(file, "Num_simulated_batches = %d\n", Num_batch);
    fprintf(file, "Num_simulated_primaries = %ld\n", (Num_batch*config->Num_Primaries/MIN_NUM_BATCH));
    fprintf(file, "Estimated_mean_uncertainty = %.3f %%\n", 100*sigma);
    fclose(file);
  }

  return sigma;
}


void Free_Scoring(DATA_Scoring *scoring){

  if(scoring->energy != NULL) free(scoring->energy);
  if(scoring->dose != NULL) free(scoring->dose);
  if(scoring->dose_squared != NULL) free(scoring->dose_squared);

  if(scoring->PG_particles != NULL) free(scoring->PG_particles);
  if(scoring->PG_spectrum != NULL) free(scoring->PG_spectrum);

  if(scoring->LET != NULL) free(scoring->LET);
  if(scoring->LET_denominator != NULL) free(scoring->LET_denominator);

}
