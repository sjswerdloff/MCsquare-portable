/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/compute_LET_accumulation.h"


// 1 when the run that is being scored is one of several 4D phases or fractions that are summed before the results
// are written. Its LET numerator and denominator are then kept apart until the last run (LET_Accumulate, LET_Divide).
int LET_Is_Accumulated(DATA_config *config){

  if(config->Simu_4D_Mode == 1 && config->Dose_4D_Accumulation == 1) return 1;
  if(config->Fraction_accumulation == 1) return 1;
  return 0;
}


// Turns a LET numerator into the LET, in place: numerator / denominator, in keV/um (the factor 1e7: eV/cm to keV/um).
// A voxel where nothing was scored gets 0.
// The expression is word for word the one PostProcess_Scoring had: written another way it could round differently,
// and the LET of a single run must stay the same to the last bit.
void LET_Divide(VAR_SCORING *LET, VAR_SCORING *denominator, int Nbr_voxels){

  int ii;
  for(ii=0; ii<Nbr_voxels; ii++){
    LET[ii] = (LET[ii] > 0) * LET[ii] / ((denominator[ii] * 1e7) + FLT_EPSILON);
  }
}


// Adds one run (a 4D phase or a fraction) to the sums of the LET numerator and denominator.
//
// scoring->LET must still hold the numerator of this run (PostProcess_Scoring leaves it alone when LET_Is_Accumulated).
// weight: what one simulated particle of this run stands for, relative to the other runs. The dose of the run is
//         scaled by the same number before it is summed, so the LET is weighted exactly as the dose is.
// Phase2Ref: the deformation field of this phase to the reference phase, or NULL when nothing is deformed (fractions
//         on one CT). ct is the CT of this run.
//
// What is deformed is energy per mass, not energy. A voxel of the reference phase is a piece of tissue. In another
// phase the same tissue is compressed or stretched, so it fills more or less than one voxel, but its mass is the same.
// The energy that tissue received is therefore (its mass) x (energy per mass where it was), and the mass, being the
// same in every phase, drops out of the ratio. Energy per voxel would count a phase in which the tissue is twice as
// dense twice. The dose is energy per mass and is deformed in the same way.
void LET_Accumulate(VAR_SCORING *numerator_sum, VAR_SCORING *denominator_sum, DATA_Scoring *scoring, DATA_CT *ct, VAR_COMPUTE weight, VAR_DATA *Phase2Ref, DATA_4D_Fields *Fields, DATA_config *config){

  int ii, CT_ID;

  if(Phase2Ref == NULL){
    for(ii=0; ii<scoring->Nbr_voxels; ii++){
      numerator_sum[ii] += scoring->LET[ii] * weight;
      denominator_sum[ii] += scoring->LET_denominator[ii] * weight;
    }
    return;
  }

  // Energy per mass of this phase: divide by the density of the voxel (the voxels all have the same volume).
  VAR_SCORING *numerator = (VAR_SCORING*)calloc(scoring->Nbr_voxels, sizeof(VAR_SCORING));
  VAR_SCORING *denominator = (VAR_SCORING*)calloc(scoring->Nbr_voxels, sizeof(VAR_SCORING));
  for(ii=0; ii<scoring->Nbr_voxels; ii++){
    if(config->Independent_scoring_grid == 0) CT_ID = ii;
    else CT_ID = Scoring_to_CT_index(ii, scoring, ct);
    if(CT_ID >= ct->Nbr_voxels) CT_ID = ct->Nbr_voxels - 1;
    if(ct->density[CT_ID] > 0){
      numerator[ii] = scoring->LET[ii] / ct->density[CT_ID];
      denominator[ii] = scoring->LET_denominator[ii] / ct->density[CT_ID];
    }
  }

  VAR_COMPUTE *deformed_numerator = Image_deformation(numerator, scoring->GridSize, scoring->VoxelLength, scoring->Origin, Phase2Ref, Fields->GridSize, Fields->Spacing, Fields->Origin);
  VAR_COMPUTE *deformed_denominator = Image_deformation(denominator, scoring->GridSize, scoring->VoxelLength, scoring->Origin, Phase2Ref, Fields->GridSize, Fields->Spacing, Fields->Origin);
  for(ii=0; ii<scoring->Nbr_voxels; ii++){
    numerator_sum[ii] += deformed_numerator[ii] * weight;
    denominator_sum[ii] += deformed_denominator[ii] * weight;
  }

  free(numerator);
  free(denominator);
  free(deformed_numerator);
  free(deformed_denominator);
}
