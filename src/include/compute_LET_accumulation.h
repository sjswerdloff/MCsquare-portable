/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#ifndef H_compute_LET_accumulation
#define H_compute_LET_accumulation

#include "define.h"
#include "struct.h"
#include "compute_4D.h"
#include "compute_scoring.h"

// The dose-averaged LET of several 4D phases or fractions (issue #148). The LET of a voxel is a ratio:
//   numerator   = sum over the steps of (energy of the step x its LET)
//   denominator = sum over the steps of (energy of the step)
// To combine several runs the numerators are added, the denominators are added, and the division is done once at the
// end. Averaging the finished LET maps instead gives a run with almost no dose in a voxel the same say as the others.

int LET_Is_Accumulated(DATA_config *config);
void LET_Divide(VAR_SCORING *LET, VAR_SCORING *denominator, int Nbr_voxels);
void LET_Accumulate(VAR_SCORING *numerator_sum, VAR_SCORING *denominator_sum, DATA_Scoring *scoring, DATA_CT *ct, VAR_COMPUTE weight, VAR_DATA *Phase2Ref, DATA_4D_Fields *Fields, DATA_config *config);

#endif
