/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/compute_DVH.h"
#include "include/File_process.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>


void compute_all_DVH(DATA_config *config, VAR_SCORING *Dose, VAR_SCORING DoseScaling){

  char DVH_file_path[PATH_SIZE];

  // main has read ./structs and checked the grids before the simulation.
  if(config->StructList == NULL || config->StructList->Nbr_Structs == 0){
    printf("\n Warning: Compute_DVH is on, but no structure was found in \"./structs\": no DVH is written.\n\n");
    return;
  }

  int i;
  for(i=0; i<config->StructList->Nbr_Structs; i++){
    
    DATA_Struct *Struct = &config->StructList->Structs[i];

    int Length = snprintf(DVH_file_path, sizeof(DVH_file_path), "%sDVH_%s%s%s%s%s.txt", config->Output_Directory, Struct->Name,
                          config->output_robustness_suffix, config->output_beamlet_suffix, config->output_4D_suffix, config->output_beams_suffix);
    if(Length < 0 || (size_t)Length >= sizeof(DVH_file_path)){
      Report_output_failure(DVH_file_path, "the path of this DVH file is too long");
      continue;
    }

    // A DVH is a percentage of the structure's volume: without a voxel it is 0/0. It was written as 4096 lines of
    // "nan" (issue #212). A file of zeros would say that no part of the structure got any dose, which is not known. The
    // file is still written, without a curve: the DVH of an earlier run in this folder must not stay beside the new dose.
    if(Struct->N_Index == 0){
      printf("\n Warning: the structure \"%s\" has no voxel: its DVH is not defined, and its DVH file has no curve.\n\n", Struct->Name);
      FILE *file = Open_output_file(DVH_file_path, "w");
      if(file != NULL) fprintf(file, "# not defined: the structure \"%s\" has no voxel\n", Struct->Name);
      Close_output_file(file, DVH_file_path);
      continue;
    }

    compute_DVH(Struct->IndexList, Struct->N_Index, Dose, DoseScaling, DVH_file_path);
  }
    
}


#define DVH_BINS 4096

void compute_DVH(int *ListIndex, int ListSize, VAR_SCORING *Dose, VAR_SCORING DoseScaling, char *Output_file){

  float interval[2] = {0, 100};
  float bin_size = (interval[1]-interval[0])/DVH_BINS;

  // Voxels are counted in integers. A float stops counting at 2^24, 16.8 million voxels (issue #223).
  unsigned int Count[DVH_BINS] = {0};

  int i, bin, Undefined = 0;
  for(i=0; i<ListSize; i++){
    double position = floor(Dose[ListIndex[i]] * DoseScaling / bin_size);
    if(!(position >= 0)){	// not a number, or negative: it has no bin
      Undefined++;
      continue;
    }
    if(position >= DVH_BINS) bin = DVH_BINS-1;	// before the conversion: an int can't hold every dose
    else bin = (int)position;
    Count[bin]++;
  }

  for(i=DVH_BINS-2; i>=0; i--) Count[i] += Count[i+1];

  FILE *file = Open_output_file(Output_file, "w");
  if(file == NULL) return;
  if(Undefined > 0){
    printf("\n Error: the dose is negative or not a number in %d of the %d voxels of \"%s\": the DVH is not defined.\n\n", Undefined, ListSize, Output_file);
    fprintf(file, "# not defined: the dose is negative or not a number in %d of %d voxels\n", Undefined, ListSize);
  }
  else{
    for(i=0; i<DVH_BINS; i++) fprintf(file, "%f\t%lf\n", (i+1)*bin_size, 100*(float)Count[i]/(float)Count[0]);
  }
  Close_output_file(file, Output_file);
}
