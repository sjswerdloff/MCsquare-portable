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
#include <errno.h>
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
      printf("\n Error: the path of the DVH file of the structure \"%s\" is too long: no DVH file is written for it.\n\n", Struct->Name);
      continue;
    }

    // A DVH is a percentage of the structure's volume: without a voxel it is 0/0. It was written as 4096 lines of
    // "nan" (issue #212). A file of zeros would say that no part of the structure got any dose, which is not known. The
    // file is still written, without a curve: the DVH of an earlier run in this folder must not stay beside the new dose.
    if(Struct->N_Index == 0){
      printf("\n Warning: the structure \"%s\" has no voxel: its DVH is not defined, and its DVH file has no curve.\n\n", Struct->Name);
      FILE *file = fopen(DVH_file_path, "w");
      if(file == NULL){
        printf("\n Error: unable to write the DVH file \"%s\": %s.\n\n", DVH_file_path, strerror(errno));
        continue;
      }
      fprintf(file, "# not defined: the structure \"%s\" has no voxel\n", Struct->Name);
      fclose(file);
      continue;
    }

    compute_DVH(Struct->IndexList, Struct->N_Index, Dose, DoseScaling, DVH_file_path);
  }
    
}


void compute_DVH(int *ListIndex, int ListSize, VAR_SCORING *Dose, VAR_SCORING DoseScaling, char *Output_file){

  int NbrBins = 4096;
  float interval[2] = {0, 100};

  float bin_size = (interval[1]-interval[0])/NbrBins;
  float *DVH = (float*)calloc(NbrBins, sizeof(float));

  int i, bin;
  for(i=0; i<ListSize; i++){
    bin = floor(Dose[ListIndex[i]] * DoseScaling / bin_size);
    if(bin >= NbrBins) bin = NbrBins-1;
    DVH[bin] += 1;
  }

  for(i=NbrBins-2; i>=0; i--){
    DVH[i] += DVH[i+1];
  }

  for(i=NbrBins-1; i>=0; i--){
    DVH[i] = 100*DVH[i]/DVH[0];
  }


  // A long structure name can make a file name that the system refuses, in a path that fits.
  FILE *file = NULL;
  file = fopen(Output_file, "w");
  if(file == NULL){
    printf("\n Error: unable to write the DVH file \"%s\": %s.\n\n", Output_file, strerror(errno));
    free(DVH);
    return;
  }
  for(i=0; i<NbrBins; i++){
    fprintf(file, "%f\t%lf\n", (i+1)*bin_size, DVH[i]);
  }
  fclose(file);

  if(DVH != NULL) free(DVH);

  return;
}
