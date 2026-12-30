/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/data_4D.h"
#include "include/data_contours.h"

// Counts the files prefix1suffix, prefix2suffix and so on in a directory, until a number is missing. Returns -1 if there
// is another file with such a name that would not be read: one after the missing number, number 0, or 03 instead of 3.
static int Count_numbered_images(const char *directory, const char *prefix, const char *suffix){

  char file_path[PATH_SIZE];
  int count = 0;
  while(1){
    snprintf(file_path, PATH_SIZE, "%s/%s%d%s", directory, prefix, count+1, suffix);
    FILE *file = fopen(file_path, "r");
    if(file == NULL) break;
    fclose(file);
    count++;
  }

  DIR *dir = opendir(directory);
  if(dir == NULL) return count;

  size_t prefix_length = strlen(prefix);
  long lowest = -1;	// the lowest number that would not be read, so that the message does not depend on the order in the directory
  char lowest_name[300] = "";
  struct dirent *entry;
  while((entry = readdir(dir)) != NULL){
    if(strncmp(entry->d_name, prefix, prefix_length) != 0) continue;
    const char *digits = entry->d_name + prefix_length;
    size_t nbr_digits = strspn(digits, "0123456789");
    if(nbr_digits == 0 || strcmp(digits + nbr_digits, suffix) != 0) continue;

    long number = strtol(digits, NULL, 10);
    if(digits[0] != '0' && number <= count) continue;	// it is read
    if(lowest < 0 || number < lowest){
      lowest = number;
      snprintf(lowest_name, sizeof(lowest_name), "%s", entry->d_name);
    }
  }
  closedir(dir);

  if(lowest >= 0){
    printf("\n Error: \"%s\" would not be read: the images in \"%s\" must be numbered 1, 2, 3 and so on, without a gap. The first %d can be opened, and \"%s%d%s\" can't.\n\n", lowest_name, directory, count, prefix, count+1, suffix);
    return -1;
  }

  return count;
}


DATA_CT **Import_4DCT(DATA_config *config, DATA_4D_Fields *Fields){

  char phase_file_path[PATH_SIZE];
  config->Num_4DCT_phases = 0;
  int i;
  DATA_CT **CT =  NULL;

  // Nothing here applies a density override to the phases (issue #211). Nothing is allocated yet.
  if(Refuse_overrides_on_imported_4DCT(config) != 0) return NULL;

  // count number of phases.
  int Num_phases = Count_numbered_images("./4DCT", "CT_", ".mhd");
  if(Num_phases < 0) return NULL;
  config->Num_4DCT_phases = Num_phases;

  if(config->Num_4DCT_phases == 0){
    printf("\n Error: 4D-CT phases not found in directory \"./4DCT\"\n\n");
    return NULL;
  }

  printf("\n4D data: %d phases found in directory \"./4DCT\"\n", config->Num_4DCT_phases);

  if(Fields != NULL && Fields->Nbr_Fields != config->Num_4DCT_phases){
    printf("\n Error: \"./4DCT\" has %d phases, but \"./Fields\" has fields for %d. Each phase needs its own.\n\n", config->Num_4DCT_phases, Fields->Nbr_Fields);
    return NULL;
  }

  CT = (DATA_CT**)malloc(config->Num_4DCT_phases * sizeof(DATA_CT*));
  for(i=0; i < config->Num_4DCT_phases; i++) CT[i] = NULL;



  // import HU conversion data
  CT[0] = (DATA_CT*) malloc(sizeof(DATA_CT));
  CT[0]->density = NULL;
  CT[0]->material = NULL;
  CT[0]->Conversion_HU_Density = NULL;
  CT[0]->Conversion_Densities = NULL;
  CT[0]->Conversion_HU_Material = NULL;
  CT[0]->Conversion_Density_Material = NULL;
  CT[0]->Conversion_Material_labels = NULL;

  if(Read_Density_conversion_data(config->HU_Density_File, CT[0]) != 0){
    Free_4DCT(CT, config->Num_4DCT_phases);
    return NULL;
  }
//  Display_Density_conversion_data(CT);

  if(Read_Material_conversion_data(config->HU_Material_File, CT[0]) != 0){
    Free_4DCT(CT, config->Num_4DCT_phases);
    return NULL;
  }
//  Display_Material_conversion_data(CT);




  // import all phases
  int GridSize[3];
  VAR_DATA VoxelLength[3], Origin[3];
  int phaseID = 0;
  VAR_DATA *hu;
  MHD_header header;

  for(phaseID=0; phaseID<config->Num_4DCT_phases; phaseID++){

    printf(" Loading phase %d\n", phaseID+1);

    if(phaseID != 0){
      CT[phaseID] = (DATA_CT*) malloc(sizeof(DATA_CT));
      CT[phaseID]->density = NULL;
      CT[phaseID]->material = NULL;
      CT[phaseID]->Conversion_HU_Density = CT[0]->Conversion_HU_Density;
      CT[phaseID]->Conversion_Densities = CT[0]->Conversion_Densities;
      CT[phaseID]->Conversion_HU_Material = CT[0]->Conversion_HU_Material;
      CT[phaseID]->Conversion_Density_Material = CT[0]->Conversion_Density_Material;
      CT[phaseID]->Conversion_Material_labels = CT[0]->Conversion_Material_labels;
      CT[phaseID]->Num_Density_Data = CT[0]->Num_Density_Data;
      CT[phaseID]->Num_Materials_Data = CT[0]->Num_Materials_Data;	
    }

    sprintf(phase_file_path, "./4DCT/CT_%d.mhd", phaseID+1);
    hu = import_MHD_image(phase_file_path, GridSize, VoxelLength, Origin, &header, 1);
    if(hu == NULL){
      Free_4DCT(CT, config->Num_4DCT_phases);
      return NULL;
    }

    CT[phaseID]->GridSize[0] = GridSize[0];
    CT[phaseID]->GridSize[1] = GridSize[1];
    CT[phaseID]->GridSize[2] = GridSize[2];

    CT[phaseID]->Nbr_voxels = GridSize[0]*GridSize[1]*GridSize[2];
  
    CT[phaseID]->Length[0] = VoxelLength[0]*GridSize[0];
    CT[phaseID]->Length[1] = VoxelLength[1]*GridSize[1];
    CT[phaseID]->Length[2] = VoxelLength[2]*GridSize[2];

    CT[phaseID]->VoxelLength[0] = VoxelLength[0];
    CT[phaseID]->VoxelLength[1] = VoxelLength[1];
    CT[phaseID]->VoxelLength[2] = VoxelLength[2];

    CT[phaseID]->Origin[0] = Origin[0];
    CT[phaseID]->Origin[1] = Origin[1];
    CT[phaseID]->Origin[2] = Origin[2];
 
    CT[phaseID]->density = (VAR_DATA*)malloc(CT[phaseID]->Nbr_voxels * sizeof(VAR_DATA));
    CT[phaseID]->material = (unsigned short int*)malloc(CT[phaseID]->Nbr_voxels * sizeof(unsigned short int));

    #pragma omp parallel for private(i)
    for(i=0; i<CT[phaseID]->Nbr_voxels; i++){
      CT[phaseID]->density[i] = (VAR_DATA)HU_to_Density_convertion(hu[i], CT[phaseID]);
      CT[phaseID]->material[i] = (unsigned short int)Density_to_Material_convertion(CT[phaseID]->density[i], CT[phaseID]);
    }
    
    free(hu);
  }


  // Verify that all CT images have the same properties
  for(phaseID=0; phaseID<config->Num_4DCT_phases; phaseID++){
    if(CT[phaseID]->GridSize[0] != GridSize[0] || CT[phaseID]->GridSize[1] != GridSize[1] || CT[phaseID]->GridSize[2] != GridSize[2]){
      printf("\n Error: all phases of the imported 4DCT doesn't have the same grid size\n\n");
      Free_4DCT(CT, config->Num_4DCT_phases);
      return NULL;
    }
    if(CT[phaseID]->VoxelLength[0] != VoxelLength[0] || CT[phaseID]->VoxelLength[1] != VoxelLength[1] || CT[phaseID]->VoxelLength[2] != VoxelLength[2]){
      printf("\n Error: all phases of the imported 4DCT doesn't have the same voxel size\n\n");
      Free_4DCT(CT, config->Num_4DCT_phases);
      return NULL;
    }
    if(CT[phaseID]->Origin[0] != Origin[0] || CT[phaseID]->Origin[1] != Origin[1] || CT[phaseID]->Origin[2] != Origin[2]){
      printf("\n Error: all phases of the imported 4DCT doesn't have the same origin\n\n");
      Free_4DCT(CT, config->Num_4DCT_phases);
      return NULL;
    }
  }

  if(Check_struct_grids(config, CT[0]) != 0){
    Free_4DCT(CT, config->Num_4DCT_phases);
    return NULL;
  }

  printf("\n");

  return CT;
}


VAR_DATA *Import_Def_Field(char *file_path, int *GridSize, VAR_DATA *Spacing, VAR_DATA *Origin){

  int i, j, k, l, m;
  
  MHD_header header;
  VAR_DATA *Field_tmp = import_MHD_image(file_path, GridSize, Spacing, Origin, &header, 3);
  if(Field_tmp == NULL) return NULL;

  int NumVoxels = GridSize[0]*GridSize[1]*GridSize[2];
  VAR_DATA *Field = (VAR_DATA*)malloc(3*NumVoxels * sizeof(VAR_DATA));

  m = 0;
  for(j=0; j<GridSize[2]; j++){
    for(k=0; k<GridSize[1]; k++){
      for(l=0; l<GridSize[0]; l++){

	Field[m] = Field_tmp[3*m+1]/(10*Spacing[1]);
	Field[m+NumVoxels] = Field_tmp[3*m+0]/(10*Spacing[0]);
	Field[m+2*NumVoxels] = Field_tmp[3*m+2]/(10*Spacing[2]);

        m += 1;
  }}}

  free(Field_tmp);
 
  return Field;
}


// All fields are used with one grid, that of the first (issue #214). Returns 1 if a field has another one. A difference that
// adds up to less than 1 % of a voxel over the whole image is rounding.
static int Check_field_grid(DATA_4D_Fields *Fields, char *file_path, int GridSize[3], VAR_DATA Spacing[3], VAR_DATA Origin[3]){

  int i, different = 0;
  for(i=0; i<3; i++){
    VAR_DATA tolerance = 0.01 * Fields->Spacing[i];
    if(GridSize[i] != Fields->GridSize[i+1]) different = 1;
    else if(fabs(Spacing[i] - Fields->Spacing[i]) * GridSize[i] > tolerance) different = 1;
    if(fabs(Origin[i] - Fields->Origin[i]) > tolerance) different = 1;
  }
  if(different == 0) return 0;

  printf("\n Error: \"%s\" is not on the same grid as the first motion field.\n", file_path);
  printf("  This field:  %d x %d x %d voxels, spacing %f %f %f cm, origin %f %f %f cm\n", GridSize[0], GridSize[1], GridSize[2], Spacing[0], Spacing[1], Spacing[2], Origin[0], Origin[1], Origin[2]);
  printf("  First field: %d x %d x %d voxels, spacing %f %f %f cm, origin %f %f %f cm\n\n", Fields->GridSize[1], Fields->GridSize[2], Fields->GridSize[3], Fields->Spacing[0], Fields->Spacing[1], Fields->Spacing[2], Fields->Origin[0], Fields->Origin[1], Fields->Origin[2]);
  return 1;
}


// Reads one field. The first one read sets the grid, and the others must have the same. Returns NULL for an error.
static VAR_DATA *Import_field_on_grid(DATA_4D_Fields *Fields, char *file_path, int is_first){

  int GridSize[3], i;
  VAR_DATA Spacing[3], Origin[3];

  VAR_DATA *Field = Import_Def_Field(file_path, GridSize, Spacing, Origin);
  if(Field == NULL) return NULL;

  if(is_first){
    Fields->GridSize[0] = 3;
    for(i=0; i<3; i++){
      Fields->GridSize[i+1] = GridSize[i];
      Fields->Spacing[i] = Spacing[i];
      Fields->Origin[i] = Origin[i];
    }
  }
  else if(Check_field_grid(Fields, file_path, GridSize, Spacing, Origin) != 0){
    free(Field);
    return NULL;
  }

  return Field;
}


DATA_4D_Fields *Import_4D_Fields(DATA_config *config){

  int i;
  char file_path[PATH_SIZE];
  DATA_4D_Fields *Fields =  NULL;

  config->Num_4DCT_phases = 0;

  // count number of phases.
  int Num_phases = Count_numbered_images("./Fields", "Field_Ref_to_phase", ".mhd");
  if(Num_phases < 0) return NULL;
  if(config->Field_type != 1){	// velocity fields go one way only
    int Num_back = Count_numbered_images("./Fields", "Field_phase", "_to_Ref.mhd");
    if(Num_back < 0) return NULL;
    if(Num_back != Num_phases){
      printf("\n Error: \"./Fields\" has %d fields from the reference to a phase, but %d back. Each phase needs both.\n\n", Num_phases, Num_back);
      return NULL;
    }
  }
  config->Num_4DCT_phases = Num_phases;

  if(config->Num_4DCT_phases < 1){
    printf("\n Error: The number of fields to be imported must be >= 1.\n\n");
    return NULL;
  }

  printf("\n4D data: %d phases found in directory \"./Fields\"\n", config->Num_4DCT_phases);

  Fields = (DATA_4D_Fields*) malloc(sizeof(DATA_4D_Fields));
  Fields->Nbr_Fields = config->Num_4DCT_phases;
  Fields->Phase2Ref = (VAR_DATA**)malloc(config->Num_4DCT_phases * sizeof(VAR_DATA*));
  Fields->Ref2Phase = (VAR_DATA**)malloc(config->Num_4DCT_phases * sizeof(VAR_DATA*));
  for(i=0; i < config->Num_4DCT_phases; i++){
    Fields->Phase2Ref[i] = NULL;
    Fields->Ref2Phase[i] = NULL;
  }
  
  if(config->Field_type == 1){ // Field type == Velocity

    Fields->Ref2Phase_log = (VAR_DATA**)malloc(config->Num_4DCT_phases * sizeof(VAR_DATA*));
    for(i=0; i < config->Num_4DCT_phases; i++) Fields->Ref2Phase_log[i] = NULL;

    for(i=0; i<config->Num_4DCT_phases; i++){
      printf(" Loading deformation field %d\n", i+1);

      sprintf(file_path, "./Fields/Field_Ref_to_phase%d.mhd", i+1);
      Fields->Ref2Phase_log[i] = Import_field_on_grid(Fields, file_path, i == 0);

      if(Fields->Ref2Phase_log[i] == NULL){
        Free_4D_Fields(Fields);
        return NULL;
      }
    }

    printf(" Fields exponentiation\n");
    
    for(i=0; i<config->Num_4DCT_phases; i++){
      Fields->Phase2Ref[i] = Field_exponentiation(Fields->Ref2Phase_log[i], Fields->GridSize, Fields->Spacing, Fields->Origin, 1);
      Fields->Ref2Phase[i] = Field_exponentiation(Fields->Ref2Phase_log[i], Fields->GridSize, Fields->Spacing, Fields->Origin, 0);
    }

  }
  else{  // Field type == Displacement

    Fields->Ref2Phase_log = NULL;

    for(i=0; i<config->Num_4DCT_phases; i++){
      printf(" Loading deformation field %d\n", i+1);

      sprintf(file_path, "./Fields/Field_phase%d_to_Ref.mhd", i+1);
      Fields->Phase2Ref[i] = Import_field_on_grid(Fields, file_path, i == 0);

      if(Fields->Phase2Ref[i] == NULL){
        Free_4D_Fields(Fields);
        return NULL;
      }

      sprintf(file_path, "./Fields/Field_Ref_to_phase%d.mhd", i+1);
      Fields->Ref2Phase[i] = Import_field_on_grid(Fields, file_path, 0);

      if(Fields->Ref2Phase[i] == NULL){
        Free_4D_Fields(Fields);
        return NULL;
      }
    }

  }

  printf("\n");

  return Fields;
}


void Free_4D_Fields(DATA_4D_Fields *Fields){

  if(Fields == NULL) return;

  int i;
  for(i=0; i<Fields->Nbr_Fields; i++){
    if(Fields->Phase2Ref[i] != NULL) free(Fields->Phase2Ref[i]);
    if(Fields->Ref2Phase[i] != NULL) free(Fields->Ref2Phase[i]);
  }

  if(Fields->Ref2Phase_log != NULL){
    for(i=0; i<Fields->Nbr_Fields; i++){
      if(Fields->Ref2Phase_log[i] != NULL) free(Fields->Ref2Phase_log[i]);
    }
  }

  if(Fields->Phase2Ref != NULL) free(Fields->Phase2Ref);
  if(Fields->Ref2Phase != NULL) free(Fields->Ref2Phase);
  if(Fields->Ref2Phase_log != NULL) free(Fields->Ref2Phase_log);

  free(Fields);

  return;
}


void Free_4DCT(DATA_CT **CT, int Nbr_phases){

  if(CT == NULL) return;

  int i;
  for(i=0; i<Nbr_phases; i++){
    if(i == 0) Free_CT_DATA(CT[i]);
    else Free_CT_DATA_shared_tables(CT[i]);
  }

  free(CT);

  return;
}
