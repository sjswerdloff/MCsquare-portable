/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/data_contours.h"


// Sets *error to 1 if a structure image can't be read: its density override or its DVH would be missing without a word.
DATA_StructList *load_all_structs(int *error){

  *error = 0;
  int NbrStructs = 0;
  char struct_file_path[PATH_SIZE];
  char *file_extension;

  DIR *directory;
  struct dirent *struct_file;
  
  if((directory = opendir("./structs")) != NULL){
    
    // start by counting the number of structures to load
    while((struct_file = readdir(directory)) != NULL){
      file_extension = strrchr(struct_file->d_name, '.');
      if(file_extension==NULL || struct_file->d_name[0] == '.') continue;	// hidden files: macOS writes a "._name.mhd" beside each file on some disks
      if(strcmp(file_extension, ".txt")!=0 && strcmp(file_extension, ".TXT")!=0 && strcmp(file_extension, ".mhd")!=0 && strcmp(file_extension, ".MHD")!=0) continue;
      NbrStructs++;
    }

    if(NbrStructs == 0){
      printf("\n Warning: No RT-struct found in \"./structs\"\n\n");
      closedir(directory);
      return NULL;
    }
    else{

      DATA_StructList *StructList = (DATA_StructList*) malloc(sizeof(DATA_StructList));
      StructList->Nbr_Structs = NbrStructs;
      StructList->Structs = (DATA_Struct*) malloc(NbrStructs * sizeof(DATA_Struct));

      NbrStructs = 0;
      rewinddir(directory);

      // import the structures
      while((struct_file = readdir(directory)) != NULL){
        file_extension = strrchr(struct_file->d_name, '.');

        if(file_extension==NULL || struct_file->d_name[0] == '.') continue;	// hidden files: macOS writes a "._name.mhd" beside each file on some disks
        if(strcmp(file_extension, ".txt")!=0 && strcmp(file_extension, ".TXT")!=0 && strcmp(file_extension, ".mhd")!=0 && strcmp(file_extension, ".MHD")!=0) continue;

        // The name is the file name without its 4 characters of extension. It was copied into 50 bytes whatever its
        // length (issue #212). A name that doesn't fit is refused, never cut: two structures could get the same name.
        DATA_Struct *Struct = &StructList->Structs[NbrStructs];
        size_t NameLength = strlen(struct_file->d_name) - 4;
        int Unreadable = 1;

        strcpy(struct_file_path, "./structs/");
        strcat(struct_file_path, struct_file->d_name);
        if(NameLength >= sizeof(Struct->Name)){
          printf("\n Error: the name of the structure file \"%s\" is too long: at most %d characters.\n", struct_file->d_name, (int)sizeof(Struct->Name) + 3);
        }
        else{
          memcpy(Struct->Name, struct_file->d_name, NameLength);
          Struct->Name[NameLength] = '\0';
          Unreadable = import_struct(Struct, struct_file_path);
        }
        if(Unreadable != 0){
          printf("\n Error: the structure \"%s\" can't be read.\n\n", struct_file_path);
          StructList->Nbr_Structs = NbrStructs;
          Free_all_structs(&StructList);
          closedir(directory);
          *error = 1;
          return NULL;
        }
        if(Struct->Mask == NULL){
          // Not an image. Say so: a header that lost all its lines looks the same as a file of notes.
          printf("\n Warning: \"%s\" has no line of an image header: it is not read as a structure.\n\n", struct_file_path);
          continue;
        }
		    NbrStructs++;
      }
  
      if(NbrStructs < StructList->Nbr_Structs) StructList->Nbr_Structs = NbrStructs;

      closedir(directory);

      return StructList;
    }
  }
  else{
    printf("\n Warning: Unable to open directory \"./structs\"\n\n");
    return NULL;
  }

}


// Returns 1 if the file is an image that can't be read, else 0. Mask stays NULL for a text file that is not an image.
int import_struct(DATA_Struct *Struct, char *file_name){

  FILE *header_file;
  char read[500], *read_token;
  int isMHD = 0, isSparse = 0;

  Struct->Mask = NULL;
  Struct->IndexList = NULL;
  Struct->N_Index = 0;
  Struct->Override = 0;	// a sparse structure has none

  // A .mhd file is always an image, even if its header is cut off before ElementDataFile, the last line.
  char *file_extension = strrchr(file_name, '.');
  if(file_extension != NULL && (strcmp(file_extension, ".mhd") == 0 || strcmp(file_extension, ".MHD") == 0)) isMHD = 1;

  header_file = fopen(file_name,"r");
  if(header_file == NULL){
    printf("Error: Unable to open \"%s\".\n", file_name);
    return 1;
  }

  // A sparse header is known by any of its lines, not only by BinaryFile, the last one: a header cut off before it was
  // taken for a file of notes and skipped, and its DVH was missing without a word (issue #212). These are the first line
  // that the engine writes, and the tags that Read_Sparse_Header reads, without Offset, which an MHD header has too.
  static const char *SparseTags[] = {"SimulationDate", "PlanName", "SimulationMode", "NbrSpots", "ImageSize", "VoxelSpacing", "BinaryFile"};
  size_t t;

  while(fgets(read, 500, header_file) != NULL){
    if(read[0] == '#'){
      if(strstr(read, "MCsquare sparse matrix format") != NULL) isSparse = 1;
      continue;
    }
    strtok(read, "#");
    read_token = strtok(read, " \t=\r\n");
    if(read_token == NULL) continue;
    if(strcmp(read_token, "ElementDataFile") == 0) isMHD = 1;
    for(t=0; t<sizeof(SparseTags)/sizeof(SparseTags[0]); t++){
      if(strcmp(read_token, SparseTags[t]) == 0) isSparse = 1;
    }
  }

  fclose(header_file);

  if(isMHD == 1) {
	  MHD_header header;
	  Struct->Mask = import_MHD_image(file_name, Struct->GridSize, Struct->VoxelLength, Struct->Origin, &header, 1);
    if(Struct->Mask == NULL) return 1;

    if (header.Override != 0) {
      Struct->Override = 1;
		  Struct->rho = header.Density;
		  Struct->material = header.Material;
	  }
  }
  else if(isSparse == 1) Struct->Mask = import_Sparse_image(file_name, Struct->GridSize, Struct->VoxelLength, Struct->Origin);
  else return 0;

  if(Struct->Mask == NULL) return 1;

  int NbrVoxels = Struct->GridSize[0] * Struct->GridSize[1] * Struct->GridSize[2];

  int i;
  for(i=0; i<NbrVoxels; i++){
    if(Struct->Mask[i] != 0){
      Struct->Mask[i] = 1;
      Struct->N_Index++;
    }
  }

  Struct->IndexList = (int*)malloc(Struct->N_Index * sizeof(int));

  Struct->N_Index = 0;
  for(i=0; i<NbrVoxels; i++){
    if(Struct->Mask[i] != 0){
      Struct->IndexList[Struct->N_Index] = i;
      Struct->N_Index++;
    }
  }

  return 0;
}


// Compares a structure with the grid it is used on. Returns 1 if the number of voxels differs: the mask would be read
// at the wrong voxels, or past its end. Another spacing or origin gets a warning: the engine ignores both in a structure.
static int Check_struct_grid(DATA_Struct *Struct, const char *GridName, int GridSize[3], VAR_DATA VoxelLength[3], VAR_DATA Origin[3]){

  if(Struct->GridSize[0] != GridSize[0] || Struct->GridSize[1] != GridSize[1] || Struct->GridSize[2] != GridSize[2]){
    printf("\n Error: the structure \"%s\" has %d x %d x %d voxels, but the %s has %d x %d x %d.\n\n", Struct->Name, Struct->GridSize[0], Struct->GridSize[1], Struct->GridSize[2], GridName, GridSize[0], GridSize[1], GridSize[2]);
    return 1;
  }

  int i;
  for(i=0; i<3; i++){
    if(fabs(Struct->VoxelLength[i] - VoxelLength[i]) > 0.01*VoxelLength[i] || fabs(Struct->Origin[i] - Origin[i]) > 0.01*VoxelLength[i]){
      printf("\n Warning: the structure \"%s\" has another voxel spacing or origin than the %s. Both are ignored: it is used voxel by voxel, as if it were on that grid.\n", Struct->Name, GridName);
      printf("  Structure: spacing %f %f %f cm, origin %f %f %f cm\n", Struct->VoxelLength[0], Struct->VoxelLength[1], Struct->VoxelLength[2], Struct->Origin[0], Struct->Origin[1], Struct->Origin[2]);
      printf("  Grid:      spacing %f %f %f cm, origin %f %f %f cm\n\n", VoxelLength[0], VoxelLength[1], VoxelLength[2], Origin[0], Origin[1], Origin[2]);
      break;
    }
  }

  return 0;
}


// Checks the structures that are used: an override changes the CT, and a DVH reads the dose. Returns 1 to refuse the run.
// An override without a voxel changes nothing: the dose was calculated without it, without a word (issue #223).
int Check_struct_grids(DATA_config *config, DATA_CT *ct){

  if(config->StructList == NULL) return 0;

  int DoseGridSize[3] = {config->Scoring_grid_size[0], config->Scoring_grid_size[1], config->Scoring_grid_size[2]};
  int DoseOnCT = config->Independent_scoring_grid == 0;

  int i;
  for(i=0; i<config->StructList->Nbr_Structs; i++){
    DATA_Struct *Struct = &config->StructList->Structs[i];
    if(Struct->Override != 0 && Struct->N_Index == 0){
      printf("\n Error: the structure \"%s\" has a density override, but no voxel: the dose would be calculated without the override.\n\n", Struct->Name);
      return 1;
    }
    if(Struct->Override != 0 || (config->Compute_DVH == 1 && DoseOnCT)){
      if(Check_struct_grid(Struct, "CT", ct->GridSize, ct->VoxelLength, ct->Origin) != 0) return 1;
    }
    if(config->Compute_DVH == 1 && !DoseOnCT){
      if(Check_struct_grid(Struct, "scoring grid", DoseGridSize, config->Scoring_voxel_spacing, config->Scoring_origin) != 0) return 1;
    }
  }

  return 0;
}


// An override is applied where the image in CT_File is read (Read_CT_MHD), and nowhere else. The phases of an imported
// 4DCT never got it: the dose was calculated on the unchanged phases without a word (issue #211). A mask is drawn on one
// image; the engine is not told which, and the anatomy moves between the phases, so it does not apply the mask to them
// either. Phases made from CT_File get the density of the override, but not its material: that is looked up again from the
// deformed density (issue #220). Returns 1 to refuse the run if a structure has an override. Call it before the images are
// read. Imported is 1 for phases read from "./4DCT", and 0 for phases made from CT_File.
int Refuse_overrides_in_4D(DATA_config *config, int Imported){

  if(config->StructList == NULL) return 0;

  int i;
  for(i=0; i<config->StructList->Nbr_Structs; i++){
    DATA_Struct *Struct = &config->StructList->Structs[i];
    if(Struct->Override != 0){
      if(Imported){
        printf("\n Error: the structure \"%s\" has a density override, and the 4DCT is imported from \"./4DCT\".\n", Struct->Name);
        printf(" An override is only applied to the image in CT_File, never to imported phases: the dose would be calculated without it.\n");
        printf(" The mask of a structure fits one image, and the engine does not move it to the other phases.\n");
        printf(" Take the override out of the structure, or write it into the image of each phase.\n\n");
      }
      else{
        printf("\n Error: the structure \"%s\" has a density override, and the 4DCT is made from the image in CT_File.\n", Struct->Name);
        printf(" The phases would get the density of the override, but not its material: the dose would be calculated with the wrong material.\n");
        printf(" Take the override out of the structure, or write it into the image in CT_File.\n\n");
      }
      return 1;
    }
  }

  return 0;
}



void display_structs_information(DATA_StructList *StructList){

  
  if(StructList == NULL){ 
    printf("\nStructures not loaded\n\n");
    return;
  }
  else printf("\nLoaded structures:\n\n");

  int i;
  for(i=0; i<StructList->Nbr_Structs; i++){
    printf("Struct %d:\n", i);
    printf("Name: %s\n", StructList->Structs[i].Name);
    printf("Mask GridSize: %d %d %d\n", StructList->Structs[i].GridSize[0], StructList->Structs[i].GridSize[1], StructList->Structs[i].GridSize[2]);
    printf("Mask VoxelLength: %f %f %f (cm)\n", StructList->Structs[i].VoxelLength[0], StructList->Structs[i].VoxelLength[1], StructList->Structs[i].VoxelLength[2]);
    printf("Mask Origin: %f %f %f (cm)\n", StructList->Structs[i].Origin[0], StructList->Structs[i].Origin[1], StructList->Structs[i].Origin[2]);
    printf("Number voxels inside mask: %d\n", StructList->Structs[i].N_Index);
    printf("Override: %d\n", StructList->Structs[i].Override);
    if (StructList->Structs[i].Override!=0) {
      printf("Density: %f\n", StructList->Structs[i].rho);
      printf("Material num: %hu\n", StructList->Structs[i].material);
    }
    printf("\n");
  }

  printf("\n");

}



void Free_all_structs(DATA_StructList **StructList){

  if(*StructList == NULL) return;

  DATA_StructList *ptr = *StructList;
  
  int i;
  for(i=0; i<ptr->Nbr_Structs; i++){
    if(ptr->Structs[i].Mask != NULL) free(ptr->Structs[i].Mask);
    if(ptr->Structs[i].IndexList != NULL) free(ptr->Structs[i].IndexList);
  }

  if(ptr->Structs != NULL) free(ptr->Structs);

  if(*StructList != NULL) free(*StructList);
  *StructList = NULL;
}




