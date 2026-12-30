/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/data_mhd.h"
#include "include/File_process.h"
#include <limits.h>

void export_MHD_image(char *file_name, int GridSize[3], VAR_DATA VoxelLength[3], VAR_DATA Offset[3], VAR_SCORING *data){

  char file_path[PATH_SIZE];
  char file_mhd_name[PATH_SIZE];
  char file_mhd_path[PATH_SIZE];
  char file_raw_name[PATH_SIZE];
  char file_raw_path[PATH_SIZE];

  char *path_ptr = strrchr(file_name, '/');
  if(path_ptr==NULL){
    strcpy(file_path, "./");
    strcpy(file_mhd_name, file_name);
  }
  else{
    strncpy(file_path, file_name, strlen(file_name)-strlen(path_ptr)+1);
    file_path[strlen(file_name)-strlen(path_ptr)+1] = '\0';
    strcpy(file_mhd_name, &path_ptr[1]);
  }


  char *file_extension = strrchr(file_mhd_name, '.');
  if(file_extension==NULL || strcmp(file_extension, ".mhd")!=0){
    strcpy(file_raw_name, file_mhd_name);
    strcat(file_raw_name, ".raw");
    strcat(file_mhd_name, ".mhd");
  }
  else{
    strncpy(file_raw_name, file_mhd_name, strlen(file_mhd_name)-4);
    file_raw_name[strlen(file_mhd_name)-4] = '\0';
    strcat(file_raw_name, ".raw");
  }

  strcpy(file_mhd_path, file_path);
  strcat(file_mhd_path, file_mhd_name);
  strcpy(file_raw_path, file_path);
  strcat(file_raw_path, file_raw_name);

  FILE *file_mhd = NULL;	// Header file (ASCII)
  FILE *file_raw = NULL;	// Data file (Binary)

  // The data first: if they can't be written, no new header says that they are there.
  file_raw = Open_output_file(file_raw_path, "wb");
  if(file_raw == NULL) return;
  fwrite(data, sizeof(VAR_SCORING), (size_t)GridSize[0]*GridSize[1]*GridSize[2], file_raw);
  if(Close_output_file(file_raw, file_raw_path) != 0) return;

  file_mhd = Open_output_file(file_mhd_path, "w");
  if(file_mhd == NULL) return;
  fprintf(file_mhd, "ObjectType = Image\n");
  fprintf(file_mhd, "NDims = 3\n");
  fprintf(file_mhd, "DimSize = %d %d %d\n", GridSize[0], GridSize[1], GridSize[2]);
  #if VAR_DATA_PRECISION==1
    fprintf(file_mhd, "ElementSpacing = %f %f %f\n", 10*VoxelLength[0], 10*VoxelLength[1], 10*VoxelLength[2]);
    fprintf(file_mhd, "Offset = %f %f %f\n", 10*Offset[0], 10*Offset[1], 10*Offset[2]);
  #else
    fprintf(file_mhd, "ElementSpacing = %lf %lf %lf\n", 10*VoxelLength[0], 10*VoxelLength[1], 10*VoxelLength[2]);
    fprintf(file_mhd, "Offset = %lf %lf %lf\n", 10*Offset[0], 10*Offset[1], 10*Offset[2]);
  #endif
  #if VAR_SCORING_PRECISION==1
    fprintf(file_mhd, "ElementType = MET_FLOAT\n");
  #else
    fprintf(file_mhd, "ElementType = MET_DOUBLE\n");
  #endif
  fprintf(file_mhd, "ElementByteOrderMSB = False\n");
  fprintf(file_mhd, "ElementDataFile = %s\n", file_raw_name);
  Close_output_file(file_mhd, file_mhd_path);

}


static int Read_MHD_lines(FILE *file_mhd, char *file_name, MHD_header *header);

// Reads the header of an image. Returns 0, after a message, if it can't be used.
int Parse_MHD_header(char *file_name, MHD_header *header){

  // Initialize Header informations
  header->NDims = 0;
  header->DimSize[0] = 0;
  header->DimSize[1] = 0;
  header->DimSize[2] = 0;
  header->ElementNumberOfChannels = 1;
  header->ElementSpacing[0] = 1.0;
  header->ElementSpacing[1] = 1.0;
  header->ElementSpacing[2] = 1.0;
  header->Offset[0] = 0.0;
  header->Offset[1] = 0.0;
  header->Offset[2] = 0.0;
  header->Override = 0;
  header->Density = 1.0;
  header->Material = 17; // Water
  header->ElementType = NotDefined;
  header->ElementByteOrderMSB = 0;
  strcpy(header->ElementDataFile, "");

  FILE *file_mhd = fopen(file_name,"r");
  if(file_mhd == NULL){
    printf("Error: Unable to open \"%s\".\n", file_name);
    return 0;
  }

  int Valid = Read_MHD_lines(file_mhd, file_name, header);
  fclose(file_mhd);

  return Valid;
}


// Parse_MHD_header, without the opening and closing of the file.
static int Read_MHD_lines(FILE *file_mhd, char *file_name, MHD_header *header){

  char read[500], *read_token;


  while (fgets(read, 500, file_mhd) != NULL){

    // remove comments
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t=\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "NDims") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(!isUnsignedInt(read_token)){
        printf("\n Error: \"%s\" is not a valid value for NDims in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->NDims = atoi(read_token);
    }

    else if(strcmp(read_token, "ElementNumberOfChannels") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(!isUnsignedInt(read_token)){
        printf("\n Error: \"%s\" is not a valid value for ElementNumberOfChannels in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->ElementNumberOfChannels = atoi(read_token);
    }

    else if(strcmp(read_token, "DimSize") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(!isUnsignedInt(read_token) || atoi(read_token) == 0){
        printf("\n Error: \"%s\" is not a valid value for DimSize in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->DimSize[0] = atoi(read_token);
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedInt(read_token) || atoi(read_token) == 0){
        printf("\n Error: \"%s\" is not a valid value for DimSize in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->DimSize[1] = atoi(read_token);
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedInt(read_token) || atoi(read_token) == 0){
        printf("\n Error: \"%s\" is not a valid value for DimSize in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->DimSize[2] = atoi(read_token);
    }

    else if(strcmp(read_token, "ElementSpacing") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(!isUnsignedFloat(read_token)){
        printf("\n Error: \"%s\" is not a valid value for ElementSpacing in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->ElementSpacing[0] = atof(read_token);
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
        printf("\n Error: \"%s\" is not a valid value for ElementSpacing in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->ElementSpacing[1] = atof(read_token);
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
        printf("\n Error: \"%s\" is not a valid value for ElementSpacing in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->ElementSpacing[2] = atof(read_token);
    }

    else if(strcmp(read_token, "Offset") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(!isFloat(read_token)){
        printf("\n Error: \"%s\" is not a valid value for Offset in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->Offset[0] = atof(read_token);
      read_token = strtok(NULL, " \t\r\n");
      if(!isFloat(read_token)){
        printf("\n Error: \"%s\" is not a valid value for Offset in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->Offset[1] = atof(read_token);
      read_token = strtok(NULL, " \t\r\n");
      if(!isFloat(read_token)){
        printf("\n Error: \"%s\" is not a valid value for Offset in \"%s\"\n\n", read_token, file_name);
        return 0;
      }
      header->Offset[2] = atof(read_token);
    }

    else if(strcmp(read_token, "ElementType") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(read_token == NULL) read_token = "";	// no value (issue #223)
      if(strcmp(read_token, "MET_FLOAT") == 0) header->ElementType = MET_FLOAT;
      else if(strcmp(read_token, "MET_DOUBLE") == 0) header->ElementType = MET_DOUBLE;
      
        // added by Dezhi Liu from JHMI
      else if (strcmp(read_token, "MET_INT") == 0) header->ElementType = MET_INT;
      else if (strcmp(read_token, "MET_SHORT") == 0) header->ElementType = MET_SHORT;
      
      else{
        printf("\n Error: \"%s\" is not a valid value for ElementType in \"%s\".  Supported formats are MET_FLOAT, MET_DOUBLE, MET_SHORT, and MET_INT.\n\n", read_token, file_name);
        return 0;
      }
    }

    // Big-endian data are refused: the engine does not swap bytes, so every value would be read wrong, and simulated
    // (issue #212). Both tags mean the same; which one a file has depends on what wrote it.
    else if(strcmp(read_token, "ElementByteOrderMSB") == 0 || strcmp(read_token, "BinaryDataByteOrderMSB") == 0){
      const char *tag = read_token;
      read_token = strtok(NULL, " \t=\r\n");
      if(read_token != NULL && (strcmp(read_token, "False") == 0 || strcmp(read_token, "false") == 0)) header->ElementByteOrderMSB = 0;
      else{
        if(read_token != NULL && (strcmp(read_token, "True") == 0 || strcmp(read_token, "true") == 0)){
          printf("\n Error: \"%s\" has %s = True: its data are big-endian, and the engine only reads little-endian data.\n", file_name, tag);
          printf(" Write the image again with %s = False.\n\n", tag);
        }
        else printf("\n Error: \"%s\" is not a valid value for %s in \"%s\".  The value must be True or False.\n\n", read_token != NULL ? read_token : "", tag, file_name);
        return 0;
      }
    }

    else if(strcmp(read_token, "ElementDataFile") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(read_token == NULL){
        printf("\n Error: \"%s\" is not a valid value for ElementDataFile in \"%s\".\n\n", read_token, file_name);
        return 0;
      }
      strcpy(header->ElementDataFile, read_token);
    }
    
    else if(strcmp(read_token, "Override") == 0){
      read_token = strtok(NULL, " \t=\r\n");
      if(read_token == NULL) read_token = "";	// no value (issue #223)
      if(strcmp(read_token, "True") == 0 || strcmp(read_token, "true") == 0) header->Override = 1;
      else if(strcmp(read_token, "False") == 0 || strcmp(read_token, "false") == 0) header->Override = 0;
      else{
      printf("\n Error: \"%s\" is not a valid value for Override in \"%s\".  The value must be True or False.\n\n", read_token, file_name);
      return 0;
      }
    }
    
    else if(strcmp(read_token, "Density") == 0){
	  read_token = strtok(NULL, " \t=\r\n");
	  if(!isUnsignedFloat(read_token)){
		printf("\n Error: \"%s\" is not a valid value for Densitiy in \"%s\"\n\n", read_token, file_name);
		return 0;
	  }
	  header->Density = atof(read_token);
	}
    
    else if(strcmp(read_token, "Material") == 0){
	  read_token = strtok(NULL, " \t=\r\n");
	  if(!isUnsignedInt(read_token)){
		printf("\n Error: \"%s\" is not a valid value for Material in \"%s\"\n\n", read_token, file_name);
		return 0;
	  }
	  header->Material = atoi(read_token);
	}

    
  }

  return 1;

}


// NumberOfChannels is what the caller needs: 1 for a CT, a phase or a structure, 3 for a motion field.
VAR_DATA *import_MHD_image(char *file_name, int *GridSize, VAR_DATA *VoxelLength, VAR_DATA *Origin, MHD_header *header, int NumberOfChannels){

  // Header informations
  if(Parse_MHD_header(file_name, header) != 1){
    return NULL;
  }

  // Verification of saved parameters
  if(header->NDims != 3){
    printf("\n Error: NDims value must be 3 in \"%s\".\n\n", file_name);
    return NULL;
  }
  if(header->DimSize[0] <= 0 || header->DimSize[1] <= 0 || header->DimSize[2] <= 0){
    printf("\n Error: the three DimSize values must > 0 in \"%s\".\n\n", file_name);
    return NULL;
  }
  if(header->ElementNumberOfChannels != NumberOfChannels){
    printf("\n Error: ElementNumberOfChannels must be %d in \"%s\", not %d.\n\n", NumberOfChannels, file_name, header->ElementNumberOfChannels);
    return NULL;
  }
  // The engine counts voxels and values with int. In double, the product itself can't overflow.
  if((double)NumberOfChannels * header->DimSize[0] * header->DimSize[1] * header->DimSize[2] > INT_MAX){
    printf("\n Error: the image is too large in \"%s\".\n\n", file_name);
    return NULL;
  }
  if(header->ElementSpacing[0] <= 0.0 || header->ElementSpacing[1] <= 0.0 || header->ElementSpacing[2] <= 0.0){
    printf("\n Error: the three ElementSpacing values must > 0.0 in \"%s\".\n\n", file_name);
    return NULL;
  }
  if(header->ElementType == NotDefined){
    printf("\n Error: ElementType is not defined in \"%s\".\n\n", file_name);
    return NULL;
  }
  if(strcmp(header->ElementDataFile, "") == 0){
    printf("\n Error: ElementDataFile is not defined in \"%s\".\n\n", file_name);
    return NULL;
  }

  // Read binary data
  char *path_ptr = strrchr(file_name, '/');
  char file_path[PATH_SIZE];
  char file_raw_path[PATH_SIZE];
  if(path_ptr!=NULL){
    strncpy(file_path, file_name, strlen(file_name)-strlen(path_ptr)+1);
    file_path[strlen(file_name)-strlen(path_ptr)+1] = '\0';
    strcpy(file_raw_path, file_path);
    strcat(file_raw_path, header->ElementDataFile);
  }
  else{
    strcpy(file_raw_path, header->ElementDataFile);
  }

  FILE *file_raw = fopen(file_raw_path,"rb");
  if(file_raw == NULL){
    printf("Error: Unable to open \"%s\".\n", file_raw_path);
    return NULL;
  }

  GridSize[0] = header->DimSize[0];
  GridSize[1] = header->DimSize[1];
  GridSize[2] = header->DimSize[2];
  
  VoxelLength[0] = (VAR_DATA)header->ElementSpacing[0]/10;
  VoxelLength[1] = (VAR_DATA)header->ElementSpacing[1]/10;
  VoxelLength[2] = (VAR_DATA)header->ElementSpacing[2]/10;
  
  Origin[0] = (VAR_DATA)header->Offset[0]/10;
  Origin[1] = (VAR_DATA)header->Offset[1]/10;
  Origin[2] = (VAR_DATA)header->Offset[2]/10;

  size_t NumValues = (size_t)header->ElementNumberOfChannels * GridSize[0] * GridSize[1] * GridSize[2];
  size_t ValueSize = 0;
  if(header->ElementType == MET_FLOAT) ValueSize = sizeof(float);
  else if(header->ElementType == MET_DOUBLE) ValueSize = sizeof(double);
  else if(header->ElementType == MET_INT) ValueSize = sizeof(int);	// added by Dezhi Liu from JHMI
  else if(header->ElementType == MET_SHORT) ValueSize = sizeof(short);	// added by Dezhi Liu from JHMI
  else{
    printf("Error: Unable to read data in \"%s\".\n", file_raw_path);
    fclose(file_raw);
    return NULL;
  }

  // The file must hold exactly what the header says: missing voxels would be simulated with whatever was in the memory,
  // and a longer file belongs to another header.
  size_t NumBytes = NumValues * ValueSize;
  void *buffer = malloc(NumBytes);
  VAR_DATA *data = (VAR_DATA*)malloc(NumValues * sizeof(VAR_DATA));
  size_t BytesRead = (buffer != NULL && data != NULL) ? fread(buffer, 1, NumBytes, file_raw) : 0;
  int TooLong = BytesRead == NumBytes && fgetc(file_raw) != EOF;
  if(BytesRead != NumBytes || TooLong){
    if(buffer == NULL || data == NULL) printf("\n Error: not enough memory for the image \"%s\".\n\n", file_raw_path);
    else if(TooLong) printf("\n Error: \"%s\" has more data than its header \"%s\" says: more than %zu bytes.\n\n", file_raw_path, file_name, NumBytes);
    else printf("\n Error: \"%s\" has less data than its header \"%s\" says: %zu bytes instead of %zu.\n\n", file_raw_path, file_name, BytesRead, NumBytes);
    free(buffer);
    free(data);
    fclose(file_raw);
    return NULL;
  }

  size_t i;
  if(header->ElementType == MET_FLOAT) for(i=0; i<NumValues; i++) data[i] = (VAR_DATA)((float*)buffer)[i];
  else if(header->ElementType == MET_DOUBLE) for(i=0; i<NumValues; i++) data[i] = (VAR_DATA)((double*)buffer)[i];
  else if(header->ElementType == MET_INT) for(i=0; i<NumValues; i++) data[i] = (VAR_DATA)((int*)buffer)[i];
  else for(i=0; i<NumValues; i++) data[i] = (VAR_DATA)((short*)buffer)[i];
  free(buffer);
  fclose(file_raw);

  for(i=0; i<NumValues; i++){
    if(!isfinite(data[i])){
      printf("\n Error: \"%s\" holds a value that is not a finite number (value %zu).\n\n", file_raw_path, i+1);
      free(data);
      return NULL;
    }
  }

  return data;
}


