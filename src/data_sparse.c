/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #define NOMINMAX
  #include <windows.h>
#else
  #ifndef _GNU_SOURCE
    #define _GNU_SOURCE	// nftw() in glibc's <ftw.h>
  #endif
  #include <ftw.h>
  #include <errno.h>
#endif

#include "include/data_sparse.h"
#include <limits.h>
#include <stdint.h>

// The sparse files that hold several beamlets, one after the other. Without Beamlet_Parallelization each beamlet is added to
// the file that the first one started. The engine remembers which files this run has started. It used to recognise them by
// reading the header back, which failed for a plan name with a space, "=" or "#": each beamlet then started the file again,
// and only the last one was left (issue #227). Beamlets come here one at a time, so the list needs no lock.
typedef struct Started_file Started_file;
struct Started_file{
  char Path[PATH_SIZE];	// of the header
  int Failed;		// a beamlet could not be written whole: nothing after it can be read
  Started_file *Next;
};
static Started_file *Started_files = NULL;

static Started_file *Find_started_file(const char *path){
  Started_file *Started;
  for(Started = Started_files; Started != NULL; Started = Started->Next){
    if(strcmp(Started->Path, path) == 0) return Started;
  }
  return NULL;
}


void export_Sparse_image(char *file_name, DATA_config *config, DATA_Scoring *scoring, plan_parameters *plan, VAR_SCORING *data, VAR_SCORING threshold){

  char file_path[PATH_SIZE];
  char file_header_name[PATH_SIZE];
  char file_header_path[PATH_SIZE];
  char file_bin_name[PATH_SIZE];
  char file_bin_path[PATH_SIZE];

  char *path_ptr = strrchr(file_name, '/');
  if(path_ptr==NULL){
    strcpy(file_path, "./");
    strcpy(file_header_name, file_name);
  }
  else{
    strncpy(file_path, file_name, strlen(file_name)-strlen(path_ptr)+1);
    file_path[strlen(file_name)-strlen(path_ptr)+1] = '\0';
    strcpy(file_header_name, &path_ptr[1]);
  }


  char *file_extension = strrchr(file_header_name, '.');
  if(file_extension==NULL || strcmp(file_extension, ".txt")!=0){
    strcpy(file_bin_name, file_header_name);
    strcat(file_bin_name, ".bin");
    strcat(file_header_name, ".txt");
  }
  else{
    strncpy(file_bin_name, file_header_name, strlen(file_header_name)-4);
    file_bin_name[strlen(file_header_name)-4] = '\0';
    strcat(file_bin_name, ".bin");
  }

  strcpy(file_header_path, file_path);
  strcat(file_header_path, file_header_name);
  strcpy(file_bin_path, file_path);
  strcat(file_bin_path, file_bin_name);

  FILE *file_header = NULL;	// Header file (ASCII)
  FILE *file_bin = NULL;	// Data file (Binary)

  Started_file *Started = NULL;	// NULL for a file with one image
  int FileAlreadyCreated = 0;

  if(config->Beamlet_Mode == 1 && config->Beamlet_Parallelization == 0){
    Started = Find_started_file(file_header_path);
    if(Started != NULL){
      if(Started->Failed == 1) return;	// reported when it failed
      FileAlreadyCreated = 1;
    }
    else{
      Started = (Started_file*)malloc(sizeof(Started_file));
      if(Started == NULL){
        Report_output_failure(file_header_path, "out of memory");
        exit(1);
      }
      strcpy(Started->Path, file_header_path);
      Started->Next = Started_files;
      Started_files = Started;
    }
    Started->Failed = 1;	// until this beamlet is written
  }

  if(FileAlreadyCreated == 0){
    file_header = Open_output_file(file_header_path, "w");
    if(file_header == NULL) return;
    fprintf(file_header, "# MCsquare sparse matrix format\n");
    struct tm *date = localtime(&config->timestamp);
    fprintf(file_header, "SimulationDate = %d/%d/%d %d:%d:%d\n", date->tm_year+1900, date->tm_mon+1, date->tm_mday, date->tm_hour, date->tm_min, date->tm_sec);
    fprintf(file_header, "PlanName = %s\n", plan->PlanName);
    if(config->Beamlet_Mode == 1){ 
	fprintf(file_header, "SimulationMode = Beamlet\n");
	fprintf(file_header, "NbrSpots = %u\n", config->TotalNbrSpots);
    }
    if(config->Robustness_Mode == 1){ 
	fprintf(file_header, "SimulationMode = Robustness\n");
	fprintf(file_header, "RobustParam_SystematicSetupError = %f %f %f\n", config->Systematic_Setup_Error[0], config->Systematic_Setup_Error[1], config->Systematic_Setup_Error[2]);
	fprintf(file_header, "RobustParam_RandomSetupError = %f %f %f\n", config->Random_Setup_Error[0], config->Random_Setup_Error[1], config->Random_Setup_Error[2]);
	fprintf(file_header, "RobustParam_SystematicRangeError = %f\n", config->Systematic_Range_Error);
	fprintf(file_header, "Scenario_SystematicSetupError = %f %f %f\n", config->Current_Systematic_setup[0], config->Current_Systematic_setup[1], config->Current_Systematic_setup[2]);
	fprintf(file_header, "Scenario_RandomSetupError = %f %f %f\n", config->Current_Random_setup[0], config->Current_Random_setup[1], config->Current_Random_setup[2]);
	fprintf(file_header, "Scenario_SystematicRangeError = %f\n", config->Current_Range_error);
    }
    if(config->Simu_4D_Mode == 1 && config->Dose_4D_Accumulation == 0){
	fprintf(file_header, "SimulationMode = 4D\n");
	fprintf(file_header, "Dose_Accumulation = disabled\n");
	fprintf(file_header, "4D_Phase = %d\n", config->Current_4D_phase);
    }
    else if(config->Simu_4D_Mode == 1 && config->Dose_4D_Accumulation == 1){
	fprintf(file_header, "SimulationMode = 4D\n");
	fprintf(file_header, "Dose_Accumulation = enabled\n");
    }
    fprintf(file_header, "ImageSize = %d %d %d\n", scoring->GridSize[0], scoring->GridSize[1], scoring->GridSize[2]);
    #if VAR_DATA_PRECISION==1
      fprintf(file_header, "VoxelSpacing = %f %f %f\n", 10*scoring->VoxelLength[0], 10*scoring->VoxelLength[1], 10*scoring->VoxelLength[2]);
      fprintf(file_header, "Offset = %f %f %f\n", 10*scoring->Origin[0], 10*scoring->Origin[1], 10*scoring->Origin[2]);
    #else
      fprintf(file_header, "VoxelSpacing = %lf %lf %lf\n", 10*scoring->VoxelLength[0], 10*scoring->VoxelLength[1], 10*scoring->VoxelLength[2]);
      fprintf(file_header, "Offset = %lf %lf %lf\n", 10*scoring->Origin[0], 10*scoring->Origin[1], 10*scoring->Origin[2]);
    #endif
    fprintf(file_header, "BinaryFile = %s\n", file_bin_name);
    if(Close_output_file(file_header, file_header_path) != 0) return;

    file_bin = Open_output_file(file_bin_path, "wb");
  }
  else{
    file_bin = Open_output_file(file_bin_path, "ab");
  }
  if(file_bin == NULL) return;

  uint32_t i,j,k, index=0, NbrSelectedVoxel=0;
  for(i=1; i<=scoring->GridSize[2]; i++){
    for(j=1; j<=scoring->GridSize[1]; j++){
      for(k=1; k<=scoring->GridSize[0]; k++){
        if(data[index] > threshold) NbrSelectedVoxel++;
        index++;
      }
    }
  }


/*
// Standard sparse format
  if(config->Robustness_Mode == 0 && config->Beamlet_Mode == 0) printf("\nSparse matrix (threshold=%f): %u / %u voxels stored\n", threshold, NbrSelectedVoxel, index);

  fwrite(&NbrSelectedVoxel, sizeof(uint32_t), 1, file_bin); // Number of nonzero voxels

  if(config->Beamlet_Mode == 1){
    uint32_t FieldID = (uint32_t)plan->fields[0].FieldID;
    fwrite(&FieldID, sizeof(uint32_t), 1, file_bin); // FieldID
    uint32_t ControlPointIndex = (uint32_t)plan->fields[0].ControlPoints[0].ControlPointIndex;
    fwrite(&ControlPointIndex, sizeof(uint32_t), 1, file_bin); // ControlPointID
    float Spot_X = (float)plan->fields[0].ControlPoints[0].spots[0].Spot_X;
    fwrite(&Spot_X, sizeof(float), 1, file_bin); // Spot_X
    float Spot_Y = (float)plan->fields[0].ControlPoints[0].spots[0].Spot_Y;
    fwrite(&Spot_Y, sizeof(float), 1, file_bin); // Spot_Y
  }

  index = 0;
  float value;

  for(i=1; i<=scoring->GridSize[2]; i++){
    for(j=1; j<=scoring->GridSize[1]; j++){
      for(k=1; k<=scoring->GridSize[0]; k++){
        if(data[index] > threshold){
	  fwrite(&index, sizeof(uint32_t), 1, file_bin); // 1D-index
	  value = (float)data[index];
	  fwrite(&value, sizeof(float), 1, file_bin); 	 // voxel value
	}
        index++;
      }
    }
  }
  
  fclose(file_bin);
*/



// Continuous sparse format:
  fwrite(&NbrSelectedVoxel, sizeof(uint32_t), 1, file_bin); // Number of nonzero voxels

  if(config->Beamlet_Mode == 1){
    uint32_t FieldID = (uint32_t)plan->fields[0].FieldID;
    fwrite(&FieldID, sizeof(uint32_t), 1, file_bin); // FieldID
    uint32_t ControlPointIndex = (uint32_t)plan->fields[0].ControlPoints[0].ControlPointIndex;
    fwrite(&ControlPointIndex, sizeof(uint32_t), 1, file_bin); // ControlPointID
    float Spot_X = (float)plan->fields[0].ControlPoints[0].spots[0].Spot_X;
    fwrite(&Spot_X, sizeof(float), 1, file_bin); // Spot_X
    float Spot_Y = (float)plan->fields[0].ControlPoints[0].spots[0].Spot_Y;
    fwrite(&Spot_Y, sizeof(float), 1, file_bin); // Spot_Y
  }

  index = 0;
  float *value_array = (float*)malloc(scoring->GridSize[0]*scoring->GridSize[1]*scoring->GridSize[2] * sizeof(float));
  uint32_t FirstIndex, NumContinuousValues = 0;

  for(i=1; i<=scoring->GridSize[2]; i++){
    for(j=1; j<=scoring->GridSize[1]; j++){
      for(k=1; k<=scoring->GridSize[0]; k++){
        if(data[index] > threshold){
	  value_array[NumContinuousValues] = (float)data[index];
	  if(NumContinuousValues == 0) FirstIndex = index;
	  NumContinuousValues += 1;
	}
	else if(NumContinuousValues != 0){
	  fwrite(&NumContinuousValues, sizeof(uint32_t), 1, file_bin); // Number of continuous non-zero voxels
	  fwrite(&FirstIndex, sizeof(uint32_t), 1, file_bin); // First 1D-index of the list of continuous voxels
	  fwrite(value_array, sizeof(float)*NumContinuousValues, 1, file_bin); 	 // voxel values
	  NumContinuousValues = 0;
	}
        index++;
      }
    }
  }

  if(NumContinuousValues != 0){
	  fwrite(&NumContinuousValues, sizeof(uint32_t), 1, file_bin); // Number of continuous non-zero voxels
	  fwrite(&FirstIndex, sizeof(uint32_t), 1, file_bin); // First 1D-index of the list of continuous voxels
	  fwrite(value_array, sizeof(float)*NumContinuousValues, 1, file_bin); 	 // voxel values
  }

  free(value_array);

  int Written = Close_output_file(file_bin, file_bin_path);
  if(Started != NULL && Written == 0) Started->Failed = 0;

  return;  
}


VAR_DATA *import_Sparse_image(char *file_name, int *GridSize, VAR_DATA *VoxelLength, VAR_DATA *Origin){


  // Read Header data
  DATA_Sparse_Header Header = Read_Sparse_Header(file_name);

  if(Header.SimulationTimestamp == 0){
    printf("\n Error: the sparse header \"%s\" is not valid, or has no SimulationDate.\n\n", file_name);
    return NULL;
  }

  if(Header.Beamlet_mode != 0){
    printf("Error: Unable to import Sparse file \"%s\" in Beamlet mode.\n", file_name);
    return NULL;
  }
  if(Header.ImageSize[0] <= 0 || Header.ImageSize[1] <= 0 || Header.ImageSize[2] <= 0){
    printf("\n Error: the three ImageSize values must > 0 in \"%s\".\n\n", file_name);
    return NULL;
  }
  // The engine counts voxels with int. In double, the product itself can't overflow.
  if((double)Header.ImageSize[0] * Header.ImageSize[1] * Header.ImageSize[2] > INT_MAX){
    printf("\n Error: the image is too large in \"%s\".\n\n", file_name);
    return NULL;
  }
  if(Header.VoxelSpacing[0] <= 0.0 || Header.VoxelSpacing[1] <= 0.0 || Header.VoxelSpacing[2] <= 0.0){
    printf("\n Error: the three VoxelSpacing values must > 0.0 in \"%s\".\n\n", file_name);
    return NULL;
  }
  if(strcmp(Header.BinaryFile, "") == 0){
    printf("\n Error: BinaryFile is not defined in \"%s\".\n\n", file_name);
    return NULL;
  }

  
  // Read binary data
  char file_path_bin[PATH_SIZE];
  char file_path[PATH_SIZE];

  char *path_ptr = strrchr(file_name, '/');
  if(path_ptr==NULL) strcpy(file_path, "./");
  else{
    strncpy(file_path, file_name, strlen(file_name)-strlen(path_ptr)+1);
    file_path[strlen(file_name)-strlen(path_ptr)+1] = '\0';
  }
  
  strcpy(file_path_bin, file_path);
  strcat(file_path_bin, Header.BinaryFile);

  FILE *fid = fopen(file_path_bin,"rb");
  if(fid == NULL){
	printf("Error: Unable to open \"%s\".\n", file_path_bin);
	return NULL;
  }

  uint32_t NonZeroVoxels, NbrContinuousValues, FirstIndex;
  uint64_t ReadVoxels = 0;	// 64 bits: sums of two uint32_t can't overflow
  uint32_t NbrVoxels = Header.ImageSize[0]*Header.ImageSize[1]*Header.ImageSize[2];

  if(fread(&NonZeroVoxels, sizeof(uint32_t), 1, fid) != 1){
	printf("Error: \"%s\" ends before its number of non-zero values.\n", file_path_bin);
	fclose(fid);
	return NULL;
  }
  if(NonZeroVoxels > NbrVoxels){
	printf("Error: Number of non-zero values must be lower than number of voxels in \"%s\".\n", file_path_bin);
	fclose(fid);
	return NULL;
  }

  VAR_DATA *data = (VAR_DATA*)calloc(NbrVoxels, sizeof(VAR_DATA));
  if(data == NULL){
	printf("Error: not enough memory for the image \"%s\".\n", file_path_bin);
	fclose(fid);
	return NULL;
  }

  // An image without non-zero values has no block at all.
  while(ReadVoxels < NonZeroVoxels){
    if(fread(&NbrContinuousValues, sizeof(uint32_t), 1, fid) != 1 || fread(&FirstIndex, sizeof(uint32_t), 1, fid) != 1){
	printf("Error: \"%s\" ends after %llu of its %u non-zero values.\n", file_path_bin, (unsigned long long)ReadVoxels, NonZeroVoxels);
	fclose(fid);
	free(data);
	return NULL;
    }

    if((uint64_t)FirstIndex + NbrContinuousValues > NbrVoxels){
	printf("Error: Exceeds the maximum index in \"%s\".\n", file_path_bin);
	fclose(fid);
	free(data);
	return NULL;
    }

    if(fread(&data[FirstIndex], sizeof(float), NbrContinuousValues, fid) != NbrContinuousValues){
	printf("Error: \"%s\" ends inside a block of %u values, after %llu of its %u non-zero values.\n", file_path_bin, NbrContinuousValues, (unsigned long long)ReadVoxels, NonZeroVoxels);
	fclose(fid);
	free(data);
	return NULL;
    }
    ReadVoxels += NbrContinuousValues;
  }

  if(ReadVoxels != NonZeroVoxels || fgetc(fid) != EOF){
	printf("Error: \"%s\" has more data than its %u non-zero values.\n", file_path_bin, NonZeroVoxels);
	fclose(fid);
	free(data);
	return NULL;
  }

  fclose(fid);

  GridSize[0] = Header.ImageSize[0];
  GridSize[1] = Header.ImageSize[1];
  GridSize[2] = Header.ImageSize[2];
  
  VoxelLength[0] = (VAR_DATA)Header.VoxelSpacing[0]/10;
  VoxelLength[1] = (VAR_DATA)Header.VoxelSpacing[1]/10;
  VoxelLength[2] = (VAR_DATA)Header.VoxelSpacing[2]/10;
  
  Origin[0] = (VAR_DATA)Header.Offset[0]/10;
  Origin[1] = (VAR_DATA)Header.Offset[1]/10;
  Origin[2] = (VAR_DATA)Header.Offset[2]/10;

  return data;
}


DATA_Sparse_Header Read_Sparse_Header(char *file_name){

  DATA_Sparse_Header Header = Init_Sparse_Header();

  char read[500], *read_token;

  FILE *file = fopen(file_name,"r");
  if(file == NULL){
	printf("Error: Unable to open \"%s\".\n", file_name);
	return Init_Sparse_Header();
  }


  while (fgets(read, 500, file) != NULL){

    // on ignore les commentaires
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t=\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "SimulationDate") == 0){
	time_t timestamp = time(NULL);
	struct tm *tmp = localtime(&timestamp);
	struct tm date;
	read_token = strtok(NULL, " \t=\r\n/:");
	if(!isUnsignedInt(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for SimulationDate in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
	date.tm_year = atoi(read_token) - 1900;
	read_token = strtok(NULL, " \t=\r\n/:");
	if(!isUnsignedInt(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for SimulationDate in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
	date.tm_mon = atoi(read_token) - 1;
	read_token = strtok(NULL, " \t=\r\n/:");
	if(!isUnsignedInt(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for SimulationDate in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
	date.tm_mday = atoi(read_token);
	read_token = strtok(NULL, " \t=\r\n/:");
	if(!isUnsignedInt(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for SimulationDate in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
	date.tm_hour = atoi(read_token);
	read_token = strtok(NULL, " \t=\r\n/:");
	if(!isUnsignedInt(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for SimulationDate in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
	date.tm_min = atoi(read_token);
	read_token = strtok(NULL, " \t=\r\n/:");
	if(!isUnsignedInt(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for SimulationDate in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
	date.tm_sec = atoi(read_token);
	date.tm_isdst = tmp->tm_isdst;
	Header.SimulationTimestamp = mktime(&date);
    }

    else if(strcmp(read_token, "PlanName") == 0){
	read_token = strtok(NULL, " \t=\r\n");
	if(read_token != NULL) snprintf(Header.PlanName, sizeof(Header.PlanName), "%s", read_token);	// a header cut off after the tag has no value. A long name is cut, as in the plan
    }

    else if(strcmp(read_token, "ImageSize") == 0){
	read_token = strtok(NULL, " \t=\r\n");
	if(!isUnsignedInt(read_token) || atoi(read_token) == 0){
	    printf("\n Error: \"%s\" is not a valid value for ImageSize in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
        Header.ImageSize[0] = atoi(read_token);
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedInt(read_token) || atoi(read_token) == 0){
	    printf("\n Error: \"%s\" is not a valid value for ImageSize in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.ImageSize[1] = atoi(read_token);
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedInt(read_token) || atoi(read_token) == 0){
	    printf("\n Error: \"%s\" is not a valid value for ImageSize in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.ImageSize[2] = atoi(read_token);
    }

    else if(strcmp(read_token, "VoxelSpacing") == 0){
	read_token = strtok(NULL, " \t=\r\n");
	if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for VoxelSpacing in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.VoxelSpacing[0] = atof(read_token);
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for VoxelSpacing in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.VoxelSpacing[1] = atof(read_token);
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for VoxelSpacing in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.VoxelSpacing[2] = atof(read_token);
    }

    else if(strcmp(read_token, "Offset") == 0){
	read_token = strtok(NULL, " \t=\r\n");
	if(!isFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for Offset in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.Offset[0] = atof(read_token);
	read_token = strtok(NULL, " \t\r\n");
	if(!isFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for Offset in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.Offset[1] = atof(read_token);
	read_token = strtok(NULL, " \t\r\n");
	if(!isFloat(read_token)){
	    printf("\n Error: \"%s\" is not a valid value for Offset in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
	}
	Header.Offset[2] = atof(read_token);
    }

    else if(strcmp(read_token, "BinaryFile") == 0){
	read_token = strtok(NULL, " \t=\r\n");
	if(read_token != NULL) strcpy(Header.BinaryFile, read_token);	// a header cut off after the tag has no value
    }

    else if(strcmp(read_token, "SimulationMode") == 0){
	read_token = strtok(NULL, " \t=\r\n");
	if(read_token != NULL && strcmp(read_token, "Beamlet") == 0) Header.Beamlet_mode = 1;
    }

    else if(strcmp(read_token, "NbrSpots") == 0){
	read_token = strtok(NULL, " \t=\r\n");
	if(!isUnsignedInt(read_token) || atoi(read_token) == 0){
	    printf("\n Error: \"%s\" is not a valid value for NbrSpots in \"%s\"\n\n", read_token, file_name);
	    return Init_Sparse_Header();
        }
        Header.NbrSpots = atoi(read_token);
    }

  }

  fclose(file);

  //Display_Sparse_Header(&Header);

  return Header;
}


void Display_Sparse_Header(DATA_Sparse_Header *Header){

  printf("\n");
  printf("SimulationTimestamp = %d\n", (int)Header->SimulationTimestamp);	
  printf("PlanName = %s\n", Header->PlanName);
  printf("Image Size = %d %d %d\n", Header->ImageSize[0], Header->ImageSize[1], Header->ImageSize[2]);
  printf("Voxel Size = %f %f %f\n", Header->VoxelSpacing[0], Header->VoxelSpacing[1], Header->VoxelSpacing[2]);	
  printf("BinaryFile = %s\n", Header->BinaryFile);
  printf("\n");

  return;

}


DATA_Sparse_Header Init_Sparse_Header(){

  DATA_Sparse_Header Header;
  Header.SimulationTimestamp = 0;
  strcpy(Header.PlanName, "");	
  Header.ImageSize[0] = 0;	
  Header.ImageSize[1] = 0;	
  Header.ImageSize[2] = 0;
  Header.VoxelSpacing[0] = 1.0;
  Header.VoxelSpacing[1] = 1.0;
  Header.VoxelSpacing[2] = 1.0;
  strcpy(Header.BinaryFile, "");
  Header.Beamlet_mode = 0;
  Header.NbrSpots = 0;

  return Header;
}


int Merge_Sparse_Files(char *InputPath, char *FileName, int NbrDirectories, char *OutputFile){

  char file_header_path[PATH_SIZE];
  char file_bin_path[PATH_SIZE];
  char out_header_path[PATH_SIZE];
  char out_bin_path[PATH_SIZE];

  char *file_extension = strrchr(FileName, '.');
  if(file_extension==NULL || strcmp(file_extension, ".txt")!=0){
    strcpy(file_bin_path, FileName);
    strcat(file_bin_path, ".bin");
    strcpy(file_header_path, FileName);
    strcat(file_header_path, ".txt");
  }
  else{
    strncpy(file_bin_path, FileName, strlen(FileName)-4);
    file_bin_path[strlen(FileName)-4] = '\0';
    strcpy(file_header_path, file_bin_path);
    strcat(file_bin_path, ".bin");
    strcat(file_header_path, ".txt");
  }

  file_extension = strrchr(OutputFile, '.');
  if(file_extension==NULL || strcmp(file_extension, ".txt")!=0){
    strcpy(out_bin_path, OutputFile);
    strcat(out_bin_path, ".bin");
    strcpy(out_header_path, OutputFile);
    strcat(out_header_path, ".txt");
  }
  else{
    strncpy(out_bin_path, OutputFile, strlen(OutputFile)-4);
    out_bin_path[strlen(OutputFile)-4] = '\0';
    strcpy(out_header_path, out_bin_path);
    strcat(out_bin_path, ".bin");
    strcat(out_header_path, ".txt");
  }
  
  // The binary files first, then the header: without all of the data there must be no header to read them with.
  char from[PATH_SIZE];
  int i, Failed = 0;

  FILE *fd_to = Open_output_file(out_bin_path, "wb");
  if(fd_to == NULL) return -1;

  for(i=0; i<NbrDirectories && Failed == 0; i++){
    sprintf(from, "%s%d/%s", InputPath, i+1, file_bin_path);
    if(Append_file(fd_to, from) != 0) Failed = 1;
    // Each file is removed once it is copied, or the disk would need room for all of them twice. fflush: a full disk shows
    // here, not after the only copy is gone.
    else if(fflush(fd_to) != 0) Failed = 1;
    else remove(from);
  }
  if(Close_output_file(fd_to, out_bin_path) != 0) return -1;
  if(Failed){
    Report_output_failure(out_bin_path, "a temporary file could not be read");
    return -1;
  }

  fd_to = Open_output_file(out_header_path, "wb");
  if(fd_to == NULL) return -1;
  sprintf(from, "%s1/%s", InputPath, file_header_path);
  Failed = Append_file(fd_to, from);
  if(Close_output_file(fd_to, out_header_path) != 0) return -1;
  if(Failed){
    Report_output_failure(out_header_path, "a temporary file could not be read");
    return -1;
  }

  for(i=0; i<NbrDirectories; i++){
    sprintf(from, "%s%d/%s", InputPath, i+1, file_header_path);
    remove(from);
  }

  return 0;
}


#ifdef _WIN32
// Windows counterpart of the nftw walk below: delete the contents depth-first, then the folder.
// A reparse point (symbolic link or junction) is removed itself and never followed, as FTW_PHYS does.
static void remove_tree_win(const char *dir){
  char pattern[PATH_SIZE + 3], entry[PATH_SIZE];
  WIN32_FIND_DATAA fd;
  if(snprintf(pattern, sizeof pattern, "%s\\*", dir) >= (int)sizeof pattern) return;
  HANDLE h = FindFirstFileA(pattern, &fd);
  if(h != INVALID_HANDLE_VALUE){
    do{
      if(strcmp(fd.cFileName, ".") == 0 || strcmp(fd.cFileName, "..") == 0) continue;
      if(snprintf(entry, sizeof entry, "%s\\%s", dir, fd.cFileName) >= (int)sizeof entry){
        printf("\nWarning: temporary file path too long, not removed: %s\\%s \n", dir, fd.cFileName);
        continue;
      }
      if(fd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY){
        if(!(fd.dwFileAttributes & FILE_ATTRIBUTE_REPARSE_POINT)) remove_tree_win(entry);
        if(!RemoveDirectoryA(entry)) printf("\nWarning: unable to remove temporary folder %s \n", entry);
      }
      else if(!DeleteFileA(entry)) printf("\nWarning: unable to remove temporary file %s \n", entry);
    } while(FindNextFileA(h, &fd));
    FindClose(h);
  }
}
#else
// nftw callback: remove each entry after its contents (FTW_DEPTH). Symbolic links are removed
// themselves, never followed (FTW_PHYS), as with `rm -r`.
static int remove_tree_entry(const char *fpath, const struct stat *sb, int typeflag, struct FTW *ftwbuf){
  (void)sb; (void)typeflag; (void)ftwbuf;
  if(remove(fpath) != 0) printf("\nWarning: unable to remove temporary file %s \n", fpath);
  return 0;
}
#endif

// Deletes the per-beamlet temporary folders InputPath1 .. InputPathN. The path comes from the
// config, so it is never passed through a shell (issue #12).
int Remove_temporary_folders(char *InputPath, int NbrDirectories){
  char path[PATH_SIZE];
  int i;
  for(i=0; i<NbrDirectories; i++){
    int len = snprintf(path, sizeof path, "%s%d", InputPath, i+1);
    if(len < 0 || len >= (int)sizeof path){
      printf("\nWarning: temporary folder path too long, not removed: %s%d \n", InputPath, i+1);
      continue;
    }
#ifdef _WIN32
    DWORD attr = GetFileAttributesA(path);
    if(attr == INVALID_FILE_ATTRIBUTES){
      DWORD err = GetLastError();
      // Only "not there" is silent, as ENOENT is below; any other failure is reported.
      if(err != ERROR_FILE_NOT_FOUND && err != ERROR_PATH_NOT_FOUND)
        printf("\nWarning: unable to remove temporary folder %s (error %lu) \n", path, (unsigned long)err);
      continue;
    }
    if(!(attr & FILE_ATTRIBUTE_DIRECTORY)){  // a plain file: removed, as nftw does
      if(!DeleteFileA(path)) printf("\nWarning: unable to remove temporary file %s \n", path);
      continue;
    }
    if(!(attr & FILE_ATTRIBUTE_REPARSE_POINT)) remove_tree_win(path);
    if(!RemoveDirectoryA(path)) printf("\nWarning: unable to remove temporary folder %s \n", path);
#else
    if(nftw(path, remove_tree_entry, 16, FTW_DEPTH | FTW_PHYS) != 0 && errno != ENOENT)
      printf("\nWarning: unable to remove temporary folder %s \n", path);
#endif
  }
  return 0;
}



