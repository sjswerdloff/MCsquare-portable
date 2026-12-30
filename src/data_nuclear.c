/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/data_nuclear.h"

// A nuclear data file that is damaged or cut short must end the run. The tables behind it would be read all the same, and
// the dose would be wrong without a word (issue #193). The three readers below check the values as they read them. When
// the file is read, Check_... makes sure that nothing is missing. MISSING marks what the file has not given yet.
#define MISSING -1.0

static int Nuclear_data_error(const char *problem, const char *file_name, double Energy){
  printf("\n\n Error: %s in \"%s\" for Energy = %f. The file is damaged or incomplete.\n\n", problem, file_name, Energy);
  return -1;
}


// The energies must rise, and go on to Last_needed: above its last energy, a table is used as if it went on.
static int Check_energies(const VAR_DATA *Energy_List, int Nbr_Energy, double Last_needed, const char *file_name){
  int i;
  if(Nbr_Energy < 2) return Nuclear_data_error("fewer than two energies", file_name, (Nbr_Energy == 1) ? Energy_List[0] : 0.0);
  for(i=1; i<Nbr_Energy; i++){
    if(!(Energy_List[i] > Energy_List[i-1])) return Nuclear_data_error("the energy is not higher than the one before it", file_name, Energy_List[i]);
  }
  if(Energy_List[Nbr_Energy-1] < Last_needed){
    printf("\n\n Error: the data in \"%s\" end at %f MeV, but they are needed up to %f MeV. The file is damaged or incomplete.\n\n", file_name, Energy_List[Nbr_Energy-1], Last_needed);
    return -1;
  }
  return 0;
}


static int Check_elastic(const Materials *material, const char *file_name){
  int i;
  // The shipped data of copper end at 150 MeV, those of every other element at 250 MeV (issue #165).
  double Last_needed = (strcmp(material->Name, "copper") == 0) ? 150.0 : NUCLEAR_MAX_MEV;
  if(Check_energies(material->Elastic_Energy_List, material->Nbr_Elastic_Energy, Last_needed, file_name) != 0) return -1;
  for(i=0; i<material->Nbr_Elastic_Energy; i++){
    if(material->Nuclear_Elastic[i].Cross_section < 0) return Nuclear_data_error("no Cross_section", file_name, material->Elastic_Energy_List[i]);
    if(material->Nuclear_Elastic[i].Diff_Cross_section[35] <= 0) return Nuclear_data_error("no Differential_cross_section", file_name, material->Elastic_Energy_List[i]);
  }
  return 0;
}


// One kind of secondary particle at one energy. Without a table and without a multiplicity, none is produced.
static int Check_secondary(VAR_DATA *Multiplicity, int Nbr_data, int Nbr_data_before, const char *file_name, double Energy){
  if(*Multiplicity == MISSING){
    if(Nbr_data > 0) return Nuclear_data_error("a Differential_cross_section without its Multiplicity", file_name, Energy);
    *Multiplicity = 0;
  }
  if(*Multiplicity > 0 && Nbr_data == 0) return Nuclear_data_error("a Multiplicity without its Differential_cross_section", file_name, Energy);
  // The sampling goes through the tables of two energies side by side.
  if(Nbr_data > 0 && Nbr_data_before > 0 && Nbr_data != Nbr_data_before) return Nuclear_data_error("a Differential_cross_section with another number of rows than at the energy before it", file_name, Energy);
  return 0;
}


static int Check_inelastic(Materials *material, const char *file_name){
  int i;
  if(Check_energies(material->Inelastic_Energy_List, material->Nbr_Inelastic_Energy, NUCLEAR_MAX_MEV, file_name) != 0) return -1;
  for(i=0; i<material->Nbr_Inelastic_Energy; i++){
    DATA_Nuclear_Inelastic *data = &material->Nuclear_Inelastic[i];
    DATA_Nuclear_Inelastic *before = (i > 0) ? data-1 : data;
    double Energy = material->Inelastic_Energy_List[i];
    if(data->Cross_section < 0) return Nuclear_data_error("no Cross_section", file_name, Energy);
    if(data->Energy_fraction_recoils == MISSING) return Nuclear_data_error("no Energy_fraction_recoils", file_name, Energy);
    if(Check_secondary(&data->Proton_Mult, data->P_Nbr_data, before->P_Nbr_data, file_name, Energy) != 0) return -1;
    if(Check_secondary(&data->Alpha_Mult, data->A_Nbr_data, before->A_Nbr_data, file_name, Energy) != 0) return -1;
    if(Check_secondary(&data->Deuteron_Mult, data->D_Nbr_data, before->D_Nbr_data, file_name, Energy) != 0) return -1;
  }
  return 0;
}


static int Check_prompt_gammas(const Materials *material, const char *file_name){
  int i;
  if(Check_energies(material->PG_Energy_List, material->Nbr_PG_Energy, NUCLEAR_MAX_MEV, file_name) != 0) return -1;
  for(i=0; i<material->Nbr_PG_Energy; i++){
    if(material->PG_data[i].Multiplicity == MISSING) return Nuclear_data_error("no Multiplicity", file_name, material->PG_Energy_List[i]);
    if(material->PG_data[i].Nbr_data == 0) return Nuclear_data_error("no Differential_cross_section", file_name, material->PG_Energy_List[i]);
  }
  return 0;
}


int Init_Nuclear_Data(Materials *material, int Nbr_Materials, DATA_config *config){

  int i, j, fail;

  for(i=0; i<Nbr_Materials; i++){
    if(material[i].Nuclear_data_type == Mixture){
      for(j=0; j < material[i].NbrComponents; j++){
        if(material[material[i].Mixture_Components_label[j]].Nuclear_data_type != Proton_Proton && material[material[i].Mixture_Components_label[j]].Nuclear_data_type != ICRU){
          printf("\n Error: The Nuclear_Data value for material %s must be \"ICRU\" or \"proton-proton\" because it is used in Mixture %s.\n\n", material[material[i].Mixture_Components_label[j]].Name, material[i].Name);
	  return -1;
        }
      }
    }

    else if(material[i].Nuclear_data_type == ICRU){

      fail = read_Nuclear_Elastic_ICRU(&material[i], config);
      if(fail != 0) return -1;

      fail = read_Nuclear_Inelastic_ICRU(&material[i], config);
      if(fail != 0) return -1;

  if(config->Score_PromptGammas == 1){
      fail = read_PromptGamma_ICRU(&material[i], config);
      if(fail != 0) return -1;
  }

    }
  }

  Interp_Nuclear_Cross_section(material, Nbr_Materials);

  return 0;

}



int read_Nuclear_Elastic_ICRU(Materials *material, DATA_config *config){
  FILE *file = NULL;
  char read[500], file_name[PATH_SIZE], *read_token;
  int i, Nbr_Energy = 0;

  strcpy(file_name, config->Materials_Dir);
  strcat(file_name, material->Name);
  strcat(file_name, "/ICRU_Nuclear_elastic.dat");
  file = fopen(file_name, "r");

  if(file == NULL){
    printf("\n\n ERROR: File \"%s\" is missing! \n\n", file_name);
    return -1;
  }

  // Count the number of Energy in the file
  while (fgets(read, 500, file) != NULL){
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "Energy") == 0){
      Nbr_Energy++;
    }
  }

  material->Nbr_Elastic_Energy = Nbr_Energy;

  material->Nuclear_Elastic = (DATA_Nuclear_Elastic*) calloc(Nbr_Energy, sizeof(DATA_Nuclear_Elastic));
  material->Elastic_Energy_List = (VAR_DATA*) malloc(Nbr_Energy * sizeof(VAR_DATA));

  // Go to the beginning of the file
  rewind(file);
  Nbr_Energy = 0;

  // Data Processing
  while (fgets(read, 500, file) != NULL){
    // on ignore les commentaires
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "Energy") == 0){
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
	printf("\n\n Error: \"%s\" is not a valid value for Energy in \"%s\"\n\n", Shown(read_token), file_name);
	fclose(file);
	return -1;
      }
      Nbr_Energy++;
      material->Elastic_Energy_List[Nbr_Energy-1] = atof(read_token);
      material->Nuclear_Elastic[Nbr_Energy-1].Cross_section = MISSING;
    }

    else if(strcmp(read_token, "Cross_section") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Cross_section\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
	printf("\n\n Error: \"%s\" is not a valid value for Cross_section in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Elastic_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
      if(material->Nuclear_Elastic[Nbr_Energy-1].Cross_section != MISSING){
	fclose(file);
	return Nuclear_data_error("a second Cross_section", file_name, material->Elastic_Energy_List[Nbr_Energy-1]);
      }
      material->Nuclear_Elastic[Nbr_Energy-1].Cross_section = N_AVO * atof(read_token) * 1e-24 / material->A ;
    }

    else if(strcmp(read_token, "Differential_cross_section") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Differential_cross_section\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }
      if(material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[35] > 0){
	fclose(file);
	return Nuclear_data_error("a second Differential_cross_section", file_name, material->Elastic_Energy_List[Nbr_Energy-1]);
      }
      i = 0;
      while (i < 36 && fgets(read, 500, file) != NULL){
	// on ignore les commentaires
    	if(read[0] == '#') continue;
    	strtok(read, "#");
    	read_token = strtok(read, " \t\r\n");
    	if(read_token == NULL) continue;

	if(!isUnsignedFloat(read_token) || atof(read_token) != (i+1)*5.0){
	  printf("\n\n Error: \"%s\" is not a valid angle for Differential_cross_section in \"%s\" for Energy = %f\n", Shown(read_token), file_name, material->Elastic_Energy_List[Nbr_Energy-1]);
	  printf("The angle must be a multible of 5 between 5 and 180 degrees\n\n");
	  fclose(file);
	  return -1;
	}
	
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid value for Differential_cross_section in \"%s\" for Energy = %f & Angle = %f\n\n", Shown(read_token), file_name, material->Elastic_Energy_List[Nbr_Energy-1], (i+1)*5.0);
	  fclose(file);
	  return -1;
        }
	if(i == 0) material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[i] = atof(read_token) * (SolidAngle(7.5) - SolidAngle(5));
	else if(i > 0 && i < 35) material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[i] = material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[i-1] + atof(read_token) * (SolidAngle((i+1)*5 + 2.5) - SolidAngle((i+1)*5 - 2.5));
	else if(i == 35) material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[i] = material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[i-1] + atof(read_token) * (4*M_PI - SolidAngle(177.5));
	i++;
      }
      
      if(i < 36 || material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[35] <= 0){
	fclose(file);
	return Nuclear_data_error((i < 36) ? "fewer than 36 angles" : "a Differential_cross_section of zero", file_name, material->Elastic_Energy_List[Nbr_Energy-1]);
      }

      // Normalisation de la fonction de probabilité cumulative
      for(i=0; i<36; i++){
	material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[i] = material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[i] / material->Nuclear_Elastic[Nbr_Energy-1].Diff_Cross_section[35];
      }
    }

    else{
      printf("\n\n Error: \"%s\" is not expected in \"%s\" after Energy = %f. The file is damaged or incomplete.\n\n", Shown(read_token), file_name, (Nbr_Energy > 0) ? material->Elastic_Energy_List[Nbr_Energy-1] : 0.0);
      fclose(file);
      return -1;
    }
  }
  
  fclose(file);
  return Check_elastic(material, file_name);
}




int read_Nuclear_Inelastic_ICRU(Materials *material, DATA_config *config){

  static const double ICRU_angles[13] = { 0, 10, 20, 30, 40, 50, 60, 70, 90, 110, 130, 150, 180 };

  FILE *file = NULL;
  char read[500], file_name[PATH_SIZE], *read_token, secondary[25];
  int Nbr_Energy = 0, Nbr_rows, i, j;
  VAR_DATA *pt_Energy, *pt_cross_section, *pt_diff_cross_section;

  strcpy(file_name, config->Materials_Dir);
  strcat(file_name, material->Name);
  strcat(file_name, "/ICRU_Nuclear_inelastic.dat");
  file = fopen(file_name, "r");

  if(file == NULL){
    printf("\n\n ERROR: File \"%s\" is missing! \n\n", file_name);
    return -1;
  }

  // Count the number of Energy in the file
  while (fgets(read, 500, file) != NULL){
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "Energy") == 0){
      Nbr_Energy++;
    }
  }

  material->Nbr_Inelastic_Energy = Nbr_Energy;

  // Zeroed: when the file is refused halfway, the rows not read yet are freed as empty ones (issue #191).
  material->Nuclear_Inelastic = (DATA_Nuclear_Inelastic*) calloc(Nbr_Energy, sizeof(DATA_Nuclear_Inelastic));
  material->Inelastic_Energy_List = (VAR_DATA*) malloc(Nbr_Energy * sizeof(VAR_DATA));

  // Go to the beginning of the file
  rewind(file);
  Nbr_Energy = 0;

  while (fgets(read, 500, file) != NULL){
    // on ignore les commentaires
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "Energy") == 0){
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
	printf("\n\n Error: \"%s\" is not a valid value for Energy in \"%s\"\n\n", Shown(read_token), file_name);
	fclose(file);
	return -1;
      }
      Nbr_Energy++;
      material->Inelastic_Energy_List[Nbr_Energy-1] = atof(read_token);

      material->Nuclear_Inelastic[Nbr_Energy-1].P_Nbr_data = 0;
      material->Nuclear_Inelastic[Nbr_Energy-1].Proton_Mult = MISSING;
      material->Nuclear_Inelastic[Nbr_Energy-1].P_Energy_list = NULL;
      material->Nuclear_Inelastic[Nbr_Energy-1].P_D_Cross_section = NULL;
      material->Nuclear_Inelastic[Nbr_Energy-1].P_DD_Cross_section = NULL;

      material->Nuclear_Inelastic[Nbr_Energy-1].A_Nbr_data = 0;
      material->Nuclear_Inelastic[Nbr_Energy-1].Alpha_Mult = MISSING;
      material->Nuclear_Inelastic[Nbr_Energy-1].A_Energy_list = NULL;
      material->Nuclear_Inelastic[Nbr_Energy-1].A_D_Cross_section = NULL;
      material->Nuclear_Inelastic[Nbr_Energy-1].A_DD_Cross_section = NULL;

      material->Nuclear_Inelastic[Nbr_Energy-1].D_Nbr_data = 0;
      material->Nuclear_Inelastic[Nbr_Energy-1].Deuteron_Mult = MISSING;
      material->Nuclear_Inelastic[Nbr_Energy-1].Cross_section = MISSING;
      material->Nuclear_Inelastic[Nbr_Energy-1].Energy_fraction_recoils = MISSING;
      material->Nuclear_Inelastic[Nbr_Energy-1].D_Energy_list = NULL;
      material->Nuclear_Inelastic[Nbr_Energy-1].D_D_Cross_section = NULL;
      material->Nuclear_Inelastic[Nbr_Energy-1].D_DD_Cross_section = NULL;
    }

    else if(strcmp(read_token, "Cross_section") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Cross_section\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
	printf("\n\n Error: \"%s\" is not a valid value for Cross_section in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
      if(material->Nuclear_Inelastic[Nbr_Energy-1].Cross_section != MISSING){
	fclose(file);
	return Nuclear_data_error("a second Cross_section", file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
      }
      material->Nuclear_Inelastic[Nbr_Energy-1].Cross_section = N_AVO * atof(read_token) * 1e-24 / material->A ;
    }

    else if(strcmp(read_token, "Multiplicity") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Multiplicity\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }
      read_token = strtok(NULL, " \t\r\n");
      if(read_token == NULL){
	fclose(file);
	return Nuclear_data_error("a Multiplicity without a particle", file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
      }
      if(strcmp(read_token, "proton") == 0){
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid value for Multiplicity proton in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	  fclose(file);
	  return -1;
        }
	material->Nuclear_Inelastic[Nbr_Energy-1].Proton_Mult = atof(read_token);
      }
      else if(strcmp(read_token, "alpha") == 0){
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid value for Multiplicity alpha in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	  fclose(file);
	  return -1;
        }
	material->Nuclear_Inelastic[Nbr_Energy-1].Alpha_Mult = atof(read_token);
      }
      else if(strcmp(read_token, "deuteron") == 0){
	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid value for Multiplicity deuteron in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	  fclose(file);
	  return -1;
        }
	material->Nuclear_Inelastic[Nbr_Energy-1].Deuteron_Mult = atof(read_token);
      }
      else{
	printf("\n\n Error: \"%s\" is not a valid value for Multiplicity in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
    }

    else if(strcmp(read_token, "Energy_fraction_recoils") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Energy_fraction_recoils\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
	printf("\n\n Error: \"%s\" is not a valid value for Energy_fraction_recoils in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
      material->Nuclear_Inelastic[Nbr_Energy-1].Energy_fraction_recoils = atof(read_token);
    }

    else if(strcmp(read_token, "Differential_cross_section") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Differential_cross_section\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }

      read_token = strtok(NULL, " \t\r\n");
      snprintf(secondary, sizeof(secondary), "%s", Shown(read_token));

      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedInt(read_token) || atoi(read_token) < 1){
	printf("\n\n Error: \"%s\" is not a valid \"Number of rows\" for \"Differential_cross_section\" in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
      Nbr_rows = atoi(read_token);

      if(strcmp(secondary, "proton") == 0){
	if(material->Nuclear_Inelastic[Nbr_Energy-1].P_Nbr_data > 0){
	  fclose(file);
	  return Nuclear_data_error("a second Differential_cross_section of protons", file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	}
	material->Nuclear_Inelastic[Nbr_Energy-1].P_Nbr_data = Nbr_rows;
	material->Nuclear_Inelastic[Nbr_Energy-1].P_Energy_list = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));
	material->Nuclear_Inelastic[Nbr_Energy-1].P_D_Cross_section = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));
	material->Nuclear_Inelastic[Nbr_Energy-1].P_DD_Cross_section = (VAR_DATA*) malloc(Nbr_rows*13 * sizeof(VAR_DATA));

	pt_Energy = material->Nuclear_Inelastic[Nbr_Energy-1].P_Energy_list;
	pt_cross_section = material->Nuclear_Inelastic[Nbr_Energy-1].P_D_Cross_section;
	pt_diff_cross_section = material->Nuclear_Inelastic[Nbr_Energy-1].P_DD_Cross_section;
      }
      else if(strcmp(secondary, "alpha") == 0){
	if(material->Nuclear_Inelastic[Nbr_Energy-1].A_Nbr_data > 0){
	  fclose(file);
	  return Nuclear_data_error("a second Differential_cross_section of alphas", file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	}
	material->Nuclear_Inelastic[Nbr_Energy-1].A_Nbr_data = Nbr_rows;
	material->Nuclear_Inelastic[Nbr_Energy-1].A_Energy_list = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));
	material->Nuclear_Inelastic[Nbr_Energy-1].A_D_Cross_section = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));
	material->Nuclear_Inelastic[Nbr_Energy-1].A_DD_Cross_section = (VAR_DATA*) malloc(Nbr_rows*13 * sizeof(VAR_DATA));

	pt_Energy = material->Nuclear_Inelastic[Nbr_Energy-1].A_Energy_list;
	pt_cross_section = material->Nuclear_Inelastic[Nbr_Energy-1].A_D_Cross_section;
	pt_diff_cross_section = material->Nuclear_Inelastic[Nbr_Energy-1].A_DD_Cross_section;
      }
      else if(strcmp(secondary, "deuteron") == 0){
	if(material->Nuclear_Inelastic[Nbr_Energy-1].D_Nbr_data > 0){
	  fclose(file);
	  return Nuclear_data_error("a second Differential_cross_section of deuterons", file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	}
	material->Nuclear_Inelastic[Nbr_Energy-1].D_Nbr_data = Nbr_rows;
	material->Nuclear_Inelastic[Nbr_Energy-1].D_Energy_list = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));
	material->Nuclear_Inelastic[Nbr_Energy-1].D_D_Cross_section = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));
	material->Nuclear_Inelastic[Nbr_Energy-1].D_DD_Cross_section = (VAR_DATA*) malloc(Nbr_rows*13 * sizeof(VAR_DATA));

	pt_Energy = material->Nuclear_Inelastic[Nbr_Energy-1].D_Energy_list;
	pt_cross_section = material->Nuclear_Inelastic[Nbr_Energy-1].D_D_Cross_section;
	pt_diff_cross_section = material->Nuclear_Inelastic[Nbr_Energy-1].D_DD_Cross_section;
      }
      else{
	printf("\n\n Error: \"%s\" is not a valid value for Differential_cross_section in \"%s\" for Energy = %f\n\n", secondary, file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }

      i = 0;
      while (i < Nbr_rows && fgets(read, 500, file) != NULL){

	// on ignore les commentaires
    	if(read[0] == '#') continue;
    	strtok(read, "#");
    	read_token = strtok(read, " \t\r\n");
    	if(read_token == NULL) continue;
	
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid Energy for the %s Differential cross section in \"%s\" for Energy = %f\n\n", Shown(read_token), secondary, file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	  fclose(file);
	  return -1;
        }
	pt_Energy[i] = atof(read_token);
	if(i > 0 && !(pt_Energy[i] > pt_Energy[i-1])){
	  fclose(file);
	  return Nuclear_data_error("a Differential_cross_section whose energies don't rise", file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	}

	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid value for the %s Integrated Differential cross section in \"%s\" for Energy = %f\n\n", Shown(read_token), secondary, file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	  fclose(file);
	  return -1;
        }
	pt_cross_section[i] = atof(read_token);

	for(j=0; j<13; j++){
	  read_token = strtok(NULL, " \t\r\n");

	  if(!isUnsignedFloat(read_token)){
	    printf("\n\n %d-%d Error: \"%s\" is not a valid value for the %s Differential cross section in \"%s\" for Energy = %f\n\n", i, j, Shown(read_token), secondary, file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
	    fclose(file);
	    return -1;
          }

          if(j == 0) pt_diff_cross_section[i*13+j] = atof(read_token) * SolidAngle(5);
          else if(j == 12) pt_diff_cross_section[i*13+j] = atof(read_token) * (4*M_PI - SolidAngle(165));
          else pt_diff_cross_section[i*13+j] = atof(read_token) * (SolidAngle((ICRU_angles[j]+ICRU_angles[j+1])/2) - SolidAngle((ICRU_angles[j-1]+ICRU_angles[j])/2));

	}
	i++;
      }
      if(i < Nbr_rows){
	fclose(file);
	return Nuclear_data_error("a Differential_cross_section with fewer rows than its heading says", file_name, material->Inelastic_Energy_List[Nbr_Energy-1]);
      }
    }

    else{
      printf("\n\n Error: \"%s\" is not expected in \"%s\" after Energy = %f. The file is damaged or incomplete.\n\n", Shown(read_token), file_name, (Nbr_Energy > 0) ? material->Inelastic_Energy_List[Nbr_Energy-1] : 0.0);
      fclose(file);
      return -1;
    }

  }

  fclose(file);
  return Check_inelastic(material, file_name);
}


int read_PromptGamma_ICRU(Materials *material, DATA_config *config){
  FILE *file = NULL;
  char read[500], file_name[PATH_SIZE], *read_token, secondary[25];
  int i, Nbr_Energy = 0, Nbr_rows;
  VAR_DATA *pt_Energy, *pt_diff_cross_section;

  strcpy(file_name, config->Materials_Dir);
  strcat(file_name, material->Name);
  strcat(file_name, "/ICRU_PromptGamma.dat");
  file = fopen(file_name, "r");

  if(file == NULL){
    printf("\n\n ERROR: File \"%s\" is missing! \n\n", file_name);
    return -1;
  }

  // Count the number of Energy in the file
  while (fgets(read, 500, file) != NULL){
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "Energy") == 0){
      Nbr_Energy++;
    }
  }

  material->Nbr_PG_Energy = Nbr_Energy;

  material->PG_data = (DATA_PG*) calloc(Nbr_Energy, sizeof(DATA_PG));  // zeroed, as in the inelastic reader
  material->PG_Energy_List = (VAR_DATA*) malloc(Nbr_Energy * sizeof(VAR_DATA));

  // Go to the beginning of the file
  rewind(file);
  Nbr_Energy = 0;

  // Data Processing
  while (fgets(read, 500, file) != NULL){
    // on ignore les commentaires
    if(read[0] == '#') continue;
    strtok(read, "#");

    read_token = strtok(read, " \t\r\n");
    if(read_token == NULL) continue;

    if(strcmp(read_token, "Energy") == 0){
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
	printf("\n\n Error: \"%s\" is not a valid value for Energy in \"%s\"\n\n", Shown(read_token), file_name);
	fclose(file);
	return -1;
      }
      Nbr_Energy++;
      material->PG_Energy_List[Nbr_Energy-1] = atof(read_token);
      material->PG_data[Nbr_Energy-1].Multiplicity = MISSING;
      material->PG_data[Nbr_Energy-1].Energy_list = NULL;
      material->PG_data[Nbr_Energy-1].Diff_Cross_section = NULL;
    }

    else if(strcmp(read_token, "Multiplicity") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Multiplicity\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }
      read_token = strtok(NULL, " \t\r\n");
      if(read_token == NULL){
	fclose(file);
	return Nuclear_data_error("a Multiplicity without a particle", file_name, material->PG_Energy_List[Nbr_Energy-1]);
      }
      if(strcmp(read_token, "PromptGamma") != 0){
	printf("\n\n Error: \"%s\" is not a valid secondary particle for Multiplicity in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->PG_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedFloat(read_token)){
	printf("\n\n Error: \"%s\" is not a valid value for Multiplicity in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->PG_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
      material->PG_data[Nbr_Energy-1].Multiplicity = atof(read_token);
    }

    else if(strcmp(read_token, "Differential_cross_section") == 0){
      if(Nbr_Energy == 0){
	printf("\n\n Error: \"Energy\" must be defined before \"Differential_cross_section\" in \"%s\"\n\n", file_name);
	fclose(file);
	return -1;
      }

      read_token = strtok(NULL, " \t\r\n");
      snprintf(secondary, sizeof(secondary), "%s", Shown(read_token));

      read_token = strtok(NULL, " \t\r\n");
      if(!isUnsignedInt(read_token) || atoi(read_token) < 1){
	printf("\n\n Error: \"%s\" is not a valid \"Number of rows\" for \"Differential_cross_section\" in \"%s\" for Energy = %f\n\n", Shown(read_token), file_name, material->PG_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }
      Nbr_rows = atoi(read_token);

      if(strcmp(secondary, "PromptGamma") == 0){
	if(material->PG_data[Nbr_Energy-1].Nbr_data > 0){
	  fclose(file);
	  return Nuclear_data_error("a second Differential_cross_section", file_name, material->PG_Energy_List[Nbr_Energy-1]);
	}
	material->PG_data[Nbr_Energy-1].Nbr_data = Nbr_rows;
	material->PG_data[Nbr_Energy-1].Energy_list = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));
	material->PG_data[Nbr_Energy-1].Diff_Cross_section = (VAR_DATA*) malloc(Nbr_rows * sizeof(VAR_DATA));

	pt_Energy = material->PG_data[Nbr_Energy-1].Energy_list;
	pt_diff_cross_section = material->PG_data[Nbr_Energy-1].Diff_Cross_section;
      }
      else{
	printf("\n\n Error: \"%s\" is not a valid value for Differential_cross_section in \"%s\" for Energy = %f\n\n", secondary, file_name, material->PG_Energy_List[Nbr_Energy-1]);
	fclose(file);
	return -1;
      }

      i = 0;
      while (i < Nbr_rows && fgets(read, 500, file) != NULL){

	// on ignore les commentaires
    	if(read[0] == '#') continue;
    	strtok(read, "#");
    	read_token = strtok(read, " \t\r\n");
    	if(read_token == NULL) continue;
	
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid Energy for the %s Differential cross section in \"%s\" for Energy = %f\n\n", Shown(read_token), secondary, file_name, material->PG_Energy_List[Nbr_Energy-1]);
	  fclose(file);
	  return -1;
        }
	pt_Energy[i] = atof(read_token);
	if(i > 0 && !(pt_Energy[i] > pt_Energy[i-1])){
	  fclose(file);
	  return Nuclear_data_error("a Differential_cross_section whose energies don't rise", file_name, material->PG_Energy_List[Nbr_Energy-1]);
	}

	read_token = strtok(NULL, " \t\r\n");
	if(!isUnsignedFloat(read_token)){
	  printf("\n\n Error: \"%s\" is not a valid value for the %s Integrated Differential cross section in \"%s\" for Energy = %f\n\n", Shown(read_token), secondary, file_name, material->PG_Energy_List[Nbr_Energy-1]);
	  fclose(file);
	  return -1;
        }
	pt_diff_cross_section[i] = atof(read_token);

	i++;
      }
      if(i < Nbr_rows){
	fclose(file);
	return Nuclear_data_error("a Differential_cross_section with fewer rows than its heading says", file_name, material->PG_Energy_List[Nbr_Energy-1]);
      }
    }

    else{
      printf("\n\n Error: \"%s\" is not expected in \"%s\" after Energy = %f. The file is damaged or incomplete.\n\n", Shown(read_token), file_name, (Nbr_Energy > 0) ? material->PG_Energy_List[Nbr_Energy-1] : 0.0);
      fclose(file);
      return -1;
    }
  }
  
  fclose(file);
  return Check_prompt_gammas(material, file_name);
}


// The row of a table's energy list to interpolate from, together with the next one. It is always inside the list:
// 0 at or below the first energy, Nbr_Energy - 2 at or above the last. Every lookup by energy in the nuclear tables
// goes through here, so none reads before the first row or after the last (issue #165). Inside the list it is the
// row Binary_Search gives.
int Nuclear_energy_row(VAR_COMPUTE Energy, VAR_DATA *Energy_List, int Nbr_Energy){
  int index = Binary_Search(Energy, Energy_List, Nbr_Energy);
  if(index > Nbr_Energy - 2) index = Nbr_Energy - 2;
  if(index < 0) index = 0;
  return index;
}


// Elastic cross section of an element (cm2/g) at an energy in MeV, for a mixture's table and for the sampling, which
// must agree.
// Above the element's last energy there are no data. That happens for copper only, whose table ends at 150 MeV while
// interactions go on to 250 MeV. The value there is the straight line through the last two points, as the table has
// always had it, but never below zero: for copper the line reaches zero at 223.7 MeV. This is an approximation, not
// data (validation/copper_elastic/REPORT.md).
VAR_COMPUTE Nuclear_elastic_cross_section(Materials *element, VAR_COMPUTE Energy){
  int index = Nuclear_energy_row(Energy, element->Elastic_Energy_List, element->Nbr_Elastic_Energy);
  VAR_COMPUTE cross_section = Linear_Interpolation(	Energy,
							element->Elastic_Energy_List[index],
							element->Elastic_Energy_List[index+1],
							element->Nuclear_Elastic[index].Cross_section,
							element->Nuclear_Elastic[index+1].Cross_section);
  if(Energy > element->Elastic_Energy_List[element->Nbr_Elastic_Energy-1] && cross_section < 0) cross_section = 0;
  return cross_section;
}


void Interp_Nuclear_Cross_section(Materials *material, int Nbr_Materials){

  // Rows 0 to NUCLEAR_LAST_ROW. The row at 250 MeV was missing, so the data between 249 and 250 MeV could not be
  // read (issue #154).
  int Nbr_bin = NUCLEAR_LAST_ROW + 1;
  VAR_DATA tmp;

  int i, j, k, index, label;
  // From 1: Init_materials gives label 0 water's table, and a table made here for it would be lost (issue #191).
  for(i=1; i<Nbr_Materials; i++){

    material[i].Interp_Total_Nuclear_Cross_Section = (VAR_DATA*) calloc(Nbr_bin, sizeof(VAR_DATA));

    if(material[i].Nuclear_data_type == Proton_Proton){
      for(j=0; j<Nbr_bin; j++){
	if(j*INTERP_BIN < 10.0) material[i].Interp_Total_Nuclear_Cross_Section[j] = 0.0;
	else material[i].Interp_Total_Nuclear_Cross_Section[j] = (0.315*pow((j*INTERP_BIN), -1.126) + 3.78e-6 * (j*INTERP_BIN))/0.1119;
      }
    }

    else if(material[i].Nuclear_data_type == ICRU){
      for(j=0; j<Nbr_bin; j++){

	material[i].Interp_Total_Nuclear_Cross_Section[j] = 0;

        index = Binary_Search((j*INTERP_BIN), material[i].Elastic_Energy_List, material[i].Nbr_Elastic_Energy);
	if(index < 0) index = 0;
	else if(index >= material[i].Nbr_Elastic_Energy-1) index = material[i].Nbr_Elastic_Energy - 2;
	
	tmp = (VAR_DATA)Linear_Interpolation(	(j*INTERP_BIN), 
						material[i].Elastic_Energy_List[index], 
						material[i].Elastic_Energy_List[index+1], 
						material[i].Nuclear_Elastic[index].Cross_section, 
						material[i].Nuclear_Elastic[index+1].Cross_section);

	if(tmp > 0) material[i].Interp_Total_Nuclear_Cross_Section[j] += tmp;

	index = Binary_Search((j*INTERP_BIN), material[i].Inelastic_Energy_List, material[i].Nbr_Inelastic_Energy);
	if(index < 0) index = 0;
	else if(index >= material[i].Nbr_Inelastic_Energy-1) index = material[i].Nbr_Inelastic_Energy - 2;

	tmp = (VAR_DATA)Linear_Interpolation(	(j*INTERP_BIN), 
						material[i].Inelastic_Energy_List[index], 
						material[i].Inelastic_Energy_List[index+1], 
						material[i].Nuclear_Inelastic[index].Cross_section, 
						material[i].Nuclear_Inelastic[index+1].Cross_section);

	material[i].Interp_Total_Nuclear_Cross_Section[j] += tmp;


/*
	if(j*INTERP_BIN <= material[i].Elastic_Energy_List[0] || j*INTERP_BIN <= material[i].Inelastic_Energy_List[0]) material[i].Interp_Total_Nuclear_Cross_Section[j] = 0.0;
        else{
	  index = Binary_Search((j*INTERP_BIN), material[i].Elastic_Energy_List, material[i].Nbr_Elastic_Energy);
	  material[i].Interp_Total_Nuclear_Cross_Section[j] = (VAR_DATA)Linear_Interpolation(	(j*INTERP_BIN), 
											material[i].Elastic_Energy_List[index], 
											material[i].Elastic_Energy_List[index+1], 
											material[i].Nuclear_Elastic[index].Cross_section, 
											material[i].Nuclear_Elastic[index+1].Cross_section);

	  index = Binary_Search((j*INTERP_BIN), material[i].Inelastic_Energy_List, material[i].Nbr_Inelastic_Energy);
	  material[i].Interp_Total_Nuclear_Cross_Section[j] += (VAR_DATA)Linear_Interpolation(	(j*INTERP_BIN), 
											material[i].Inelastic_Energy_List[index], 
											material[i].Inelastic_Energy_List[index+1], 
											material[i].Nuclear_Inelastic[index].Cross_section, 
											material[i].Nuclear_Inelastic[index+1].Cross_section);
	}
*/
      }
    }

    else if(material[i].Nuclear_data_type == Mixture){
      for(j=0; j<Nbr_bin; j++){
        material[i].Interp_Total_Nuclear_Cross_Section[j] = 0.0;

        for(k=0; k < material[i].NbrComponents; k++){
	  label = material[i].Mixture_Components_label[k];
	
	  if(material[label].Nuclear_data_type == Proton_Proton){
	    if(j*INTERP_BIN >= 10.0) 
	      material[i].Interp_Total_Nuclear_Cross_Section[j] += 	material[i].Mixture_Components_fraction[k] 
									* (0.315*pow((j*INTERP_BIN), -1.126) + 3.78e-6 * (j*INTERP_BIN))/0.1119;
	  }

	  else if(material[label].Nuclear_data_type == ICRU){
	    if(j*INTERP_BIN > 7){
	      material[i].Interp_Total_Nuclear_Cross_Section[j] += 	material[i].Mixture_Components_fraction[k] 
									* (VAR_DATA)Nuclear_elastic_cross_section(&material[label], (j*INTERP_BIN));

	      index = Binary_Search((j*INTERP_BIN), material[label].Inelastic_Energy_List, material[label].Nbr_Inelastic_Energy);
	      if(index < 0) index = 0;
	      else if(index >= material[label].Nbr_Inelastic_Energy-1) index = material[label].Nbr_Inelastic_Energy - 2;
	      material[i].Interp_Total_Nuclear_Cross_Section[j] += 	material[i].Mixture_Components_fraction[k]
									* (VAR_DATA)Linear_Interpolation(	(j*INTERP_BIN),
												material[label].Inelastic_Energy_List[index],
												material[label].Inelastic_Energy_List[index+1], 
												material[label].Nuclear_Inelastic[index].Cross_section, 
												material[label].Nuclear_Inelastic[index+1].Cross_section);
	    }
	  }

        }

      }
    }

  }

  return;
}


void Free_DATA_Nuclear_Inelastic(DATA_Nuclear_Inelastic *data, int Nbr_data){
  if (data == NULL) return;

  int i;
  for(i=0; i<Nbr_data; i++){
    if(data[i].P_Energy_list != NULL) free(data[i].P_Energy_list);
    if(data[i].P_D_Cross_section != NULL) free(data[i].P_D_Cross_section);
    if(data[i].P_DD_Cross_section != NULL) free(data[i].P_DD_Cross_section);

    if(data[i].A_Energy_list != NULL) free(data[i].A_Energy_list);
    if(data[i].A_D_Cross_section != NULL) free(data[i].A_D_Cross_section);
    if(data[i].A_DD_Cross_section != NULL) free(data[i].A_DD_Cross_section);

    if(data[i].D_Energy_list != NULL) free(data[i].D_Energy_list);
    if(data[i].D_D_Cross_section != NULL) free(data[i].D_D_Cross_section);
    if(data[i].D_DD_Cross_section != NULL) free(data[i].D_DD_Cross_section);
  }

  free(data);
}


void Free_DATA_PG(DATA_PG *data, int Nbr_data){
  if (data == NULL) return;

  int i;
  for(i=0; i<Nbr_data; i++){
    if(data[i].Energy_list != NULL) free(data[i].Energy_list);
    if(data[i].Diff_Cross_section != NULL) free(data[i].Diff_Cross_section);
  }

  free(data);
}



