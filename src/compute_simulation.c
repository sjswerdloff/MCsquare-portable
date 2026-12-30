/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include "include/compute_simulation.h"
#include "include/compute_LET_accumulation.h"


void Run_simulation(DATA_config *config, Materials *material, DATA_CT *ct, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields){


  
  double time_init, time_MC, time_end;
  time_init = omp_get_wtime();

  char file_path[PATH_SIZE], progress_message[50];

  unsigned long Num_simulated_primaries = 0;
  VAR_SCORING stat_uncertainty = 1.0;
  int Num_batch = MIN_NUM_BATCH;

  time_t time_count;
  time(&time_count);
  struct tm *start_time = localtime(&time_count);
  strftime(progress_message,50,"\nSimulation started (%F %T) \n", start_time);
  Display_simulation_progression(config, progress_message);

  DATA_Scoring Batch_scoring, Tot_scoring;
  Tot_scoring = Init_Scoring(config, ct, 1);

  if(config->Compute_stat_uncertainty == 1 && (config->Simu_4D_Mode == 0 || config->Dose_4D_Accumulation == 0) && config->Fraction_accumulation == 0){
  
    unsigned long Particles_per_batch = (unsigned long)config->Num_Primaries/MIN_NUM_BATCH;

    int batch = 1;
    while(batch<=Num_batch){
      Batch_scoring = Init_Scoring(config, ct, 1);
      Num_simulated_primaries += Simulation_loop(config, material, ct, plan, machine, Fields, &Batch_scoring, Particles_per_batch);
      stat_uncertainty = Process_batch(&Tot_scoring, &Batch_scoring, material, ct, batch, config);
      Free_Scoring(&Batch_scoring);

      if(config->Stat_uncertainty == 0.0){
        if(batch < 5) sprintf(progress_message, " %.1f %% \n", batch*(100.0/MIN_NUM_BATCH));
        else sprintf(progress_message, " %.1f %% (stat uncertainty: %.2f %%) \n", batch*(100.0/MIN_NUM_BATCH), stat_uncertainty*100);  
	    
	Display_simulation_progression(config, progress_message);
      }
      else{
        if(batch < 5) sprintf(progress_message, "batch %d completed \n", batch);
        else sprintf(progress_message, "batch %d completed (stat uncertainty: %.2f %%) \n", batch, stat_uncertainty*100);

	Display_simulation_progression(config, progress_message);
	
	// increase number of particles per batch if progress too slow after 10 batches
	if(batch == 10 && stat_uncertainty*100 > config->Stat_uncertainty*3.5){
	  Particles_per_batch *= 10;
	  batch = 1;
	  Display_simulation_progression(config, "\nThe statistical uncertainty is still very high after 10 batches.\nSum previous batches and continue simulation with 10x more particles per batch.\nbatch 1 completed\n");
	  
	  #pragma omp parallel for
	  for(int j=0; j<Tot_scoring.Nbr_voxels; j++){
	    Tot_scoring.dose_squared[j] = Tot_scoring.dose[j] * Tot_scoring.dose[j];
	  }
	  
	}
	  
        // check stopping criteria
	if(batch == Num_batch && stat_uncertainty*100 > config->Stat_uncertainty){
	  if(config->Max_Num_Primaries != 0 && config->Max_Num_Primaries < ((unsigned long)batch*Particles_per_batch)){
	    Display_simulation_progression(config, "The maximum number of simulated particles has been reached. The simulation is stopped.\n");
	  }
	  else if(config->Max_Simulation_time != 0 && (config->Max_Simulation_time*60) < (omp_get_wtime()-time_init)){
	    Display_simulation_progression(config, "The maximum simulation time has been reached. The simulation is stopped.\n");
	  }
	  else Num_batch++;
	}
      }

      batch++;
    }

  }

  else{  // no uncertainty evaluation (1 batch)

    Num_simulated_primaries += Simulation_loop(config, material, ct, plan, machine, Fields, &Tot_scoring, (unsigned long)config->Num_Primaries);

  }

  PostProcess_Scoring(&Tot_scoring, ct, material, plan->normalization_factor, Num_simulated_primaries, config); // convert energy to dose per proton, etc...
  
  time_MC = omp_get_wtime();

  // Accumulation of multiple 4D phases and fractions (if required):

  int export_results = 0;
  static VAR_SCORING *energy_accumulation = NULL;
  static VAR_SCORING *dose_accumulation = NULL;
  static VAR_SCORING *PG_accumulation = NULL;
  static VAR_SCORING *PG_Spectrum_accumulation = NULL;
  static VAR_SCORING *LET_numerator_sum = NULL;
  static VAR_SCORING *LET_denominator_sum = NULL;
  static VAR_COMPUTE LET_first_weight = 0;
  VAR_COMPUTE *deformed;
  VAR_COMPUTE norm_factor = 1;

  int ii;

  if((config->Simu_4D_Mode == 0 || config->Dose_4D_Accumulation == 0) && config->Fraction_accumulation == 0) export_results = 1;
  else{

    strcpy(config->output_4D_suffix, "");

    if(config->Simu_4D_Mode == 1 && config->Dose_4D_Accumulation == 1) norm_factor /= config->Num_4DCT_phases;
    if(config->Fraction_accumulation == 1) norm_factor /= plan->NumberOfFractions;


    if(config->Energy_ASCII_Output == 1 || config->Energy_MHD_Output == 1 || config->Energy_Sparse_Output == 1){

      if(config->Current_4D_phase == 0 && (config->Current_fraction == 1 || config->Fraction_accumulation == 0)) energy_accumulation = (VAR_SCORING*)calloc(Tot_scoring.Nbr_voxels, sizeof(VAR_SCORING));

      if(config->Simu_4D_Mode == 0){
        for(ii=0; ii<Tot_scoring.Nbr_voxels; ii++) energy_accumulation[ii] += Tot_scoring.energy[ii] * norm_factor;
      }
      else{
        deformed = Image_deformation(Tot_scoring.energy, Tot_scoring.GridSize, Tot_scoring.VoxelLength, Tot_scoring.Origin, Fields->Phase2Ref[config->Current_4D_phase], Fields->GridSize, Fields->Spacing, Fields->Origin);
        for(ii=0; ii<Tot_scoring.Nbr_voxels; ii++) energy_accumulation[ii] += deformed[ii] * norm_factor;
        free(deformed);
      }
      
      if(config->Current_4D_phase == (config->Num_4DCT_phases-1) && config->Current_fraction == plan->NumberOfFractions){
        export_results = 1;
        if(Tot_scoring.energy != NULL) free(Tot_scoring.energy);
        Tot_scoring.energy = energy_accumulation;
      }
    }


    if(config->Compute_DVH == 1 || config->Dose_ASCII_Output == 1 || config->Dose_MHD_Output == 1 || config->Dose_Sparse_Output == 1){

      if(config->Current_4D_phase == 0 && (config->Current_fraction == 1 || config->Fraction_accumulation == 0)) dose_accumulation = (VAR_SCORING*)calloc(Tot_scoring.Nbr_voxels, sizeof(VAR_SCORING));

      if(config->Simu_4D_Mode == 0){
        for(ii=0; ii<Tot_scoring.Nbr_voxels; ii++) dose_accumulation[ii] += Tot_scoring.dose[ii] * norm_factor;
      }
      else{
        deformed = Image_deformation(Tot_scoring.dose, Tot_scoring.GridSize, Tot_scoring.VoxelLength, Tot_scoring.Origin, Fields->Phase2Ref[config->Current_4D_phase], Fields->GridSize, Fields->Spacing, Fields->Origin);
        for(ii=0; ii<Tot_scoring.Nbr_voxels; ii++) dose_accumulation[ii] += deformed[ii] * norm_factor;
        free(deformed);
      }
      
      if(config->Current_4D_phase == (config->Num_4DCT_phases-1) && config->Current_fraction == plan->NumberOfFractions){
        export_results = 1;
        if(Tot_scoring.dose != NULL) free(Tot_scoring.dose);
        Tot_scoring.dose = dose_accumulation;
      }
    }


    if(config->Score_PromptGammas == 1){

      if(config->Current_4D_phase == 0 && (config->Current_fraction == 1 || config->Fraction_accumulation == 0)){
        PG_accumulation = (VAR_SCORING*)calloc(Tot_scoring.Nbr_voxels, sizeof(VAR_SCORING));
        PG_Spectrum_accumulation = (VAR_SCORING*)calloc(config->PG_Spectrum_NumBin, sizeof(VAR_SCORING));
      }

      if(config->Simu_4D_Mode == 0){
        for(ii=0; ii<Tot_scoring.Nbr_voxels; ii++) PG_accumulation[ii] += Tot_scoring.PG_particles[ii] * norm_factor;
      }
      else{
        deformed = Image_deformation(Tot_scoring.PG_particles, Tot_scoring.GridSize, Tot_scoring.VoxelLength, Tot_scoring.Origin, Fields->Phase2Ref[config->Current_4D_phase], Fields->GridSize, Fields->Spacing, Fields->Origin);
        for(ii=0; ii<Tot_scoring.Nbr_voxels; ii++) PG_accumulation[ii] += deformed[ii] * norm_factor;
        free(deformed);
      }

      for(ii=0; ii<config->PG_Spectrum_NumBin; ii++) PG_Spectrum_accumulation[ii] += Tot_scoring.PG_spectrum[ii];
      
      if(config->Current_4D_phase == (config->Num_4DCT_phases-1) && config->Current_fraction == plan->NumberOfFractions){
        export_results = 1;
        if(Tot_scoring.PG_particles != NULL) free(Tot_scoring.PG_particles);
        if(Tot_scoring.PG_spectrum != NULL) free(Tot_scoring.PG_spectrum);
        Tot_scoring.PG_particles = PG_accumulation;
        Tot_scoring.PG_spectrum = PG_Spectrum_accumulation;
      }
    }


    if(config->Score_LET == 1){

      // Dose-averaged over the phases and fractions: sum the numerators and the denominators, divide once at the end.
      // The weight of a run is what its dose is multiplied by, relative to the first run that has a weight: a single
      // phase or fraction then has the weight 1 and its LET is the same to the last bit as without accumulation.
      VAR_COMPUTE LET_weight = 0;
      if(Num_simulated_primaries > 0) LET_weight = plan->normalization_factor / Num_simulated_primaries;

      if(config->Current_4D_phase == 0 && (config->Current_fraction == 1 || config->Fraction_accumulation == 0)){
        LET_numerator_sum = (VAR_SCORING*)calloc(Tot_scoring.Nbr_voxels, sizeof(VAR_SCORING));
        LET_denominator_sum = (VAR_SCORING*)calloc(Tot_scoring.Nbr_voxels, sizeof(VAR_SCORING));
        LET_first_weight = 0;
      }
      if(LET_first_weight == 0) LET_first_weight = LET_weight;
      if(LET_first_weight > 0) LET_weight /= LET_first_weight;

      if(config->Simu_4D_Mode == 0) LET_Accumulate(LET_numerator_sum, LET_denominator_sum, &Tot_scoring, ct, LET_weight, NULL, Fields, config);
      else LET_Accumulate(LET_numerator_sum, LET_denominator_sum, &Tot_scoring, ct, LET_weight, Fields->Phase2Ref[config->Current_4D_phase], Fields, config);

      if(config->Current_4D_phase == (config->Num_4DCT_phases-1) && config->Current_fraction == plan->NumberOfFractions){
        export_results = 1;
        LET_Divide(LET_numerator_sum, LET_denominator_sum, Tot_scoring.Nbr_voxels);
        if(Tot_scoring.LET != NULL) free(Tot_scoring.LET);
        Tot_scoring.LET = LET_numerator_sum;	// freed with Tot_scoring
        free(LET_denominator_sum);
        LET_numerator_sum = NULL;
        LET_denominator_sum = NULL;
      }
    }

  }


  // Export results

  // Convert the dose in Gray units for DVH calculation
  // 1 eV = 1.602176e-19 J
  VAR_SCORING DoseScaling = 1.602176e-19 * 1000 * config->Num_delivered_protons * plan->NumberOfFractions;

  if(export_results == 1 && config->Compute_DVH == 1) compute_all_DVH(config, Tot_scoring.dose, DoseScaling);

  if(export_results == 1 && config->Energy_ASCII_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "Energy");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_beamlet_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".dat");
	export_dose_ascii(file_path, Tot_scoring.GridSize, Tot_scoring.energy);
  }
  if(export_results == 1 && config->Energy_MHD_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "Energy");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_beamlet_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".mhd");
	export_MHD_image(file_path, Tot_scoring.GridSize, Tot_scoring.VoxelLength, Tot_scoring.Origin, Tot_scoring.energy);
  }
  if(export_results == 1 && config->Energy_Sparse_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "Sparse_Energy");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".txt");
	export_Sparse_image(file_path, config, &Tot_scoring, plan, Tot_scoring.energy, config->Energy_Sparse_Threshold);
  }
  if(export_results == 1 && config->Dose_ASCII_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "Dose");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_beamlet_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".dat");
	export_dose_ascii(file_path, Tot_scoring.GridSize, Tot_scoring.dose);
  }
  if(export_results == 1 && config->Dose_MHD_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "Dose");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_beamlet_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".mhd");
	export_MHD_image(file_path, Tot_scoring.GridSize, Tot_scoring.VoxelLength, Tot_scoring.Origin, Tot_scoring.dose);
  }
  if(export_results == 1 && config->Dose_Sparse_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "Sparse_Dose");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".txt");
	export_Sparse_image(file_path, config, &Tot_scoring, plan, Tot_scoring.dose, config->Dose_Sparse_Threshold);
  }
  if(export_results == 1 && config->LET_ASCII_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "LET");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_beamlet_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".dat");
	export_dose_ascii(file_path, Tot_scoring.GridSize, Tot_scoring.LET);
  }
  if(export_results == 1 && config->LET_MHD_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "LET");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_beamlet_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".mhd");
	export_MHD_image(file_path, Tot_scoring.GridSize, Tot_scoring.VoxelLength, Tot_scoring.Origin, Tot_scoring.LET);
  }
  if(export_results == 1 && config->LET_Sparse_Output == 1){
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "Sparse_LET");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".txt");
	export_Sparse_image(file_path, config, &Tot_scoring, plan, Tot_scoring.LET, config->LET_Sparse_Threshold);
  }
  // LET_Weight: the denominator of the dose-averaged LET, so that the LET can be summed over voxels:
  // sum(LET x weight) / sum(weight). It is the energy the LET scorer counted in the voxel, in eV per simulated primary
  // times the plan's normalisation: the scaling of the Energy output. Unlike the Energy output, a negative voxel is
  // not set to 0, so that LET x weight stays the numerator.
  // The LET was divided in PostProcess_Scoring and is not read again: scaling the denominator here cannot change it.
  // Never reached when runs are accumulated (Check_LET_Config refuses the setting): the denominator of the last run
  // alone would be written.
  if(export_results == 1 && config->LET_Weight_MHD_Output == 1){
	for(ii=0; ii<Tot_scoring.Nbr_voxels; ii++) Tot_scoring.LET_denominator[ii] = Tot_scoring.LET_denominator[ii] * plan->normalization_factor / Num_simulated_primaries;
	strcpy(file_path, config->Output_Directory);
	strcat(file_path, "LET_Weight");
	strcat(file_path, config->output_robustness_suffix);
	strcat(file_path, config->output_beamlet_suffix);
	strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
	strcat(file_path, ".mhd");
	export_MHD_image(file_path, Tot_scoring.GridSize, Tot_scoring.VoxelLength, Tot_scoring.Origin, Tot_scoring.LET_denominator);
  }


  if(export_results == 1 && config->Score_PromptGammas == 1){
    
    strcpy(file_path, config->Output_Directory);
    strcat(file_path, "PromptGamma");
    strcat(file_path, config->output_robustness_suffix);
    strcat(file_path, config->output_beamlet_suffix);
    strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
    strcat(file_path, ".dat");
    export_PG_ascii(file_path, Tot_scoring.GridSize, Tot_scoring.PG_particles);
    
    strcpy(file_path, config->Output_Directory);
    strcat(file_path, "PromptGamma_spectrum");
    strcat(file_path, config->output_robustness_suffix);
    strcat(file_path, config->output_beamlet_suffix);
    strcat(file_path, config->output_4D_suffix);
	strcat(file_path, config->output_beams_suffix);
    strcat(file_path, ".dat");
    export_PG_spectrum_ascii(file_path, config->PG_Spectrum_NumBin, config->PG_Spectrum_Binning, Tot_scoring.PG_spectrum);
  }


  time_end = omp_get_wtime();

  if(config->Robustness_Mode == 0 && config->Beamlet_Mode == 0){
    if(config->Particle_Generated_outside != 0) printf("\nNbr primaries simulated: %lu (%u generated outside the geometry) \n", Num_simulated_primaries, config->Particle_Generated_outside);
    else printf("\nNbr primaries simulated: %lu \n", Num_simulated_primaries);
    if(config->Particle_Absorbed_by_aperture != 0) printf("Particles absorbed by the aperture: %u \n", config->Particle_Absorbed_by_aperture);
  }

  printf("MC computation time: %f s \n", (time_MC-time_init));
  printf("Output computation time: %f s \n\n", (time_end-time_MC));

  // Delete dynamic variables
  Free_Scoring(&Tot_scoring);

}


void Display_simulation_progression(DATA_config *config, char *progress_message){

  FILE *progress_file = NULL;
  char file_path[PATH_SIZE];
  strcpy(file_path, config->Output_Directory);
  strcat(file_path, "Simulation_progress.txt");

  // display progression on terminal
  printf("%s", progress_message);
  fflush(stdout);

  // write progression in file. It is not a result, and the terminal has it too: a failure is only a warning.
  progress_file = fopen(file_path, "a");
  if(progress_file == NULL){
    printf("\n Warning: unable to write \"%s\".\n", file_path);
    return;
  }
  fprintf(progress_file, "%s", progress_message);
  fclose(progress_file);

  return;
}


// Takes the next group of VLENGTH primaries for the thread that asks. Returns 1 if it is to be simulated, 0 if all are taken.
static int Reserve_primaries(unsigned long *Num_reserved, unsigned long Num_primaries){

  unsigned long First;

  // Threads keep asking while their last particles are followed: then only read, and don't add.
  #pragma omp atomic read
  First = *Num_reserved;
  if(First >= Num_primaries) return 0;

  #pragma omp atomic capture
  { First = *Num_reserved; *Num_reserved += VLENGTH; }

  return First < Num_primaries;
}


unsigned long Simulation_loop(DATA_config *config, Materials *material, DATA_CT *ct, plan_parameters *plan, machine_parameters *machine, DATA_4D_Fields *Fields, DATA_Scoring *Tot_scoring, unsigned long Num_primaries){

  static int Num_call = 0;
  Num_call++;

  // The primaries handed out so far, by all threads, in groups of VLENGTH. It ends above Num_primaries if several threads ask
  // for the last group: each takes its number and adds the group in one step, and only a number below Num_primaries is
  // simulated. The test and the addition used to be separate, so that several threads could all get the last group (issue #145).
  unsigned long Num_reserved_primaries = 0;

  // The primaries that were really simulated, counted where they are generated. The dose is divided by this number.
  unsigned long Num_simulated_primaries = 0;

  char progress_message[50];

  VAR_SCORING *ptr_dose_scoring[config->Num_Threads];
  VAR_SCORING *ptr_energy_scoring[config->Num_Threads];
  VAR_SCORING *ptr_PG_scoring[config->Num_Threads];
  VAR_SCORING *ptr_PG_spectrum[config->Num_Threads];
  VAR_SCORING *ptr_LET_scoring[config->Num_Threads];
  VAR_SCORING *ptr_LET_denominator[config->Num_Threads];

  // Parallelisation
  #pragma omp parallel shared(config, material, ct, plan, machine, Fields, Num_reserved_primaries, Num_simulated_primaries, Tot_scoring, ptr_energy_scoring, ptr_PG_scoring, ptr_PG_spectrum, ptr_LET_scoring, ptr_LET_denominator, progress_message)
  {
    int tid = omp_get_thread_num();

    // Init RNG (PCG32 - portable replacement for Intel MKL VSL)
    pcg32_random_t rng_state;
    RNG_Stream_t RNDstream = &rng_state;
    ALIGNED_(64) VAR_COMPUTE v_rnd[VLENGTH];			// variable that contains random numbers
    uint64_t seed = (config->RNG_Seed == 0) ? (uint64_t)(time(NULL) + tid*1e4 + Num_call*1e5)
                                            : (uint64_t)(config->RNG_Seed + tid*1e4 + Num_call*1e5);
    pcg32_srandom_r(RNDstream, seed, (uint64_t)tid);  // thread ID as stream selector
    rand_uniform(RNDstream, v_rnd);				// the RNG is called here because random numbers seems not well distributed the first time.

    // Init scoring
    DATA_Scoring scoring = Init_Scoring(config, ct, 0);


    // Init particle stacks
    Hadron hadron;
    Init_particles(&hadron);
    Hadron_buffer HadronToSimulate[HADRON_BUFFER_CAPACITY];
    int Nbr_HadronToSimulate = 0;

    // variables
    int i, count, stop = 0;
    unsigned long Num_simulated_thread = 0;	// by this thread
    float progress_binning = 10.0;
    float progress_interval = progress_binning * Num_primaries / 100;
    float progress_next = progress_interval;

    int display_progress;
    if(config->Compute_stat_uncertainty == 0 && (config->Simu_4D_Mode == 0 || config->Dose_4D_Accumulation == 0) && config->Robustness_Mode == 0 && config->Beamlet_Mode == 0) display_progress = 1;
    else display_progress = 0;


    // Compute simulation
    while(stop == 0){
      for(i=0; i<VLENGTH; i++){
	if(hadron.v_type[i] == Unknown){

	  if(Nbr_HadronToSimulate > 0){
	    Nbr_HadronToSimulate -= 1;
	    Insert_particle(&hadron, i, &HadronToSimulate[Nbr_HadronToSimulate]);
	  }

	  else if(Reserve_primaries(&Num_reserved_primaries, Num_primaries) == 1){
	    Num_simulated_thread += VLENGTH;

	    //Generate_particle(&hadron, i, BeamPOSx, BeamPOSy, BeamPOSz, PEnergy*UMeV);
	    Generate_PBS_particle(HadronToSimulate, &Nbr_HadronToSimulate, ct->Length, plan, machine, RNDstream, config, material);
	    if(Nbr_HadronToSimulate > 0){
	      Nbr_HadronToSimulate -= 1;
	      Insert_particle(&hadron, i, &HadronToSimulate[Nbr_HadronToSimulate]);
	    }
	  }

	  else{
	    count = 0;
	    #pragma omp simd reduction(+:count)
	    for (int __j = 0; __j < VLENGTH; __j++) {
	      count += hadron.v_type[__j];
	    }
	    if(count == 0) stop = 1;
	  }

	  if(tid == 0 && display_progress == 1){
	    unsigned long Started;
	    #pragma omp atomic read
	    Started = Num_reserved_primaries;
	    if(Started > progress_next){
	      sprintf(progress_message, " %.1f %% \n", floor(Started/progress_interval)*progress_binning);
	      Display_simulation_progression(config, progress_message);
	      if((floor(Started/progress_interval)*progress_binning) == 100) display_progress = 0;
	      progress_next += progress_interval;
	    }
	  }

	}
      }

      Check_particle_buffer("the patient's secondaries", Nbr_HadronToSimulate, SECONDARIES_PER_STEP * VLENGTH, HADRON_BUFFER_CAPACITY);
      hadron_step(&hadron, &scoring, material, ct, HadronToSimulate, &Nbr_HadronToSimulate, RNDstream, config);
    }

    #pragma omp atomic
    Num_simulated_primaries += Num_simulated_thread;

    if(tid == 0 && display_progress == 1){
      Display_simulation_progression(config, " 100.0 %% \n");
    }



    // Agreggate results

/*
    #pragma omp critical
    {
      int l;
      for(l=0; l<Tot_scoring.Nbr_voxels; l++){
        Tot_scoring.energy[l] += scoring.energy[l];
        if(config->Score_PromptGammas == 1){
          Tot_scoring.PG_particles[l] += scoring.PG_particles[l];
	}
      }
      if(config->Score_PromptGammas == 1){
        for(l=0; l<config->PG_Spectrum_NumBin; l++){
          Tot_scoring.PG_spectrum[l] += scoring.PG_spectrum[l];
        }
      }
    }
*/

    ptr_dose_scoring[tid] = scoring.dose;
    if(config->Score_Energy == 1) ptr_energy_scoring[tid] = scoring.energy;
    if(config->Score_PromptGammas == 1){
      ptr_PG_scoring[tid] = scoring.PG_particles;
      ptr_PG_spectrum[tid] = scoring.PG_spectrum;
    }
    if(config->Score_LET == 1){
      ptr_LET_scoring[tid] = scoring.LET;
      ptr_LET_denominator[tid] = scoring.LET_denominator;
    }

    int k,p;

    #pragma omp barrier

    #pragma omp for
    for(k=0; k<Tot_scoring->Nbr_voxels; ++k){
      for(p=0; p<config->Num_Threads; ++p){
         Tot_scoring->dose[k] += ptr_dose_scoring[p][k];  
      }
    }

    if(config->Score_Energy == 1){
      #pragma omp for
      for(k=0; k<Tot_scoring->Nbr_voxels; ++k){
        for(p=0; p<config->Num_Threads; ++p){
	 Tot_scoring->energy[k] += ptr_energy_scoring[p][k]; 
        }
      }
    }

    if(config->Score_LET == 1){
      #pragma omp for
      for(k=0; k<Tot_scoring->Nbr_voxels; ++k){
        for(p=0; p<config->Num_Threads; ++p){
	 Tot_scoring->LET[k] += ptr_LET_scoring[p][k];
	 Tot_scoring->LET_denominator[k] += ptr_LET_denominator[p][k];
        }
      }
    }

    if(config->Score_PromptGammas == 1){
      #pragma omp for
      for(k=0; k<Tot_scoring->Nbr_voxels; ++k){
        for(p=0; p<config->Num_Threads; ++p){
	 Tot_scoring->PG_particles[k] += ptr_PG_scoring[p][k];
        }
      }

      #pragma omp for
      for(k=0; k<config->PG_Spectrum_NumBin; ++k){
        for(p=0; p<config->Num_Threads; ++p){
          Tot_scoring->PG_spectrum[k] += ptr_PG_spectrum[p][k]; 
        }
      }
    }

    // Delete dynamic variables
    Free_Scoring(&scoring);

  }  // end of Parallelization

  // Every group that starts below Num_primaries, whole. Another number means that the groups were not shared out properly.
  unsigned long Num_expected = (Num_primaries + VLENGTH - 1) / VLENGTH * VLENGTH;
  if(Num_simulated_primaries != Num_expected){
    printf("\n Error: %lu primaries were simulated instead of %lu. This is a fault in the engine: the output files are not a result.\n\n", Num_simulated_primaries, Num_expected);
    exit(1);
  }

  return Num_simulated_primaries;

}
