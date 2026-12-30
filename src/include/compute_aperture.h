/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#ifndef H_compute_aperture
#define H_compute_aperture

#include "define.h"
#include "struct.h"
#include "compute_geometry.h"
#include "compute_EM_interaction.h"
#include "compute_nuclear_interaction.h"
#include "compute_random.h"
#include "compute_beam_model.h"
#include "data_beam_model.h"

// cm: once a particle is closer than this to a wall or a face, its step carries it across.
#define APERTURE_CROSSING 1e-4

// Secondaries one transport step can add per lane: an elastic proton, or an inelastic proton, deuteron and alpha.
#define APERTURE_SECONDARIES_PER_STEP 3

int Point_in_aperture_at(double x, double y, double z, const aperture_parameters *a, const machine_parameters *mac);
double Aperture_wall_safety(double x, double y, double z, const aperture_parameters *a, const machine_parameters *mac);
int Simulate_Aperture(Hadron_buffer *hadron_list, ControlPoint_parameters **layer_data, field_parameters **field_data, int *Nbr_hadrons, int capacity, DATA_config *config, machine_parameters *machine, Materials *material, VSLStreamStatePtr RNG_Stream);

#endif
