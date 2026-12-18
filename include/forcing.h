#ifndef FORCING_H
#define FORCING_H

#include "datatypes.h"

void zero_force(SimulationBag *sim);
void gravity_forces(SimulationBag *sim);
void external_forces(SimulationBag *sim);
void compute_continuum_surface_force(SimulationBag *sim);

#endif