#ifndef FIELDS_H
#define FIELDS_H

#include "datatypes.h"

double compute_phi(double rho_RED, double rho_BLUE, ParamBag *params);
double compute_pressure(double rho_RED, double rho_BLUE, double phi, ParamBag *params);
void extract_moments(SimulationBag *sim);
void update_final_velocity(SimulationBag *sim);

#endif