#ifndef COLLIDE_H
#define COLLIDE_H

#include "datatypes.h"

void evaluate_color_gradient(SimulationBag *sim);
void compute_equilibrium(const double rho, const double u, const double v, const double w, const double P, double *restrict const feq, SimulationBag *sim);
void compute_q_fields(SimulationBag *sim);
void compute_Q_corrections(SimulationBag *sim);
void collide(SimulationBag *sim);

#endif