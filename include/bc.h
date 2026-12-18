#ifndef BC_H
#define BC_H

void bc_distributions(SimulationBag *sim);
void bc_extrapolate(double *field, SimulationBag *sim);
void bc_contactangle(SimulationBag *sim);

#endif