#ifndef PARAMS_H
#define PARAMS_H

#include "include/datatypes.h"

static inline void set_params(ParamBag *params)
{
    // General parameters
    params->NTIME = 6000; 
    params->NSTORE = 60; 
    params->NLOG = 6; 
    params->NX = 1;    
    params->NY = 33;  
    params->NZ = 1;  

    // Initial denities
    params->rho_0_RED = 1.0;
    params->rho_0_BLUE = 1.0;
    
    // Equations of state
    params->cs2_BLUE = 1.0/3.0;

    // Kinematic viscosities
    params->mu_RED = 0.1;
    params->mu_BLUE = 0.1;

    // Color gradient
    params->sigma = 0.0;
    params->beta = 0.0;

    // Gravity
    params->gx = 0.0;
    params->gy = 0.0;
    params->gz = 0.0;

    // External forces
    params->Fx_ext = 1e-5;
    params->Fy_ext = 0.0;
    params->Fz_ext = 0.0;
}

#endif