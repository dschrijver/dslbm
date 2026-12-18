#include <math.h>
#include <string.h>

#include "../include/datatypes.h"
#include "../include/communicate.h"
#include "../definitions.h"

double compute_phi(double rho_RED, double rho_BLUE, ParamBag *params)
{
    (void)params;
    return (rho_RED - rho_BLUE) / (rho_RED + rho_BLUE);
}

double compute_pressure(double rho_RED, double rho_BLUE, double phi, ParamBag *params)
{
    (void)phi;

    PARAM(cs2_BLUE)

    // TODO: different eos 
    return rho_RED/3.0 + cs2_BLUE*rho_BLUE;
}

void extract_moments(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    READ_DIST(f1_RED)
    READ_DIST(f1_BLUE)

    WRITE_FIELD(rho)
    WRITE_FIELD(rho_RED)
    WRITE_FIELD(rho_BLUE)
    WRITE_FIELD(u)
    WRITE_FIELD(v)
    WRITE_FIELD(w)
    WRITE_FIELD(phi)
    WRITE_FIELD(pressure)

    PARAM(rho_0_RED)
    PARAM(rho_0_BLUE)

    FOR_DOMAIN
    {
        double rho_RED_i = 0.0;
        double rho_BLUE_i = 0.0;
        double u_i = 0.0;
        double v_i = 0.0;
        double w_i = 0.0;

        for (int p = 0; p < NP; p++)
        {
            const int idfx = INDEX_F(i, j, k, p);

            const double f1_RED_i = f1_RED[idfx];
            const double f1_BLUE_i = f1_BLUE[idfx];
            const double f1_i = f1_RED_i + f1_BLUE_i;

            rho_RED_i += f1_RED_i;
            rho_BLUE_i += f1_BLUE_i;
            u_i += f1_i * (double)cx[p];
            v_i += f1_i * (double)cy[p];
            w_i += f1_i * (double)cz[p];
        }

        const int idx0 = INDEX(i, j, k);

        const double rho_i = rho_RED_i + rho_BLUE_i;
        rho[idx0] = rho_i;
        phi[idx0] = compute_phi(rho_RED_i, rho_BLUE_i, params);
        pressure[idx0] = compute_pressure(rho_RED_i, rho_BLUE_i, phi[idx0], params);

        rho_RED[idx0] = rho_RED_i;
        rho_BLUE[idx0] = rho_BLUE_i;

        u[idx0] = u_i / rho_i;
        v[idx0] = v_i / rho_i;
        w[idx0] = w_i / rho_i;
    }
}

void update_final_velocity(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    
    READ_FIELD(rho)
    READ_FIELD(Fx)
    READ_FIELD(Fy)
    READ_FIELD(Fz)

    WRITE_FIELD(u)
    WRITE_FIELD(v)
    WRITE_FIELD(w)

    FOR_DOMAIN
    {
        const int idx = INDEX(i, j, k);

        const double rho_i = rho[idx];

        const double Fx_i = Fx[idx];
        const double Fy_i = Fy[idx];
        const double Fz_i = Fz[idx];

        u[idx] += 0.5 * Fx_i / rho_i;
        v[idx] += 0.5 * Fy_i / rho_i;
        w[idx] += 0.5 * Fz_i / rho_i;
    }
}