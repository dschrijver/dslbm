#include "../include/datatypes.h"

void zero_force(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

    WRITE_FIELD(Fx)
    WRITE_FIELD(Fy)
    WRITE_FIELD(Fz)

    FOR_DOMAIN
    {
        const int idx = INDEX(i, j, k);

        Fx[idx] = 0.0;
        Fy[idx] = 0.0;
        Fz[idx] = 0.0;
    }
}

void gravity_forces(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

    READ_FIELD(rho)

    WRITE_FIELD(Fx)
    WRITE_FIELD(Fy)
    WRITE_FIELD(Fz)

    PARAM(gx)
    PARAM(gy)
    PARAM(gz)

    FOR_DOMAIN
    {
        const int idx = INDEX(i, j, k);

        const double rho_i = rho[idx];

        Fx[idx] += rho_i * gx;
        Fy[idx] += rho_i * gy;
        Fz[idx] += rho_i * gz;
    }
}

void external_forces(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

    WRITE_FIELD(Fx)
    WRITE_FIELD(Fy)
    WRITE_FIELD(Fz)

    PARAM(Fx_ext)
    PARAM(Fy_ext)
    PARAM(Fz_ext)

    FOR_DOMAIN
    {
        const int idx = INDEX(i, j, k);

        Fx[idx] += Fx_ext;
        Fy[idx] += Fy_ext;
        Fz[idx] += Fz_ext;
    }
}

void compute_continuum_surface_force(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    READ_FIELD(nx)
    READ_FIELD(ny)
    READ_FIELD(nz)
    READ_FIELD(Gx)
    READ_FIELD(Gy)
    READ_FIELD(Gz)

    WRITE_FIELD(Fx)
    WRITE_FIELD(Fy)
    WRITE_FIELD(Fz)

    PARAM(sigma)

    int *c_vec[3] = {cx, cy, cz};

    double n_i[3];
    double n_local[3];
    double dn[3][3];

    FOR_DOMAIN
    {
        for (int alpha = 0; alpha < 3; alpha++)
        {
            for (int beta = 0; beta < 3; beta++)
            {
                dn[alpha][beta] = 0.0;
            }
        }

        for (int p = 0; p < NP; p++)
        {
            const int ic = i + cx[p];
            const int jc = j + cy[p];
            const int kc = k + cz[p];

            const int idxl = INDEX(ic, jc, kc);

            n_local[0] = nx[idxl];
            n_local[1] = ny[idxl];
            n_local[2] = nz[idxl];

            for (int alpha = 0; alpha < 3; alpha++)
            {
                for (int beta = 0; beta < 3; beta++)
                {
                    dn[alpha][beta] += 3.0 * wp[p] * n_local[beta] * (double)c_vec[alpha][p];
                }
            }
        }

        const int idx = INDEX(i, j, k);

        n_i[0] = nx[idx];
        n_i[1] = ny[idx];
        n_i[2] = nz[idx];

        double kappa = 0.0;
        for (int alpha = 0; alpha < 3; alpha++)
        {
            kappa += -dn[alpha][alpha];
            for (int beta = 0; beta < 3; beta++)
            {
                kappa += n_i[alpha] * n_i[beta] * dn[beta][alpha];
            }
        }

        Fx[idx] += 0.5 * sigma * kappa * Gx[idx];
        Fy[idx] += 0.5 * sigma * kappa * Gy[idx];
        Fz[idx] += 0.5 * sigma * kappa * Gz[idx];
    }
}