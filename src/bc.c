#include <math.h>

#include "../include/datatypes.h"
#include "../definitions.h"
#include "../include/communicate.h"

double extrapolate_wall(double *field, const int i, const int j, const int k, SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    double sum_field = 0.0;
    double sum_wp = 0.0;

    for (int p = 1; p < NP; p++)
    {
        int ic = i + cx[p];
        int jc = j + cy[p];
        int kc = k + cz[p];

#ifndef XPERIODIC
        if ((ic < 0) || (ic > NX - 1))
            continue;
#endif
#ifndef YPERIODIC
        if ((jc < 0) || (jc > NY - 1))
            continue;
#endif
#ifndef ZPERIODIC
        if ((kc < 0) || (kc > NZ - 1))
            continue;
#endif

        sum_field += wp[p] * field[INDEX(ic, jc, kc)];
        sum_wp += wp[p];
    }

    if (sum_wp == 0.0)
        return 0.0;
    else
        return sum_field / sum_wp;
}

void bc_extrapolate(double *field, SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

#ifdef LEFT_NOSLIP
    if (i_start == 0)
    {
        for (int j = j_start; j < j_end; j++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                field[INDEX(-1, j, k)] = extrapolate_wall(field, -1, j, k, sim);
            }
        }
    }
#endif

#ifdef RIGHT_NOSLIP
    if (i_end == NX)
    {
        for (int j = j_start; j < j_end; j++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                field[INDEX(NX, j, k)] = extrapolate_wall(field, NX, j, k, sim);
            }
        }
    }
#endif

#ifdef BOTTOM_NOSLIP
    if (j_start == 0)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                field[INDEX(i, -1, k)] = extrapolate_wall(field, i, -1, k, sim);
            }
        }
    }
#endif

#ifdef TOP_NOSLIP
    if (j_end == NY)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                field[INDEX(i, NY, k)] = extrapolate_wall(field, i, NY, k, sim);
            }
        }
    }
#endif

#ifdef BACK_NOSLIP
    if (k_start == 0)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int j = j_start; j < j_end; j++)
            {
                field[INDEX(i, j, -1)] = extrapolate_wall(field, i, j, -1, sim);
            }
        }
    }
#endif

#ifdef FRONT_NOSLIP
    if (k_end == NZ)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int j = j_start; j < j_end; j++)
            {
                field[INDEX(i, j, NZ)] = extrapolate_wall(field, i, j, NZ, sim);
            }
        }
    }
#endif
}

void change_colorgradient_normal(int i, int j, int k, int nx_hat, int ny_hat, int nz_hat, double theta, SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

    WRITE_FIELD(Gx)
    WRITE_FIELD(Gy)
    WRITE_FIELD(Gz)
    WRITE_FIELD(G_norm)
    WRITE_FIELD(nx)
    WRITE_FIELD(ny)
    WRITE_FIELD(nz)

    const int idx = INDEX(i, j, k);

    double Gx_i = Gx[idx];
    double Gy_i = Gy[idx];
    double Gz_i = Gz[idx];

    double Gn = nx_hat * Gx_i + ny_hat * Gy_i + nz_hat * Gz_i;
    Gx_i -= Gn * nx_hat;
    Gy_i -= Gn * ny_hat;
    Gz_i -= Gn * nz_hat;

    Gn = tan(theta - 0.5 * DS_PI) * sqrt(Gx_i * Gx_i + Gy_i * Gy_i + Gz_i * Gz_i);

    Gx_i += Gn * nx_hat;
    Gy_i += Gn * ny_hat;
    Gz_i += Gn * nz_hat;

    Gx[idx] = Gx_i;
    Gy[idx] = Gy_i;
    Gz[idx] = Gz_i;

    const double G_i = sqrt(Gx_i * Gx_i + Gy_i * Gy_i + Gz_i * Gz_i);

    G_norm[idx] = G_i;

    nx[idx] = Gx_i / (G_i + 1e-15);
    ny[idx] = Gy_i / (G_i + 1e-15);
    nz[idx] = Gz_i / (G_i + 1e-15);
}

void bc_contactangle(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

#ifdef LEFT_THETA
    if (i_start == 0)
    {
        for (int j = j_start; j < j_end; j++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                change_colorgradient_normal(0, j, k, 1, 0, 0, LEFT_THETA, sim);
            }
        }
    }
#endif

#ifdef RIGHT_THETA
    if (i_end == NX)
    {
        for (int j = j_start; j < j_end; j++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                change_colorgradient_normal(NX - 1, j, k, -1, 0, 0, RIGHT_THETA, sim);
            }
        }
    }
#endif

#ifdef BOTTOM_THETA
    if (j_start == 0)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                change_colorgradient_normal(i, 0, k, 0, 1, 0, BOTTOM_THETA, sim);
            }
        }
    }
#endif

#ifdef TOP_THETA
    if (j_end == NY)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                change_colorgradient_normal(i, NY - 1, k, 0, -1, 0, TOP_THETA, sim);
            }
        }
    }
#endif

#ifdef BACK_THETA
    if (k_start == 0)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int j = j_start; j < j_end; j++)
            {
                change_colorgradient_normal(i, j, 0, 0, 0, 1, BACK_THETA, sim);
            }
        }
    }
#endif

#ifdef FRONT_THETA
    if (k_end == NZ)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int j = j_start; j < j_end; j++)
            {
                change_colorgradient_normal(i, j, NZ - 1, 0, 0, -1, FRONT_THETA, sim);
            }
        }
    }
#endif
}

void bc_distributions(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    WRITE_DIST(f2_RED)
    WRITE_DIST(f2_BLUE)

#ifdef LEFT_NOSLIP
    if (i_start == 0)
    {
        for (int j = j_start; j < j_end; j++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                for (int p = 0; p < NP; p++)
                {
                    if (cx[p] < 0)
                    {
                        const int p_bb = p_bounceback[p];
                        const int jc = j + cy[p];
                        const int kc = k + cz[p];

                        f2_RED[INDEX_F(i_start - 1, jc, kc, p_bb)] = f2_RED[INDEX_F(i_start, j, k, p)];
                        f2_BLUE[INDEX_F(i_start - 1, jc, kc, p_bb)] = f2_BLUE[INDEX_F(i_start, j, k, p)];
                    }
                }
            }
        }
    }
#endif

#ifdef RIGHT_NOSLIP
    if (i_end == NX)
    {
        for (int j = j_start; j < j_end; j++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                for (int p = 0; p < NP; p++)
                {
                    if (cx[p] > 0)
                    {
                        const int p_bb = p_bounceback[p];
                        const int jc = j + cy[p];
                        const int kc = k + cz[p];

                        f2_RED[INDEX_F(i_end, jc, kc, p_bb)] = f2_RED[INDEX_F(i_end - 1, j, k, p)];
                        f2_BLUE[INDEX_F(i_end, jc, kc, p_bb)] = f2_BLUE[INDEX_F(i_end - 1, j, k, p)];
                    }
                }
            }
        }
    }
#endif

#ifdef BOTTOM_NOSLIP
    if (j_start == 0)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                for (int p = 0; p < NP; p++)
                {
                    if (cy[p] < 0)
                    {
                        const int p_bb = p_bounceback[p];
                        const int ic = i + cx[p];
                        const int kc = k + cz[p];

                        f2_RED[INDEX_F(ic, j_start - 1, kc, p_bb)] = f2_RED[INDEX_F(i, j_start, k, p)];
                        f2_BLUE[INDEX_F(ic, j_start - 1, kc, p_bb)] = f2_BLUE[INDEX_F(i, j_start, k, p)];
                    }
                }
            }
        }
    }
#endif

#ifdef TOP_NOSLIP
    if (j_end == NY)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int k = k_start; k < k_end; k++)
            {
                for (int p = 0; p < NP; p++)
                {
                    if (cy[p] > 0)
                    {
                        const int p_bb = p_bounceback[p];
                        const int ic = i + cx[p];
                        const int kc = k + cz[p];

                        f2_RED[INDEX_F(ic, j_end, kc, p_bb)] = f2_RED[INDEX_F(i, j_end - 1, k, p)];
                        f2_BLUE[INDEX_F(ic, j_end, kc, p_bb)] = f2_BLUE[INDEX_F(i, j_end - 1, k, p)];
                    }
                }
            }
        }
    }
#endif

#ifdef BACK_NOSLIP
    if (k_start == 0)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int j = j_start; j < j_end; j++)
            {
                for (int p = 0; p < NP; p++)
                {
                    if (cz[p] < 0)
                    {
                        const int p_bb = p_bounceback[p];
                        const int ic = i + cx[p];
                        const int jc = j + cy[p];

                        f2_RED[INDEX_F(ic, jc, k_start - 1, p_bb)] = f2_RED[INDEX_F(i, j, k_start, p)];
                        f2_BLUE[INDEX_F(ic, jc, k_start - 1, p_bb)] = f2_BLUE[INDEX_F(i, j, k_start, p)];
                    }
                }
            }
        }
    }
#endif

#ifdef FRONT_NOSLIP
    if (k_end == NZ)
    {
        for (int i = i_start; i < i_end; i++)
        {
            for (int j = j_start; j < j_end; j++)
            {
                for (int p = 0; p < NP; p++)
                {
                    if (cz[p] > 0)
                    {
                        const int p_bb = p_bounceback[p];
                        const int ic = i + cx[p];
                        const int jc = j + cy[p];

                        f2_RED[INDEX_F(ic, jc, k_end, p_bb)] = f2_RED[INDEX_F(i, j, k_end - 1, p)];
                        f2_BLUE[INDEX_F(ic, jc, k_end, p_bb)] = f2_BLUE[INDEX_F(i, j, k_end - 1, p)];
                    }
                }
            }
        }
    }
#endif

}