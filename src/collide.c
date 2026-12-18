#include <math.h>

#include "../include/datatypes.h"

void evaluate_color_gradient(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    READ_FIELD(phi)

    WRITE_FIELD(G_norm)
    WRITE_FIELD(Gx)
    WRITE_FIELD(Gy)
    WRITE_FIELD(Gz)
    WRITE_FIELD(nx)
    WRITE_FIELD(ny)
    WRITE_FIELD(nz)

    FOR_DOMAIN
    {
        // Compute Color Gradient
        double Gx_i = 0.0;
        double Gy_i = 0.0;
        double Gz_i = 0.0;
        for (int p = 0; p < NP; p++)
        {
            const int ic = i + cx[p];
            const int jc = j + cy[p];
            const int kc = k + cz[p];

            const double phi_local = phi[INDEX(ic, jc, kc)];

            Gx_i += wp[p] * phi_local * (double)cx[p];
            Gy_i += wp[p] * phi_local * (double)cy[p];
            Gz_i += wp[p] * phi_local * (double)cz[p];
        }
        Gx_i *= 3.0;
        Gy_i *= 3.0;
        Gz_i *= 3.0;

        const double G_i = sqrt(Gx_i * Gx_i + Gy_i * Gy_i + Gz_i * Gz_i);

        const int idx = INDEX(i, j, k);

        G_norm[idx] = G_i;
        Gx[idx] = Gx_i;
        Gy[idx] = Gy_i;
        Gz[idx] = Gz_i;
        nx[idx] = Gx_i / (G_i + 1e-15);
        ny[idx] = Gy_i / (G_i + 1e-15);
        nz[idx] = Gz_i / (G_i + 1e-15);
    }
}

void raw_to_pop(const double *restrict raw, double *restrict pop)
{
    pop[0] = raw[0] + raw[17] + raw[18] + raw[19] - raw[26] - raw[9];
    pop[1] = -raw[10] / 2.0 - raw[11] / 2.0 - raw[17] / 2.0 - raw[18] / 2.0 + raw[1] / 2.0 + raw[23] / 2.0 + raw[26] / 2.0 + raw[7] / 6.0 + raw[8] / 6.0 + raw[9] / 6.0;
    pop[2] = raw[10] / 2.0 + raw[11] / 2.0 - raw[17] / 2.0 - raw[18] / 2.0 - raw[1] / 2.0 - raw[23] / 2.0 + raw[26] / 2.0 + raw[7] / 6.0 + raw[8] / 6.0 + raw[9] / 6.0;
    pop[3] = -raw[12] / 2.0 - raw[13] / 2.0 - raw[17] / 2.0 - raw[19] / 2.0 + raw[24] / 2.0 + raw[26] / 2.0 + raw[2] / 2.0 - raw[7] / 3.0 + raw[8] / 6.0 + raw[9] / 6.0;
    pop[4] = raw[12] / 2.0 + raw[13] / 2.0 - raw[17] / 2.0 - raw[19] / 2.0 - raw[24] / 2.0 + raw[26] / 2.0 - raw[2] / 2.0 - raw[7] / 3.0 + raw[8] / 6.0 + raw[9] / 6.0;
    pop[5] = -raw[14] / 2.0 - raw[15] / 2.0 - raw[18] / 2.0 - raw[19] / 2.0 + raw[25] / 2.0 + raw[26] / 2.0 + raw[3] / 2.0 + raw[7] / 6.0 - raw[8] / 3.0 + raw[9] / 6.0;
    pop[6] = raw[14] / 2.0 + raw[15] / 2.0 - raw[18] / 2.0 - raw[19] / 2.0 - raw[25] / 2.0 + raw[26] / 2.0 - raw[3] / 2.0 + raw[7] / 6.0 - raw[8] / 3.0 + raw[9] / 6.0;
    pop[7] = raw[10] / 4.0 + raw[13] / 4.0 + raw[17] / 4.0 - raw[22] / 4.0 - raw[23] / 4.0 - raw[24] / 4.0 - raw[26] / 4.0 + raw[4] / 4.0;
    pop[8] = -raw[10] / 4.0 - raw[13] / 4.0 + raw[17] / 4.0 - raw[22] / 4.0 + raw[23] / 4.0 + raw[24] / 4.0 - raw[26] / 4.0 + raw[4] / 4.0;
    pop[9] = raw[10] / 4.0 - raw[13] / 4.0 + raw[17] / 4.0 + raw[22] / 4.0 - raw[23] / 4.0 + raw[24] / 4.0 - raw[26] / 4.0 - raw[4] / 4.0;
    pop[10] = -raw[10] / 4.0 + raw[13] / 4.0 + raw[17] / 4.0 + raw[22] / 4.0 + raw[23] / 4.0 - raw[24] / 4.0 - raw[26] / 4.0 - raw[4] / 4.0;
    pop[11] = raw[12] / 4.0 + raw[15] / 4.0 + raw[19] / 4.0 - raw[20] / 4.0 - raw[24] / 4.0 - raw[25] / 4.0 - raw[26] / 4.0 + raw[6] / 4.0;
    pop[12] = -raw[12] / 4.0 - raw[15] / 4.0 + raw[19] / 4.0 - raw[20] / 4.0 + raw[24] / 4.0 + raw[25] / 4.0 - raw[26] / 4.0 + raw[6] / 4.0;
    pop[13] = raw[12] / 4.0 - raw[15] / 4.0 + raw[19] / 4.0 + raw[20] / 4.0 - raw[24] / 4.0 + raw[25] / 4.0 - raw[26] / 4.0 - raw[6] / 4.0;
    pop[14] = -raw[12] / 4.0 + raw[15] / 4.0 + raw[19] / 4.0 + raw[20] / 4.0 + raw[24] / 4.0 - raw[25] / 4.0 - raw[26] / 4.0 - raw[6] / 4.0;
    pop[15] = raw[11] / 4.0 + raw[14] / 4.0 + raw[18] / 4.0 - raw[21] / 4.0 - raw[23] / 4.0 - raw[25] / 4.0 - raw[26] / 4.0 + raw[5] / 4.0;
    pop[16] = -raw[11] / 4.0 - raw[14] / 4.0 + raw[18] / 4.0 - raw[21] / 4.0 + raw[23] / 4.0 + raw[25] / 4.0 - raw[26] / 4.0 + raw[5] / 4.0;
    pop[17] = raw[11] / 4.0 - raw[14] / 4.0 + raw[18] / 4.0 + raw[21] / 4.0 - raw[23] / 4.0 + raw[25] / 4.0 - raw[26] / 4.0 - raw[5] / 4.0;
    pop[18] = -raw[11] / 4.0 + raw[14] / 4.0 + raw[18] / 4.0 + raw[21] / 4.0 + raw[23] / 4.0 - raw[25] / 4.0 - raw[26] / 4.0 - raw[5] / 4.0;
    pop[19] = raw[16] / 8.0 + raw[20] / 8.0 + raw[21] / 8.0 + raw[22] / 8.0 + raw[23] / 8.0 + raw[24] / 8.0 + raw[25] / 8.0 + raw[26] / 8.0;
    pop[20] = -raw[16] / 8.0 + raw[20] / 8.0 + raw[21] / 8.0 + raw[22] / 8.0 - raw[23] / 8.0 - raw[24] / 8.0 - raw[25] / 8.0 + raw[26] / 8.0;
    pop[21] = -raw[16] / 8.0 - raw[20] / 8.0 - raw[21] / 8.0 + raw[22] / 8.0 + raw[23] / 8.0 + raw[24] / 8.0 - raw[25] / 8.0 + raw[26] / 8.0;
    pop[22] = raw[16] / 8.0 - raw[20] / 8.0 - raw[21] / 8.0 + raw[22] / 8.0 - raw[23] / 8.0 - raw[24] / 8.0 + raw[25] / 8.0 + raw[26] / 8.0;
    pop[23] = -raw[16] / 8.0 - raw[20] / 8.0 + raw[21] / 8.0 - raw[22] / 8.0 + raw[23] / 8.0 - raw[24] / 8.0 + raw[25] / 8.0 + raw[26] / 8.0;
    pop[24] = raw[16] / 8.0 - raw[20] / 8.0 + raw[21] / 8.0 - raw[22] / 8.0 - raw[23] / 8.0 + raw[24] / 8.0 - raw[25] / 8.0 + raw[26] / 8.0;
    pop[25] = -raw[16] / 8.0 + raw[20] / 8.0 - raw[21] / 8.0 - raw[22] / 8.0 - raw[23] / 8.0 + raw[24] / 8.0 + raw[25] / 8.0 + raw[26] / 8.0;
    pop[26] = raw[16] / 8.0 + raw[20] / 8.0 - raw[21] / 8.0 - raw[22] / 8.0 + raw[23] / 8.0 - raw[24] / 8.0 - raw[25] / 8.0 + raw[26] / 8.0;
}

void central_to_raw(const double *restrict central, double *restrict raw, const double u, const double v, const double w)
{
    double u2 = u * u;
    double v2 = v * v;
    double w2 = w * w;

    raw[0] = central[0];
    raw[1] = central[0] * u + central[1];
    raw[2] = central[0] * v + central[2];
    raw[3] = central[0] * w + central[3];
    raw[4] = central[0] * u * v + central[1] * v + central[2] * u + central[4];
    raw[5] = central[0] * u * w + central[1] * w + central[3] * u + central[5];
    raw[6] = central[0] * v * w + central[2] * w + central[3] * v + central[6];
    raw[7] = central[0] * (u2 - v2) + 2.0 * central[1] * u - 2.0 * central[2] * v + central[7];
    raw[8] = central[0] * (u2 - w2) + 2.0 * central[1] * u - 2.0 * central[3] * w + central[8];
    raw[9] = central[0] * (u2 + v2 + w2) + 2.0 * central[1] * u + 2.0 * central[2] * v + 2.0 * central[3] * w + central[9];
    raw[10] = central[0] * u * v2 + central[10] + central[1] * v2 + 2.0 * central[2] * u * v + 2.0 * central[4] * v - 2.0 * central[7] * u / 3.0 + central[8] * u / 3.0 + central[9] * u / 3.0;
    raw[11] = central[0] * u * w2 + central[11] + central[1] * w2 + 2.0 * central[3] * u * w + 2.0 * central[5] * w + central[7] * u / 3.0 - 2.0 * central[8] * u / 3.0 + central[9] * u / 3.0;
    raw[12] = central[0] * v * w2 + central[12] + central[2] * w2 + 2.0 * central[3] * v * w + 2.0 * central[6] * w + central[7] * v / 3.0 - 2.0 * central[8] * v / 3.0 + central[9] * v / 3.0;
    raw[13] = central[0] * u2 * v + central[13] + 2.0 * central[1] * u * v + central[2] * u2 + 2.0 * central[4] * u + central[7] * v / 3.0 + central[8] * v / 3.0 + central[9] * v / 3.0;
    raw[14] = central[0] * u2 * w + central[14] + 2.0 * central[1] * u * w + central[3] * u2 + 2.0 * central[5] * u + central[7] * w / 3.0 + central[8] * w / 3.0 + central[9] * w / 3.0;
    raw[15] = central[0] * v2 * w + central[15] + 2.0 * central[2] * v * w + central[3] * v2 + 2.0 * central[6] * v - 2.0 * central[7] * w / 3.0 + central[8] * w / 3.0 + central[9] * w / 3.0;
    raw[16] = central[0] * u * v * w + central[16] + central[1] * v * w + central[2] * u * w + central[3] * u * v + central[4] * w + central[5] * v + central[6] * u;
    raw[17] = central[0] * u2 * v2 + 2.0 * central[10] * u + 2.0 * central[13] * v + central[17] + 2.0 * central[1] * u * v2 + 2.0 * central[2] * u2 * v + 4.0 * central[4] * u * v - central[7] * (2.0 * u2 - v2) / 3.0 + central[8] * (u2 + v2) / 3.0 + central[9] * (u2 + v2) / 3.0;
    raw[18] = central[0] * u2 * w2 + 2.0 * central[11] * u + 2.0 * central[14] * w + central[18] + 2.0 * central[1] * u * w2 + 2.0 * central[3] * u2 * w + 4.0 * central[5] * u * w + central[7] * (u2 + w2) / 3.0 - central[8] * (2.0 * u2 - w2) / 3.0 + central[9] * (u2 + w2) / 3.0;
    raw[19] = central[0] * v2 * w2 + 2.0 * central[12] * v + 2.0 * central[15] * w + central[19] + 2.0 * central[2] * v * w2 + 2.0 * central[3] * v2 * w + 4.0 * central[6] * v * w + central[7] * (v2 - 2.0 * w2) / 3.0 - central[8] * (2.0 * v2 - w2) / 3.0 + central[9] * (v2 + w2) / 3.0;
    raw[20] = central[0] * u2 * v * w + central[13] * w + central[14] * v + 2.0 * central[16] * u + 2.0 * central[1] * u * v * w + central[20] + central[2] * u2 * w + central[3] * u2 * v + 2.0 * central[4] * u * w + 2.0 * central[5] * u * v + central[6] * u2 + central[7] * v * w / 3.0 + central[8] * v * w / 3.0 + central[9] * v * w / 3.0;
    raw[21] = central[0] * u * v2 * w + central[10] * w + central[15] * u + 2.0 * central[16] * v + central[1] * v2 * w + central[21] + 2.0 * central[2] * u * v * w + central[3] * u * v2 + 2.0 * central[4] * v * w + central[5] * v2 + 2.0 * central[6] * u * v - 2.0 * central[7] * u * w / 3.0 + central[8] * u * w / 3.0 + central[9] * u * w / 3.0;
    raw[22] = central[0] * u * v * w2 + central[11] * v + central[12] * u + 2.0 * central[16] * w + central[1] * v * w2 + central[22] + central[2] * u * w2 + 2.0 * central[3] * u * v * w + central[4] * w2 + 2.0 * central[5] * v * w + 2.0 * central[6] * u * w + central[7] * u * v / 3.0 - 2.0 * central[8] * u * v / 3.0 + central[9] * u * v / 3.0;
    raw[23] = central[0] * u * v2 * w2 + central[10] * w2 + central[11] * v2 + 2.0 * central[12] * u * v + 2.0 * central[15] * u * w + 4.0 * central[16] * v * w + central[19] * u + central[1] * v2 * w2 + 2.0 * central[21] * w + 2.0 * central[22] * v + central[23] + 2.0 * central[2] * u * v * w2 + 2.0 * central[3] * u * v2 * w + 2.0 * central[4] * v * w2 + 2.0 * central[5] * v2 * w + 4.0 * central[6] * u * v * w + central[7] * u * (v2 - 2.0 * w2) / 3.0 - central[8] * u * (2.0 * v2 - w2) / 3.0 + central[9] * u * (v2 + w2) / 3.0;
    raw[24] = central[0] * u2 * v * w2 + 2.0 * central[11] * u * v + central[12] * u2 + central[13] * w2 + 2.0 * central[14] * v * w + 4.0 * central[16] * u * w + central[18] * v + 2.0 * central[1] * u * v * w2 + 2.0 * central[20] * w + 2.0 * central[22] * u + central[24] + central[2] * u2 * w2 + 2.0 * central[3] * u2 * v * w + 2.0 * central[4] * u * w2 + 4.0 * central[5] * u * v * w + 2.0 * central[6] * u2 * w + central[7] * v * (u2 + w2) / 3.0 - central[8] * v * (2.0 * u2 - w2) / 3.0 + central[9] * v * (u2 + w2) / 3.0;
    raw[25] = central[0] * u2 * v2 * w + 2.0 * central[10] * u * w + 2.0 * central[13] * v * w + central[14] * v2 + central[15] * u2 + 4.0 * central[16] * u * v + central[17] * w + 2.0 * central[1] * u * v2 * w + 2.0 * central[20] * v + 2.0 * central[21] * u + central[25] + 2.0 * central[2] * u2 * v * w + central[3] * u2 * v2 + 4.0 * central[4] * u * v * w + 2.0 * central[5] * u * v2 + 2.0 * central[6] * u2 * v - central[7] * w * (2.0 * u2 - v2) / 3.0 + central[8] * w * (u2 + v2) / 3.0 + central[9] * w * (u2 + v2) / 3.0;
    raw[26] = central[0] * u2 * v2 * w2 + 2.0 * central[10] * u * w2 + 2.0 * central[11] * u * v2 + 2.0 * central[12] * u2 * v + 2.0 * central[13] * v * w2 + 2.0 * central[14] * v2 * w + 2.0 * central[15] * u2 * w + 8.0 * central[16] * u * v * w + central[17] * w2 + central[18] * v2 + central[19] * u2 + 2.0 * central[1] * u * v2 * w2 + 4.0 * central[20] * v * w + 4.0 * central[21] * u * w + 4.0 * central[22] * u * v + 2.0 * central[23] * u + 2.0 * central[24] * v + 2.0 * central[25] * w + central[26] + 2.0 * central[2] * u2 * v * w2 + 2.0 * central[3] * u2 * v2 * w + 4.0 * central[4] * u * v * w2 + 4.0 * central[5] * u * v2 * w + 4.0 * central[6] * u2 * v * w + central[7] * (u2 * v2 - 2.0 * u2 * w2 + v2 * w2) / 3.0 + central[8] * (-2.0 * u2 * v2 + u2 * w2 + v2 * w2) / 3.0 + central[9] * (u2 * v2 + u2 * w2 + v2 * w2) / 3.0;
}

void compute_equilibrium(const double rho, const double u, const double v, const double w, const double P, double *restrict const feq, SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_STENCIL

    double meq[NP];

    const double u2 = u * u;
    const double v2 = v * v;
    const double w2 = w * w;

    meq[0] = rho;
    meq[1] = rho * u;
    meq[2] = rho * v;
    meq[3] = rho * w;
    meq[4] = rho * u * v;
    meq[5] = rho * u * w;
    meq[6] = rho * v * w;
    meq[7] = rho * (u2 - v2);
    meq[8] = rho * (u2 - w2);
    meq[9] = 3.0 * P + rho * (u2 + v2 + w2);
    meq[10] = u * (P + rho * v2);
    meq[11] = u * (P + rho * w2);
    meq[12] = v * (P + rho * w2);
    meq[13] = v * (P + rho * u2);
    meq[14] = w * (P + rho * u2);
    meq[15] = w * (P + rho * v2);
    meq[16] = rho * u * v * w;
    meq[17] = P * (u2 + v2) + P / 3.0 + rho * u2 * v2;
    meq[18] = P * (u2 + w2) + P / 3.0 + rho * u2 * w2;
    meq[19] = P * (v2 + w2) + P / 3.0 + rho * v2 * w2;
    meq[20] = v * w * (P + rho * u2);
    meq[21] = u * w * (P + rho * v2);
    meq[22] = u * v * (P + rho * w2);
    meq[23] = u * (3.0 * P * (v2 + w2) + P + 3.0 * rho * v2 * w2) / 3.0;
    meq[24] = v * (3.0 * P * (u2 + w2) + P + 3.0 * rho * u2 * w2) / 3.0;
    meq[25] = w * (3.0 * P * (u2 + v2) + P + 3.0 * rho * u2 * v2) / 3.0;
    meq[26] = P * u2 / 3.0 + P * v2 / 3.0 + P * w2 / 3.0 + P * (u2 * v2 + u2 * w2 + v2 * w2) + P / 9.0 + rho * u2 * v2 * w2;

    raw_to_pop(meq, feq);
}

void compute_q_fields(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    
    READ_FIELD(rho)
    READ_FIELD(pressure)
    READ_FIELD(u)
    READ_FIELD(v)
    READ_FIELD(w)

    WRITE_FIELD(qx)
    WRITE_FIELD(qy)
    WRITE_FIELD(qz)

    FOR_DOMAIN
    {
        const int idx = INDEX(i, j, k);

        const double difference = rho[idx] - 3.0*pressure[idx];

        qx[idx] = difference * u[idx];
        qy[idx] = difference * v[idx];
        qz[idx] = difference * w[idx];
    }
}

void compute_Q_corrections(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    READ_FIELD(qx)
    READ_FIELD(qy)
    READ_FIELD(qz)

    WRITE_FIELD(Qx)
    WRITE_FIELD(Qy)
    WRITE_FIELD(Qz)

    FOR_DOMAIN
    {
        double Qx_i = 0.0;
        double Qy_i = 0.0;
        double Qz_i = 0.0;

        for (int p = 0; p < NP; p++)
        {
            const int ic = i + cx[p];
            const int jc = j + cy[p];
            const int kc = k + cz[p];

            const int idxl = INDEX(ic, jc, kc);

            const double qx_local = qx[idxl];
            const double qy_local = qy[idxl];
            const double qz_local = qz[idxl];

            Qx_i += wp[p] * qx_local * (double)cx[p];
            Qy_i += wp[p] * qy_local * (double)cy[p];
            Qz_i += wp[p] * qz_local * (double)cz[p];
        }

        const int idx = INDEX(i, j, k);

        Qx[idx] = 3.0 * Qx_i;
        Qy[idx] = 3.0 * Qy_i;
        Qz[idx] = 3.0 * Qz_i;
    }
}

double interpolate_omega(const double phi, ParamBag *params)
{
    PARAM(mu_RED)
    PARAM(mu_BLUE)
    PARAM(cs2_BLUE)
    PARAM(rho_0_BLUE)

    const double p_0 = cs2_BLUE * rho_0_BLUE;

    const double tau_RED = mu_RED / p_0 + 0.5;
    const double tau_BLUE = mu_BLUE / p_0 + 0.5;

    // Wen 2019, 10.1103/PhysRevE.100.023301
    const double delta = 0.98;

    // Grunau 1993, 10.1063/1.858769
    const double alpha = 2.0 * tau_RED * tau_BLUE / (tau_RED + tau_BLUE);
    const double beta = 2.0 * (tau_RED - alpha) / delta;
    const double kappa = -beta / (2.0 * delta);
    const double eta = 2.0 * (alpha - tau_BLUE) / delta;
    const double xi = eta / (2.0 * delta);

    double tau;
    if (phi > delta)
    {
        tau = tau_RED;
    }
    else if (phi > 0)
    {
        tau = alpha + beta * phi + kappa * phi * phi;
    }
    else if (phi >= -delta)
    {
        tau = alpha + eta * phi + xi * phi * phi;
    }
    else
    {
        tau = tau_BLUE;
    }

    return 1.0 / tau;
}

void collide(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    READ_FIELD(rho)
    READ_FIELD(rho_RED)
    READ_FIELD(rho_BLUE)
    READ_FIELD(pressure)
    READ_FIELD(u)
    READ_FIELD(v)
    READ_FIELD(w)
    READ_FIELD(Fx)
    READ_FIELD(Fy)
    READ_FIELD(Fz)
    READ_FIELD(Qx)
    READ_FIELD(Qy)
    READ_FIELD(Qz)
    READ_FIELD(phi)
    READ_FIELD(nx)
    READ_FIELD(ny)
    READ_FIELD(nz)
    READ_FIELD(G_norm)

    WRITE_DIST(f1_RED)
    WRITE_DIST(f2_RED)
    WRITE_DIST(f1_BLUE)
    WRITE_DIST(f2_BLUE)

    double m_star[NP];
    double t_star[NP];
    double f_star[NP];

    PARAM(sigma)
    PARAM(beta)

    FOR_DOMAIN
    {
        const int idx = INDEX(i, j, k);

        const double rho_i = rho[idx];
        const double pressure_i = pressure[idx];
        const double phi_i = phi[idx];

        const double rho_RED_i = rho_RED[idx];
        const double rho_BLUE_i = rho_BLUE[idx];

        const double u_i = u[idx];
        const double v_i = v[idx];
        const double w_i = w[idx];

        const double Fx_i = Fx[idx];
        const double Fy_i = Fy[idx];
        const double Fz_i = Fz[idx];

        const double Qx_i = Qx[idx];
        const double Qy_i = Qy[idx];
        const double Qz_i = Qz[idx];

        const double G_i = G_norm[idx];

        const double omega = interpolate_omega(phi_i, params);

        double t4 = 0.0;
        double t5 = 0.0;
        double t6 = 0.0;
        double t7 = 0.0;
        double t8 = 0.0;

        for (int p = 0; p < NP; p++)
        {
            double cx_bar = (double)cx[p] - u_i;
            double cy_bar = (double)cy[p] - v_i;
            double cz_bar = (double)cz[p] - w_i;

            const int idxf = INDEX_F(i, j, k, p);
            double f = f1_RED[idxf] + f1_BLUE[idxf];

            t4 += f * cx_bar * cy_bar;
            t5 += f * cx_bar * cz_bar;
            t6 += f * cy_bar * cz_bar;
            t7 += f * (cx_bar * cx_bar - cy_bar * cy_bar);
            t8 += f * (cx_bar * cx_bar - cz_bar * cz_bar);
        }

        t_star[0] = rho_i;
        t_star[1] = Fx_i / 2.0;
        t_star[2] = Fy_i / 2.0;
        t_star[3] = Fz_i / 2.0;
        t_star[4] = t4 * (1.0 - omega);
        t_star[5] = t5 * (1.0 - omega);
        t_star[6] = t6 * (1.0 - omega);
        t_star[7] = t7 * (1.0 - omega) - (Qx_i - Qy_i) * (omega - 2.0) / 2.0;
        t_star[8] = t8 * (1.0 - omega) - (Qx_i - Qz_i) * (omega - 2.0) / 2.0;
        t_star[9] = Qx_i / 2.0 + Qy_i / 2.0 + Qz_i / 2.0 + 3.0 * pressure_i;
        t_star[10] = Fx_i / 6.0;
        t_star[11] = Fx_i / 6.0;
        t_star[12] = Fy_i / 6.0;
        t_star[13] = Fy_i / 6.0;
        t_star[14] = Fz_i / 6.0;
        t_star[15] = Fz_i / 6.0;
        t_star[16] = 0.0;
        t_star[17] = pressure_i / 3.0;
        t_star[18] = pressure_i / 3.0;
        t_star[19] = pressure_i / 3.0;
        t_star[20] = 0.0;
        t_star[21] = 0.0;
        t_star[22] = 0.0;
        t_star[23] = Fx_i / 18.0;
        t_star[24] = Fy_i / 18.0;
        t_star[25] = Fz_i / 18.0;
        t_star[26] = pressure_i / 9.0;

        central_to_raw(t_star, m_star, u_i, v_i, w_i);

        raw_to_pop(m_star, f_star);

        // Mixing
        for (int p = 0; p < NP; p++)
        {
            const int idxf = INDEX_F(i, j, k, p);

            f2_RED[idxf] = rho_RED_i / rho_i * f_star[p];
            f2_BLUE[idxf] = rho_BLUE_i / rho_i * f_star[p];
        }

        if (G_i > 1e-15)
        {
            const double nx_i = nx[idx];
            const double ny_i = ny[idx];
            const double nz_i = nz[idx];

            for (int p = 1; p < NP; p++)
            {
                const double feq_i = 3.0*wp[p]*pressure_i;
                const double nc = nx_i * (double)cx[p] + ny_i * (double)cy[p] + nz_i * (double)cz[p];

                const double mom_exchange = beta * rho_RED_i * rho_BLUE_i / (rho_i * rho_i) * nc * feq_i;
                f2_RED[INDEX_F(i, j, k, p)] += mom_exchange;
                f2_BLUE[INDEX_F(i, j, k, p)] -= mom_exchange;
            }
        }
    }
}