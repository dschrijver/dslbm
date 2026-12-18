#include "../include/datatypes.h"
#include "../definitions.h"

void stream_distributions(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    READ_DIST(f2_RED)
    READ_DIST(f2_BLUE)

    WRITE_DIST(f1_RED)
    WRITE_DIST(f1_BLUE)

    FOR_DOMAIN
    {
        for (int p = 0; p < NP; p++)
        {
            const int ic = i - cx[p];
            const int jc = j - cy[p];
            const int kc = k - cz[p];

            f1_RED[INDEX_F(i, j, k, p)] = f2_RED[INDEX_F(ic, jc, kc, p)];
            f1_BLUE[INDEX_F(i, j, k, p)] = f2_BLUE[INDEX_F(ic, jc, kc, p)];
        }
    }
}