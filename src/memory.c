#include <stdlib.h>
#include <string.h>

#include "../include/datatypes.h"

void allocate_bags(SimulationBag **sim, DistributionBag **dists, FieldBag **fields, ParamBag **params, Stencil **stencil)
{
    *sim = (SimulationBag *)malloc(sizeof(SimulationBag));
    *dists = (DistributionBag *)malloc(sizeof(DistributionBag));
    *fields = (FieldBag *)malloc(sizeof(FieldBag));
    *params = (ParamBag *)malloc(sizeof(ParamBag));
    *stencil = (Stencil *)malloc(sizeof(Stencil));

    (*sim)->params = (*params);
    (*sim)->dists = (*dists);
    (*sim)->fields = (*fields);
    (*sim)->stencil = (*stencil);
}

void allocate_stencil(SimulationBag *sim)
{
    Stencil *stencil = sim->stencil;

    int NP = stencil->NP;

    stencil->cx = (int *)malloc(NP * sizeof(int));
    stencil->cy = (int *)malloc(NP * sizeof(int));
    stencil->cz = (int *)malloc(NP * sizeof(int));
    stencil->wp = (double *)malloc(NP * sizeof(double));
    stencil->p_bounceback = (int *)malloc(NP * sizeof(int));
}

void allocate_distributions(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID
    UNPACK_STENCIL

    long malloc_size = (long)(NX_proc + 2) * (NY_proc + 2) * (NZ_proc + 2) * NP * sizeof(double);

    dists->f1_RED = (double *)malloc(malloc_size);
    dists->f2_RED = (double *)malloc(malloc_size);
    dists->f1_BLUE = (double *)malloc(malloc_size);
    dists->f2_BLUE = (double *)malloc(malloc_size);

    // Distribution buffers
    malloc_size = (long)NY_proc * NZ_proc * NP * sizeof(double);
    dists->send_buffer_x = (double *)malloc(malloc_size);
    dists->recv_buffer_x = (double *)malloc(malloc_size);

    malloc_size = (long)(NX_proc + 2) * NZ_proc * NP * sizeof(double);
    dists->send_buffer_y = (double *)malloc(malloc_size);
    dists->recv_buffer_y = (double *)malloc(malloc_size);

    malloc_size = (long)(NX_proc + 2) * (NY_proc + 2) * NP * sizeof(double);
    dists->send_buffer_z = (double *)malloc(malloc_size);
    dists->recv_buffer_z = (double *)malloc(malloc_size);

}

void allocate_fields(SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

    long malloc_size = (long)(NX_proc + 2) * (NY_proc + 2) * (NZ_proc + 2) * sizeof(double);

    // Densities and composition
    fields->rho = (double *)malloc(malloc_size);
    fields->phi = (double *)malloc(malloc_size);
    fields->rho_RED = (double *)malloc(malloc_size);
    fields->rho_BLUE = (double *)malloc(malloc_size);
    fields->pressure = (double *)malloc(malloc_size);

    // Velocities
    fields->u = (double *)malloc(malloc_size);
    fields->v = (double *)malloc(malloc_size);
    fields->w = (double *)malloc(malloc_size);

    // Forces
    fields->Fx = (double *)malloc(malloc_size);
    fields->Fy = (double *)malloc(malloc_size);
    fields->Fz = (double *)malloc(malloc_size);

    // Color-Gradient
    fields->G_norm = (double *)malloc(malloc_size);
    fields->Gx = (double *)malloc(malloc_size);
    fields->Gy = (double *)malloc(malloc_size);
    fields->Gz = (double *)malloc(malloc_size);
    fields->nx = (double *)malloc(malloc_size);
    fields->ny = (double *)malloc(malloc_size);
    fields->nz = (double *)malloc(malloc_size);

    // Wen's correction
    fields->qx = (double *)malloc(malloc_size);
    fields->qy = (double *)malloc(malloc_size);
    fields->qz = (double *)malloc(malloc_size);
    fields->Qx = (double *)malloc(malloc_size);
    fields->Qy = (double *)malloc(malloc_size);
    fields->Qz = (double *)malloc(malloc_size);

    // Scalar buffers
    malloc_size = (long)(NY_proc + 2) * (NZ_proc + 2) * sizeof(double);
    fields->send_buffer_x = (double *)malloc(malloc_size);
    fields->recv_buffer_x = (double *)malloc(malloc_size);

    malloc_size = (long)(NX_proc + 2) * (NZ_proc + 2) * sizeof(double);
    fields->send_buffer_y = (double *)malloc(malloc_size);
    fields->recv_buffer_y = (double *)malloc(malloc_size);

    malloc_size = (long)(NX_proc + 2) * (NY_proc + 2) * sizeof(double);
    fields->send_buffer_z = (double *)malloc(malloc_size);
    fields->recv_buffer_z = (double *)malloc(malloc_size);
}

int get_VmRSS(ParamBag *params) 
{
    FILE *f = fopen("/proc/self/status", "r");
    char line[128];

    int VmRSS, total_VmRSS = 0;
    while (fgets(line, 128, f)) {
        if (strncmp(line, "VmRSS:", 6) == 0) {
            sscanf(line, "VmRSS: %d", &VmRSS);      
            break;
        }
    }
    fclose(f);

    MPI_Reduce(&VmRSS, &total_VmRSS, 1, MPI_INT, MPI_SUM, 0, params->comm_cart);

    return total_VmRSS;
}