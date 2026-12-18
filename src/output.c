#include <hdf5.h>

#include "../include/datatypes.h"
#include "../definitions.h"
#include "../include/output.h"

void output_field(double *field, char *fieldname, hid_t loc_id, SimulationBag *sim)
{
    UNPACK_BAGS
    UNPACK_GRID

    // Create dataset
    hid_t dset_id = H5Dcreate2(loc_id, fieldname, H5T_NATIVE_DOUBLE, params->filespace, H5P_DEFAULT, params->dcpl_id, H5P_DEFAULT);

    // File hyperslab
    hsize_t start_file[3] = {i_start, j_start, k_start};
    hsize_t count[3] = {NX_proc, NY_proc, NZ_proc};
    H5Sselect_hyperslab(params->filespace, H5S_SELECT_SET, start_file, NULL, count, NULL);

    // Process hyperslab
    hsize_t start_proc[3] = {1, 1, 1};
    H5Sselect_hyperslab(params->memspace, H5S_SELECT_SET, start_proc, NULL, count, NULL);

    // Write data
    H5Dwrite(dset_id, H5T_NATIVE_DOUBLE, params->memspace, params->filespace, params->dxpl_id, field);

    H5Dclose(dset_id);
}

void output_data(SimulationBag *sim)
{
    UNPACK_BAGS

    char filename[32];

    int t = params->t;

    // Create file
    sprintf(filename, "data_%d.h5", params->n_output);
    hid_t file_id = H5Fcreate(filename, H5F_ACC_TRUNC, H5P_DEFAULT, params->fapl_id);

    // Write time
    hid_t dset_scalar = H5Dcreate2(file_id, "t", H5T_NATIVE_INT, params->scalar_space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dset_scalar, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &t);
    H5Dclose(dset_scalar);

    hid_t cg = H5Gcreate2(file_id, "/cg", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    output_field(fields->rho, "rho", file_id, sim);
    output_field(fields->phi, "phi", file_id, sim);
    output_field(fields->rho_RED, "rho_RED", file_id, sim);
    output_field(fields->rho_BLUE, "rho_BLUE", file_id, sim);
    output_field(fields->pressure, "pressure", file_id, sim);

    // Velocities
    output_field(fields->u, "u", file_id, sim);
    output_field(fields->v, "v", file_id, sim);
    output_field(fields->w, "w", file_id, sim);

    // Forces
    output_field(fields->Fx, "Fx", file_id, sim);
    output_field(fields->Fy, "Fy", file_id, sim);
    output_field(fields->Fz, "Fz", file_id, sim);

    // Color-Gradient
    output_field(fields->G_norm, "G_norm", cg, sim);
    output_field(fields->Gx, "Gx", cg, sim);
    output_field(fields->Gy, "Gy", cg, sim);
    output_field(fields->Gz, "Gz", cg, sim);
    output_field(fields->nx, "nx", cg, sim);
    output_field(fields->ny, "ny", cg, sim);
    output_field(fields->nz, "nz", cg, sim);

    // Close groups
    H5Gclose(cg);

    // Close file
    H5Fflush(file_id, H5F_SCOPE_GLOBAL);
    H5Fclose(file_id);

    params->n_output++;
}