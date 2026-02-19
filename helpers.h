#include <hdf5.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*! \brief Read an integer attribute of a HDF5 object (with error handling)
 *
 *  \param obj_id HDF5 identifier of parent object (e.g. group, file, dataset)
 *  \param attr_name Name of the attribute to read
 *  \param buf Buffer to store the read value
 */
inline void read_hdf5_int_attr(hid_t obj_id, const char *attr_name, int *buf)
  {
    hid_t attr_id = H5Aopen(obj_id, attr_name, H5P_DEFAULT);
    if (attr_id < 0)
    {
      printf("Cannot find attribute '%s'\n", attr_name);
      exit(EXIT_FAILURE);
    }
    hid_t status = H5Aread(attr_id, H5T_NATIVE_INT, buf);
    if (status < 0)
    {
      printf("Cannot read attribute '%s'\n", attr_name);
      exit(EXIT_FAILURE);
    }
    H5Aclose(attr_id);
  }

/*! \brief Read an boolean attribute of a HDF5 object (with error handling)
 *
 *  \param obj_id HDF5 identifier of parent object (e.g. group, file, dataset)
 *  \param attr_name Name of the attribute to read
 *  \param buf Buffer to store the read value
 */
inline void read_hdf5_bool_attr(hid_t obj_id, const char *attr_name, bool *buf)
  {
    hid_t attr_id = H5Aopen(obj_id, attr_name, H5P_DEFAULT);
    if (attr_id < 0)
    {
      printf("Cannot find attribute '%s'\n", attr_name);
      exit(EXIT_FAILURE);
    }
    hid_t status = H5Aread(attr_id, H5T_NATIVE_HBOOL, buf);
    if (status < 0)
    {
      printf("Cannot read attribute '%s'\n", attr_name);
      exit(EXIT_FAILURE);
    }
    H5Aclose(attr_id);
  }

/* TODO: add equivalent helpers for char and bool attributes */

/*! \brief Checks that the dataspace of a HDF5 dataset has the expected size
 *
 *  This function reads the extent of a HDF5 dataspace and compares it to provided
 *  values (usually given as attributes or metadata). Used for sanity checking
 *
 *  \param obj_id HDF5 identifier of dataset
 *  \param ndim Number of dimensions of the dataset
 *  \param extent Array containing the expected size (extent) in each dimension
 */
void check_dataset_size(hid_t obj_id, int ndim, int extent[])
{
  hid_t space_id = H5Dget_space(obj_id);
  if (space_id < 0)
  {
    printf("Error opening dataspace\n");
    exit(EXIT_FAILURE);
  }
  if (H5Sget_simple_extent_ndims(space_id) != ndim)
  {
    printf("Dataspace is not %d-dimensional\n", ndim);
    exit(EXIT_FAILURE);
  }
  hsize_t dims[ndim];
  H5Sget_simple_extent_dims(space_id, dims, NULL);
  for (int k = 0 ; k < ndim ; ++k)
  {
    if (dims[k] != extent[k])
    {
      printf("Inconsistent table size at dimension k=%d. In metadata = %d, from dataset = %d\n", k, extent[k], dims[0]);
      exit(EXIT_FAILURE);
    }
  }
  H5Sclose(space_id);
}