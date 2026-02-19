#include <hdf5.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "vars.h"
#include "YieldTable.h"
#include "helpers.h"

/*! \brief Constructor for 1D Yield table
 *
 *  Reads in HDF5 file, allocates & initializes arrays + metadata
 *
 *  \param fname Path to HDF5 yield table file
 *  \param tablename Semantic name given to the yield table
 */
YieldTable1D::YieldTable1D(const std::string & fname, const std::string & tablename)
  : YieldTable(fname, tablename, 1), stellar_mass_in_log(false),  yield_in_log(false) // For now, no option to store in log scale
  {
    printf("NOCTUA: Setting up yield table '%s' from base file '%s'...\n", get_name().c_str(), get_filename().c_str());
    read_hdf5_yield_table(fname);
  }

/*! \brief Function that reads a formatted HDF5 yield table file
 *
 *  \param fname Path to HDF5 yield table file
 */
void YieldTable1D::read_hdf5_yield_table(const std::string & fname)
  {
    hid_t file_id, dset_id, dspace_id, dattr_id, group_id, status;
    const char *filename = fname.c_str();
    char dsetName[300];
    hsize_t dims[2];

    /* Open HDF5 file */
    file_id = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file_id < 0) {
      printf("NOCTUA: Error opening file \"%s\"\n", filename);
      exit(EXIT_FAILURE);
    }
    else {
      printf("NOCTUA: Successfully opened file \"%s\".\n", filename);
    }
    
    /* Open Yield group */
    group_id = H5Gopen1(file_id, "Yields");
    if (group_id < 0) {exit(EXIT_FAILURE);}

    /* Group attributes */
    int NElements, NMass;
    read_hdf5_int_attr(group_id, "NElements", &NElements);
    read_hdf5_int_attr(group_id, "NStellarMasses", &NMass);

    /* ---------------- Read stellar masses dataset ---------------- */
    /* Open dataset */
    dset_id = H5Dopen2(group_id, "StellarMasses", H5P_DEFAULT);
    if (dset_id < 0)
    {
      printf("NOCTUA: Cannot find stellar masses dataset\n");
      exit(EXIT_FAILURE);
    }

    /* Check that dataset size is consistent with size specified in attributes */
    int expected_extent_sm[1] = {NMass};
    check_dataset_size(dset_id, 1, expected_extent_sm);
    
    /* Allocate array and read dataset */
    stellar_masses = (double *)malloc(NMass * sizeof(double));
    status = H5Dread(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, stellar_masses);
    if (status < 0)
    {
      printf("NOCTUA: Error reading stellar masses dataset\n");
      exit(EXIT_FAILURE);
    } 

    H5Dclose(dset_id);

    /* ---------------- Read yields dataset ---------------- */
    /* Open dataset */
    dset_id = H5Dopen2(group_id, "ElementalYields", H5P_DEFAULT);
    if (dset_id < 0)
    {
      printf("NOCTUA: Cannot find yields dataset\n");
      exit(EXIT_FAILURE);
    }
    
    /* Check that dataset size is consistent with size specified in attributes */
    int expected_extent_yields[2] = {NElements, NMass};
    check_dataset_size(dset_id, 2, expected_extent_yields);

    /* Allocate array and read dataset */
    yields = (double *)malloc(NElements * NMass * sizeof(double));
    status = H5Dread(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, yields);
    if (status < 0)
    {
      printf("NOCTUA: Error reading yields dataset\n");
      exit(EXIT_FAILURE);
    }

    H5Dclose(dset_id);
    
    /* Set class attributes */
    this->NStellarMasses = NMass;
    this->NElements = NElements;
    /* TODO: bools for log tables */

    /* ----------------------------------------------------- */

    /* Test */
    printf("Stellar masses: [");
    for (size_t i = 0; i < NMass ; ++i)
    {
      printf(" %g ", stellar_masses[i]);
    }
    printf("]\n");

    printf("Carbon Yields: [");
    for (size_t i = 0; i < NMass ; ++i)
    {
      printf(" %g ", yields[2 * NMass + i]);
    }
    printf("]\n");
    printf("Oxygen Yields: [");
    for (size_t i = 0; i < NMass ; ++i)
    {
      printf(" %g ", yields[4 * NMass + i]);
    }
    printf("]\n");

    H5Gclose(group_id);
    H5Fclose(file_id);
  }

/*! \brief Get yields for a progenitor star as a function of its mass
 *
 *  \param total_ejected_mass Buffer to store the total ejecta mass
 *  \param yields_mass_array Buffer to store the individual elemental yields (size `NOCTUA_N_CHEM_ELEMENTS`)
 *  \param progenitor_mass Mass of (individual) progenitor star
 */
void YieldTable1D::get_yields(double& total_ejected_mass, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS],
  double const& progenitor_mass)
  {
    /* Ensure that the given mass is within table range */
    if (progenitor_mass < this->stellar_masses[0])
    {
      printf("Below\n");
      /* For now, set yields to zero outside table range */
      total_ejected_mass = 0;
      for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
        {
          yields_mass_array[k] = 0.0;
        }
    }
    else if (progenitor_mass > this->stellar_masses[this->NStellarMasses - 1])
    {
      printf("Above\n");
      /* For now, set yields to zero outside table range */
      total_ejected_mass = 0;
      for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
        {
          yields_mass_array[k] = 0.0;
        }
    }
    else
    {
      /* Find interpolation point */
      int i = 0;
      while(progenitor_mass > this->stellar_masses[i + 1])
        {++i;}
      printf("Interpolation point: i=%d\n",i);

      /* Do linear interpolation for all 10 elements */
      linear_interpolation_1d_all_elements(progenitor_mass, i, yields_mass_array);

      /* Also compute total ejected mass (sum of yields of all elements) */
      total_ejected_mass = 0;
      for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
        {
          total_ejected_mass += yields_mass_array[k];
        } 
    }

  }

/*! \brief Linear interpolation helper function for a single element
 *
 *  Returns yield only for one chosen element. This is used mainly for testing.
 *
 *  \param val Input value for table (stellar mass)
 *  \param i Interpolation point
 *  \param k_elem Element index
 *  \return Yield of element `k_elem`
 */
inline double YieldTable1D::linear_interpolation_1d_single_element(const double &val, int i, int k_elem)
{
  double *x = this->stellar_masses;
  double *y = this->yields;
  int j = NStellarMasses * k_elem;
  return y[j] + ((y[j + 1] - y[j]) / (x[i + 1] - x[i])) * (val - x[i]);
}

/*! \brief Linear interpolation helper function
 *
 *  Returns yield only for all `NOCTUA_N_CHEM_ELEMENTS` elements.
 *
 *  \param val Input value for table (stellar mass)
 *  \param i Interpolation point
 *  \param yields_mass_array Buffer to store computed yields
 */
void YieldTable1D::linear_interpolation_1d_all_elements(const double &val, int i, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS])
{
  double *x = this->stellar_masses;
  double *y = this->yields;
  int j;
  for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
  {
    /* 2D indexing and do linear interp for element k */
    j = NStellarMasses * k + i;
    yields_mass_array[k] = y[j] + ((y[j + 1] - y[j]) / (x[i + 1] - x[i])) * (val - x[i]);
  }
}

YieldTable::YieldTable(const std::string & fname, const std::string & tablename, int ndim)
  : filename(fname), name(tablename), Ndim(ndim) {}

YieldTable1D::~YieldTable1D()
  {
    free(stellar_masses);
    free(yields);
    printf("Deallocated yield table\n");
  }