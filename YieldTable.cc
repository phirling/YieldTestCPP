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
  : YieldTable(fname, tablename, 1)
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

    read_hdf5_bool_attr(dset_id, "is_log", &this->stellar_mass_in_log);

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
    
    read_hdf5_bool_attr(dset_id, "is_log", &this->yield_in_log);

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

    printf("NOCTUA_INIT: Successfully initialized yield table. NMass=%d (log: %d), NElem=%d, Yields in log: %d\n",
      this->NStellarMasses, this->stellar_mass_in_log,
      this->NElements, this->yield_in_log);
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
    /* First, convert things to log if needed */
    double val_M;
    if (this->stellar_mass_in_log)
    {
      val_M = log10(progenitor_mass);
    }
    else
    {
      val_M = progenitor_mass;
    }

    /* Treat boundary cases */
    /* For mass, set yields to zero outside mass range */
    if ((val_M < this->stellar_masses[0]) || (val_M > this->stellar_masses[NStellarMasses-1]))
    {
      total_ejected_mass = 0;
      for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
        {
          yields_mass_array[k] = 0.0;
        }
      return;
    }
    else
    {
      /* Find interpolation point */
      int i = 0;
      while(val_M > this->stellar_masses[i + 1])
        {++i;}
      printf("Interpolation point: i=%d\n",i);

      /* Do linear interpolation for all 10 elements */
      linear_interpolation_1d_all_elements(val_M, i, yields_mass_array);

      /* Convert from log if needed */
      if (this->yield_in_log)
      {
        for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
          {
            yields_mass_array[k] = pow(10, yields_mass_array[k]);
          }
      }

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

/*! \brief Constructor for 2D Yield table
 *
 *  Reads in HDF5 file, allocates & initializes arrays + metadata
 *
 *  \param fname Path to HDF5 yield table file
 *  \param tablename Semantic name given to the yield table
 */
YieldTable2D::YieldTable2D(const std::string & fname, const std::string & tablename)
  : YieldTable(fname, tablename, 1)
  {
    printf("NOCTUA: Setting up yield table '%s' from base file '%s'...\n", get_name().c_str(), get_filename().c_str());
    read_hdf5_yield_table(fname);
  }

/*! \brief Function that reads a formatted HDF5 yield table file
 *
 *  \param fname Path to HDF5 yield table file
 */
void YieldTable2D::read_hdf5_yield_table(const std::string & fname)
  {
    hid_t file_id, dset_id, dspace_id, dattr_id, group_id, status;
    const char *filename = fname.c_str();
    char dsetName[300];
    hsize_t dims[3];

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
    int NMet, NElements, NMass;
    read_hdf5_int_attr(group_id, "NMet", &NMet);
    read_hdf5_int_attr(group_id, "NElements", &NElements);
    read_hdf5_int_attr(group_id, "NStellarMasses", &NMass);

    printf("NMetallicities = %d, NStellarMasses = %d, NElements = %d\n", NMet, NMass, NElements);


    /* ---------------- Read metallicities dataset ---------------- */
    /* Open dataset */
    dset_id = H5Dopen2(group_id, "Metallicities", H5P_DEFAULT);
    if (dset_id < 0)
    {
      printf("NOCTUA: Cannot find metallicities dataset\n");
      exit(EXIT_FAILURE);
    }

    read_hdf5_bool_attr(dset_id, "is_log", &this->metallicity_in_log);

    /* Check that dataset size is consistent with size specified in attributes */
    int expected_extent_sZ[1] = {NMet};
    check_dataset_size(dset_id, 1, expected_extent_sZ);
    
    /* Allocate array and read dataset */
    metallicities = (double *)malloc(NMet * sizeof(double));
    status = H5Dread(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, metallicities);
    if (status < 0)
    {
      printf("NOCTUA: Error reading metallicities dataset\n");
      exit(EXIT_FAILURE);
    } 

    H5Dclose(dset_id);

    /* ---------------- Read stellar masses dataset ---------------- */
    /* Open dataset */
    dset_id = H5Dopen2(group_id, "StellarMasses", H5P_DEFAULT);
    if (dset_id < 0)
    {
      printf("NOCTUA: Cannot find stellar masses dataset\n");
      exit(EXIT_FAILURE);
    }

    read_hdf5_bool_attr(dset_id, "is_log", &this->stellar_mass_in_log);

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
    
    read_hdf5_bool_attr(dset_id, "is_log", &this->yield_in_log);

    /* Check that dataset size is consistent with size specified in attributes */
    int expected_extent_yields[3] = {NMet, NMass, NElements};
    check_dataset_size(dset_id, 3, expected_extent_yields);

    /* Allocate array and read dataset */
    yields = (double *)malloc(NMet * NElements * NMass * sizeof(double));
    status = H5Dread(dset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, yields);
    if (status < 0)
    {
      printf("NOCTUA: Error reading yields dataset\n");
      exit(EXIT_FAILURE);
    }

    H5Dclose(dset_id);
    
    /* Set class attributes */
    this->NMetallicities = NMet;
    this->NStellarMasses = NMass;
    this->NElements = NElements;
    printf("Metallicities/masses/yields in log: %d / %d / %d\n", metallicity_in_log, stellar_mass_in_log, yield_in_log);

    /* ----------------------------------------------------- */

    /* Test */
    printf("Metallicities: [");
    for (size_t i = 0; i < NMet ; ++i)
    {
      printf(" %g ", pow(10, metallicities[i]));
    }
    printf("]\n");

    printf("Stellar masses: [");
    for (size_t i = 0; i < NMass ; ++i)
    {
      printf(" %g ", stellar_masses[i]);
    }
    printf("]\n");

    printf("Carbon Yields (first met bin): [");
    for (size_t i = 0; i < NMass ; ++i)
    {
      printf(" %g ", pow(10,yields[0 * NMass * NElements + i * NElements + 2]));
    }
    printf("]\n");
    printf("Oxygen Yields (third met bin): [");
    for (size_t i = 0; i < NMass ; ++i)
    {
      printf(" %g ", pow(10, yields[2 * NMass * NElements + i * NElements + 4]));
    }
    printf("]\n");

    H5Gclose(group_id);
    H5Fclose(file_id);

    printf("NOCTUA_INIT: Successfully initialized yield table. NZ=%d (log: %d), NMass=%d (log: %d), NElem=%d, Yields in log: %d\n",
      this->NMetallicities, this->metallicity_in_log,
      this->NStellarMasses, this->stellar_mass_in_log,
      this->NElements, this->yield_in_log);
  }

/*
Note
----
Recall that the yields are stored as a 3D array in C-ordering, such that
yields[i,j,k] means Yield of element k at stellar mass j and metallicity i
and
yields[i,j,k] = NStellarMasses * NElements * i + NElements * j + k
*/

/*! \brief Linear interpolation helper function
 *
 *  Returns yield only for all `NOCTUA_N_CHEM_ELEMENTS` elements.
 *  Note that this function works fully in the internal units of
 *  the table, e.g. if metallicities are stored in log, `val_Z`
 *  should be a log(Z) value. It also makes no checks about the
 *  interpolation indices, and should only be used as a helper.
 *
 *  \param val_Z Input value for table (metallicity)
 *  \param val_M Input value for table (stellar mass)
 *  \param i Interpolation point in metallicity
 *  \param j Interpolation point in stellar mass
 *  \param yields_mass_array Buffer to store computed yields
 */
void YieldTable2D::linear_interpolation_2d_all_elements(const double &val_Z, const double &val_M,
  int i, int j, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS])
{
  /* Convenient quantities */
  double *x = this->metallicities;
  double *y = this->stellar_masses;
  double *z = this->yields;
  double fxy0, fxy1;
  double Delta_x = x[i + 1] - x[i];
  double dx = val_Z - x[i];
  double Delta_y = y[j + 1] - y[j];
  double dy = val_M - y[j];

  /* 3D indexing into yield array */
  int ij00 = NStellarMasses * NElements * (i) + NElements * (j);
  int ij10 = NStellarMasses * NElements * (i+1) + NElements * (j);
  int ij01 = NStellarMasses * NElements * (i) + NElements * (j+1);
  int ij11 = NStellarMasses * NElements * (i+1) + NElements * (j+1);
  for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
  {
    /* Do bilinear interpolation */
    fxy0 = z[ij00 + k] + dx/Delta_x * (z[ij10 + k] - z[ij00 + k]);
    fxy1 = z[ij01 + k] + dx/Delta_x * (z[ij11 + k] - z[ij01 + k]);
    yields_mass_array[k] = fxy0 + dy / Delta_y * (fxy1 - fxy0);
  }
}

/*! \brief Get yields for a progenitor star as a function of its mass
 *
 *  \param total_ejected_mass Buffer to store the total ejecta mass
 *  \param yields_mass_array Buffer to store the individual elemental yields (size `NOCTUA_N_CHEM_ELEMENTS`)
 *  \param progenitor_metallicity Metallicity of (individual) progenitor star (in units of solar metallicity)
 *  \param progenitor_mass Mass of (individual) progenitor star (in units of solar mass)
 */
void YieldTable2D::get_yields(double& total_ejected_mass, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS],
      double const& progenitor_metallicity, double const& progenitor_mass)
  {
    /* First, convert things to log if needed */
    double val_Z, val_M;
    if (this->metallicity_in_log)
    {
      val_Z = log10(progenitor_metallicity);
    }
    else
    {
      val_Z = progenitor_metallicity;
    }
    if (this->stellar_mass_in_log)
    {
      val_M = log10(progenitor_mass);
    }
    else
    {
      val_M = progenitor_mass;
    }

    /* Treat boundary cases */
    /* For metallicity, we clip the value to table edges */
    if (val_Z < this->metallicities[0])
    {
      val_Z = this->metallicities[0];
    }
    if (val_Z > this->metallicities[NMetallicities - 1])
    {
      val_Z = this->metallicities[NMetallicities - 1];
    }
    /* For mass, set yields to zero outside mass range */
    if ((val_M < this->stellar_masses[0]) || (val_M > this->stellar_masses[NStellarMasses-1]))
    {
      total_ejected_mass = 0;
      for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
        {
          yields_mass_array[k] = 0.0;
        }
      return;
    }

    /* Find interpolation points */
    int i = 0;
    int j = 0;
    while(val_Z > this->metallicities[i + 1])
      {++i;}
    while(val_M > this->stellar_masses[j + 1])
      {++j;}
    printf("Interpolation points: i=%d, j=%d\n",i,j);

    /* Do linear interpolation for all 10 elements */
    linear_interpolation_2d_all_elements(val_Z, val_M, i, j, yields_mass_array);

    /* Convert from log if needed */
    if (this->yield_in_log)
    {
      for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
        {
          yields_mass_array[k] = pow(10, yields_mass_array[k]);
        }
    }

    /* Also compute total ejected mass (sum of yields of all elements) */
    total_ejected_mass = 0;
    for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
      {
        total_ejected_mass += yields_mass_array[k];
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

YieldTable2D::~YieldTable2D()
  {
    free(metallicities);
    free(stellar_masses);
    free(yields);
    printf("Deallocated yield table\n");
  }