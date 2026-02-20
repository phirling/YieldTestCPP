/*!
 * \file        
 * \date        02/2026
 * \author      Patrick Hirling
 * \brief       
 * \details
 */

#include <string>
#include "vars.h"

/* Abstract base class for yield tables */
class YieldTable
{
  public:
    YieldTable(const std::string & fname, const std::string & tablename, int ndim);
    
    virtual void get_yields(double& total_ejected_mass, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS],
      double const& progenitor_metallicity, double const& progenitor_mass) = 0;

    int get_Ndim() {return Ndim; }
    std::string get_name() {return name; }
    std::string get_filename() {return filename; }

  private:
    virtual void read_hdf5_yield_table(const std::string & fname) = 0;
    unsigned int Ndim;
    std::string name;
    std::string filename;
};

/* 1D yield table (only dependent on progenitor mass) */
class YieldTable1D : public YieldTable
{
  public:
    YieldTable1D(const std::string & fname, const std::string & tablename);
    ~YieldTable1D();

    void get_yields(double& total_ejected_mass, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS],
      double const& progenitor_mass);
      
    /* Allow calling with metallicity (ignored argument) */
    void get_yields(double& total_ejected_mass, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS],
      double const& progenitor_metallicity, double const& progenitor_mass) override
        {get_yields(total_ejected_mass, yields_mass_array, progenitor_mass);}

  private:
    void read_hdf5_yield_table(const std::string & fname) override;
    inline double linear_interpolation_1d_single_element(const double &val, int i, int k_elem);
    void linear_interpolation_1d_all_elements(const double &val, int i, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS]);

    unsigned int NStellarMasses;
    unsigned int NElements;

    double* stellar_masses;
    double* yields;

    /* TODO: add option to store table in log scale in x/y dimension */
    bool stellar_mass_in_log;
    bool yield_in_log;
};

/* 2D yield table (dependent on metallicity and progenitor mass) */
class YieldTable2D : public YieldTable
{
  public:
    YieldTable2D(const std::string & fname, const std::string & tablename);
    ~YieldTable2D();

    void get_yields(double& total_ejected_mass, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS],
      double const& progenitor_metallicity, double const& progenitor_mass);

  private:
    void read_hdf5_yield_table(const std::string & fname) override;
    void linear_interpolation_2d_all_elements(const double &val_Z, const double &val_M,
      int i, int j, double (&yields_mass_array)[NOCTUA_N_CHEM_ELEMENTS]);

    unsigned int NMetallicities;
    unsigned int NStellarMasses;
    unsigned int NElements;

    double* metallicities;
    double* stellar_masses;
    double* yields;

    bool metallicity_in_log;
    bool stellar_mass_in_log;
    bool yield_in_log;
};