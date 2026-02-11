#include <hdf5.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "YieldTable.h"

int main()
{
    YieldTable1D YT1("../yields_LC2018_XXXAv000.hdf5", "Test yield table A");

    double test_mass;
    double ejected_mass;
    double testyields[NOCTUA_N_CHEM_ELEMENTS];

    test_mass = 14;
    printf("\n Testing with star of mass=%g...\n", test_mass);
    YT1.get_yields(ejected_mass, testyields, test_mass);
    printf("Total ejected mass = %g\n", ejected_mass);
    printf("Full yields: [");
    for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
    {
        printf(" %g ",testyields[k]);
    }
    printf("]\n");

    test_mass = 22;
    printf("\n Testing with star of mass=%g...\n", test_mass);
    YT1.get_yields(ejected_mass, testyields, test_mass);
    printf("Total ejected mass = %g\n", ejected_mass);
    printf("Full yields: [");
    for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
    {
        printf(" %g ",testyields[k]);
    }
    printf("]\n");

    test_mass = 35;
    printf("\n Testing with star of mass=%g...\n", test_mass);
    YT1.get_yields(ejected_mass, testyields, test_mass);
    printf("Total ejected mass = %g\n", ejected_mass);
    printf("Full yields: [");
    for (int k=0 ; k < NOCTUA_N_CHEM_ELEMENTS ; ++k)
    {
        printf(" %g ",testyields[k]);
    }
    printf("]\n");

    return 0;
}