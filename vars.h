#define NOCTUA_N_CHEM_ELEMENTS 10
#define MAXLEN_PATH 512

/* Element index macros */
#define NOCTUA_IDX_HYDROGEN 0  // Careful! In SGCHEM, hydrogen and helium abundances are assumed perfectly constant !
#define NOCTUA_IDX_HELIUM 1
#define NOCTUA_IDX_CARBON 2
#define NOCTUA_IDX_NITROGEN 3
#define NOCTUA_IDX_OXYGEN 4
#define NOCTUA_IDX_NEON 5
#define NOCTUA_IDX_MAGNESIUM 6
#define NOCTUA_IDX_SILICON 7
#define NOCTUA_IDX_IRON 8
#define NOCTUA_IDX_OTHERMETALS 9

/* This value is copied from GFM for now */
#define NOCTUA_SOLAR_METALLICITY 0.0127