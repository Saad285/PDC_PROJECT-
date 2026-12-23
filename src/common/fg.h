/* ============================================================
 * File   : src/common/fg.h
 * Author : Muhammad Saad Zia (232394)
 *
 * (header file: types and declarations, no function bodies)
 * ============================================================ */
/* =============================================================================
 * fg.h -- FireGrid common core (strict C11)
 *
 * Shared by every implementation (sequential / pthreads / OpenMP / MPI /
 * hybrid).  The cellular-automaton model (Alexandridis et al., 2008) and the
 * deterministic hash PRNG are adapted from the starting-point repository
 *   https://github.com/Vinnu124/WildFire-Simulation-IPC   (see NOTICE.md)
 * but the data layout, the block/halo abstraction, the drivers and all
 * parallel code in FireGrid are new.
 *
 * KEY DESIGN IDEA: the whole simulation is a *pure function* of
 * (global cell coordinates, step, config).  Terrain, ignition and the random
 * numbers depend only on global (i, j, step), never on thread/rank identity or
 * execution order.  Therefore every parallel version must reproduce the
 * sequential result bit-for-bit, which gives us an exact correctness oracle.
 * ===========================================================================*/
/* Include guard: compile this header only once */
#ifndef FG_H
/* Mark the header as included */
#define FG_H

/* Fixed-size integer types such as uint8_t */
#include <stdint.h>
/* size_t and ptrdiff_t */
#include <stddef.h>
/* FILE and printf */
#include <stdio.h>

/* ---- cell states (kept identical to the original repository) ------------- */
/* Cell state: cannot burn (road, river, border) */
#define FG_NOFUEL   1   /* road / water / rock / grid border (never burns)   */
/* Cell state: vegetation that has not burned */
#define FG_UNBURNED 2   /* vegetation                                         */
/* Cell state: on fire now */
#define FG_BURNING  3
/* Cell state: already burned */
#define FG_BURNED   4

/* ---- model constants (Alexandridis et al. 2008, as used by the original) -- */
/* Base ignition probability */
#define FG_P_H       0.58f
/* Wind speed coefficient */
#define FG_C1        0.045f
/* Wind direction coefficient */
#define FG_C2        0.131f
/* Slope coefficient */
#define FG_A_SLOPE   0.078f
/* Chance a burning cell keeps burning (original model) */
#define FG_P_CONTINUE 0.50f

/* All settings of one simulation */
typedef struct {
    /* Grid width and height */
    int      M;            /* grid is M x M                                  */
    /* Maximum time steps */
    int      steps;        /* maximum number of time steps                   */
    /* Wind speed */
    float    wind_speed;   /* m/s                                            */
    /* Wind direction */
    float    wind_dir;     /* degrees                                        */
    /* Size of one cell in metres */
    float    cell;         /* cell edge length (m)                           */
    /* Seed for terrain and fire */
    unsigned seed;         /* terrain / fire seed                            */
    /* ---- environmental model (docs/environment_model.md). env == 0 reproduces the ORIGINAL model
     *      bit for bit; env == 1 activates the fields below.  In env mode wind_speed is in m/s
     *      (the CLI takes km/h) and wind_dir is the meteorological bearing the wind blows FROM. ---- */
    /* Switch for the environmental model */
    int      env;          /* 1 = environmental model active                                       */
    /* Which wind formula to use */
    int      wind_model;   /* 0 = cosine: exp(c1 V cos(phi))  (default, never below no-wind at the flanks)
                            * 1 = Alexandridis 2008 as published: exp(c1 V) exp(c2 V (cos(phi)-1)) */
    /* Air temperature */
    float    temp_c;       /* air temperature (deg C), allowed -10 .. 50                           */
    /* Relative humidity */
    float    rh_pct;       /* relative humidity (%), allowed 0 .. 100                              */
    /* Fuel type */
    int      fuel;         /* 0 = mixed landscape, 1 dry grass, 2 shrubs, 3 normal forest, 4 dense forest */
    /* Ignition row in percent */
    float    ign_row_pct;  /* ignition centre as % of grid height (<0 = original default position) */
    /* Ignition column in percent */
    float    ign_col_pct;  /* ignition centre as % of grid width                                   */
/* End of the configuration structure */
} FGConfig;

/* 3x3 table of wind factors, one per neighbour */
typedef struct { float w[3][3]; } FGWind;
/* Cell counts of one step */
typedef struct { long burning, burned, unburned; } FGCounts;

/* ---- generic command-line options shared by all drivers ------------------- */
/* Options that are not part of the physics */
typedef struct {
    /* CSV output file */
    const char *csv;        /* per-step statistics file (or NULL)            */
    /* Folder for frame files */
    const char *dump_dir;   /* directory for frames (or NULL)                */
    /* How often to save a frame */
    int         dump_every; /* frame period, 0 = only final frame            */
    /* Run evacuation analysis or not */
    int         evac;       /* run emergency-response analysis at the end    */
    /* Hide progress messages */
    int         quiet;
/* End of the options structure */
} FGOpts;

/* Fill a configuration with defaults */
void fg_config_default(FGConfig *c);
/* returns 1 if argv[*i] (and possibly its value) was consumed */
/* Read one common command-line option */
int  fg_parse_common(FGConfig *c, FGOpts *o, int argc, char **argv, int *i);
/* Print help for the common options */
void fg_usage_common(void);
/* Build the wind factor table */
void fg_wind_init(FGWind *w, float speed, float dir_deg);

/* ---- environmental model API ---------------------------------------------- */
/* Number of fuel types */
#define FG_N_FUEL 4
/* Names of the fuel types */
extern const char *const fg_fuel_names[5];          /* [1..4] */
/* Derived environment values shown to the user */
typedef struct {
    /* Temperature in Fahrenheit and fuel moisture */
    double temp_f, emc_pct;                         /* air temp (F) and equilibrium moisture content (%) */
    /* Per fuel: load, extinction moisture, moisture, damping */
    double load[5], mx[5], moisture[5], eta[5];     /* kg/m2, extinction %, dead-fuel moisture %, damping 0..1 */
    /* Per fuel: spread factor, wind reduction, wind speed, burn chance */
    double k[5], waf[5], veff[5], pcont[5];
    /* Per fuel: ignition chance with, across and against wind */
    double p_with[5], p_cross[5], p_against[5];     /* ignition prob. per burning neighbour, flat terrain */
/* End of the environment info structure */
} FGEnvInfo;
/* Compute those values */
void fg_env_info(const FGConfig *c, FGEnvInfo *out);
/* Convert "N", "NE" or degrees into a number */
int  fg_parse_compass(const char *s, float *deg);   /* "N","NE",...,"NW" or degrees; 0 on success */
/* static susceptibility maps for the UI: fuel code, mean 8-neighbour ignition probability (x255), elevation (x255) */
/* Build fuel, risk and elevation maps */
int  fg_env_maps(const FGConfig *c, uint8_t *fuel, uint8_t *risk, uint8_t *elev);

/* ---- a block = a contiguous strip of rows owned by one worker -------------
 * Local row l (1..nrows) <-> global row row0 + l - 1.  Local rows 0 and
 * nrows+1 are halo ("ghost") rows holding the neighbours' edge rows.  The
 * sequential/pthreads/OpenMP versions use a single block that covers the whole
 * grid (row0 = 0, nrows = M); MPI gives each rank its own block.
 * Static layers (vegetation, density, elevation) are generated locally, so no
 * rank ever needs the whole terrain.                                          */
/* A block is the strip of rows owned by one worker */
typedef struct {
    /* Pointer to the settings */
    const FGConfig *cfg;
    /* Wind table */
    FGWind   wm;
    /* Grid size, first global row and number of rows */
    int      M, row0, nrows;
    /* Vegetation (or fuel code) and density layers */
    uint8_t *veg, *den;      /* (nrows+2)*M */
    /* Elevation layer */
    float   *elev;           /* (nrows+2)*M */
    /* environmental model (only used when cfg->env): the vegetation layer then holds the FUEL CODE
     * 1..4 (dry grass, shrubs, normal forest, dense forest) and these tables are precomputed once:
     *   pk[fuel][(di+1)*3+(dj+1)] = p_h * k_fuel * eta_moisture * p_wind * w_distance
     *   pcont[fuel]               = probability that a burning cell keeps burning next step        */
    /* 1 if the environmental model is on */
    int      env;
    /* Precomputed ignition probabilities per fuel and neighbour */
    float    pk[5][9];
    /* Precomputed keep-burning chance per fuel */
    float    pcont[5];
/* End of the block structure */
} FGBlock;

/* ignition probability of cell (l,j) caused by the burning neighbour at offset (di,dj) (same code as the kernel) */
/* Ignition probability caused by one neighbour */
float fg_ignite_prob(const FGBlock *b, int l, int j, int di, int dj);
/* Allocate a block */
int  fg_block_alloc(FGBlock *b, const FGConfig *cfg, int row0, int nrows);
/* Free a block */
void fg_block_free(FGBlock *b);
/* fill state for local rows 0..nrows+1 (halo rows outside the grid = NOFUEL) */
/* Create the starting state of a block */
void fg_block_init_state(const FGBlock *b, uint8_t *state);
/* static layers (+ state if non-NULL) for local rows [l0,l1): lets drivers parallelise terrain generation */
/* Generate only some rows (used for parallel setup) */
void fg_block_gen_rows(const FGBlock *b, uint8_t *state, int l0, int l1);
/* Rows l0..l1-1 of `next` from `cur`.  Accumulates counts of the new states and, if
 * rowwork != NULL (2 ints per local row): rowwork[2l] += 1 when row l was fully scanned
 * (not skipped), rowwork[2l+1] += fire-interaction evaluations.  Used for load balancing. */
/* Tuning switch (default 1): rows whose 3-row neighbourhood contains no burning cell cannot change,
 * so they are copied instead of scanned.  Output is bit-identical; --no-skip disables it (naive kernel). */
/* Switch for skipping rows with no fire */
extern int fg_skip_quiet;
/* Advance some rows by one time step (the core function) */
void fg_step_rows(const FGBlock *b, const uint8_t *cur, uint8_t *next,
                  /* Remaining parameters of the step function */
                  int l0, int l1, int step, FGCounts *c, int32_t *rowwork);

/* ---- helpers -------------------------------------------------------------- */
/* Fingerprint of a grid, to compare results */
uint64_t fg_checksum(const uint8_t *state, long n);       /* FNV-1a 64 */
/* Current time in seconds */
double   fg_now(void);                                    /* monotonic seconds */
/* Open a CSV file and write its header */
int      fg_csv_open(FILE **f, const char *path);
/* Write one CSV row */
void     fg_csv_row(FILE *f, int step, const FGCounts *c);
/* machine-readable summary line parsed by the benchmark scripts */
/* Print the machine-readable RESULT line */
void     fg_print_result(const char *impl, const FGConfig *c, int workers,
                         /* Workers, steps and results */
                         int steps_run, long burned_total, uint64_t checksum,
                         /* Timings and extra fields */
                         double t_init, double t_sim, const char *extra);

/* ---- frames for the Python visualiser (format "FGF1") --------------------- */
/* Save a frame file for visualisation */
void fg_dump_frame(const char *dir, int M, int step, const uint8_t *state,
                   /* Optional population and flag layers */
                   const uint8_t *pop, const uint8_t *flags);

/* ---- plain sequential driver (also used per-task by the MPI ensemble) ----- */
/* Result of a sequential run */
typedef struct {
    /* Steps actually simulated */
    int      steps_run;
    /* Total burned cells */
    long     burned_total;      /* burned + still burning at the end */
    /* Fingerprint of the final grid */
    uint64_t checksum;
    /* Setup time and simulation time */
    double   t_init, t_sim;
    /* Final grid */
    uint8_t *state;             /* M*M, malloc'ed, caller frees      */
/* End of the result structure */
} FGResult;
/* Run the whole simulation on one thread */
int fg_run_serial(const FGConfig *c, const FGOpts *o, FGResult *r);

/* ---- emergency-response extension (secondary feature) --------------------- */
/* Result of the evacuation analysis */
typedef struct {
    /* All people */
    long   population_total;
    /* People inside the fire */
    long   pop_in_fire;         /* people in cells that are burning or burned  */
    /* People close to the fire */
    long   pop_at_risk;         /* unburned cells within hazard radius of fire */
    /* People with no way to a shelter */
    long   pop_unreachable;     /* at-risk people with no route to a shelter   */
    /* Average route length */
    double mean_route_cells;    /* mean route length (cells) of reachable ones */
    /* Longest route */
    int    max_route_cells;
    /* Number of shelters */
    int    n_shelters;
    /* Distance counted as dangerous */
    int    hazard_radius;
/* End of the evacuation structure */
} FGEvac;
/* Run the evacuation analysis */
int  fg_evac_analyze(const FGConfig *c, const uint8_t *state, int hazard_radius,
                     /* Outputs of the analysis */
                     FGEvac *out, uint8_t *pop_img, uint8_t *flags_img);
/* Print the evacuation report */
void fg_evac_print(const FGEvac *e, const FGConfig *c);

/* End of the include guard */
#endif
