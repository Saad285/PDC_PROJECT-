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
#ifndef FG_H
#define FG_H

#include <stdint.h>
#include <stddef.h>
#include <stdio.h>

/* ---- cell states (kept identical to the original repository) ------------- */
#define FG_NOFUEL   1   /* road / water / rock / grid border (never burns)   */
#define FG_UNBURNED 2   /* vegetation                                         */
#define FG_BURNING  3
#define FG_BURNED   4

/* ---- model constants (Alexandridis et al. 2008, as used by the original) -- */
#define FG_P_H       0.58f
#define FG_C1        0.045f
#define FG_C2        0.131f
#define FG_A_SLOPE   0.078f
#define FG_P_CONTINUE 0.50f

typedef struct {
    int      M;            /* grid is M x M                                  */
    int      steps;        /* maximum number of time steps                   */
    float    wind_speed;   /* m/s                                            */
    float    wind_dir;     /* degrees                                        */
    float    cell;         /* cell edge length (m)                           */
    unsigned seed;         /* terrain / fire seed                            */
    /* ---- environmental model (docs/environment_model.md). env == 0 reproduces the ORIGINAL model
     *      bit for bit; env == 1 activates the fields below.  In env mode wind_speed is in m/s
     *      (the CLI takes km/h) and wind_dir is the meteorological bearing the wind blows FROM. ---- */
    int      env;          /* 1 = environmental model active                                       */
    int      wind_model;   /* 0 = cosine: exp(c1 V cos(phi))  (default, never below no-wind at the flanks)
                            * 1 = Alexandridis 2008 as published: exp(c1 V) exp(c2 V (cos(phi)-1)) */
    float    temp_c;       /* air temperature (deg C), allowed -10 .. 50                           */
    float    rh_pct;       /* relative humidity (%), allowed 0 .. 100                              */
    int      fuel;         /* 0 = mixed landscape, 1 dry grass, 2 shrubs, 3 normal forest, 4 dense forest */
    float    ign_row_pct;  /* ignition centre as % of grid height (<0 = original default position) */
    float    ign_col_pct;  /* ignition centre as % of grid width                                   */
} FGConfig;

typedef struct { float w[3][3]; } FGWind;
typedef struct { long burning, burned, unburned; } FGCounts;

/* ---- generic command-line options shared by all drivers ------------------- */
typedef struct {
    const char *csv;        /* per-step statistics file (or NULL)            */
    const char *dump_dir;   /* directory for frames (or NULL)                */
    int         dump_every; /* frame period, 0 = only final frame            */
    int         evac;       /* run emergency-response analysis at the end    */
    int         quiet;
} FGOpts;

void fg_config_default(FGConfig *c);
/* returns 1 if argv[*i] (and possibly its value) was consumed */
int  fg_parse_common(FGConfig *c, FGOpts *o, int argc, char **argv, int *i);
void fg_usage_common(void);
void fg_wind_init(FGWind *w, float speed, float dir_deg);

/* ---- environmental model API ---------------------------------------------- */
#define FG_N_FUEL 4
extern const char *const fg_fuel_names[5];          /* [1..4] */
typedef struct {
    double temp_f, emc_pct;                         /* air temp (F) and equilibrium moisture content (%) */
    double load[5], mx[5], moisture[5], eta[5];     /* kg/m2, extinction %, dead-fuel moisture %, damping 0..1 */
    double k[5], waf[5], veff[5], pcont[5];
    double p_with[5], p_cross[5], p_against[5];     /* ignition prob. per burning neighbour, flat terrain */
} FGEnvInfo;
void fg_env_info(const FGConfig *c, FGEnvInfo *out);
int  fg_parse_compass(const char *s, float *deg);   /* "N","NE",...,"NW" or degrees; 0 on success */
/* static susceptibility maps for the UI: fuel code, mean 8-neighbour ignition probability (x255), elevation (x255) */
int  fg_env_maps(const FGConfig *c, uint8_t *fuel, uint8_t *risk, uint8_t *elev);

/* ---- a block = a contiguous strip of rows owned by one worker -------------
 * Local row l (1..nrows) <-> global row row0 + l - 1.  Local rows 0 and
 * nrows+1 are halo ("ghost") rows holding the neighbours' edge rows.  The
 * sequential/pthreads/OpenMP versions use a single block that covers the whole
 * grid (row0 = 0, nrows = M); MPI gives each rank its own block.
 * Static layers (vegetation, density, elevation) are generated locally, so no
 * rank ever needs the whole terrain.                                          */
typedef struct {
    const FGConfig *cfg;
    FGWind   wm;
    int      M, row0, nrows;
    uint8_t *veg, *den;      /* (nrows+2)*M */
    float   *elev;           /* (nrows+2)*M */
    /* environmental model (only used when cfg->env): the vegetation layer then holds the FUEL CODE
     * 1..4 (dry grass, shrubs, normal forest, dense forest) and these tables are precomputed once:
     *   pk[fuel][(di+1)*3+(dj+1)] = p_h * k_fuel * eta_moisture * p_wind * w_distance
     *   pcont[fuel]               = probability that a burning cell keeps burning next step        */
    int      env;
    float    pk[5][9];
    float    pcont[5];
} FGBlock;

/* ignition probability of cell (l,j) caused by the burning neighbour at offset (di,dj) (same code as the kernel) */
float fg_ignite_prob(const FGBlock *b, int l, int j, int di, int dj);
int  fg_block_alloc(FGBlock *b, const FGConfig *cfg, int row0, int nrows);
void fg_block_free(FGBlock *b);
/* fill state for local rows 0..nrows+1 (halo rows outside the grid = NOFUEL) */
void fg_block_init_state(const FGBlock *b, uint8_t *state);
/* static layers (+ state if non-NULL) for local rows [l0,l1): lets drivers parallelise terrain generation */
void fg_block_gen_rows(const FGBlock *b, uint8_t *state, int l0, int l1);
/* Rows l0..l1-1 of `next` from `cur`.  Accumulates counts of the new states and, if
 * rowwork != NULL (2 ints per local row): rowwork[2l] += 1 when row l was fully scanned
 * (not skipped), rowwork[2l+1] += fire-interaction evaluations.  Used for load balancing. */
/* Tuning switch (default 1): rows whose 3-row neighbourhood contains no burning cell cannot change,
 * so they are copied instead of scanned.  Output is bit-identical; --no-skip disables it (naive kernel). */
extern int fg_skip_quiet;
void fg_step_rows(const FGBlock *b, const uint8_t *cur, uint8_t *next,
                  int l0, int l1, int step, FGCounts *c, int32_t *rowwork);

/* ---- helpers -------------------------------------------------------------- */
uint64_t fg_checksum(const uint8_t *state, long n);       /* FNV-1a 64 */
double   fg_now(void);                                    /* monotonic seconds */
int      fg_csv_open(FILE **f, const char *path);
void     fg_csv_row(FILE *f, int step, const FGCounts *c);
/* machine-readable summary line parsed by the benchmark scripts */
void     fg_print_result(const char *impl, const FGConfig *c, int workers,
                         int steps_run, long burned_total, uint64_t checksum,
                         double t_init, double t_sim, const char *extra);

/* ---- frames for the Python visualiser (format "FGF1") --------------------- */
void fg_dump_frame(const char *dir, int M, int step, const uint8_t *state,
                   const uint8_t *pop, const uint8_t *flags);

/* ---- plain sequential driver (also used per-task by the MPI ensemble) ----- */
typedef struct {
    int      steps_run;
    long     burned_total;      /* burned + still burning at the end */
    uint64_t checksum;
    double   t_init, t_sim;
    uint8_t *state;             /* M*M, malloc'ed, caller frees      */
} FGResult;
int fg_run_serial(const FGConfig *c, const FGOpts *o, FGResult *r);

/* ---- emergency-response extension (secondary feature) --------------------- */
typedef struct {
    long   population_total;
    long   pop_in_fire;         /* people in cells that are burning or burned  */
    long   pop_at_risk;         /* unburned cells within hazard radius of fire */
    long   pop_unreachable;     /* at-risk people with no route to a shelter   */
    double mean_route_cells;    /* mean route length (cells) of reachable ones */
    int    max_route_cells;
    int    n_shelters;
    int    hazard_radius;
} FGEvac;
int  fg_evac_analyze(const FGConfig *c, const uint8_t *state, int hazard_radius,
                     FGEvac *out, uint8_t *pop_img, uint8_t *flags_img);
void fg_evac_print(const FGEvac *e, const FGConfig *c);

#endif
