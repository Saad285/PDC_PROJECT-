/* ============================================================
 * File   : src/common/fg.c
 * Author : Muhammad Saad Zia (232394)
 *
 * Lines        Function
 * 74-83        fg_config_default()
 * 86-121       fg_usage_common()
 * 124-129      need_value()
 * 132-246      fg_parse_common()
 * 249-271      fg_wind_init()
 * 275-284      hash_random()
 * 288-295      noise2d()
 * 297-312      smooth_noise()
 * 314-326      fbm_noise()
 * 330-402      terrain_cell()
 * 436-457      fg_parse_compass()
 * 460-471      emc_percent()
 * 473-482      damping()
 * 487-492      wind_factor()
 * 495-531      env_fill_tables()
 * 534-563      fg_env_info()
 * 567-572      fg_block_free()
 * 575-594      fg_block_alloc()
 * 597-625      fg_block_gen_rows()
 * 627-627      fg_block_init_state()
 * 634-637      slope_factor()
 * 642-670      ignite_p()
 * 673-678      fg_ignite_prob()
 * 681-764      fg_step_rows()
 * 769-824      fg_env_maps()
 * 828-835      fg_checksum()
 * 837-844      fg_now()
 * 846-859      fg_csv_open()
 * 861-864      fg_csv_row()
 * 866-875      fg_print_result()
 * 878-912      fg_dump_frame()
 * 916-992      fg_run_serial()
 * ============================================================ */
/* fg.c -- FireGrid core: config, terrain, CA kernel, helpers, serial driver.
 * Model + terrain adapted from Vinnu124/WildFire-Simulation-IPC (see NOTICE.md).
 * Compile WITHOUT -ffast-math / -march=native so all builds are bit-identical. */
/* Ask the system headers for clock_gettime */
#define _POSIX_C_SOURCE 199309L
/* Our own header */
#include "fg.h"
/* Memory and number conversion */
#include <stdlib.h>
/* memcpy, memset, strcmp */
#include <string.h>
/* Math functions */
#include <math.h>
/* Time functions */
#include <time.h>
/* On Windows */
#ifdef _WIN32
/* the folder functions are in direct.h */
#include <direct.h>
/* On other systems */
#else
/* they are in sys/stat.h */
#include <sys/stat.h>
/* End of the platform choice */
#endif

/* If the compiler does not define pi */
#ifndef M_PI
/* define it here */
#define M_PI 3.14159265358979323846
/* End of check */
#endif

/* ------------------------------------------------------------------ config */
/* Set every setting to its default */
void fg_config_default(FGConfig *c) {
    /* Grid, steps and wind */
    c->M = 512; c->steps = 300; c->wind_speed = 8.0f; c->wind_dir = 135.0f;
    /* Cell size and seed */
    c->cell = 30.0f; c->seed = 42u;
    /* Environment model off, with default weather */
    c->env = 0; c->wind_model = 0; c->temp_c = 25.0f; c->rh_pct = 40.0f; c->fuel = 0;
    /* Default ignition position */
    c->ign_row_pct = -1.0f; c->ign_col_pct = -1.0f;
}

/* Print the help text */
void fg_usage_common(void) {
    /* First help line */
    printf("  --size N          grid is N x N (default 512, min 16, max 16384)\n"
           /* Help: steps */
           "  --steps N         maximum time steps (default 300)\n"
           /* Help: wind */
           "  --wind-speed V    m/s (default 8)      --wind-dir D  degrees (default 135)\n"
           /* Help: cell size */
           "  --cell-size L     metres per cell (default 30)\n"
           /* Help: seed */
           "  --seed S          terrain/fire seed (default 42)\n"
           /* Help: CSV file */
           "  --csv FILE        write per-step counts (step,burning,burned,unburned)\n"
           /* Help: frame folder */
           "  --dump-dir DIR    write FGF1 frames for visualization/\n"
           /* Help: frame period */
           "  --dump-every N    frame period (default: final frame only)\n"
           /* Help: evacuation */
           "  --evac            run emergency-response analysis on the final state\n"
           /* Help: naive kernel */
           "  --no-skip         disable quiet-row skipping (naive full-scan kernel)\n"
           /* Help: environment heading */
           "  environmental model (any of these switches it on; see docs/environment_model.md):\n"
           /* Help: enable environment model */
           "  --env             enable with defaults (T=25C, RH=40%%, mixed fuel, wind from SE 28.8 km/h)\n"
           /* Help: wind speed and direction */
           "  --wind-kmh V      wind speed km/h, 0..100     --wind-from N|NE|E|SE|S|SW|W|NW|deg (direction wind blows FROM)\n"
           /* Help: temperature and humidity */
           "  --temp C          air temperature degC, -10..50      --rh P   relative humidity %%, 0..100\n"
           /* Help: wind formula */
           "  --wind-model cosine|alexandridis   wind term (default cosine; alexandridis = published form)\n"
           /* Help: fuel and ignition */
           "  --fuel grass|shrub|forest|dense|mixed         --ign ROW%% COL%%   ignition centre (percent of grid)\n"
           /* Help: quiet mode */
           "  --quiet           suppress progress lines\n");
}

/* Return the value that follows an option */
static const char *need_value(int argc, char **argv, int *i) {
    /* Stop with an error if the value is missing */
    if (*i + 1 >= argc) { fprintf(stderr, "missing value for %s\n", argv[*i]); exit(2); }
    /* Move to the value and return it */
    return argv[++(*i)];
}

/* Parse one option; returns 1 if it was recognised */
int fg_parse_common(FGConfig *c, FGOpts *o, int argc, char **argv, int *i) {
    /* The current argument */
    const char *a = argv[*i];
    /* Grid size */
    if (!strcmp(a, "--size") || !strcmp(a, "-s")) c->M = atoi(need_value(argc, argv, i));
    /* Number of steps */
    else if (!strcmp(a, "--steps") || !strcmp(a, "-n")) c->steps = atoi(need_value(argc, argv, i));
    /* Wind speed in m/s */
    else if (!strcmp(a, "--wind-speed")) c->wind_speed = (float)atof(need_value(argc, argv, i));
    /* Wind direction in degrees */
    else if (!strcmp(a, "--wind-dir")) c->wind_dir = (float)atof(need_value(argc, argv, i));
    /* Cell size */
    else if (!strcmp(a, "--cell-size")) c->cell = (float)atof(need_value(argc, argv, i));
    /* Random seed */
    else if (!strcmp(a, "--seed")) c->seed = (unsigned)strtoul(need_value(argc, argv, i), NULL, 10);
    /* CSV path */
    else if (!strcmp(a, "--csv")) o->csv = need_value(argc, argv, i);
    /* Frame folder */
    else if (!strcmp(a, "--dump-dir")) o->dump_dir = need_value(argc, argv, i);
    /* Frame period */
    else if (!strcmp(a, "--dump-every")) o->dump_every = atoi(need_value(argc, argv, i));
    /* Evacuation on */
    else if (!strcmp(a, "--evac")) o->evac = 1;
    /* Quiet on */
    else if (!strcmp(a, "--quiet")) o->quiet = 1;
    /* Turn off the row-skipping optimisation */
    else if (!strcmp(a, "--no-skip")) fg_skip_quiet = 0;
    /* Turn on the environmental model */
    else if (!strcmp(a, "--env")) c->env = 1;
    /* Choose the wind formula */
    else if (!strcmp(a, "--wind-model")) {
        /* Read its name */
        const char *v = need_value(argc, argv, i);
        /* Cosine formula */
        if (!strcmp(v, "cosine")) c->wind_model = 0;
        /* Published formula */
        else if (!strcmp(v, "alexandridis")) c->wind_model = 1;
        /* Anything else is an error */
        else { fprintf(stderr, "bad --wind-model %s (cosine|alexandridis)\n", v); exit(2); }
        /* Choosing a formula enables the model */
        c->env = 1;
    }
    /* Wind speed in km/h, converted to m/s */
    else if (!strcmp(a, "--wind-kmh")) { c->env = 1; c->wind_speed = (float)(atof(need_value(argc, argv, i)) / 3.6); }
    /* Wind direction as a compass point */
    else if (!strcmp(a, "--wind-from")) {
        /* Read the text */
        const char *v = need_value(argc, argv, i);
        /* Degrees result */
        float d;
        /* Reject unknown directions */
        if (fg_parse_compass(v, &d)) { fprintf(stderr, "bad --wind-from %s (use N NE E SE S SW W NW or degrees)\n", v); exit(2); }
        /* Store the direction */
        c->env = 1; c->wind_dir = d;
    }
    /* Temperature */
    else if (!strcmp(a, "--temp")) { c->env = 1; c->temp_c = (float)atof(need_value(argc, argv, i)); }
    /* Humidity */
    else if (!strcmp(a, "--rh")) { c->env = 1; c->rh_pct = (float)atof(need_value(argc, argv, i)); }
    /* Fuel type */
    else if (!strcmp(a, "--fuel")) {
        /* Read its name */
        const char *v = need_value(argc, argv, i);
        /* Enable the model */
        c->env = 1;
        /* Dry grass */
        if (!strcmp(v, "grass")) c->fuel = 1;
        /* Shrubs */
        else if (!strcmp(v, "shrub")) c->fuel = 2;
        /* Normal forest */
        else if (!strcmp(v, "forest")) c->fuel = 3;
        /* Dense forest */
        else if (!strcmp(v, "dense")) c->fuel = 4;
        /* Mixed landscape */
        else if (!strcmp(v, "mixed")) c->fuel = 0;
        /* Unknown fuel is an error */
        else { fprintf(stderr, "bad --fuel %s (grass shrub forest dense mixed)\n", v); exit(2); }
    }
    /* Ignition position */
    else if (!strcmp(a, "--ign")) {
        /* Row percent */
        c->ign_row_pct = (float)atof(need_value(argc, argv, i));
        /* Column percent */
        c->ign_col_pct = (float)atof(need_value(argc, argv, i));
    }
    /* Not a common option */
    else return 0;
    /* Smallest allowed grid */
    if (c->M < 16) c->M = 16;
    /* Largest allowed grid */
    if (c->M > 16384) c->M = 16384;
    /* No negative steps */
    if (c->steps < 0) c->steps = 0;
    /* Keep weather values inside their ranges */
    if (c->env) {                                   /* documented input ranges (docs/environment_model.md) */
        /* No negative wind */
        if (c->wind_speed < 0.0f) c->wind_speed = 0.0f;
        /* Wind at most 100 km/h */
        if (c->wind_speed > 100.0f / 3.6f) c->wind_speed = 100.0f / 3.6f;
        /* Lowest temperature */
        if (c->temp_c < -10.0f) c->temp_c = -10.0f;
        /* Highest temperature */
        if (c->temp_c > 50.0f) c->temp_c = 50.0f;
        /* Lowest humidity */
        if (c->rh_pct < 0.0f) c->rh_pct = 0.0f;
        /* Highest humidity */
        if (c->rh_pct > 100.0f) c->rh_pct = 100.0f;
    }
    /* Limit the ignition row */
    if (c->ign_row_pct > 100.0f) c->ign_row_pct = 100.0f;
    /* Limit the ignition column */
    if (c->ign_col_pct > 100.0f) c->ign_col_pct = 100.0f;
    /* Option was handled */
    return 1;
}

/* Wind factor for each of the 8 neighbours */
void fg_wind_init(FGWind *wm, float speed, float dir_deg) {
    /* Direction in radians */
    float rad = dir_deg * (float)M_PI / 180.0f;
    /* Wind direction as a vector */
    float wx = sinf(rad), wy = -cosf(rad);
    /* Loop over neighbour rows */
    for (int di = -1; di <= 1; di++)
        /* Loop over neighbour columns */
        for (int dj = -1; dj <= 1; dj++) {
            /* The centre cell is not a neighbour */
            if (!di && !dj) { wm->w[1][1] = 0.0f; continue; }
            /* Spread direction from the neighbour to the cell */
            float sx = (float)(-di), sy = (float)(-dj);
            /* Its length */
            float mg = sqrtf(sx * sx + sy * sy);
            /* Make it a unit vector */
            sx /= mg; sy /= mg;
            /* Cosine of the angle between wind and spread */
            float ct = sx * wx + sy * wy;
            /* Published wind formula */
            wm->w[di + 1][dj + 1] = expf(FG_C1 * speed) * expf(speed * FG_C2 * (ct - 1.0f));
        }
}

/* ------------------------------------------------------------------ PRNG */
/* Random number that depends only on its inputs */
static inline float hash_random(int x, int y, int t) {
    /* Mix the three inputs into one integer */
    unsigned h = (unsigned)x * 374761393u + (unsigned)y * 668265263u + (unsigned)t * 1274126177u;
    /* Scramble the bits */
    h = (h ^ (h >> 13)) * 1274126177u;
    /* Scramble again */
    h = h ^ (h >> 16);
    /* Scale to the range 0 to 1 */
    return (float)h / (float)0xFFFFFFFFu;
}

/* ------------------------------------------------------------------ terrain */
/* One random value at an integer point */
static float noise2d(int x, int y, unsigned seed) {
    /* Combine point and seed */
    unsigned n = (unsigned)x * 1619u + (unsigned)y * 31337u + seed * 6971u;
    /* Scramble the bits */
    n = (n << 13) ^ n;
    /* Return a value between -1 and 1 */
    return 1.0f - (float)((n * (n * n * 15731u + 789221u) + 1376312589u) & 0x7fffffff) / 1073741824.0f;
}
/* Noise that changes smoothly between points */
static float smooth_noise(float fx, float fy, unsigned seed) {
    /* Integer corner of the square */
    int ix = (int)floorf(fx), iy = (int)floorf(fy);
    /* Position inside the square */
    float fxr = fx - (float)ix, fyr = fy - (float)iy;
    /* Values of the lower two corners */
    float v00 = noise2d(ix, iy, seed), v10 = noise2d(ix + 1, iy, seed);
    /* Values of the upper two corners */
    float v01 = noise2d(ix, iy + 1, seed), v11 = noise2d(ix + 1, iy + 1, seed);
    /* Smooth the interpolation weights */
    float sx = fxr * fxr * (3.0f - 2.0f * fxr), sy = fyr * fyr * (3.0f - 2.0f * fyr);
    /* Interpolate along x */
    float top = v00 + sx * (v10 - v00), bot = v01 + sx * (v11 - v01);
    /* Interpolate along y */
    return top + sy * (bot - top);
}
/* Add several layers of noise for natural terrain */
static float fbm_noise(float x, float y, unsigned seed, int oct) {
    /* Sum, strength, frequency and maximum */
    float v = 0, amp = 1, fr = 1, mx = 0;
    /* For each layer */
    for (int k = 0; k < oct; k++) {
        /* Add this layer */
        v += amp * smooth_noise(x * fr, y * fr, seed + (unsigned)k * 1000u);
        /* Next layer is weaker and finer */
        mx += amp; amp *= 0.5f; fr *= 2.0f;
    }
    /* Normalise the sum */
    return v / mx;
}

/* Pure function of global (i, j): static layers + initial state. */
/* Compute everything about one cell from its position */
static void terrain_cell(const FGConfig *c, int i, int j,
                         /* Outputs of the function */
                         uint8_t *state, uint8_t *veg, uint8_t *den, float *elev) {
    /* Grid size */
    const int M = c->M;
    /* Size of terrain features */
    const float scale = 0.01f;
    /* Elevation noise */
    float e = fbm_noise((float)i * scale, (float)j * scale, c->seed, 6);
    /* Convert to metres */
    float el = (e + 1.0f) * 500.0f;
    /* Distance from the diagonal */
    float ridge = fabsf((float)(i - j)) / (float)M;
    /* Add a ridge */
    el += (1.0f - ridge) * 300.0f;
    /* Store the elevation */
    *elev = el;
    /* Vegetation type chosen by height */
    *veg = (el < 300.0f) ? 1 : (el < 800.0f) ? 2 : 3;
    /* Density noise */
    float dn = fbm_noise((float)i * scale * 2.0f, (float)j * scale * 2.0f, c->seed + 5000u, 4);
    /* Sparse, normal or dense */
    *den = (dn < -0.2f) ? 1 : (dn < 0.3f) ? 2 : 3;
    /* Environmental model uses fuel codes */
    if (c->env) {
        /* environmental model: the vegetation layer holds the FUEL CODE (1 grass, 2 shrubs, 3 forest, 4 dense forest).
         * fuel > 0: uniform landscape; fuel == 0: mixed landscape derived from the original elevation/density layers. */
        /* One fuel everywhere */
        if (c->fuel >= 1) *veg = (uint8_t)c->fuel;
        /* Or a mix based on terrain */
        else *veg = (*veg == 1) ? 1 : (*veg == 2) ? 2 : (*den >= 3 ? 4 : 3);
    }
    /* Cell starts unburned */
    uint8_t s = FG_UNBURNED;
    /* The outer border cannot burn */
    if (i == 0 || j == 0 || i == M - 1 || j == M - 1) s = FG_NOFUEL;
    /* Row of the winding river at this column */
    int river = M / 3 + (int)(15.0f * sinf((float)j * 0.03f));
    /* River cells cannot burn */
    if (river >= 1 && river < M - 1 && i == river) { s = FG_NOFUEL; *veg = 1; }
    /* Column of the road */
    int road = 2 * M / 3;
    /* Road cells cannot burn */
    if (road >= 1 && road < M - 1 && j == road) { s = FG_NOFUEL; *veg = 1; }
    /* Default ignition centre and radius */
    int cx = M / 2 - M / 8, cy = M / 2, r = M / 50;
    /* If the user chose a position */
    if (c->ign_row_pct >= 0.0f && c->ign_col_pct >= 0.0f) {        /* user-chosen ignition location */
        /* Ignition row */
        cy = (int)(c->ign_row_pct * 0.01f * (float)(M - 1) + 0.5f);
        /* Ignition column */
        cx = (int)(c->ign_col_pct * 0.01f * (float)(M - 1) + 0.5f);
        /* Keep away from the top edge */
        if (cy < 2) cy = 2;
        /* Keep away from the bottom edge */
        if (cy > M - 3) cy = M - 3;
        /* Keep away from the left edge */
        if (cx < 2) cx = 2;
        /* Keep away from the right edge */
        if (cx > M - 3) cx = M - 3;
    }
    /* Minimum radius */
    if (r < 2) r = 2;
    /* Only inside the grid */
    if (i > 0 && i < M - 1 && j > 0 && j < M - 1) {
        /* Distance from the centre */
        int di = i - cy, dj = j - cx;
        /* Cells inside the circle start burning */
        if (di * di + dj * dj <= r * r) s = FG_BURNING;
    }
    /* Return the state */
    *state = s;
}

/* ------------------------------------------------------------------ environmental model
 * Full derivation, assumptions, ranges and references: docs/environment_model.md.
 * Ignition probability of an UNBURNED cell for ONE burning neighbour at offset (di,dj):
 *     p = p_h * k_fuel * eta_M(m_f / M_x) * p_wind(V * WAF_fuel, angle) * w_dist(di,dj) * p_slope
 *  - m_f = dead-fuel moisture = equilibrium moisture content EMC(T, RH)          [Fosberg/Simard regression]
 *  - eta_M = 1 - 2r + 1.5 r^2 - 0.5 r^3, r = min(1, m_f / M_x)                    [Fosberg moisture damping]
 *  - p_wind = exp(c1 V) exp(c2 V (cos(phi) - 1))                                  [Alexandridis et al. 2008]
 *  - w_dist = 1 (orthogonal) or 1/sqrt(2) (diagonal)                              [probability ~ 1 / distance]
 *  - p_slope = exp(a * atan(dE / L))                                              [Alexandridis et al. 2008]
 *  - k_fuel, M_x, WAF_fuel, fuel load: modelling ASSUMPTIONS (qualitative ordering after the NFFL fuel models) */
/* Fuel names, index 1 to 4 */
const char *const fg_fuel_names[5] = { "", "Dry grass", "Shrubs/bushes", "Normal forest", "Dense forest" };
/* Fuel parameters: load, extinction moisture, spread, wind factor */
static const struct { double load, mx, k, waf; } FUEL[5] = {
    /* Index 0 is unused */
    { 0, 0, 0, 0 },
    /* Dry grass */
    { 0.166, 12.0, 3.0, 1.0 },     /* dry grass      ~ NFFL 1  (0.74 t/ac)  */
    /* Shrubs */
    { 0.785, 20.0, 1.0, 0.8 },     /* shrubs/bushes  ~ NFFL 5  (3.5 t/ac)   */
    /* Normal forest */
    { 1.121, 30.0, 0.3, 0.5 },     /* normal forest  ~ NFFL 8  (5 t/ac)     */
    /* Dense forest */
    { 2.690, 25.0, 0.5, 0.4 },     /* dense forest   ~ NFFL 10 (12 t/ac)    */
/* End of the fuel table */
};
/* mean burn time (steps) tau = 1 + load / load_ref: one step to ignite plus a residence time proportional to the fuel
 * load.  load_ref = shrubs gives tau = 2, i.e. the original P_CONTINUE = 0.5 (p_continue = 1 - 1/tau). */
/* Load that gives a burn time of two steps */
#define FUEL_LOAD_REF 0.785

/* Text to wind bearing */
int fg_parse_compass(const char *s, float *deg) {
    /* The eight compass names */
    static const char *const nm[8] = { "N", "NE", "E", "SE", "S", "SW", "W", "NW" };
    /* Check each name */
    for (int k = 0; k < 8; k++)
        /* Each step is 45 degrees */
        if (!strcmp(s, nm[k])) { *deg = 45.0f * (float)k; return 0; }
    /* Used to detect bad numbers */
    char *end;
    /* Try to read a number */
    double v = strtod(s, &end);
    /* Not a number: fail */
    if (end == s || *end) return 1;
    /* Wrap to one circle */
    v = fmod(v, 360.0);
    /* Make negative angles positive */
    if (v < 0) v += 360.0;
    /* Store the result */
    *deg = (float)v;
    /* Success */
    return 0;
}

/* Equilibrium fuel moisture from temperature and humidity */
static double emc_percent(double tc, double rh) {          /* equilibrium moisture content, % of dry weight */
    /* Temperature in Fahrenheit and humidity limited to 0-100 */
    double tf = tc * 9.0 / 5.0 + 32.0, h = rh < 0 ? 0 : (rh > 100 ? 100 : rh), m;
    /* Formula for very dry air */
    if (h < 10.0) m = 0.03229 + 0.281073 * h - 0.000578 * h * tf;
    /* Formula for medium humidity */
    else if (h < 50.0) m = 2.22749 + 0.160107 * h - 0.014784 * tf;
    /* Formula for humid air */
    else m = 21.0606 + 0.005565 * h * h - 0.00035 * h * tf - 0.483199 * h;
    /* Limit to 0-30 percent */
    return m < 0.0 ? 0.0 : (m > 30.0 ? 30.0 : m);
}
/* How strongly moisture slows the fire */
static double damping(double m, double mx) {
    /* Moisture relative to extinction moisture */
    double r = m / mx;
    /* Cannot exceed 1 */
    if (r > 1.0) r = 1.0;
    /* Polynomial damping */
    double e = 1.0 - 2.0 * r + 1.5 * r * r - 0.5 * r * r * r;
    /* Never negative */
    return e < 0.0 ? 0.0 : e;
}
/* wind term; v = effective wind speed in m/s, cosphi = cos(angle between wind and spread direction).
 * model 1: Alexandridis et al. (2008) as published.  model 0 (default): exp(c1 v cos(phi)) -- same head-fire factor
 * exp(c1 v), but flank = 1 and back = exp(-c1 v), so wind never makes the flanks less flammable than no wind. */
/* Wind multiplier for one direction */
static double wind_factor(double v, double cosphi, int model) {
    /* Published Alexandridis form */
    if (model == 1) return exp(FG_C1 * v) * exp(FG_C2 * v * (cosphi - 1.0));
    /* Default cosine form */
    return exp(FG_C1 * v * cosphi);
}

/* Precompute the tables used by the kernel */
static void env_fill_tables(const FGConfig *c, float pk[5][9], float pcont[5]) {
    /* Fuel moisture */
    const double emc = emc_percent(c->temp_c, c->rh_pct);
    /* Wind bearing in radians */
    const double th = (double)c->wind_dir * M_PI / 180.0;
    /* Direction the wind blows toward */
    const double tow_e = -sin(th), tow_n = -cos(th);        /* unit vector the wind blows TOWARD (east, north) */
    /* For each fuel */
    for (int f = 1; f <= 4; f++) {
        /* Its moisture damping and reduced wind speed */
        double eta = damping(emc, FUEL[f].mx), veff = (double)c->wind_speed * FUEL[f].waf;
        /* For each neighbour row */
        for (int di = -1; di <= 1; di++)
            /* For each neighbour column */
            for (int dj = -1; dj <= 1; dj++) {
                /* Table index */
                int k = (di + 1) * 3 + (dj + 1);
                /* Centre is zero */
                if (!di && !dj) { pk[f][k] = 0.0f; continue; }
                /* spread direction = from the burning neighbour (di,dj) to the target cell; rows grow southward */
                /* Vector from the burning neighbour to the cell */
                double se = -(double)dj, sn = (double)di, nrm = sqrt(se * se + sn * sn);
                /* Angle to the wind */
                double cosphi = (se * tow_e + sn * tow_n) / nrm;
                /* Diagonal neighbours are farther away */
                double wd = (di && dj) ? 0.70710678118654752 : 1.0;
                /* Final probability without slope */
                pk[f][k] = (float)((double)FG_P_H * FUEL[f].k * eta * wind_factor(veff, cosphi, c->wind_model) * wd);
            }
        /* Average burn time in steps */
        double tau = 1.0 + FUEL[f].load / FUEL_LOAD_REF;
        /* Chance to keep burning */
        pcont[f] = (float)(1.0 - 1.0 / tau);
    }
    /* Unused entry */
    pcont[0] = 0.0f;
}

/* Values shown in the UI */
void fg_env_info(const FGConfig *c, FGEnvInfo *o) {
    /* Clear the structure */
    memset(o, 0, sizeof *o);
    /* Temperature in Fahrenheit */
    o->temp_f = (double)c->temp_c * 9.0 / 5.0 + 32.0;
    /* Fuel moisture */
    o->emc_pct = emc_percent(c->temp_c, c->rh_pct);
    /* Temporary tables */
    float pk[5][9], pc[5];
    /* Fill them */
    env_fill_tables(c, pk, pc);
    /* For each fuel */
    for (int f = 1; f <= 4; f++) {
        /* Load, extinction moisture and moisture */
        o->load[f] = FUEL[f].load; o->mx[f] = FUEL[f].mx; o->moisture[f] = o->emc_pct;
        /* Damping, spread factor and wind factor */
        o->eta[f] = damping(o->emc_pct, FUEL[f].mx); o->k[f] = FUEL[f].k; o->waf[f] = FUEL[f].waf;
        /* Wind speed and burn chance */
        o->veff[f] = (double)c->wind_speed * FUEL[f].waf; o->pcont[f] = pc[f];
        /* Probability without wind */
        double base = (double)FG_P_H * FUEL[f].k * o->eta[f];
        /* probabilities (the kernel clamps to [0,1] as well) */
        /* With the wind */
        o->p_with[f] = fmin(1.0, base * wind_factor(o->veff[f], 1.0, c->wind_model));
        /* Across the wind */
        o->p_cross[f] = fmin(1.0, base * wind_factor(o->veff[f], 0.0, c->wind_model));
        /* Against the wind */
        o->p_against[f] = fmin(1.0, base * wind_factor(o->veff[f], -1.0, c->wind_model));
    }
}

/* ------------------------------------------------------------------ block */
/* Release a block */
void fg_block_free(FGBlock *b) {
    /* Free the three layers */
    free(b->veg); free(b->den); free(b->elev);
    /* Clear the pointers */
    b->veg = b->den = NULL; b->elev = NULL;
}

/* Create a block */
int fg_block_alloc(FGBlock *b, const FGConfig *cfg, int row0, int nrows) {
    /* Clear it */
    memset(b, 0, sizeof *b);
    /* Store its position and size */
    b->cfg = cfg; b->M = cfg->M; b->row0 = row0; b->nrows = nrows;
    /* Wind table */
    fg_wind_init(&b->wm, cfg->wind_speed, cfg->wind_dir);
    /* Remember the model type */
    b->env = cfg->env;
    /* Environment tables if enabled */
    if (cfg->env) env_fill_tables(cfg, b->pk, b->pcont);
    /* Cells including two halo rows */
    size_t n = (size_t)(nrows + 2) * (size_t)cfg->M;
    /* Allocate the layers */
    b->veg = malloc(n); b->den = malloc(n); b->elev = malloc(n * sizeof(float));
    /* Fail if memory ran out */
    if (!b->veg || !b->den || !b->elev) { fg_block_free(b); return -1; }
    /* Success */
    return 0;
}

/* Generate terrain for some rows */
void fg_block_gen_rows(const FGBlock *b, uint8_t *state, int l0, int l1) {
    /* Grid width */
    const int M = b->M;
    /* For each local row */
    for (int l = l0; l < l1; l++) {
        /* Its global row number */
        int gi = b->row0 + l - 1;
        /* For each column */
        for (int j = 0; j < M; j++) {
            /* Index in the block */
            size_t k = (size_t)l * M + j;
            /* Halo rows outside the grid */
            if (gi < 0 || gi >= M) {
                /* get harmless values */
                b->veg[k] = 1; b->den[k] = 1; b->elev[k] = 0.0f;
                /* and cannot burn */
                if (state) state[k] = FG_NOFUEL;
                /* Next cell */
                continue;
            }
            /* State of this cell */
            uint8_t s;
            /* Generate the cell */
            terrain_cell(b->cfg, gi, j, &s, &b->veg[k], &b->den[k], &b->elev[k]);
            /* Store the state if requested */
            if (state) state[k] = s;
        }
    }
}
/* Generate the whole block including halos */
void fg_block_init_state(const FGBlock *b, uint8_t *state) { fg_block_gen_rows(b, state, 0, b->nrows + 2); }

/* ------------------------------------------------------------------ kernel */
/* Row skipping is on by default */
int fg_skip_quiet = 1;

/* Effect of the ground slope */
static inline float slope_factor(float e_burning, float e_target, float dist) {
    /* Fire spreads faster uphill */
    return expf(FG_A_SLOPE * atanf((e_burning - e_target) / dist));
}

/* THE propagation rule: probability that the unburned cell idx is ignited by the burning neighbour nidx at
 * offset (di,dj).  Used by every implementation (they all call fg_step_rows) and by the UI risk map. */
/* Probability that one neighbour ignites this cell */
static inline float ignite_p(const FGBlock *b, size_t idx, size_t nidx, int di, int dj) {
    /* Cell size */
    const float cell = b->cfg->cell;
    /* Diagonal distance is longer */
    float dist = (di && dj) ? cell * 1.41421356f : cell;
    /* Slope factor */
    float ps = slope_factor(b->elev[nidx], b->elev[idx], dist);
    /* Result */
    float p;
    /* Environmental model */
    if (b->env) {
        /* Table value times slope */
        p = b->pk[b->veg[idx]][(di + 1) * 3 + (dj + 1)] * ps;
    /* Original model */
    } else {
        /* Vegetation modifier */
        float pveg = (b->veg[idx] == 1) ? -0.3f : (b->veg[idx] == 3) ? 0.4f : 0.0f;
        /* Density modifier */
        float pden = (b->den[idx] == 1) ? -0.4f : (b->den[idx] == 3) ? 0.3f : 0.0f;
        /* Combine all factors */
        p = FG_P_H * (1.0f + pveg) * (1.0f + pden) * b->wm.w[di + 1][dj + 1] * ps;
    }
    /* At most 1 */
    if (p > 1.0f) p = 1.0f;
    /* At least 0 */
    if (p < 0.0f) p = 0.0f;
    /* Return it */
    return p;
}

/* Public version of the same rule */
float fg_ignite_prob(const FGBlock *b, int l, int j, int di, int dj) {
    /* Index of the cell */
    size_t idx = (size_t)l * b->M + j;
    /* Call the kernel rule */
    return ignite_p(b, idx, idx + (size_t)(ptrdiff_t)(di * b->M + dj), di, dj);
}

/* Core function: advance rows l0 to l1 by one step */
void fg_step_rows(const FGBlock *b, const uint8_t *cur, uint8_t *next,
                  /* Output counters and optional work statistics */
                  int l0, int l1, int step, FGCounts *cnt, int32_t *rowwork) {
    /* Grid width */
    const int M = b->M;
    /* Local counters */
    long nb = 0, nd = 0, nu = 0;
    /* For each row */
    for (int l = l0; l < l1; l++) {
        /* Global row number */
        const int gi = b->row0 + l - 1;
        /* Border rows never change */
        if (gi < 1 || gi > M - 2) continue;       /* global border: never changes */
        /* Work done in this row */
        int work = 0;
        /* If no fire is in this row or its neighbours */
        if (fg_skip_quiet && !memchr(cur + (size_t)(l - 1) * M, FG_BURNING, (size_t)3 * M)) {
            /* no burning cell in rows l-1..l+1: nothing can ignite or burn here */
            /* Source row */
            const uint8_t *src = cur + (size_t)l * M;
            /* Copy the row unchanged */
            memcpy(next + (size_t)l * M + 1, src + 1, (size_t)M - 2);
            /* Still count the cells */
            for (int j = 1; j < M - 1; j++) { nd += (src[j] == FG_BURNED); nu += (src[j] == FG_UNBURNED); }
            /* Skip to the next row */
            continue;
        }
        /* For each inner cell */
        for (int j = 1; j < M - 1; j++) {
            /* Its index */
            const size_t idx = (size_t)l * M + j;
            /* Current and new state */
            uint8_t s = cur[idx], ns;
            /* No-fuel and burned cells never change */
            if (s == FG_NOFUEL || s == FG_BURNED) {
                /* Copy the state */
                next[idx] = s;
                /* Count burned */
                if (s == FG_BURNED) nd++;
                /* Next cell */
                continue;
            }
            /* A burning cell */
            if (s == FG_BURNING) {
                /* Chance to keep burning */
                const float pc = b->env ? b->pcont[b->veg[idx]] : FG_P_CONTINUE;
                /* Keep burning or burn out */
                ns = (hash_random(gi, j, step * 3 + 1) < pc) ? FG_BURNING : FG_BURNED;
                /* Count the work */
                work++;
            /* An unburned cell */
            } else {
                /* Assume it stays unburned */
                ns = FG_UNBURNED;
                /* Check neighbour rows */
                for (int di = -1; di <= 1 && ns == FG_UNBURNED; di++)
                    /* Check neighbour columns */
                    for (int dj = -1; dj <= 1; dj++) {
                        /* Skip itself */
                        if (!di && !dj) continue;
                        /* Neighbour index */
                        size_t nidx = idx + (size_t)(ptrdiff_t)(di * M + dj);
                        /* Only burning neighbours matter */
                        if (cur[nidx] != FG_BURNING) continue;
                        /* Count the work */
                        work++;
                        /* Ignition probability */
                        float p = ignite_p(b, idx, nidx, di, dj);
                        /* the (i*7+di, j*13+dj) key is the original repository's; kept for fidelity */
                        /* Random draw: ignite if below the probability */
                        if (hash_random(gi * 7 + di, j * 13 + dj, step * 3 + 2) < p) { ns = FG_BURNING; break; }
                    }
            }
            /* Store the new state */
            next[idx] = ns;
            /* Count it */
            if (ns == FG_BURNING) nb++; else if (ns == FG_BURNED) nd++; else nu++;
        }
        /* Record work for load balancing */
        if (rowwork) { rowwork[2 * l] += 1; rowwork[2 * l + 1] += work; }
    }
    /* Add to the totals */
    cnt->burning += nb; cnt->burned += nd; cnt->unburned += nu;
}

/* static maps for the UI: fuel code (0 = no fuel), risk = mean ignition probability over the 8 neighbours
 * if each of them were burning (x255), normalised elevation (x255). All computed with the kernel's own rule. */
/* Build the static maps */
int fg_env_maps(const FGConfig *c, uint8_t *fuel, uint8_t *risk, uint8_t *elev) {
    /* Grid size */
    const int M = c->M;
    /* One block covering the grid */
    FGBlock b;
    /* Allocate it */
    if (fg_block_alloc(&b, c, 0, M)) return -1;
    /* State buffer */
    uint8_t *st = malloc((size_t)(M + 2) * M);
    /* Fail if no memory */
    if (!st) { fg_block_free(&b); return -1; }
    /* Generate the terrain */
    fg_block_init_state(&b, st);
    /* Elevation range */
    float emin = 1e30f, emax = -1e30f;
    /* Find lowest and highest */
    for (int l = 1; l <= M; l++)
        /* Across all columns */
        for (int j = 0; j < M; j++) {
            /* Elevation here */
            float e = b.elev[(size_t)l * M + j];
            /* New minimum */
            if (e < emin) emin = e;
            /* New maximum */
            if (e > emax) emax = e;
        }
    /* For each cell */
    for (int i = 0; i < M; i++)
        /* Each column */
        for (int j = 0; j < M; j++) {
            /* Block index and map index */
            size_t k = (size_t)(i + 1) * M + j, o = (size_t)i * M + j;
            /* Is it non-burnable */
            int nofuel = (st[k] == FG_NOFUEL);
            /* Fuel code, 0 if none */
            fuel[o] = nofuel ? 0 : b.veg[k];
            /* Elevation scaled to 0-255 */
            elev[o] = (uint8_t)(255.0f * (b.elev[k] - emin) / (emax - emin + 1e-6f));
            /* Sum of probabilities */
            float sum = 0.0f;
            /* Only for burnable inner cells */
            if (!nofuel && i > 0 && j > 0 && i < M - 1 && j < M - 1)
                /* Neighbour rows */
                for (int di = -1; di <= 1; di++)
                    /* Neighbour columns */
                    for (int dj = -1; dj <= 1; dj++)
                        /* Add each neighbour's probability */
                        if (di || dj) sum += fg_ignite_prob(&b, i + 1, j, di, dj);
            /* Average, scaled to 0-255 */
            risk[o] = (uint8_t)(255.0f * sum / 8.0f + 0.5f);
        }
    /* Free memory */
    free(st); fg_block_free(&b);
    /* Success */
    return 0;
}

/* ------------------------------------------------------------------ helpers */
/* Fingerprint of a byte array */
uint64_t fg_checksum(const uint8_t *s, long n) {
    /* Start value of the hash */
    uint64_t h = 1469598103934665603ull;
    /* Mix in every byte */
    for (long k = 0; k < n; k++) { h ^= s[k]; h *= 1099511628211ull; }
    /* Return the hash */
    return h;
}
/* Timer */
double fg_now(void) {
    /* Time structure */
    struct timespec t;
    /* Read a clock that never goes backwards */
    clock_gettime(CLOCK_MONOTONIC, &t);
    /* Convert to seconds */
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}
/* Open the statistics file */
int fg_csv_open(FILE **f, const char *path) {
    /* No file by default */
    *f = NULL;
    /* Nothing to do without a path */
    if (!path) return 0;
    /* Open for writing */
    *f = fopen(path, "w");
    /* Report failure */
    if (!*f) { fprintf(stderr, "cannot open %s\n", path); return -1; }
    /* Header line */
    fprintf(*f, "step,burning,burned,unburned\n");
    /* Success */
    return 0;
}
/* Write one row */
void fg_csv_row(FILE *f, int step, const FGCounts *c) {
    /* Only if the file is open */
    if (f) fprintf(f, "%d,%ld,%ld,%ld\n", step, c->burning, c->burned, c->unburned);
}
/* Print the result summary */
void fg_print_result(const char *impl, const FGConfig *c, int workers, int steps_run,
                     /* Values to print */
                     long burned_total, uint64_t cs, double t_init, double t_sim, const char *extra) {
    /* Format string */
    printf("RESULT impl=%s size=%d steps=%d workers=%d burned=%ld checksum=%016llx t_init=%.6f t_sim=%.6f%s%s\n",
           /* Matching values */
           impl, c->M, steps_run, workers, burned_total, (unsigned long long)cs, t_init, t_sim,
           /* Optional extra text */
           (extra && *extra) ? " " : "", extra ? extra : "");
}

/* Save a frame file */
void fg_dump_frame(const char *dir, int M, int step, const uint8_t *state,
                   const uint8_t *pop, const uint8_t *flags) {
    /* Nothing to do without a folder */
    if (!dir) return;
    /* File name buffer */
    char name[512];
/* On Windows */
#ifdef _WIN32
    /* create the folder */
    _mkdir(dir);
/* Elsewhere */
#else
    /* create the folder with permissions */
    mkdir(dir, 0777);
/* End of platform choice */
#endif
    /* Build the file name */
    snprintf(name, sizeof name, "%s/frame_%05d.fgf", dir, step);
    /* Open in binary mode */
    FILE *f = fopen(name, "wb");
    /* Report failure */
    if (!f) { fprintf(stderr, "cannot write %s\n", name); return; }
    /* Size, step and number of layers */
    int32_t hdr[3] = { M, step, (pop && flags) ? 3 : 1 };
    /* Magic word */
    fwrite("FGF1", 1, 4, f);
    /* Header numbers */
    fwrite(hdr, 4, 3, f);
    /* Grid states */
    fwrite(state, 1, (size_t)M * M, f);
    /* Extra layers if present */
    if (pop && flags) { fwrite(pop, 1, (size_t)M * M, f); fwrite(flags, 1, (size_t)M * M, f); }
    /* Close the file */
    fclose(f);
}

/* ------------------------------------------------------------------ serial driver */
/* Sequential simulation */
int fg_run_serial(const FGConfig *c, const FGOpts *o, FGResult *r) {
    /* Grid size */
    const int M = c->M;
    /* Clear the result */
    memset(r, 0, sizeof *r);
    /* Start time */
    double t0 = fg_now();
    /* One block */
    FGBlock b;
    /* Allocate it */
    if (fg_block_alloc(&b, c, 0, M)) return -1;
    /* Grid size with halos */
    size_t n = (size_t)(M + 2) * M;
    /* Current and next buffers */
    uint8_t *A = malloc(n), *B = malloc(n);
    /* Clean up if memory ran out */
    if (!A || !B) { free(A); free(B); fg_block_free(&b); return -1; }
    /* Initial state */
    fg_block_init_state(&b, A);
    /* Copy it to the second buffer */
    memcpy(B, A, n);
    /* CSV file */
    FILE *csv;
    /* Open it if requested */
    fg_csv_open(&csv, o ? o->csv : NULL);
    /* End of setup time */
    double t1 = fg_now();
    /* Current and next pointers */
    uint8_t *cur = A, *nxt = B;
    /* Step counter and verbosity */
    int step, quiet = o ? o->quiet : 1;
    /* Steps completed */
    int done = 0;
    /* Time-step loop */
    for (step = 1; step <= c->steps; step++) {
        /* Counters */
        FGCounts k = {0, 0, 0};
        /* Advance the whole grid */
        fg_step_rows(&b, cur, nxt, 1, M + 1, step, &k, NULL);
        /* Swap buffers */
        uint8_t *t = cur; cur = nxt; nxt = t;
        /* Write statistics */
        fg_csv_row(csv, step, &k);
        /* Remember progress */
        done = step;
        /* Print progress now and then */
        if (!quiet && (step == 1 || step % 50 == 0))
            /* Progress line */
            printf("[seq] step %4d burning=%ld burned=%ld unburned=%ld\n", step, k.burning, k.burned, k.unburned);
        /* If frames are requested */
        if (o && o->dump_dir && o->dump_every > 0 && step % o->dump_every == 0)
            /* save one */
            fg_dump_frame(o->dump_dir, M, step, cur + M, NULL, NULL);
        /* Stop when the fire is out */
        if (k.burning == 0) { if (!quiet) printf("[seq] fire extinguished at step %d\n", step); break; }
    }
    /* End of simulation time */
    double t2 = fg_now();
    /* Close the CSV */
    if (csv) fclose(csv);
    /* Store steps and timings */
    r->steps_run = done; r->t_init = t1 - t0; r->t_sim = t2 - t1;
    /* Buffer for the final grid */
    r->state = malloc((size_t)M * M);
    /* Copy it without halo rows */
    memcpy(r->state, cur + M, (size_t)M * M);
    /* Count burned cells */
    for (long k = 0; k < (long)M * M; k++)
        /* Burned or still burning */
        if (r->state[k] == FG_BURNED || r->state[k] == FG_BURNING) r->burned_total++;
    /* Fingerprint */
    r->checksum = fg_checksum(r->state, (long)M * M);
    /* Free memory */
    free(A); free(B); fg_block_free(&b);
    /* Success */
    return 0;
}
