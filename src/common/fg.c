/* fg.c -- FireGrid core: config, terrain, CA kernel, helpers, serial driver.
 * Model + terrain adapted from Vinnu124/WildFire-Simulation-IPC (see NOTICE.md).
 * Compile WITHOUT -ffast-math / -march=native so all builds are bit-identical. */
#define _POSIX_C_SOURCE 199309L
#include "fg.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ config */
void fg_config_default(FGConfig *c) {
    c->M = 512; c->steps = 300; c->wind_speed = 8.0f; c->wind_dir = 135.0f;
    c->cell = 30.0f; c->seed = 42u;
    c->env = 0; c->wind_model = 0; c->temp_c = 25.0f; c->rh_pct = 40.0f; c->fuel = 0;
    c->ign_row_pct = -1.0f; c->ign_col_pct = -1.0f;
}

void fg_usage_common(void) {
    printf("  --size N          grid is N x N (default 512, min 16, max 16384)\n"
           "  --steps N         maximum time steps (default 300)\n"
           "  --wind-speed V    m/s (default 8)      --wind-dir D  degrees (default 135)\n"
           "  --cell-size L     metres per cell (default 30)\n"
           "  --seed S          terrain/fire seed (default 42)\n"
           "  --csv FILE        write per-step counts (step,burning,burned,unburned)\n"
           "  --dump-dir DIR    write FGF1 frames for visualization/\n"
           "  --dump-every N    frame period (default: final frame only)\n"
           "  --evac            run emergency-response analysis on the final state\n"
           "  --no-skip         disable quiet-row skipping (naive full-scan kernel)\n"
           "  environmental model (any of these switches it on; see docs/environment_model.md):\n"
           "  --env             enable with defaults (T=25C, RH=40%%, mixed fuel, wind from SE 28.8 km/h)\n"
           "  --wind-kmh V      wind speed km/h, 0..100     --wind-from N|NE|E|SE|S|SW|W|NW|deg (direction wind blows FROM)\n"
           "  --temp C          air temperature degC, -10..50      --rh P   relative humidity %%, 0..100\n"
           "  --wind-model cosine|alexandridis   wind term (default cosine; alexandridis = published form)\n"
           "  --fuel grass|shrub|forest|dense|mixed         --ign ROW%% COL%%   ignition centre (percent of grid)\n"
           "  --quiet           suppress progress lines\n");
}

static const char *need_value(int argc, char **argv, int *i) {
    if (*i + 1 >= argc) { fprintf(stderr, "missing value for %s\n", argv[*i]); exit(2); }
    return argv[++(*i)];
}

int fg_parse_common(FGConfig *c, FGOpts *o, int argc, char **argv, int *i) {
    const char *a = argv[*i];
    if (!strcmp(a, "--size") || !strcmp(a, "-s")) c->M = atoi(need_value(argc, argv, i));
    else if (!strcmp(a, "--steps") || !strcmp(a, "-n")) c->steps = atoi(need_value(argc, argv, i));
    else if (!strcmp(a, "--wind-speed")) c->wind_speed = (float)atof(need_value(argc, argv, i));
    else if (!strcmp(a, "--wind-dir")) c->wind_dir = (float)atof(need_value(argc, argv, i));
    else if (!strcmp(a, "--cell-size")) c->cell = (float)atof(need_value(argc, argv, i));
    else if (!strcmp(a, "--seed")) c->seed = (unsigned)strtoul(need_value(argc, argv, i), NULL, 10);
    else if (!strcmp(a, "--csv")) o->csv = need_value(argc, argv, i);
    else if (!strcmp(a, "--dump-dir")) o->dump_dir = need_value(argc, argv, i);
    else if (!strcmp(a, "--dump-every")) o->dump_every = atoi(need_value(argc, argv, i));
    else if (!strcmp(a, "--evac")) o->evac = 1;
    else if (!strcmp(a, "--quiet")) o->quiet = 1;
    else if (!strcmp(a, "--no-skip")) fg_skip_quiet = 0;
    else if (!strcmp(a, "--env")) c->env = 1;
    else if (!strcmp(a, "--wind-model")) {
        const char *v = need_value(argc, argv, i);
        if (!strcmp(v, "cosine")) c->wind_model = 0;
        else if (!strcmp(v, "alexandridis")) c->wind_model = 1;
        else { fprintf(stderr, "bad --wind-model %s (cosine|alexandridis)\n", v); exit(2); }
        c->env = 1;
    }
    else if (!strcmp(a, "--wind-kmh")) { c->env = 1; c->wind_speed = (float)(atof(need_value(argc, argv, i)) / 3.6); }
    else if (!strcmp(a, "--wind-from")) {
        const char *v = need_value(argc, argv, i);
        float d;
        if (fg_parse_compass(v, &d)) { fprintf(stderr, "bad --wind-from %s (use N NE E SE S SW W NW or degrees)\n", v); exit(2); }
        c->env = 1; c->wind_dir = d;
    }
    else if (!strcmp(a, "--temp")) { c->env = 1; c->temp_c = (float)atof(need_value(argc, argv, i)); }
    else if (!strcmp(a, "--rh")) { c->env = 1; c->rh_pct = (float)atof(need_value(argc, argv, i)); }
    else if (!strcmp(a, "--fuel")) {
        const char *v = need_value(argc, argv, i);
        c->env = 1;
        if (!strcmp(v, "grass")) c->fuel = 1;
        else if (!strcmp(v, "shrub")) c->fuel = 2;
        else if (!strcmp(v, "forest")) c->fuel = 3;
        else if (!strcmp(v, "dense")) c->fuel = 4;
        else if (!strcmp(v, "mixed")) c->fuel = 0;
        else { fprintf(stderr, "bad --fuel %s (grass shrub forest dense mixed)\n", v); exit(2); }
    }
    else if (!strcmp(a, "--ign")) {
        c->ign_row_pct = (float)atof(need_value(argc, argv, i));
        c->ign_col_pct = (float)atof(need_value(argc, argv, i));
    }
    else return 0;
    if (c->M < 16) c->M = 16;
    if (c->M > 16384) c->M = 16384;
    if (c->steps < 0) c->steps = 0;
    if (c->env) {                                   /* documented input ranges (docs/environment_model.md) */
        if (c->wind_speed < 0.0f) c->wind_speed = 0.0f;
        if (c->wind_speed > 100.0f / 3.6f) c->wind_speed = 100.0f / 3.6f;
        if (c->temp_c < -10.0f) c->temp_c = -10.0f;
        if (c->temp_c > 50.0f) c->temp_c = 50.0f;
        if (c->rh_pct < 0.0f) c->rh_pct = 0.0f;
        if (c->rh_pct > 100.0f) c->rh_pct = 100.0f;
    }
    if (c->ign_row_pct > 100.0f) c->ign_row_pct = 100.0f;
    if (c->ign_col_pct > 100.0f) c->ign_col_pct = 100.0f;
    return 1;
}

void fg_wind_init(FGWind *wm, float speed, float dir_deg) {
    float rad = dir_deg * (float)M_PI / 180.0f;
    float wx = sinf(rad), wy = -cosf(rad);
    for (int di = -1; di <= 1; di++)
        for (int dj = -1; dj <= 1; dj++) {
            if (!di && !dj) { wm->w[1][1] = 0.0f; continue; }
            float sx = (float)(-di), sy = (float)(-dj);
            float mg = sqrtf(sx * sx + sy * sy);
            sx /= mg; sy /= mg;
            float ct = sx * wx + sy * wy;
            wm->w[di + 1][dj + 1] = expf(FG_C1 * speed) * expf(speed * FG_C2 * (ct - 1.0f));
        }
}

/* ------------------------------------------------------------------ PRNG */
static inline float hash_random(int x, int y, int t) {
    unsigned h = (unsigned)x * 374761393u + (unsigned)y * 668265263u + (unsigned)t * 1274126177u;
    h = (h ^ (h >> 13)) * 1274126177u;
    h = h ^ (h >> 16);
    return (float)h / (float)0xFFFFFFFFu;
}

/* ------------------------------------------------------------------ terrain */
static float noise2d(int x, int y, unsigned seed) {
    unsigned n = (unsigned)x * 1619u + (unsigned)y * 31337u + seed * 6971u;
    n = (n << 13) ^ n;
    return 1.0f - (float)((n * (n * n * 15731u + 789221u) + 1376312589u) & 0x7fffffff) / 1073741824.0f;
}
static float smooth_noise(float fx, float fy, unsigned seed) {
    int ix = (int)floorf(fx), iy = (int)floorf(fy);
    float fxr = fx - (float)ix, fyr = fy - (float)iy;
    float v00 = noise2d(ix, iy, seed), v10 = noise2d(ix + 1, iy, seed);
    float v01 = noise2d(ix, iy + 1, seed), v11 = noise2d(ix + 1, iy + 1, seed);
    float sx = fxr * fxr * (3.0f - 2.0f * fxr), sy = fyr * fyr * (3.0f - 2.0f * fyr);
    float top = v00 + sx * (v10 - v00), bot = v01 + sx * (v11 - v01);
    return top + sy * (bot - top);
}
static float fbm_noise(float x, float y, unsigned seed, int oct) {
    float v = 0, amp = 1, fr = 1, mx = 0;
    for (int k = 0; k < oct; k++) {
        v += amp * smooth_noise(x * fr, y * fr, seed + (unsigned)k * 1000u);
        mx += amp; amp *= 0.5f; fr *= 2.0f;
    }
    return v / mx;
}

/* Pure function of global (i, j): static layers + initial state. */
static void terrain_cell(const FGConfig *c, int i, int j,
                         uint8_t *state, uint8_t *veg, uint8_t *den, float *elev) {
    const int M = c->M;
    const float scale = 0.01f;
    float e = fbm_noise((float)i * scale, (float)j * scale, c->seed, 6);
    float el = (e + 1.0f) * 500.0f;
    float ridge = fabsf((float)(i - j)) / (float)M;
    el += (1.0f - ridge) * 300.0f;
    *elev = el;
    *veg = (el < 300.0f) ? 1 : (el < 800.0f) ? 2 : 3;
    float dn = fbm_noise((float)i * scale * 2.0f, (float)j * scale * 2.0f, c->seed + 5000u, 4);
    *den = (dn < -0.2f) ? 1 : (dn < 0.3f) ? 2 : 3;
    if (c->env) {
        /* environmental model: the vegetation layer holds the FUEL CODE (1 grass, 2 shrubs, 3 forest, 4 dense forest).
         * fuel > 0: uniform landscape; fuel == 0: mixed landscape derived from the original elevation/density layers. */
        if (c->fuel >= 1) *veg = (uint8_t)c->fuel;
        else *veg = (*veg == 1) ? 1 : (*veg == 2) ? 2 : (*den >= 3 ? 4 : 3);
    }
    uint8_t s = FG_UNBURNED;
    if (i == 0 || j == 0 || i == M - 1 || j == M - 1) s = FG_NOFUEL;
    int river = M / 3 + (int)(15.0f * sinf((float)j * 0.03f));
    if (river >= 1 && river < M - 1 && i == river) { s = FG_NOFUEL; *veg = 1; }
    int road = 2 * M / 3;
    if (road >= 1 && road < M - 1 && j == road) { s = FG_NOFUEL; *veg = 1; }
    int cx = M / 2 - M / 8, cy = M / 2, r = M / 50;
    if (c->ign_row_pct >= 0.0f && c->ign_col_pct >= 0.0f) {        /* user-chosen ignition location */
        cy = (int)(c->ign_row_pct * 0.01f * (float)(M - 1) + 0.5f);
        cx = (int)(c->ign_col_pct * 0.01f * (float)(M - 1) + 0.5f);
        if (cy < 2) cy = 2;
        if (cy > M - 3) cy = M - 3;
        if (cx < 2) cx = 2;
        if (cx > M - 3) cx = M - 3;
    }
    if (r < 2) r = 2;
    if (i > 0 && i < M - 1 && j > 0 && j < M - 1) {
        int di = i - cy, dj = j - cx;
        if (di * di + dj * dj <= r * r) s = FG_BURNING;
    }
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
const char *const fg_fuel_names[5] = { "", "Dry grass", "Shrubs/bushes", "Normal forest", "Dense forest" };
static const struct { double load, mx, k, waf; } FUEL[5] = {
    { 0, 0, 0, 0 },
    { 0.166, 12.0, 3.0, 1.0 },     /* dry grass      ~ NFFL 1  (0.74 t/ac)  */
    { 0.785, 20.0, 1.0, 0.8 },     /* shrubs/bushes  ~ NFFL 5  (3.5 t/ac)   */
    { 1.121, 30.0, 0.3, 0.5 },     /* normal forest  ~ NFFL 8  (5 t/ac)     */
    { 2.690, 25.0, 0.5, 0.4 },     /* dense forest   ~ NFFL 10 (12 t/ac)    */
};
/* mean burn time (steps) tau = 1 + load / load_ref: one step to ignite plus a residence time proportional to the fuel
 * load.  load_ref = shrubs gives tau = 2, i.e. the original P_CONTINUE = 0.5 (p_continue = 1 - 1/tau). */
#define FUEL_LOAD_REF 0.785

int fg_parse_compass(const char *s, float *deg) {
    static const char *const nm[8] = { "N", "NE", "E", "SE", "S", "SW", "W", "NW" };
    for (int k = 0; k < 8; k++)
        if (!strcmp(s, nm[k])) { *deg = 45.0f * (float)k; return 0; }
    char *end;
    double v = strtod(s, &end);
    if (end == s || *end) return 1;
    v = fmod(v, 360.0);
    if (v < 0) v += 360.0;
    *deg = (float)v;
    return 0;
}

static double emc_percent(double tc, double rh) {          /* equilibrium moisture content, % of dry weight */
    double tf = tc * 9.0 / 5.0 + 32.0, h = rh < 0 ? 0 : (rh > 100 ? 100 : rh), m;
    if (h < 10.0) m = 0.03229 + 0.281073 * h - 0.000578 * h * tf;
    else if (h < 50.0) m = 2.22749 + 0.160107 * h - 0.014784 * tf;
    else m = 21.0606 + 0.005565 * h * h - 0.00035 * h * tf - 0.483199 * h;
    return m < 0.0 ? 0.0 : (m > 30.0 ? 30.0 : m);
}
static double damping(double m, double mx) {
    double r = m / mx;
    if (r > 1.0) r = 1.0;
    double e = 1.0 - 2.0 * r + 1.5 * r * r - 0.5 * r * r * r;
    return e < 0.0 ? 0.0 : e;
}
/* wind term; v = effective wind speed in m/s, cosphi = cos(angle between wind and spread direction).
 * model 1: Alexandridis et al. (2008) as published.  model 0 (default): exp(c1 v cos(phi)) -- same head-fire factor
 * exp(c1 v), but flank = 1 and back = exp(-c1 v), so wind never makes the flanks less flammable than no wind. */
static double wind_factor(double v, double cosphi, int model) {
    if (model == 1) return exp(FG_C1 * v) * exp(FG_C2 * v * (cosphi - 1.0));
    return exp(FG_C1 * v * cosphi);
}

static void env_fill_tables(const FGConfig *c, float pk[5][9], float pcont[5]) {
    const double emc = emc_percent(c->temp_c, c->rh_pct);
    const double th = (double)c->wind_dir * M_PI / 180.0;
    const double tow_e = -sin(th), tow_n = -cos(th);        /* unit vector the wind blows TOWARD (east, north) */
    for (int f = 1; f <= 4; f++) {
        double eta = damping(emc, FUEL[f].mx), veff = (double)c->wind_speed * FUEL[f].waf;
        for (int di = -1; di <= 1; di++)
            for (int dj = -1; dj <= 1; dj++) {
                int k = (di + 1) * 3 + (dj + 1);
                if (!di && !dj) { pk[f][k] = 0.0f; continue; }
                /* spread direction = from the burning neighbour (di,dj) to the target cell; rows grow southward */
                double se = -(double)dj, sn = (double)di, nrm = sqrt(se * se + sn * sn);
                double cosphi = (se * tow_e + sn * tow_n) / nrm;
                double wd = (di && dj) ? 0.70710678118654752 : 1.0;
                pk[f][k] = (float)((double)FG_P_H * FUEL[f].k * eta * wind_factor(veff, cosphi, c->wind_model) * wd);
            }
        double tau = 1.0 + FUEL[f].load / FUEL_LOAD_REF;
        pcont[f] = (float)(1.0 - 1.0 / tau);
    }
    pcont[0] = 0.0f;
}

void fg_env_info(const FGConfig *c, FGEnvInfo *o) {
    memset(o, 0, sizeof *o);
    o->temp_f = (double)c->temp_c * 9.0 / 5.0 + 32.0;
    o->emc_pct = emc_percent(c->temp_c, c->rh_pct);
    float pk[5][9], pc[5];
    env_fill_tables(c, pk, pc);
    for (int f = 1; f <= 4; f++) {
        o->load[f] = FUEL[f].load; o->mx[f] = FUEL[f].mx; o->moisture[f] = o->emc_pct;
        o->eta[f] = damping(o->emc_pct, FUEL[f].mx); o->k[f] = FUEL[f].k; o->waf[f] = FUEL[f].waf;
        o->veff[f] = (double)c->wind_speed * FUEL[f].waf; o->pcont[f] = pc[f];
        double base = (double)FG_P_H * FUEL[f].k * o->eta[f];
        /* probabilities (the kernel clamps to [0,1] as well) */
        o->p_with[f] = fmin(1.0, base * wind_factor(o->veff[f], 1.0, c->wind_model));
        o->p_cross[f] = fmin(1.0, base * wind_factor(o->veff[f], 0.0, c->wind_model));
        o->p_against[f] = fmin(1.0, base * wind_factor(o->veff[f], -1.0, c->wind_model));
    }
}

/* ------------------------------------------------------------------ block */
void fg_block_free(FGBlock *b) {
    free(b->veg); free(b->den); free(b->elev);
    b->veg = b->den = NULL; b->elev = NULL;
}

int fg_block_alloc(FGBlock *b, const FGConfig *cfg, int row0, int nrows) {
    memset(b, 0, sizeof *b);
    b->cfg = cfg; b->M = cfg->M; b->row0 = row0; b->nrows = nrows;
    fg_wind_init(&b->wm, cfg->wind_speed, cfg->wind_dir);
    b->env = cfg->env;
    if (cfg->env) env_fill_tables(cfg, b->pk, b->pcont);
    size_t n = (size_t)(nrows + 2) * (size_t)cfg->M;
    b->veg = malloc(n); b->den = malloc(n); b->elev = malloc(n * sizeof(float));
    if (!b->veg || !b->den || !b->elev) { fg_block_free(b); return -1; }
    return 0;
}

void fg_block_gen_rows(const FGBlock *b, uint8_t *state, int l0, int l1) {
    const int M = b->M;
    for (int l = l0; l < l1; l++) {
        int gi = b->row0 + l - 1;
        for (int j = 0; j < M; j++) {
            size_t k = (size_t)l * M + j;
            if (gi < 0 || gi >= M) {
                b->veg[k] = 1; b->den[k] = 1; b->elev[k] = 0.0f;
                if (state) state[k] = FG_NOFUEL;
                continue;
            }
            uint8_t s;
            terrain_cell(b->cfg, gi, j, &s, &b->veg[k], &b->den[k], &b->elev[k]);
            if (state) state[k] = s;
        }
    }
}
void fg_block_init_state(const FGBlock *b, uint8_t *state) { fg_block_gen_rows(b, state, 0, b->nrows + 2); }

/* ------------------------------------------------------------------ kernel */
int fg_skip_quiet = 1;

static inline float slope_factor(float e_burning, float e_target, float dist) {
    return expf(FG_A_SLOPE * atanf((e_burning - e_target) / dist));
}

/* THE propagation rule: probability that the unburned cell idx is ignited by the burning neighbour nidx at
 * offset (di,dj).  Used by every implementation (they all call fg_step_rows) and by the UI risk map. */
static inline float ignite_p(const FGBlock *b, size_t idx, size_t nidx, int di, int dj) {
    const float cell = b->cfg->cell;
    float dist = (di && dj) ? cell * 1.41421356f : cell;
    float ps = slope_factor(b->elev[nidx], b->elev[idx], dist);
    float p;
    if (b->env) {
        p = b->pk[b->veg[idx]][(di + 1) * 3 + (dj + 1)] * ps;
    } else {
        float pveg = (b->veg[idx] == 1) ? -0.3f : (b->veg[idx] == 3) ? 0.4f : 0.0f;
        float pden = (b->den[idx] == 1) ? -0.4f : (b->den[idx] == 3) ? 0.3f : 0.0f;
        p = FG_P_H * (1.0f + pveg) * (1.0f + pden) * b->wm.w[di + 1][dj + 1] * ps;
    }
    if (p > 1.0f) p = 1.0f;
    if (p < 0.0f) p = 0.0f;
    return p;
}

float fg_ignite_prob(const FGBlock *b, int l, int j, int di, int dj) {
    size_t idx = (size_t)l * b->M + j;
    return ignite_p(b, idx, idx + (size_t)(ptrdiff_t)(di * b->M + dj), di, dj);
}

void fg_step_rows(const FGBlock *b, const uint8_t *cur, uint8_t *next,
                  int l0, int l1, int step, FGCounts *cnt, int32_t *rowwork) {
    const int M = b->M;
    long nb = 0, nd = 0, nu = 0;
    for (int l = l0; l < l1; l++) {
        const int gi = b->row0 + l - 1;
        if (gi < 1 || gi > M - 2) continue;       /* global border: never changes */
        int work = 0;
        if (fg_skip_quiet && !memchr(cur + (size_t)(l - 1) * M, FG_BURNING, (size_t)3 * M)) {
            /* no burning cell in rows l-1..l+1: nothing can ignite or burn here */
            const uint8_t *src = cur + (size_t)l * M;
            memcpy(next + (size_t)l * M + 1, src + 1, (size_t)M - 2);
            for (int j = 1; j < M - 1; j++) { nd += (src[j] == FG_BURNED); nu += (src[j] == FG_UNBURNED); }
            continue;
        }
        for (int j = 1; j < M - 1; j++) {
            const size_t idx = (size_t)l * M + j;
            uint8_t s = cur[idx], ns;
            if (s == FG_NOFUEL || s == FG_BURNED) {
                next[idx] = s;
                if (s == FG_BURNED) nd++;
                continue;
            }
            if (s == FG_BURNING) {
                const float pc = b->env ? b->pcont[b->veg[idx]] : FG_P_CONTINUE;
                ns = (hash_random(gi, j, step * 3 + 1) < pc) ? FG_BURNING : FG_BURNED;
                work++;
            } else {
                ns = FG_UNBURNED;
                for (int di = -1; di <= 1 && ns == FG_UNBURNED; di++)
                    for (int dj = -1; dj <= 1; dj++) {
                        if (!di && !dj) continue;
                        size_t nidx = idx + (size_t)(ptrdiff_t)(di * M + dj);
                        if (cur[nidx] != FG_BURNING) continue;
                        work++;
                        float p = ignite_p(b, idx, nidx, di, dj);
                        /* the (i*7+di, j*13+dj) key is the original repository's; kept for fidelity */
                        if (hash_random(gi * 7 + di, j * 13 + dj, step * 3 + 2) < p) { ns = FG_BURNING; break; }
                    }
            }
            next[idx] = ns;
            if (ns == FG_BURNING) nb++; else if (ns == FG_BURNED) nd++; else nu++;
        }
        if (rowwork) { rowwork[2 * l] += 1; rowwork[2 * l + 1] += work; }
    }
    cnt->burning += nb; cnt->burned += nd; cnt->unburned += nu;
}

/* static maps for the UI: fuel code (0 = no fuel), risk = mean ignition probability over the 8 neighbours
 * if each of them were burning (x255), normalised elevation (x255). All computed with the kernel's own rule. */
int fg_env_maps(const FGConfig *c, uint8_t *fuel, uint8_t *risk, uint8_t *elev) {
    const int M = c->M;
    FGBlock b;
    if (fg_block_alloc(&b, c, 0, M)) return -1;
    uint8_t *st = malloc((size_t)(M + 2) * M);
    if (!st) { fg_block_free(&b); return -1; }
    fg_block_init_state(&b, st);
    float emin = 1e30f, emax = -1e30f;
    for (int l = 1; l <= M; l++)
        for (int j = 0; j < M; j++) {
            float e = b.elev[(size_t)l * M + j];
            if (e < emin) emin = e;
            if (e > emax) emax = e;
        }
    for (int i = 0; i < M; i++)
        for (int j = 0; j < M; j++) {
            size_t k = (size_t)(i + 1) * M + j, o = (size_t)i * M + j;
            int nofuel = (st[k] == FG_NOFUEL);
            fuel[o] = nofuel ? 0 : b.veg[k];
            elev[o] = (uint8_t)(255.0f * (b.elev[k] - emin) / (emax - emin + 1e-6f));
            float sum = 0.0f;
            if (!nofuel && i > 0 && j > 0 && i < M - 1 && j < M - 1)
                for (int di = -1; di <= 1; di++)
                    for (int dj = -1; dj <= 1; dj++)
                        if (di || dj) sum += fg_ignite_prob(&b, i + 1, j, di, dj);
            risk[o] = (uint8_t)(255.0f * sum / 8.0f + 0.5f);
        }
    free(st); fg_block_free(&b);
    return 0;
}

/* ------------------------------------------------------------------ helpers */
uint64_t fg_checksum(const uint8_t *s, long n) {
    uint64_t h = 1469598103934665603ull;
    for (long k = 0; k < n; k++) { h ^= s[k]; h *= 1099511628211ull; }
    return h;
}
double fg_now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}
int fg_csv_open(FILE **f, const char *path) {
    *f = NULL;
    if (!path) return 0;
    *f = fopen(path, "w");
    if (!*f) { fprintf(stderr, "cannot open %s\n", path); return -1; }
    fprintf(*f, "step,burning,burned,unburned\n");
    return 0;
}
void fg_csv_row(FILE *f, int step, const FGCounts *c) {
    if (f) fprintf(f, "%d,%ld,%ld,%ld\n", step, c->burning, c->burned, c->unburned);
}
void fg_print_result(const char *impl, const FGConfig *c, int workers, int steps_run,
                     long burned_total, uint64_t cs, double t_init, double t_sim, const char *extra) {
    printf("RESULT impl=%s size=%d steps=%d workers=%d burned=%ld checksum=%016llx t_init=%.6f t_sim=%.6f%s%s\n",
           impl, c->M, steps_run, workers, burned_total, (unsigned long long)cs, t_init, t_sim,
           (extra && *extra) ? " " : "", extra ? extra : "");
}

void fg_dump_frame(const char *dir, int M, int step, const uint8_t *state,
                   const uint8_t *pop, const uint8_t *flags) {
    if (!dir) return;
    char name[512];
#ifdef _WIN32
    _mkdir(dir);
#else
    mkdir(dir, 0777);
#endif
    snprintf(name, sizeof name, "%s/frame_%05d.fgf", dir, step);
    FILE *f = fopen(name, "wb");
    if (!f) { fprintf(stderr, "cannot write %s\n", name); return; }
    int32_t hdr[3] = { M, step, (pop && flags) ? 3 : 1 };
    fwrite("FGF1", 1, 4, f);
    fwrite(hdr, 4, 3, f);
    fwrite(state, 1, (size_t)M * M, f);
    if (pop && flags) { fwrite(pop, 1, (size_t)M * M, f); fwrite(flags, 1, (size_t)M * M, f); }
    fclose(f);
}

/* ------------------------------------------------------------------ serial driver */
int fg_run_serial(const FGConfig *c, const FGOpts *o, FGResult *r) {
    const int M = c->M;
    memset(r, 0, sizeof *r);
    double t0 = fg_now();
    FGBlock b;
    if (fg_block_alloc(&b, c, 0, M)) return -1;
    size_t n = (size_t)(M + 2) * M;
    uint8_t *A = malloc(n), *B = malloc(n);
    if (!A || !B) { free(A); free(B); fg_block_free(&b); return -1; }
    fg_block_init_state(&b, A);
    memcpy(B, A, n);
    FILE *csv;
    fg_csv_open(&csv, o ? o->csv : NULL);
    double t1 = fg_now();
    uint8_t *cur = A, *nxt = B;
    int step, quiet = o ? o->quiet : 1;
    int done = 0;
    for (step = 1; step <= c->steps; step++) {
        FGCounts k = {0, 0, 0};
        fg_step_rows(&b, cur, nxt, 1, M + 1, step, &k, NULL);
        uint8_t *t = cur; cur = nxt; nxt = t;
        fg_csv_row(csv, step, &k);
        done = step;
        if (!quiet && (step == 1 || step % 50 == 0))
            printf("[seq] step %4d burning=%ld burned=%ld unburned=%ld\n", step, k.burning, k.burned, k.unburned);
        if (o && o->dump_dir && o->dump_every > 0 && step % o->dump_every == 0)
            fg_dump_frame(o->dump_dir, M, step, cur + M, NULL, NULL);
        if (k.burning == 0) { if (!quiet) printf("[seq] fire extinguished at step %d\n", step); break; }
    }
    double t2 = fg_now();
    if (csv) fclose(csv);
    r->steps_run = done; r->t_init = t1 - t0; r->t_sim = t2 - t1;
    r->state = malloc((size_t)M * M);
    memcpy(r->state, cur + M, (size_t)M * M);
    for (long k = 0; k < (long)M * M; k++)
        if (r->state[k] == FG_BURNED || r->state[k] == FG_BURNING) r->burned_total++;
    r->checksum = fg_checksum(r->state, (long)M * M);
    free(A); free(B); fg_block_free(&b);
    return 0;
}
