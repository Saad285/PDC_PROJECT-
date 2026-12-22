/* test_env.c -- tests of the environmental model.  Every comparison uses the SAME grid, steps and ignition point
 * and the same 5 seeds (42..46); only the stated factor changes, so the terrain (slope) is identical in each pair
 * and differences are caused by the factor under test.  Results are averaged over the seeds because a single
 * stochastic realisation is noisy.  The printed numbers are quoted in docs/environment_model.md. */
#include "../src/common/fg.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static int fails = 0, checks = 0;
#define CHECK(c, ...) do { checks++; if (!(c)) { fails++; printf("  FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)

#define GM 300
#define NSEEDS 5
typedef struct { double area, north, south, east, west, ce, cn; } Met;

/* ignition at 60% rows / 33% columns keeps the fire away from the river (north) and the road (east) barriers */
static FGConfig base(void) {
    FGConfig c; fg_config_default(&c);
    c.M = GM; c.steps = 70; c.seed = 42; c.env = 1; c.fuel = 2;
    c.temp_c = 25.0f; c.rh_pct = 40.0f; c.wind_speed = 0.0f; c.wind_dir = 0.0f;
    c.ign_row_pct = 60.0f; c.ign_col_pct = 33.0f;
    return c;
}
static void set_wind(FGConfig *c, double kmh, const char *from) {
    float d; fg_parse_compass(from, &d); c->wind_speed = (float)(kmh / 3.6); c->wind_dir = d;
}

static Met run_avg(FGConfig c) {
    Met m; memset(&m, 0, sizeof m);
    int cy = (int)(c.ign_row_pct * 0.01f * (float)(GM - 1) + 0.5f), cx = (int)(c.ign_col_pct * 0.01f * (float)(GM - 1) + 0.5f);
    for (int s = 0; s < NSEEDS; s++) {
        c.seed = 42u + (unsigned)s;
        FGResult r;
        if (fg_run_serial(&c, NULL, &r)) { printf("run failed\n"); exit(1); }
        long area = 0; int rmin = GM, rmax = -1, cmin = GM, cmax = -1; double se = 0, sn = 0;
        for (int i = 0; i < GM; i++)
            for (int j = 0; j < GM; j++) {
                uint8_t st = r.state[(size_t)i * GM + j];
                if (st == FG_BURNED || st == FG_BURNING) {
                    area++; se += j - cx; sn += cy - i;
                    if (i < rmin) { rmin = i; }
                    if (i > rmax) { rmax = i; }
                    if (j < cmin) { cmin = j; }
                    if (j > cmax) { cmax = j; }
                }
            }
        free(r.state);
        m.area += area;
        if (area) {
            m.north += cy - rmin; m.south += rmax - cy; m.east += cmax - cx; m.west += cx - cmin;
            m.ce += se / (double)area; m.cn += sn / (double)area;
        }
    }
    m.area /= NSEEDS; m.north /= NSEEDS; m.south /= NSEEDS; m.east /= NSEEDS; m.west /= NSEEDS; m.ce /= NSEEDS; m.cn /= NSEEDS;
    return m;
}

static void unit_tests(void) {
    printf("[env] model unit tests\n");
    FGConfig c = base(); FGEnvInfo e;
    for (int t = 0; t <= 40; t += 20) {                                       /* EMC rises with humidity */
        double prev = -1; c.temp_c = (float)t;
        for (int rh = 0; rh <= 100; rh++) {
            c.rh_pct = (float)rh; fg_env_info(&c, &e);
            CHECK(e.emc_pct >= prev - 1e-9, "EMC not monotone in RH (T=%d RH=%d)", t, rh);
            prev = e.emc_pct;
        }
    }
    c.rh_pct = 40; double prevt = 1e9;
    for (int t = -10; t <= 50; t += 5) {
        c.temp_c = (float)t; fg_env_info(&c, &e);
        CHECK(e.emc_pct <= prevt + 1e-9, "EMC not decreasing in T (RH=40, T=%d)", t);
        prevt = e.emc_pct;
    }
    c.temp_c = 25; c.rh_pct = 100; fg_env_info(&c, &e);
    CHECK(e.eta[1] == 0.0, "dry grass must not burn at RH=100 (eta=%g)", e.eta[1]);
    for (int f = 1; f <= 4; f++) CHECK(e.eta[f] >= 0.0 && e.eta[f] <= 1.0, "eta out of [0,1]");
    c.rh_pct = 0; fg_env_info(&c, &e);
    for (int f = 1; f <= 4; f++) CHECK(e.eta[f] > 0.99, "eta at RH=0 should be ~1 (fuel %d: %g)", f, e.eta[f]);
    c.rh_pct = 40; set_wind(&c, 30, "N"); fg_env_info(&c, &e);
    for (int f = 1; f <= 4; f++) CHECK(e.p_with[f] > e.p_cross[f] && e.p_cross[f] > e.p_against[f], "with > cross > against, fuel %d", f);
    double pw_prev = -1, pa_prev = 2;                                         /* wind speed: downwind up, upwind down */
    for (int kmh = 0; kmh <= 100; kmh += 10) {
        set_wind(&c, kmh, "N"); fg_env_info(&c, &e);
        CHECK(e.p_with[2] >= pw_prev, "downwind probability must grow with wind speed (%d km/h)", kmh);
        CHECK(e.p_against[2] <= pa_prev + 1e-12, "upwind probability must fall with wind speed (%d km/h)", kmh);
        pw_prev = e.p_with[2]; pa_prev = e.p_against[2];
    }
    set_wind(&c, 0, "N"); fg_env_info(&c, &e);
    for (int f = 1; f <= 4; f++) CHECK(fabs(e.p_with[f] - e.p_against[f]) < 1e-12, "no wind must be isotropic");
    CHECK(e.pcont[3] > e.pcont[2] && e.pcont[4] > e.pcont[3] && e.pcont[1] < e.pcont[2], "burn-duration ordering grass<shrub<forest<dense");
    CHECK(fabs(e.pcont[2] - 0.5) < 1e-6, "shrub burn time must equal the original model (p_continue 0.5)");
    c.temp_c = 25; c.rh_pct = 40; fg_env_info(&c, &e);
    printf("  EMC(25C,40%%)=%.2f%%  eta grass/shrub/forest/dense = %.3f/%.3f/%.3f/%.3f\n", e.emc_pct, e.eta[1], e.eta[2], e.eta[3], e.eta[4]);
}

/* reference checksums from the sequential driver code (fg_run_serial); tests/run_tests.sh compares every
 * parallel implementation, launched with the equivalent command-line flags, against these */
static void refsum(const char *name, FGConfig c) {
    FGResult r;
    if (fg_run_serial(&c, NULL, &r)) { printf("run failed\n"); exit(1); }
    printf("REFSUM %s checksum=%016llx burned=%ld steps=%d\n", name, (unsigned long long)r.checksum, r.burned_total, r.steps_run);
    free(r.state);
}

int main(int argc, char **argv) {
    if (argc > 1 && !strcmp(argv[1], "--refsums")) {      /* fast mode used by run_tests.sh */
        FGConfig c;
        fg_config_default(&c); c.M = 128; c.steps = 100; c.seed = 7; c.env = 1; c.fuel = 0; c.temp_c = 32; c.rh_pct = 25; set_wind(&c, 35, "SE");
        refsum("E1", c);
        fg_config_default(&c); c.M = 100; c.steps = 120; c.seed = 3; c.env = 1; c.fuel = 1; c.temp_c = 40; c.rh_pct = 10; set_wind(&c, 50, "W");
        c.ign_row_pct = 60; c.ign_col_pct = 33; refsum("E2", c);
        fg_config_default(&c); c.M = 129; c.steps = 90; c.seed = 11; c.env = 1; c.fuel = 4; c.temp_c = 5; c.rh_pct = 70; set_wind(&c, 5, "N");
        refsum("E3", c);
        fg_config_default(&c); c.M = 96; c.steps = 100; c.seed = 5; c.env = 1; c.fuel = 2; c.temp_c = 25; c.rh_pct = 40; set_wind(&c, 20, "NE");
        c.wind_model = 1; refsum("E4", c);
        return 0;
    }
    unit_tests();
    const char *dirs[8] = { "N", "NE", "E", "SE", "S", "SW", "W", "NW" };
    FGConfig c = base(); Met calm = run_avg(c);

    printf("[env] wind direction (40 km/h, mean of %d seeds): the fire is pushed toward where the wind blows\n", NSEEDS);
    printf("  calm: area=%.0f centroid(E,N)=(%.2f,%.2f)\n", calm.area, calm.ce, calm.cn);
    for (int k = 0; k < 8; k++) {
        c = base(); set_wind(&c, 40, dirs[k]);
        Met w = run_avg(c);
        double th = 45.0 * k * M_PI / 180.0, te = -sin(th), tn = -cos(th);      /* unit vector the wind blows TOWARD */
        double de = w.ce - calm.ce, dn = w.cn - calm.cn, dot = de * te + dn * tn;
        printf("  from %-2s: area=%7.0f  centroid shift (E,N)=(%+6.2f,%+6.2f)  along-wind component=%+6.2f cells\n", dirs[k], w.area, de, dn, dot);
        CHECK(dot > 2.0, "wind from %s did not push the fire downwind (%.2f)", dirs[k], dot);
    }

    printf("[env] wind speed (wind from W = blowing east, RH 55%% so that calm spread is far below the CA limit of 1 cell/step)\n");
    double prev_east = -1, prev_asym = -1e9; Met w0 = {0}, w60 = {0};
    for (int kmh = 0; kmh <= 60; kmh += 15) {
        c = base(); c.rh_pct = 55; set_wind(&c, kmh, "W"); Met m = run_avg(c);
        printf("  %2d km/h: east=%5.1f west=%5.1f north=%5.1f south=%5.1f  east-west=%+6.1f  area=%7.0f\n", kmh, m.east, m.west, m.north, m.south, m.east - m.west, m.area);
        CHECK(m.east >= prev_east - 1.0, "downwind extent should not shrink with wind speed (%d km/h)", kmh);
        CHECK(m.east - m.west >= prev_asym - 1.0, "east-west asymmetry should not shrink with wind speed (%d km/h)", kmh);
        prev_east = m.east; prev_asym = m.east - m.west;
        if (kmh == 0) w0 = m;
        if (kmh == 60) w60 = m;
    }
    CHECK(w60.east > w0.east + 5, "downwind extent at 60 km/h must clearly exceed calm: %.1f vs %.1f", w60.east, w0.east);
    CHECK(w60.east - w60.west > w0.east - w0.west + 20, "asymmetry at 60 km/h must clearly exceed calm");
    CHECK(w60.west < w0.west, "upwind spread must be reduced by wind");
    CHECK(w60.area > w0.area, "with the cosine wind term the flanks are not suppressed, so a stronger wind must enlarge the fire");

    printf("[env] published Alexandridis wind term (--wind-model alexandridis), same RH 55%% scenario\n");
    {
        FGEnvInfo ea; double v = 30.0 / 3.6;
        c = base(); c.rh_pct = 55; c.wind_model = 1; set_wind(&c, 30, "W"); fg_env_info(&c, &ea);
        double base_p = 0.58 * 1.0 * ea.eta[2];                                  /* shrubs: k = 1, WAF = 0.8 */
        double ve = v * 0.8;
        CHECK(fabs(ea.p_with[2] - base_p * exp(0.045 * ve)) < 1e-6, "published head-fire factor exp(c1 V)");
        CHECK(fabs(ea.p_cross[2] - base_p * exp(0.045 * ve) * exp(-0.131 * ve)) < 1e-6, "published flank factor exp(c1 V) exp(-c2 V)");
        CHECK(fabs(ea.p_against[2] - base_p * exp(0.045 * ve) * exp(-2 * 0.131 * ve)) < 1e-6, "published back factor exp(c1 V) exp(-2 c2 V)");
        CHECK(ea.p_cross[2] < base_p, "published form suppresses the flanks below the no-wind probability (the reason the cosine term is the default)");
        Met a0, a30;
        c = base(); c.rh_pct = 55; c.wind_model = 1; set_wind(&c, 0, "W"); a0 = run_avg(c);
        c = base(); c.rh_pct = 55; c.wind_model = 1; set_wind(&c, 30, "W"); a30 = run_avg(c);
        printf("  alexandridis: calm area=%.0f east=%.1f | 30 km/h area=%.0f east=%.1f west=%.1f (fire is suppressed instead of elongated when spread is marginal)\n", a0.area, a0.east, a30.area, a30.east, a30.west);
    }

    printf("[env] with-wind vs against-wind (30 km/h): same terrain, opposite wind\n");
    c = base(); set_wind(&c, 30, "W"); Met fw = run_avg(c);                    /* blows east */
    c = base(); set_wind(&c, 30, "E"); Met fe = run_avg(c);                    /* blows west */
    printf("  wind from W: east=%.1f west=%.1f | wind from E: east=%.1f west=%.1f\n", fw.east, fw.west, fe.east, fe.west);
    CHECK(fw.east > fe.east + 5, "east extent must be larger when the wind blows east");
    CHECK(fe.west > fw.west + 5, "west extent must be larger when the wind blows west");
    CHECK(fw.east > fw.west, "downwind extent must exceed upwind extent (wind from W)");
    CHECK(fe.west > fe.east, "downwind extent must exceed upwind extent (wind from E)");

    printf("[env] relative humidity (shrubs, 25C, 20 km/h from W)\n");
    double prev_area = 1e30, area20 = 0, area80 = 0;
    for (int rh = 20; rh <= 80; rh += 20) {
        c = base(); set_wind(&c, 20, "W"); c.rh_pct = (float)rh; Met m = run_avg(c);
        FGEnvInfo e; fg_env_info(&c, &e);
        printf("  RH=%2d%%: EMC=%5.2f%% eta=%.3f area=%7.0f east=%.1f\n", rh, e.emc_pct, e.eta[2], m.area, m.east);
        CHECK(m.area <= prev_area, "burned area must not grow with humidity (RH=%d)", rh);
        prev_area = m.area; if (rh == 20) area20 = m.area; if (rh == 80) area80 = m.area;
    }
    CHECK(area20 > area80 * 2, "dry (RH 20) must burn much more than humid (RH 80): %.0f vs %.0f", area20, area80);

    printf("[env] temperature (shrubs, RH 30%%, 20 km/h from W)\n");
    prev_area = -1; double a0 = 0, a45 = 0;
    for (int t = 0; t <= 45; t += 15) {
        c = base(); set_wind(&c, 20, "W"); c.rh_pct = 30; c.temp_c = (float)t; Met m = run_avg(c);
        FGEnvInfo e; fg_env_info(&c, &e);
        printf("  T=%2dC: EMC=%5.2f%% eta=%.3f area=%7.0f east=%.1f\n", t, e.emc_pct, e.eta[2], m.area, m.east);
        CHECK(m.area >= prev_area * 0.97, "burned area must not shrink noticeably with temperature (T=%d)", t);
        prev_area = m.area; if (t == 0) a0 = m.area; if (t == 45) a45 = m.area;
    }
    CHECK(a45 > a0, "hot must burn more than cold: %.0f vs %.0f", a45, a0);

    printf("[env] fuel types (T=30C, RH=30%%, 20 km/h from W)\n");
    double fa[5] = {0}, fe_[5] = {0};
    FGEnvInfo e;
    for (int f = 1; f <= 4; f++) {
        c = base(); set_wind(&c, 20, "W"); c.rh_pct = 30; c.temp_c = 30; c.fuel = f; Met m = run_avg(c);
        fg_env_info(&c, &e); fa[f] = m.area; fe_[f] = m.east;
        printf("  %-14s area=%7.0f downwind(east)=%5.1f west=%5.1f | eta=%.3f p_with=%.3f p_cross=%.3f p_against=%.3f burn-continue=%.3f\n",
               fg_fuel_names[f], m.area, m.east, m.west, e.eta[f], e.p_with[f], e.p_cross[f], e.p_against[f], e.pcont[f]);
    }
    CHECK(e.p_with[1] > e.p_with[2] && e.p_with[2] > e.p_with[4] && e.p_with[4] > e.p_with[3], "ignition probability ordering grass > shrubs > dense forest > normal forest");
    CHECK(fe_[1] >= fe_[3], "dry grass front must advance at least as far downwind as normal forest");
    CHECK(fa[1] != fa[2] && fa[2] != fa[3] && fa[3] != fa[4], "different fuels must give different outcomes");
    c = base(); set_wind(&c, 20, "W"); c.rh_pct = 30; c.temp_c = 30; c.fuel = 0; Met mixed = run_avg(c);
    printf("  mixed landscape  area=%7.0f downwind(east)=%5.1f\n", mixed.area, mixed.east);
    CHECK(mixed.area > 0, "mixed landscape must burn");

    printf("[env] fuel combinations in the same weather (T=20C, RH=50%%, 10 km/h from W)\n");
    for (int f = 1; f <= 4; f++) {
        c = base(); set_wind(&c, 10, "W"); c.rh_pct = 50; c.temp_c = 20; c.fuel = f; Met m = run_avg(c);
        printf("  %-14s area=%7.0f east=%5.1f west=%5.1f\n", fg_fuel_names[f], m.area, m.east, m.west);
    }
    printf("[env] extreme / boundary cases\n");
    c = base(); c.fuel = 1; c.rh_pct = 100; c.temp_c = 10; Met none = run_avg(c);
    printf("  dry grass at RH 100%% (above moisture of extinction): area=%.0f (initial ignition disc only)\n", none.area);
    CHECK(none.area <= 130, "fuel above its moisture of extinction must not spread (area=%.0f)", none.area);
    c = base(); c.fuel = 1; c.rh_pct = 8; c.temp_c = 40; set_wind(&c, 50, "W"); Met hot = run_avg(c);
    c = base(); c.fuel = 4; c.rh_pct = 70; c.temp_c = 5; set_wind(&c, 5, "W"); Met cool = run_avg(c);
    printf("  dry/hot/windy grass: east=%.1f area=%.0f | humid/cool/calm dense forest: east=%.1f area=%.0f\n", hot.east, hot.area, cool.east, cool.area);
    CHECK(hot.east > cool.east, "downwind front in dry/hot/windy grass must outrun humid/cool/calm dense forest");
    c = base(); c.fuel = 0; c.rh_pct = 25; c.temp_c = 32; set_wind(&c, 35, "SE"); Met mx = run_avg(c);
    printf("  mixed fuels, 35 km/h from SE, RH 25%%, 32C: area=%.0f east=%.1f west=%.1f north=%.1f south=%.1f\n", mx.area, mx.east, mx.west, mx.north, mx.south);

    printf("env tests: %d checks, %d failures\n", checks, fails);
    if (fails) { printf("test_env: FAILURES\n"); return 1; }
    printf("test_env: ALL PASSED\n");
    return 0;
}
