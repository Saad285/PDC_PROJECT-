/* main_env.c -- prints the derived environmental quantities for a configuration and (optionally) writes the
 * static maps used by the UI: fuel type, fire-risk (ignition susceptibility) and elevation.
 * Everything comes from the same functions the simulation kernel uses.
 *   fg_env --temp 30 --rh 25 --wind-kmh 40 --wind-from NE --size 256 --dump-dir out
 */
#include "../common/fg.h"
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv) {
    FGConfig cfg; FGOpts opt = {0};
    fg_config_default(&cfg);
    cfg.env = 1;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--help")) { printf("fg_env [environment options] [--size N] [--dump-dir DIR]\n"); fg_usage_common(); return 0; }
        if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    cfg.env = 1;
    FGEnvInfo e;
    fg_env_info(&cfg, &e);
    printf("ENV temp_c=%.1f temp_f=%.1f rh=%.1f emc=%.3f wind_kmh=%.1f wind_ms=%.2f wind_from_deg=%.0f fuel=%d size=%d\n",
           cfg.temp_c, e.temp_f, cfg.rh_pct, e.emc_pct, cfg.wind_speed * 3.6, cfg.wind_speed, cfg.wind_dir, cfg.fuel, cfg.M);
    for (int f = 1; f <= FG_N_FUEL; f++) {
        char nm[32];
        strncpy(nm, fg_fuel_names[f], sizeof nm - 1); nm[sizeof nm - 1] = 0;
        for (char *q = nm; *q; q++) if (*q == ' ') *q = '_';            /* keep the name a single token */
        printf("FUEL id=%d name=%s load=%.3f mx=%.1f moisture=%.3f eta=%.4f k=%.2f waf=%.2f veff=%.3f pcont=%.4f "
               "p_with=%.4f p_cross=%.4f p_against=%.4f\n",
               f, nm, e.load[f], e.mx[f], e.moisture[f], e.eta[f], e.k[f], e.waf[f], e.veff[f], e.pcont[f],
               e.p_with[f], e.p_cross[f], e.p_against[f]);
    }
    if (opt.dump_dir) {
        size_t n = (size_t)cfg.M * cfg.M;
        uint8_t *fuel = malloc(n), *risk = malloc(n), *elev = malloc(n);
        if (!fuel || !risk || !elev || fg_env_maps(&cfg, fuel, risk, elev)) { fprintf(stderr, "map generation failed\n"); return 1; }
        fg_dump_frame(opt.dump_dir, cfg.M, 0, fuel, risk, elev);
        free(fuel); free(risk); free(elev);
    }
    return 0;
}
