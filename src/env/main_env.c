/* ============================================================
 * File   : src/env/main_env.c
 * Author : Muhammad Saad Zia (232394)
 *
 * Lines        Function
 * 21-77        main()
 * ============================================================ */
/* main_env.c -- prints the derived environmental quantities for a configuration and (optionally) writes the
 * static maps used by the UI: fuel type, fire-risk (ignition susceptibility) and elevation.
 * Everything comes from the same functions the simulation kernel uses.
 *   fg_env --temp 30 --rh 25 --wind-kmh 40 --wind-from NE --size 256 --dump-dir out
 */
/* Shared FireGrid header */
#include "../common/fg.h"
/* malloc and free */
#include <stdlib.h>
/* String functions */
#include <string.h>

/* Program entry point of the environment tool */
int main(int argc, char **argv) {
    /* Configuration and options */
    FGConfig cfg; FGOpts opt = {0};
    /* Load default values */
    fg_config_default(&cfg);
    /* This tool always uses the environmental model */
    cfg.env = 1;
    /* Read every command-line argument */
    for (int i = 1; i < argc; i++) {
        /* Print help and exit */
        if (!strcmp(argv[i], "--help")) { printf("fg_env [environment options] [--size N] [--dump-dir DIR]\n"); fg_usage_common(); return 0; }
        /* Parse the option or report an unknown one */
        if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    /* Keep the environment model on after parsing */
    cfg.env = 1;
    /* Structure for the derived environment values */
    FGEnvInfo e;
    /* Compute fuel moisture, damping and ignition probabilities */
    fg_env_info(&cfg, &e);
    /* Print one line describing the weather */
    printf("ENV temp_c=%.1f temp_f=%.1f rh=%.1f emc=%.3f wind_kmh=%.1f wind_ms=%.2f wind_from_deg=%.0f fuel=%d size=%d\n",
           /* Values for that line */
           cfg.temp_c, e.temp_f, cfg.rh_pct, e.emc_pct, cfg.wind_speed * 3.6, cfg.wind_speed, cfg.wind_dir, cfg.fuel, cfg.M);
    /* Print one line for each of the four fuel types */
    for (int f = 1; f <= FG_N_FUEL; f++) {
        /* Temporary copy of the fuel name */
        char nm[32];
        /* Copy the name and terminate the string */
        strncpy(nm, fg_fuel_names[f], sizeof nm - 1); nm[sizeof nm - 1] = 0;
        /* Replace spaces so the name stays one word */
        for (char *q = nm; *q; q++) if (*q == ' ') *q = '_';            /* keep the name a single token */
        /* Print the fuel parameters */
        printf("FUEL id=%d name=%s load=%.3f mx=%.1f moisture=%.3f eta=%.4f k=%.2f waf=%.2f veff=%.3f pcont=%.4f "
               /* Second half of the format string */
               "p_with=%.4f p_cross=%.4f p_against=%.4f\n",
               /* First group of values */
               f, nm, e.load[f], e.mx[f], e.moisture[f], e.eta[f], e.k[f], e.waf[f], e.veff[f], e.pcont[f],
               /* Ignition probabilities with, across and against the wind */
               e.p_with[f], e.p_cross[f], e.p_against[f]);
    }
    /* Write the maps only if a folder was given */
    if (opt.dump_dir) {
        /* Number of cells */
        size_t n = (size_t)cfg.M * cfg.M;
        /* Allocate fuel, risk and elevation maps */
        uint8_t *fuel = malloc(n), *risk = malloc(n), *elev = malloc(n);
        /* Build the maps with the simulation's own rules */
        if (!fuel || !risk || !elev || fg_env_maps(&cfg, fuel, risk, elev)) { fprintf(stderr, "map generation failed\n"); return 1; }
        /* Save the three maps in one frame file */
        fg_dump_frame(opt.dump_dir, cfg.M, 0, fuel, risk, elev);
        /* Free the maps */
        free(fuel); free(risk); free(elev);
    }
    /* Exit successfully */
    return 0;
}
