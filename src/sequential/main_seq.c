/* ============================================================
 * File   : src/sequential/main_seq.c
 * Author : Muhammad Saad Zia (232394)
 *
 * Lines        Function
 * 17-57        main()
 * ============================================================ */
/* main_seq.c -- sequential reference implementation (correctness oracle). */
/* Include the shared FireGrid header (model, config, helpers) */
#include "../common/fg.h"
/* Standard library: malloc, free */
#include <stdlib.h>
/* String functions: strcmp */
#include <string.h>

/* Program entry point of the sequential version */
int main(int argc, char **argv) {
    /* Declare the configuration and the general options (zeroed) */
    FGConfig cfg; FGOpts opt = {0};
    /* Fill the configuration with default values */
    fg_config_default(&cfg);
    /* Loop over all command-line arguments */
    for (int i = 1; i < argc; i++) {
        /* If the user asks for help, print usage and exit */
        if (!strcmp(argv[i], "--help")) { printf("fg_seq [options]\n"); fg_usage_common(); return 0; }
        /* Let the shared parser read the option; stop on an unknown one */
        if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    /* Structure that will receive the simulation result */
    FGResult r;
    /* Run the whole simulation on one thread; fail if memory runs out */
    if (fg_run_serial(&cfg, &opt, &r)) { fprintf(stderr, "allocation failed\n"); return 1; }
    /* Print the RESULT line used by tests and benchmarks */
    fg_print_result("seq", &cfg, 1, r.steps_run, r.burned_total, r.checksum, r.t_init, r.t_sim, "");
    /* If a dump folder was given, save the final grid as a frame */
    if (opt.dump_dir) fg_dump_frame(opt.dump_dir, cfg.M, r.steps_run, r.state, NULL, NULL);
    /* Run the evacuation analysis only if requested */
    if (opt.evac) {
        /* Total number of grid cells */
        long N = (long)cfg.M * cfg.M;
        /* Buffers for the population image and the flags image */
        uint8_t *pi = malloc(N), *fl = malloc(N); FGEvac e;
        /* Analyse people at risk with a 10-cell hazard radius */
        if (!fg_evac_analyze(&cfg, r.state, 10, &e, pi, fl)) {
            /* Print the evacuation report */
            fg_evac_print(&e, &cfg);
            /* Also save a frame containing population and shelter layers */
            if (opt.dump_dir) fg_dump_frame(opt.dump_dir, cfg.M, 99999, r.state, pi, fl);
        }
        /* Free the two image buffers */
        free(pi); free(fl);
    }
    /* Free the final grid */
    free(r.state);
    /* Exit successfully */
    return 0;
}
