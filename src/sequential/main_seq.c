/* main_seq.c -- sequential reference implementation (correctness oracle). */
#include "../common/fg.h"
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv) {
    FGConfig cfg; FGOpts opt = {0};
    fg_config_default(&cfg);
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--help")) { printf("fg_seq [options]\n"); fg_usage_common(); return 0; }
        if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    FGResult r;
    if (fg_run_serial(&cfg, &opt, &r)) { fprintf(stderr, "allocation failed\n"); return 1; }
    fg_print_result("seq", &cfg, 1, r.steps_run, r.burned_total, r.checksum, r.t_init, r.t_sim, "");
    if (opt.dump_dir) fg_dump_frame(opt.dump_dir, cfg.M, r.steps_run, r.state, NULL, NULL);
    if (opt.evac) {
        long N = (long)cfg.M * cfg.M;
        uint8_t *pi = malloc(N), *fl = malloc(N); FGEvac e;
        if (!fg_evac_analyze(&cfg, r.state, 10, &e, pi, fl)) {
            fg_evac_print(&e, &cfg);
            if (opt.dump_dir) fg_dump_frame(opt.dump_dir, cfg.M, 99999, r.state, pi, fl);
        }
        free(pi); free(fl);
    }
    free(r.state);
    return 0;
}
