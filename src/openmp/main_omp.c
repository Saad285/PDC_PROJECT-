/* main_omp.c -- OpenMP (shared-memory) implementation.
 *
 * NOTE: OpenMP is SHARED-memory parallelism: all threads see the same grids.
 *
 *  - one `#pragma omp parallel` region encloses the whole time loop (threads are
 *    created once, not per step; avoids repeated fork/join cost)
 *  - `#pragma omp for schedule(runtime)` over grid rows; the schedule
 *    (static / dynamic / guided + chunk) is chosen on the command line with
 *    --sched/--chunk, which call omp_set_schedule() before the region
 *  - per-step statistics use `reduction(+:...)` (no critical section, no
 *    false sharing); the buffer swap / CSV / termination test run in
 *    `#pragma omp single`
 *  - data scoping is explicit: `default(none)` forces every variable to be
 *    declared shared or private on purpose
 *  - terrain generation is parallelised too (it is otherwise the serial
 *    fraction in Amdahl's law)                                               */
#include "../common/fg.h"
#include <omp.h>
#include <stdlib.h>
#include <string.h>

#define CL 64
typedef struct { double busy; char pad[CL - sizeof(double)]; } Padded;   /* one cache line per thread */

int main(int argc, char **argv) {
    FGConfig cfg; FGOpts opt = {0};
    fg_config_default(&cfg);
    int T = omp_get_max_threads(), chunk = 0;
    omp_sched_t kind = omp_sched_static; const char *kname = "static";
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--help")) {
            printf("fg_omp [--threads T] [--sched static|dynamic|guided] [--chunk ROWS] [common options]\n"
                   "(OMP_NUM_THREADS is honoured when --threads is absent)\n");
            fg_usage_common(); return 0;
        }
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--chunk") && i + 1 < argc) chunk = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--sched") && i + 1 < argc) {
            kname = argv[++i];
            if (!strcmp(kname, "dynamic")) kind = omp_sched_dynamic;
            else if (!strcmp(kname, "guided")) kind = omp_sched_guided;
            else if (!strcmp(kname, "static")) kind = omp_sched_static;
            else { fprintf(stderr, "bad --sched %s\n", kname); return 2; }
        }
        else if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if (T < 1) T = 1;
    if (T > cfg.M) T = cfg.M;
    omp_set_schedule(kind, chunk);

    const int M = cfg.M;
    double t0 = fg_now();
    FGBlock blk;
    if (fg_block_alloc(&blk, &cfg, 0, M)) { fprintf(stderr, "alloc failed\n"); return 1; }
    size_t n = (size_t)(M + 2) * M;
    uint8_t *A = malloc(n), *B = malloc(n);
    Padded *busy = calloc((size_t)T, sizeof(Padded));
    if (!A || !B || !busy) { fprintf(stderr, "alloc failed\n"); return 1; }
    FILE *csv; fg_csv_open(&csv, opt.csv);

    uint8_t *cur = A, *nxt = B;
    long gb = 0, gd = 0, gu = 0;
    int go = 1, steps_run = 0, nthreads_seen = 0;
    double t_init_end = 0.0;

    #pragma omp parallel num_threads(T) default(none) \
        shared(cfg, opt, blk, A, B, cur, nxt, gb, gd, gu, go, steps_run, busy, csv, M, t_init_end, nthreads_seen)
    {
        const int tid = omp_get_thread_num();          /* private: declared inside the region */
        #pragma omp single nowait
        nthreads_seen = omp_get_num_threads();

        #pragma omp for schedule(static)
        for (int l = 0; l < M + 2; l++) {
            fg_block_gen_rows(&blk, A, l, l + 1);
            memcpy(B + (size_t)l * M, A + (size_t)l * M, (size_t)M);
        }                                               /* implicit barrier */
        #pragma omp single
        t_init_end = fg_now();

        for (int step = 1; go && step <= cfg.steps; step++) {
            double ts = fg_now();
            #pragma omp for schedule(runtime) reduction(+:gb,gd,gu) nowait
            for (int l = 1; l <= M; l++) {
                FGCounts k = {0, 0, 0};
                fg_step_rows(&blk, cur, nxt, l, l + 1, step, &k, NULL);
                gb += k.burning; gd += k.burned; gu += k.unburned;
            }
            busy[tid].busy += fg_now() - ts;            /* this thread's useful time */
            #pragma omp barrier                         /* reductions complete after the barrier */
            #pragma omp single
            {
                FGCounts tot = { gb, gd, gu };
                uint8_t *t = cur; cur = nxt; nxt = t;
                fg_csv_row(csv, step, &tot);
                if (!opt.quiet && (step == 1 || step % 50 == 0))
                    printf("[omp] step %4d burning=%ld burned=%ld unburned=%ld\n", step, gb, gd, gu);
                if (opt.dump_dir && opt.dump_every > 0 && step % opt.dump_every == 0)
                    fg_dump_frame(opt.dump_dir, M, step, cur + M, NULL, NULL);
                steps_run = step;
                if (gb == 0) go = 0;
                gb = gd = gu = 0;
            }                                           /* implicit barrier: go/cur/nxt visible to all */
        }
    }
    double t2 = fg_now();
    if (csv) fclose(csv);

    long burned = 0;
    for (long k = 0; k < (long)M * M; k++) { uint8_t v = cur[M + k]; if (v == FG_BURNED || v == FG_BURNING) burned++; }
    uint64_t cs = fg_checksum(cur + M, (long)M * M);
    double bmax = 0, bsum = 0;
    for (int t = 0; t < T; t++) { bsum += busy[t].busy; if (busy[t].busy > bmax) bmax = busy[t].busy; }
    char extra[256];
    snprintf(extra, sizeof extra, "sched=%s chunk=%d busy_max=%.6f busy_mean=%.6f imbalance=%.4f",
             kname, chunk, bmax, bsum / T, bsum > 0 ? bmax / (bsum / T) : 1.0);
    fg_print_result("omp", &cfg, nthreads_seen ? nthreads_seen : T, steps_run, burned, cs, t_init_end - t0, t2 - t_init_end, extra);
    if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, steps_run, cur + M, NULL, NULL);
    if (opt.evac) {
        uint8_t *pi = malloc((size_t)M * M), *fl = malloc((size_t)M * M); FGEvac e;
        if (!fg_evac_analyze(&cfg, cur + M, 10, &e, pi, fl)) {
            fg_evac_print(&e, &cfg);
            if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, 99999, cur + M, pi, fl);
        }
        free(pi); free(fl);
    }
    return 0;
}
