/* ============================================================
 * File   : src/openmp/main_omp.c
 * Author : Muhammad Saad Zia (232394)
 *
 * Lines        Function
 * 39-225       main()
 * ============================================================ */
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
/* Shared header */
#include "../common/fg.h"
/* OpenMP functions */
#include <omp.h>
/* malloc and free */
#include <stdlib.h>
/* String functions */
#include <string.h>

/* Cache line size */
#define CL 64
/* Padded timer so threads do not share a cache line */
typedef struct { double busy; char pad[CL - sizeof(double)]; } Padded;   /* one cache line per thread */

/* Program entry point */
int main(int argc, char **argv) {
    /* Configuration and options */
    FGConfig cfg; FGOpts opt = {0};
    /* Load defaults */
    fg_config_default(&cfg);
    /* Default thread count and chunk size */
    int T = omp_get_max_threads(), chunk = 0;
    /* Default schedule */
    omp_sched_t kind = omp_sched_static; const char *kname = "static";
    /* Read the arguments */
    for (int i = 1; i < argc; i++) {
        /* Help */
        if (!strcmp(argv[i], "--help")) {
            /* Usage line */
            printf("fg_omp [--threads T] [--sched static|dynamic|guided] [--chunk ROWS] [common options]\n"
                   /* Note about the environment variable */
                   "(OMP_NUM_THREADS is honoured when --threads is absent)\n");
            /* Print common help and exit */
            fg_usage_common(); return 0;
        }
        /* Thread count */
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) T = atoi(argv[++i]);
        /* Chunk size */
        else if (!strcmp(argv[i], "--chunk") && i + 1 < argc) chunk = atoi(argv[++i]);
        /* Schedule type */
        else if (!strcmp(argv[i], "--sched") && i + 1 < argc) {
            /* Its name */
            kname = argv[++i];
            /* Dynamic */
            if (!strcmp(kname, "dynamic")) kind = omp_sched_dynamic;
            /* Guided */
            else if (!strcmp(kname, "guided")) kind = omp_sched_guided;
            /* Static */
            else if (!strcmp(kname, "static")) kind = omp_sched_static;
            /* Unknown schedule is an error */
            else { fprintf(stderr, "bad --sched %s\n", kname); return 2; }
        }
        /* Any other common option */
        else if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    /* At least one thread */
    if (T < 1) T = 1;
    /* No more threads than rows */
    if (T > cfg.M) T = cfg.M;
    /* Tell OpenMP which schedule to use */
    omp_set_schedule(kind, chunk);

    /* Grid size */
    const int M = cfg.M;
    /* Start the timer */
    double t0 = fg_now();
    /* One block for the whole grid */
    FGBlock blk;
    /* Allocate it */
    if (fg_block_alloc(&blk, &cfg, 0, M)) { fprintf(stderr, "alloc failed\n"); return 1; }
    /* Cells including halo rows */
    size_t n = (size_t)(M + 2) * M;
    /* Current and next grids */
    uint8_t *A = malloc(n), *B = malloc(n);
    /* One timer per thread */
    Padded *busy = calloc((size_t)T, sizeof(Padded));
    /* Check allocation */
    if (!A || !B || !busy) { fprintf(stderr, "alloc failed\n"); return 1; }
    /* Open the CSV if requested */
    FILE *csv; fg_csv_open(&csv, opt.csv);

    /* Current and next pointers */
    uint8_t *cur = A, *nxt = B;
    /* Shared totals for reductions */
    long gb = 0, gd = 0, gu = 0;
    /* Loop flag, steps done and thread count */
    int go = 1, steps_run = 0, nthreads_seen = 0;
    /* End of setup time */
    double t_init_end = 0.0;

    /* Start the parallel region with every variable scoped explicitly */
    #pragma omp parallel num_threads(T) default(none) \
        shared(cfg, opt, blk, A, B, cur, nxt, gb, gd, gu, go, steps_run, busy, csv, M, t_init_end, nthreads_seen)
    {
        /* This thread's number */
        const int tid = omp_get_thread_num();          /* private: declared inside the region */
        /* One thread records the thread count */
        #pragma omp single nowait
        /* Store it */
        nthreads_seen = omp_get_num_threads();

        /* Split terrain generation between threads */
        #pragma omp for schedule(static)
        /* For each row */
        for (int l = 0; l < M + 2; l++) {
            /* Generate the row */
            fg_block_gen_rows(&blk, A, l, l + 1);
            /* Copy it into the second buffer */
            memcpy(B + (size_t)l * M, A + (size_t)l * M, (size_t)M);
        }                                               /* implicit barrier */
        /* One thread records the time */
        #pragma omp single
        /* End of setup */
        t_init_end = fg_now();

        /* Time-step loop, run by all threads */
        for (int step = 1; go && step <= cfg.steps; step++) {
            /* Start this thread's timer */
            double ts = fg_now();
            /* Share the rows using the chosen schedule and sum the counts */
            #pragma omp for schedule(runtime) reduction(+:gb,gd,gu) nowait
            /* For each interior row */
            for (int l = 1; l <= M; l++) {
                /* Counts of this row */
                FGCounts k = {0, 0, 0};
                /* Advance the row */
                fg_step_rows(&blk, cur, nxt, l, l + 1, step, &k, NULL);
                /* Add to the totals */
                gb += k.burning; gd += k.burned; gu += k.unburned;
            }
            /* Add this thread's working time */
            busy[tid].busy += fg_now() - ts;            /* this thread's useful time */
            /* Wait for all threads */
            #pragma omp barrier                         /* reductions complete after the barrier */
            /* One thread does the bookkeeping */
            #pragma omp single
            {
                /* Totals of this step */
                FGCounts tot = { gb, gd, gu };
                /* Swap the grids */
                uint8_t *t = cur; cur = nxt; nxt = t;
                /* Write statistics */
                fg_csv_row(csv, step, &tot);
                /* Print progress sometimes */
                if (!opt.quiet && (step == 1 || step % 50 == 0))
                    /* Progress line */
                    printf("[omp] step %4d burning=%ld burned=%ld unburned=%ld\n", step, gb, gd, gu);
                /* If frames are wanted */
                if (opt.dump_dir && opt.dump_every > 0 && step % opt.dump_every == 0)
                    /* save one */
                    fg_dump_frame(opt.dump_dir, M, step, cur + M, NULL, NULL);
                /* Remember steps done */
                steps_run = step;
                /* Stop when the fire is out */
                if (gb == 0) go = 0;
                /* Reset the totals */
                gb = gd = gu = 0;
            }                                           /* implicit barrier: go/cur/nxt visible to all */
        }
    }
    /* End time */
    double t2 = fg_now();
    /* Close the CSV */
    if (csv) fclose(csv);

    /* Count burned cells */
    long burned = 0;
    /* Burned or burning */
    for (long k = 0; k < (long)M * M; k++) { uint8_t v = cur[M + k]; if (v == FG_BURNED || v == FG_BURNING) burned++; }
    /* Fingerprint of the result */
    uint64_t cs = fg_checksum(cur + M, (long)M * M);
    /* Slowest and total thread time */
    double bmax = 0, bsum = 0;
    /* Sum and maximum */
    for (int t = 0; t < T; t++) { bsum += busy[t].busy; if (busy[t].busy > bmax) bmax = busy[t].busy; }
    /* Text buffer */
    char extra[256];
    /* Format the extra statistics */
    snprintf(extra, sizeof extra, "sched=%s chunk=%d busy_max=%.6f busy_mean=%.6f imbalance=%.4f",
             /* Imbalance is slowest divided by average */
             kname, chunk, bmax, bsum / T, bsum > 0 ? bmax / (bsum / T) : 1.0);
    /* Print the RESULT line */
    fg_print_result("omp", &cfg, nthreads_seen ? nthreads_seen : T, steps_run, burned, cs, t_init_end - t0, t2 - t_init_end, extra);
    /* Save the final frame */
    if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, steps_run, cur + M, NULL, NULL);
    /* Evacuation analysis if requested */
    if (opt.evac) {
        /* Image buffers */
        uint8_t *pi = malloc((size_t)M * M), *fl = malloc((size_t)M * M); FGEvac e;
        /* Analyse */
        if (!fg_evac_analyze(&cfg, cur + M, 10, &e, pi, fl)) {
            /* Print the report */
            fg_evac_print(&e, &cfg);
            /* Save the evacuation frame */
            if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, 99999, cur + M, pi, fl);
        }
        /* Free buffers */
        free(pi); free(fl);
    }
    /* Success */
    return 0;
}
