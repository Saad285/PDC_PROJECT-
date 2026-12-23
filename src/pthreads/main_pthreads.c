/* ============================================================
 * File   : src/pthreads/main_pthreads.c
 * Author : Muhammad Saad Zia (232394)
 *
 * Lines        Function
 * 67-158       worker()
 * 161-270      main()
 * ============================================================ */
/* main_pthreads.c -- shared-memory implementation with POSIX threads.
 *
 * Parallelisation (data parallelism, row-strip decomposition):
 *   - T persistent worker threads are created ONCE (not once per time step).
 *   - The grid is double-buffered: every thread reads `cur` and writes only its
 *     own rows of `nxt`, so no locks are needed inside a step.
 *   - ONE pthread_barrier_t per time step separates "everyone finished writing
 *     nxt" from "everyone may read it as cur".
 *   - Per-thread counters live in cache-line padded slots (no false sharing,
 *     no mutex) and are summed by every thread after the barrier; all threads
 *     therefore reach the same termination decision without a second barrier.
 *   - Scheduling: --sched static   : thread t owns one contiguous strip of rows
 *                 --sched dynamic  : rows are cut into chunks; threads pull the
 *                                    next chunk with a C11 atomic fetch-add
 *                                    (work queue; balances an irregular front)
 */
/* Shared header */
#include "../common/fg.h"
/* POSIX threads and barriers */
#include <pthread.h>
/* Atomic integers */
#include <stdatomic.h>
/* malloc and free */
#include <stdlib.h>
/* String functions */
#include <string.h>

/* Padding size */
#define CL 64
/* Per-thread results, padded to avoid false sharing */
typedef struct { FGCounts c; double busy; char pad[CL]; } Slot;   /* padded per-thread slot */

/* Data shared by all threads */
typedef struct {
    /* Settings and the grid block */
    FGConfig cfg; FGOpts opt; FGBlock blk;
    /* Threads, scheduling mode, chunk size and chunk count */
    int T, dynamic, chunk, nblocks;
    /* The two grids and the final result */
    uint8_t *A, *B, *final_state;
    /* Steps completed */
    int steps_run;
    /* Barrier that synchronises the threads */
    pthread_barrier_t bar;
    /* Two sets of per-thread slots */
    Slot *slot[2];
    /* Two work-queue counters */
    atomic_int ctr[2];
    /* CSV file */
    FILE *csv;
    /* End of setup time */
    double t_init_end;
} Shared;

/* Argument passed to each thread */
typedef struct { Shared *s; int tid; } Arg;

/* Function run by every thread */
static void *worker(void *p) {
    /* Unpack the argument */
    Arg *a = p; Shared *s = a->s; const int tid = a->tid, T = s->T, M = s->cfg.M;
    /* --- parallel initialisation: each thread generates its rows of the terrain --- */
    /* Rows this thread initialises */
    int rows = M + 2, lo = (int)((long)rows * tid / T), hi = (int)((long)rows * (tid + 1) / T);
    /* Generate its terrain */
    fg_block_gen_rows(&s->blk, s->A, lo, hi);
    /* Copy into the second grid */
    memcpy(s->B + (size_t)lo * M, s->A + (size_t)lo * M, (size_t)(hi - lo) * M);
    /* Wait until all rows are ready */
    pthread_barrier_wait(&s->bar);
    /* Thread 0 records the setup time */
    if (tid == 0) s->t_init_end = fg_now();

    /* Local current and next pointers */
    uint8_t *cur = s->A, *nxt = s->B;
    /* Fixed rows of this thread in static mode */
    const int slo = 1 + (int)((long)M * tid / T), shi = 1 + (int)((long)M * (tid + 1) / T);
    /* Step counter */
    int step, done = 0;
    /* Time-step loop */
    for (step = 1; step <= s->cfg.steps; step++) {
        /* Alternate between the two slot sets */
        const int par = step & 1;
        /* Local counts */
        FGCounts k = {0, 0, 0};
        /* Start the timer */
        double t0 = fg_now();
        /* Dynamic scheduling */
        if (s->dynamic) {
            /* Keep taking chunks */
            for (;;) {
                /* Atomically claim the next chunk */
                int b = atomic_fetch_add_explicit(&s->ctr[par], 1, memory_order_relaxed);
                /* No chunks left */
                if (b >= s->nblocks) break;
                /* Rows of this chunk */
                int l0 = 1 + b * s->chunk, l1 = l0 + s->chunk; if (l1 > M + 1) l1 = M + 1;
                /* Advance them */
                fg_step_rows(&s->blk, cur, nxt, l0, l1, step, &k, NULL);
            }
        /* Static scheduling */
        } else {
            /* Advance the fixed strip */
            fg_step_rows(&s->blk, cur, nxt, slo, shi, step, &k, NULL);
        }
        /* Publish this thread's counts */
        s->slot[par][tid].c = k;
        /* Add its working time */
        s->slot[0][tid].busy += fg_now() - t0;
        /* Thread 0 resets the queue for the next step */
        if (tid == 0) atomic_store_explicit(&s->ctr[par ^ 1], 0, memory_order_relaxed);
        /* Wait for every thread */
        pthread_barrier_wait(&s->bar);                    /* the only per-step synchronisation */
        /* Totals */
        FGCounts tot = {0, 0, 0};
        /* Add all threads */
        for (int t = 0; t < T; t++) {
            /* Burning and burned */
            tot.burning += s->slot[par][t].c.burning; tot.burned += s->slot[par][t].c.burned;
            /* Unburned */
            tot.unburned += s->slot[par][t].c.unburned;
        }
        /* Swap the grids */
        uint8_t *t = cur; cur = nxt; nxt = t;
        /* Steps done */
        done = step;
        /* Only thread 0 writes output */
        if (tid == 0) {
            /* CSV row */
            fg_csv_row(s->csv, step, &tot);
            /* Progress now and then */
            if (!s->opt.quiet && (step == 1 || step % 50 == 0))
                /* Progress line */
                printf("[pthreads] step %4d burning=%ld burned=%ld unburned=%ld\n", step, tot.burning, tot.burned, tot.unburned);
        }
        /* If frames are wanted */
        if (s->opt.dump_dir && s->opt.dump_every > 0 && step % s->opt.dump_every == 0) {
            /* thread 0 saves it */
            if (tid == 0) fg_dump_frame(s->opt.dump_dir, M, step, cur + M, NULL, NULL);
            /* others wait until it is written */
            pthread_barrier_wait(&s->bar);                /* nobody may overwrite `cur` while it is written out */
        }
        /* Stop when the fire is out */
        if (tot.burning == 0) break;
    }
    /* Thread 0 records the result */
    if (tid == 0) { s->steps_run = done; s->final_state = cur; }
    /* Thread ends */
    return NULL;
}

/* Program entry point */
int main(int argc, char **argv) {
    /* Shared data, zeroed */
    Shared S; memset(&S, 0, sizeof S);
    /* Defaults */
    fg_config_default(&S.cfg);
    /* Default threads and chunk size */
    S.T = 4; S.chunk = 16;
    /* Read arguments */
    for (int i = 1; i < argc; i++) {
        /* Help */
        if (!strcmp(argv[i], "--help")) {
            /* Print usage */
            printf("fg_pthreads [--threads T] [--sched static|dynamic] [--chunk ROWS] [common options]\n"); fg_usage_common(); return 0;
        }
        /* Thread count */
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) S.T = atoi(argv[++i]);
        /* Scheduling mode */
        else if (!strcmp(argv[i], "--sched") && i + 1 < argc) S.dynamic = !strcmp(argv[++i], "dynamic");
        /* Chunk size */
        else if (!strcmp(argv[i], "--chunk") && i + 1 < argc) S.chunk = atoi(argv[++i]);
        /* Common options */
        else if (!fg_parse_common(&S.cfg, &S.opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    /* At least one thread */
    if (S.T < 1) S.T = 1;
    /* No more threads than rows */
    if (S.T > S.cfg.M) S.T = S.cfg.M;           /* never more threads than rows */
    /* Chunk at least one row */
    if (S.chunk < 1) S.chunk = 1;
    /* Short names */
    const int M = S.cfg.M, T = S.T;
    /* Number of chunks */
    S.nblocks = (M + S.chunk - 1) / S.chunk;
    /* Start time */
    double t0 = fg_now();
    /* Allocate the block */
    if (fg_block_alloc(&S.blk, &S.cfg, 0, M)) { fprintf(stderr, "alloc failed\n"); return 1; }
    /* Grid bytes */
    size_t n = (size_t)(M + 2) * M;
    /* Two grids */
    S.A = malloc(n); S.B = malloc(n);
    /* Per-thread slots */
    S.slot[0] = calloc(T, sizeof(Slot)); S.slot[1] = calloc(T, sizeof(Slot));
    /* Check allocation */
    if (!S.A || !S.B || !S.slot[0] || !S.slot[1]) { fprintf(stderr, "alloc failed\n"); return 1; }
    /* Start the queue counters at zero */
    atomic_init(&S.ctr[0], 0); atomic_init(&S.ctr[1], 0);
    /* Open the CSV */
    fg_csv_open(&S.csv, S.opt.csv);
    /* Barrier for T threads */
    pthread_barrier_init(&S.bar, NULL, (unsigned)T);

    /* Thread handles and arguments */
    pthread_t *th = malloc(sizeof(pthread_t) * T); Arg *arg = malloc(sizeof(Arg) * T);
    /* Time thread creation */
    double tc0 = fg_now();                                    /* thread lifecycle: create */
    /* Create the threads */
    for (int t = 0; t < T; t++) { arg[t].s = &S; arg[t].tid = t; pthread_create(&th[t], NULL, worker, &arg[t]); }
    /* Creation finished */
    double tc1 = fg_now();
    /* Wait for all threads */
    for (int t = 0; t < T; t++) pthread_join(th[t], NULL);    /* ... and join */
    /* End time */
    double t2 = fg_now();
    /* Close the CSV */
    if (S.csv) fclose(S.csv);

    /* Setup and simulation time */
    double t_init = S.t_init_end - t0, t_sim = t2 - S.t_init_end;
    /* Burned cells */
    long burned = 0;
    /* Count them */
    for (long k = 0; k < (long)M * M; k++) { uint8_t v = S.final_state[M + k]; if (v == FG_BURNED || v == FG_BURNING) burned++; }
    /* Fingerprint */
    uint64_t cs = fg_checksum(S.final_state + M, (long)M * M);
    /* Slowest and total thread time */
    double bmax = 0, bsum = 0;
    /* Sum and maximum */
    for (int t = 0; t < T; t++) { double b = S.slot[0][t].busy; bsum += b; if (b > bmax) bmax = b; }
    /* Text buffer */
    char extra[256];
    /* Format the statistics */
    snprintf(extra, sizeof extra, "sched=%s chunk=%d create_us=%.1f busy_max=%.6f busy_mean=%.6f imbalance=%.4f",
             /* Values */
             S.dynamic ? "dynamic" : "static", S.dynamic ? S.chunk : 0, (tc1 - tc0) * 1e6, bmax, bsum / T,
             /* Imbalance */
             bsum > 0 ? bmax / (bsum / T) : 1.0);
    /* Print the RESULT line */
    fg_print_result("pthreads", &S.cfg, T, S.steps_run, burned, cs, t_init, t_sim, extra);
    /* Save the final frame */
    if (S.opt.dump_dir) fg_dump_frame(S.opt.dump_dir, M, S.steps_run, S.final_state + M, NULL, NULL);
    /* Evacuation if requested */
    if (S.opt.evac) {
        /* Image buffers */
        uint8_t *pi = malloc((size_t)M * M), *fl = malloc((size_t)M * M); FGEvac e;
        /* Analyse */
        if (!fg_evac_analyze(&S.cfg, S.final_state + M, 10, &e, pi, fl)) {
            /* Print the report */
            fg_evac_print(&e, &S.cfg);
            /* Save the frame */
            if (S.opt.dump_dir) fg_dump_frame(S.opt.dump_dir, M, 99999, S.final_state + M, pi, fl);
        }
        /* Free buffers */
        free(pi); free(fl);
    }
    /* Destroy the barrier */
    pthread_barrier_destroy(&S.bar);
    /* Success */
    return 0;
}
