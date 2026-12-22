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
#include "../common/fg.h"
#include <pthread.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

#define CL 64
typedef struct { FGCounts c; double busy; char pad[CL]; } Slot;   /* padded per-thread slot */

typedef struct {
    FGConfig cfg; FGOpts opt; FGBlock blk;
    int T, dynamic, chunk, nblocks;
    uint8_t *A, *B, *final_state;
    int steps_run;
    pthread_barrier_t bar;
    Slot *slot[2];
    atomic_int ctr[2];
    FILE *csv;
    double t_init_end;
} Shared;

typedef struct { Shared *s; int tid; } Arg;

static void *worker(void *p) {
    Arg *a = p; Shared *s = a->s; const int tid = a->tid, T = s->T, M = s->cfg.M;
    /* --- parallel initialisation: each thread generates its rows of the terrain --- */
    int rows = M + 2, lo = (int)((long)rows * tid / T), hi = (int)((long)rows * (tid + 1) / T);
    fg_block_gen_rows(&s->blk, s->A, lo, hi);
    memcpy(s->B + (size_t)lo * M, s->A + (size_t)lo * M, (size_t)(hi - lo) * M);
    pthread_barrier_wait(&s->bar);
    if (tid == 0) s->t_init_end = fg_now();

    uint8_t *cur = s->A, *nxt = s->B;
    const int slo = 1 + (int)((long)M * tid / T), shi = 1 + (int)((long)M * (tid + 1) / T);
    int step, done = 0;
    for (step = 1; step <= s->cfg.steps; step++) {
        const int par = step & 1;
        FGCounts k = {0, 0, 0};
        double t0 = fg_now();
        if (s->dynamic) {
            for (;;) {
                int b = atomic_fetch_add_explicit(&s->ctr[par], 1, memory_order_relaxed);
                if (b >= s->nblocks) break;
                int l0 = 1 + b * s->chunk, l1 = l0 + s->chunk; if (l1 > M + 1) l1 = M + 1;
                fg_step_rows(&s->blk, cur, nxt, l0, l1, step, &k, NULL);
            }
        } else {
            fg_step_rows(&s->blk, cur, nxt, slo, shi, step, &k, NULL);
        }
        s->slot[par][tid].c = k;
        s->slot[0][tid].busy += fg_now() - t0;
        if (tid == 0) atomic_store_explicit(&s->ctr[par ^ 1], 0, memory_order_relaxed);
        pthread_barrier_wait(&s->bar);                    /* the only per-step synchronisation */
        FGCounts tot = {0, 0, 0};
        for (int t = 0; t < T; t++) {
            tot.burning += s->slot[par][t].c.burning; tot.burned += s->slot[par][t].c.burned;
            tot.unburned += s->slot[par][t].c.unburned;
        }
        uint8_t *t = cur; cur = nxt; nxt = t;
        done = step;
        if (tid == 0) {
            fg_csv_row(s->csv, step, &tot);
            if (!s->opt.quiet && (step == 1 || step % 50 == 0))
                printf("[pthreads] step %4d burning=%ld burned=%ld unburned=%ld\n", step, tot.burning, tot.burned, tot.unburned);
        }
        if (s->opt.dump_dir && s->opt.dump_every > 0 && step % s->opt.dump_every == 0) {
            if (tid == 0) fg_dump_frame(s->opt.dump_dir, M, step, cur + M, NULL, NULL);
            pthread_barrier_wait(&s->bar);                /* nobody may overwrite `cur` while it is written out */
        }
        if (tot.burning == 0) break;
    }
    if (tid == 0) { s->steps_run = done; s->final_state = cur; }
    return NULL;
}

int main(int argc, char **argv) {
    Shared S; memset(&S, 0, sizeof S);
    fg_config_default(&S.cfg);
    S.T = 4; S.chunk = 16;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--help")) {
            printf("fg_pthreads [--threads T] [--sched static|dynamic] [--chunk ROWS] [common options]\n"); fg_usage_common(); return 0;
        }
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) S.T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--sched") && i + 1 < argc) S.dynamic = !strcmp(argv[++i], "dynamic");
        else if (!strcmp(argv[i], "--chunk") && i + 1 < argc) S.chunk = atoi(argv[++i]);
        else if (!fg_parse_common(&S.cfg, &S.opt, argc, argv, &i)) { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if (S.T < 1) S.T = 1;
    if (S.T > S.cfg.M) S.T = S.cfg.M;           /* never more threads than rows */
    if (S.chunk < 1) S.chunk = 1;
    const int M = S.cfg.M, T = S.T;
    S.nblocks = (M + S.chunk - 1) / S.chunk;
    double t0 = fg_now();
    if (fg_block_alloc(&S.blk, &S.cfg, 0, M)) { fprintf(stderr, "alloc failed\n"); return 1; }
    size_t n = (size_t)(M + 2) * M;
    S.A = malloc(n); S.B = malloc(n);
    S.slot[0] = calloc(T, sizeof(Slot)); S.slot[1] = calloc(T, sizeof(Slot));
    if (!S.A || !S.B || !S.slot[0] || !S.slot[1]) { fprintf(stderr, "alloc failed\n"); return 1; }
    atomic_init(&S.ctr[0], 0); atomic_init(&S.ctr[1], 0);
    fg_csv_open(&S.csv, S.opt.csv);
    pthread_barrier_init(&S.bar, NULL, (unsigned)T);

    pthread_t *th = malloc(sizeof(pthread_t) * T); Arg *arg = malloc(sizeof(Arg) * T);
    double tc0 = fg_now();                                    /* thread lifecycle: create */
    for (int t = 0; t < T; t++) { arg[t].s = &S; arg[t].tid = t; pthread_create(&th[t], NULL, worker, &arg[t]); }
    double tc1 = fg_now();
    for (int t = 0; t < T; t++) pthread_join(th[t], NULL);    /* ... and join */
    double t2 = fg_now();
    if (S.csv) fclose(S.csv);

    double t_init = S.t_init_end - t0, t_sim = t2 - S.t_init_end;
    long burned = 0;
    for (long k = 0; k < (long)M * M; k++) { uint8_t v = S.final_state[M + k]; if (v == FG_BURNED || v == FG_BURNING) burned++; }
    uint64_t cs = fg_checksum(S.final_state + M, (long)M * M);
    double bmax = 0, bsum = 0;
    for (int t = 0; t < T; t++) { double b = S.slot[0][t].busy; bsum += b; if (b > bmax) bmax = b; }
    char extra[256];
    snprintf(extra, sizeof extra, "sched=%s chunk=%d create_us=%.1f busy_max=%.6f busy_mean=%.6f imbalance=%.4f",
             S.dynamic ? "dynamic" : "static", S.dynamic ? S.chunk : 0, (tc1 - tc0) * 1e6, bmax, bsum / T,
             bsum > 0 ? bmax / (bsum / T) : 1.0);
    fg_print_result("pthreads", &S.cfg, T, S.steps_run, burned, cs, t_init, t_sim, extra);
    if (S.opt.dump_dir) fg_dump_frame(S.opt.dump_dir, M, S.steps_run, S.final_state + M, NULL, NULL);
    if (S.opt.evac) {
        uint8_t *pi = malloc((size_t)M * M), *fl = malloc((size_t)M * M); FGEvac e;
        if (!fg_evac_analyze(&S.cfg, S.final_state + M, 10, &e, pi, fl)) {
            fg_evac_print(&e, &S.cfg);
            if (S.opt.dump_dir) fg_dump_frame(S.opt.dump_dir, M, 99999, S.final_state + M, pi, fl);
        }
        free(pi); free(fl);
    }
    pthread_barrier_destroy(&S.bar);
    return 0;
}
