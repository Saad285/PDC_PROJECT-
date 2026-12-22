/* main_mpi.c -- distributed-memory implementation (MPI), optional hybrid MPI+OpenMP.
 *
 * Built twice from this single file:
 *   fg_mpi    : plain MPI                      (MPI_Init)
 *   fg_hybrid : -DFG_HYBRID -fopenmp           (MPI_Init_thread, MPI_THREAD_FUNNELED)
 *
 * DISTRIBUTED-MEMORY DESIGN
 *   Domain decomposition: the M x M grid is cut into horizontal strips of rows;
 *   rank r owns rows [bounds[r], bounds[r+1]).  Each rank allocates ONLY its
 *   strip (+1 ghost row above and below) and generates ONLY its part of the
 *   terrain -- no rank ever holds the whole grid except rank 0 at the very end
 *   (MPI_Gatherv).  There are no shared variables: every datum a neighbour needs
 *   is sent explicitly.
 *
 *   Per time step ("simulation round"):
 *     1. post MPI_Irecv/MPI_Isend for the two ghost rows (halo exchange)
 *     2. compute INTERIOR rows (they need no ghost data)   <- overlap
 *     3. MPI_Waitall, then compute the two EDGE rows
 *     4. MPI_Allreduce of the cell counts: global statistics + the termination
 *        decision; it also acts as the synchronisation point between rounds
 *   --halo sendrecv replaces 1-3 by blocking, deadlock-free MPI_Sendrecv pairs.
 *
 *   DYNAMIC LOAD BALANCING (--balance dynamic): every K steps the ranks
 *     - estimate the cost of every row (measured rank compute time distributed
 *       over its rows in proportion to the fire-interaction work counted in them),
 *     - MPI_Allgatherv the row costs, so every rank computes identical new bounds,
 *     - if the predicted imbalance improves, migrate rows with MPI_Alltoallv.
 *
 *   Hybrid: each rank additionally uses OpenMP threads for its row loop.  MPI is
 *   only called by the main thread outside parallel regions => FUNNELED is enough. */
#include "../common/fg.h"
#include <mpi.h>
#include <stdlib.h>
#include <string.h>
#ifdef FG_HYBRID
#include <omp.h>
#endif

typedef struct {
    int row0, nrows;
    FGBlock blk;
    uint8_t *cur, *nxt;
    int32_t *rw;              /* accumulated fire work per local row since last rebalance */
} Part;

static void part_free(Part *p) { fg_block_free(&p->blk); free(p->cur); free(p->nxt); free(p->rw); memset(p, 0, sizeof *p); }

/* `old` != NULL: reuse already generated static-layer rows of the previous strip
 * (only rows newly acquired by this rank are generated) -- used after a rebalance. */
static int part_setup(Part *p, const FGConfig *cfg, int row0, int nrows, int gen_state, const Part *old, int defer_owned) {
    memset(p, 0, sizeof *p);
    p->row0 = row0; p->nrows = nrows;
    if (fg_block_alloc(&p->blk, cfg, row0, nrows)) return -1;
    const int M = cfg->M;
    size_t n = (size_t)(nrows + 2) * M;
    p->cur = malloc(n); p->nxt = malloc(n); p->rw = calloc(2 * ((size_t)nrows + 2), sizeof(int32_t));
    if (!p->cur || !p->nxt || !p->rw) return -1;
    uint8_t *st = gen_state ? p->cur : NULL;
#ifdef FG_HYBRID
    #pragma omp parallel for schedule(static)
#endif
    for (int l = 0; l < nrows + 2; l++) {
        int g = row0 + l - 1;
        if (old && g >= old->row0 - 1 && g <= old->row0 + old->nrows) {
            size_t o = (size_t)(g - old->row0 + 1) * M, k = (size_t)l * M;
            memcpy(p->blk.veg + k, old->blk.veg + o, M);
            memcpy(p->blk.den + k, old->blk.den + o, M);
            memcpy(p->blk.elev + k, old->blk.elev + o, (size_t)M * sizeof(float));
        } else if (defer_owned && l >= 1 && l <= nrows) {
            /* owned row newly acquired from another rank: its static layers arrive by MPI_Alltoallv
             * (cheaper than regenerating the noise-based terrain, ~0.2 us per cell) */
        } else {
            fg_block_gen_rows(&p->blk, st, l, l + 1);
        }
    }
    if (gen_state) memcpy(p->nxt, p->cur, n);
    return 0;
}

/* compute local rows [l0,l1) of one step; OpenMP-parallel in the hybrid build */
static void compute_rows(Part *p, int l0, int l1, int step, FGCounts *c, int track) {
    if (l1 <= l0) return;
#ifdef FG_HYBRID
    long nb = 0, nd = 0, nu = 0;
    #pragma omp parallel for schedule(runtime) reduction(+:nb,nd,nu)
    for (int l = l0; l < l1; l++) {
        FGCounts k = {0, 0, 0};
        fg_step_rows(&p->blk, p->cur, p->nxt, l, l + 1, step, &k, track ? p->rw : NULL);
        nb += k.burning; nd += k.burned; nu += k.unburned;
    }
    c->burning += nb; c->burned += nd; c->unburned += nu;
#else
    fg_step_rows(&p->blk, p->cur, p->nxt, l0, l1, step, c, track ? p->rw : NULL);
#endif
}

/* ---- equal-cost partition of M rows into P strips (min 1 row each) ---- */
static void balance_bounds(const double *cost, int M, int P, int *nb) {
    double total = 0; for (int i = 0; i < M; i++) total += cost[i];
    nb[0] = 0; nb[P] = M;
    double cum = 0; int i = 0;
    for (int r = 1; r < P; r++) {
        double target = total * r / P;
        while (i < M && cum + cost[i] * 0.5 < target) { cum += cost[i]; i++; }
        int b = i;
        if (b < nb[r - 1] + 1) b = nb[r - 1] + 1;
        if (b > M - (P - r)) b = M - (P - r);
        nb[r] = b;
    }
}
static double max_rank_cost(const double *cost, const int *b, int P) {
    double mx = 0;
    for (int r = 0; r < P; r++) { double s = 0; for (int i = b[r]; i < b[r + 1]; i++) s += cost[i]; if (s > mx) mx = s; }
    return mx;
}

/* gather the whole grid on rank 0 (rows owned by each rank) */
static void gather_state(const Part *p, const int *bounds, int P, int rank, int M, uint8_t *full) {
    int *cnt = malloc(sizeof(int) * P), *dsp = malloc(sizeof(int) * P);
    for (int r = 0; r < P; r++) { cnt[r] = (bounds[r + 1] - bounds[r]) * M; dsp[r] = bounds[r] * M; }
    MPI_Gatherv(p->cur + M, cnt[rank], MPI_BYTE, full, cnt, dsp, MPI_BYTE, 0, MPI_COMM_WORLD);
    free(cnt); free(dsp);
}

int main(int argc, char **argv) {
    int rank, P;
#ifdef FG_HYBRID
    int provided = 0;
#endif
#ifdef FG_HYBRID
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    if (provided < MPI_THREAD_FUNNELED) { fprintf(stderr, "MPI_THREAD_FUNNELED not available\n"); MPI_Abort(MPI_COMM_WORLD, 3); }
    const char *impl = "hybrid";
#else
    MPI_Init(&argc, &argv);
    const char *impl = "mpi";
#endif
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    FGConfig cfg; FGOpts opt = {0};
    fg_config_default(&cfg);
    int halo_nb = 1, overlap = 1, dyn = 0, K = 20, nthreads = 0, migrate_static = 1;
    double heavy = 0.1, scan_w = 20.0;   /* cost-model weights, see rebalance */
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--help")) {
            if (!rank) { printf("%s [--halo nb|sendrecv] [--overlap 0|1] [--balance static|dynamic]\n"
                                "  [--rebalance-every K] [--heavy W] [--threads T (hybrid)] [common options]\n", impl); fg_usage_common(); }
            MPI_Finalize(); return 0;
        }
        if (!strcmp(argv[i], "--halo") && i + 1 < argc) halo_nb = strcmp(argv[++i], "sendrecv") != 0;
        else if (!strcmp(argv[i], "--overlap") && i + 1 < argc) overlap = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--balance") && i + 1 < argc) dyn = !strcmp(argv[++i], "dynamic");
        else if (!strcmp(argv[i], "--rebalance-every") && i + 1 < argc) K = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--heavy") && i + 1 < argc) heavy = atof(argv[++i]);
        else if (!strcmp(argv[i], "--scan-weight") && i + 1 < argc) scan_w = atof(argv[++i]);
        else if (!strcmp(argv[i], "--migrate-static") && i + 1 < argc) migrate_static = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) {
            if (!rank) fprintf(stderr, "unknown option %s\n", argv[i]);
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
    }
#ifdef FG_HYBRID
    if (nthreads > 0) omp_set_num_threads(nthreads);
    nthreads = omp_get_max_threads();
#else
    nthreads = 1;
#endif
    const int M = cfg.M;
    if (K < 1) K = 1;
    if (P > M) { if (!rank) fprintf(stderr, "more ranks (%d) than rows (%d)\n", P, M); MPI_Abort(MPI_COMM_WORLD, 2); }

    int *bounds = malloc(sizeof(int) * (P + 1)), *nbounds = malloc(sizeof(int) * (P + 1));
    for (int r = 0; r <= P; r++) bounds[r] = (int)((long)M * r / P);

    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();
    Part p;
    if (part_setup(&p, &cfg, bounds[rank], bounds[rank + 1] - bounds[rank], 1, NULL, 0)) { fprintf(stderr, "alloc failed\n"); MPI_Abort(MPI_COMM_WORLD, 1); }
    FILE *csv = NULL;
    if (!rank) fg_csv_open(&csv, opt.csv);
    MPI_Barrier(MPI_COMM_WORLD);
    double t1 = MPI_Wtime();

    double t_comp = 0, t_halo = 0, t_red = 0, t_reb = 0;
    int n_reb = 0; long rows_moved = 0;
    int steps_run = 0;
    uint8_t *full = (!rank) ? malloc((size_t)M * M) : NULL;

    for (int step = 1; step <= cfg.steps; step++) {
        const int up = rank > 0 ? rank - 1 : MPI_PROC_NULL, down = rank < P - 1 ? rank + 1 : MPI_PROC_NULL;
        const int nr = p.nrows;
        FGCounts k = {0, 0, 0};
        const int track = dyn;
        double ta;

        if (halo_nb) {
            MPI_Request rq[4];
            ta = MPI_Wtime();
            MPI_Irecv(p.cur,                      M, MPI_BYTE, up,   11, MPI_COMM_WORLD, &rq[0]);   /* ghost above <- last row of rank-1 */
            MPI_Irecv(p.cur + (size_t)(nr + 1) * M, M, MPI_BYTE, down, 10, MPI_COMM_WORLD, &rq[1]); /* ghost below <- first row of rank+1 */
            MPI_Isend(p.cur + (size_t)1 * M,      M, MPI_BYTE, up,   10, MPI_COMM_WORLD, &rq[2]);
            MPI_Isend(p.cur + (size_t)nr * M,     M, MPI_BYTE, down, 11, MPI_COMM_WORLD, &rq[3]);
            t_halo += MPI_Wtime() - ta;
            if (overlap) {
                ta = MPI_Wtime(); compute_rows(&p, 2, nr, step, &k, track); t_comp += MPI_Wtime() - ta;
            }
            ta = MPI_Wtime(); MPI_Waitall(4, rq, MPI_STATUSES_IGNORE); t_halo += MPI_Wtime() - ta;
            ta = MPI_Wtime();
            if (overlap) { compute_rows(&p, 1, 2, step, &k, track); if (nr > 1) compute_rows(&p, nr, nr + 1, step, &k, track); }
            else compute_rows(&p, 1, nr + 1, step, &k, track);
            t_comp += MPI_Wtime() - ta;
        } else {
            ta = MPI_Wtime();
            MPI_Sendrecv(p.cur + (size_t)1 * M, M, MPI_BYTE, up, 10, p.cur + (size_t)(nr + 1) * M, M, MPI_BYTE, down, 10, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Sendrecv(p.cur + (size_t)nr * M, M, MPI_BYTE, down, 11, p.cur, M, MPI_BYTE, up, 11, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            t_halo += MPI_Wtime() - ta;
            ta = MPI_Wtime(); compute_rows(&p, 1, nr + 1, step, &k, track); t_comp += MPI_Wtime() - ta;
        }

        /* global statistics + termination + round synchronisation */
        long loc[3] = { k.burning, k.burned, k.unburned }, glob[3];
        ta = MPI_Wtime();
        MPI_Allreduce(loc, glob, 3, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
        t_red += MPI_Wtime() - ta;
        uint8_t *t = p.cur; p.cur = p.nxt; p.nxt = t;
        steps_run = step;
        if (!rank) {
            FGCounts g = { glob[0], glob[1], glob[2] };
            fg_csv_row(csv, step, &g);
            if (!opt.quiet && (step == 1 || step % 50 == 0))
                printf("[%s] step %4d burning=%ld burned=%ld unburned=%ld\n", impl, step, glob[0], glob[1], glob[2]);
        }
        if (opt.dump_dir && opt.dump_every > 0 && step % opt.dump_every == 0) {
            gather_state(&p, bounds, P, rank, M, full);
            if (!rank) fg_dump_frame(opt.dump_dir, M, step, full, NULL, NULL);
        }
        if (glob[0] == 0) break;

        /* ---------------- dynamic repartitioning ---------------- */
        if (dyn && P > 1 && step % K == 0) {
            double tr0 = MPI_Wtime();
            const int nr0 = p.nrows;
            /* per-row cost model (units of one "quiet" row = memchr + copy):
             *   cost = 1 + (scan_w * scanned_steps + heavy * interactions) / K          */
            double *mycost = malloc(sizeof(double) * (nr0 > 0 ? nr0 : 1));
            for (int l = 1; l <= nr0; l++)
                mycost[l - 1] = 1.0 + (scan_w * (double)p.rw[2 * l] + heavy * (double)p.rw[2 * l + 1]) / (double)K;
            double *cost = malloc(sizeof(double) * M);
            int *cnt = malloc(sizeof(int) * P), *dsp = malloc(sizeof(int) * P);
            for (int r = 0; r < P; r++) { cnt[r] = bounds[r + 1] - bounds[r]; dsp[r] = bounds[r]; }
            MPI_Allgatherv(mycost, nr0, MPI_DOUBLE, cost, cnt, dsp, MPI_DOUBLE, MPI_COMM_WORLD);
            balance_bounds(cost, M, P, nbounds);
            double before = max_rank_cost(cost, bounds, P), after = max_rank_cost(cost, nbounds, P);
            int changed = (after < 0.95 * before);        /* migrate only if it pays off */
            if (changed) {
                int *sc = calloc(P, sizeof(int)), *sd = calloc(P, sizeof(int));
                int *rc = calloc(P, sizeof(int)), *rd = calloc(P, sizeof(int));
                int nlo = nbounds[rank], nhi = nbounds[rank + 1], nn = nhi - nlo;
                for (int q = 0; q < P; q++) {
                    int a = bounds[rank] > nbounds[q] ? bounds[rank] : nbounds[q];
                    int b = bounds[rank + 1] < nbounds[q + 1] ? bounds[rank + 1] : nbounds[q + 1];
                    if (b > a) { sc[q] = (b - a) * M; sd[q] = (a - bounds[rank] + 1) * M; if (q != rank) rows_moved += b - a; }
                    a = bounds[q] > nlo ? bounds[q] : nlo;
                    b = bounds[q + 1] < nhi ? bounds[q + 1] : nhi;
                    if (b > a) { rc[q] = (b - a) * M; rd[q] = (a - nlo + 1) * M; }
                }
                Part np;
                if (part_setup(&np, &cfg, nlo, nn, 0, &p, migrate_static)) MPI_Abort(MPI_COMM_WORLD, 1);
                memset(np.cur, FG_NOFUEL, (size_t)(nn + 2) * M);
                MPI_Alltoallv(p.cur, sc, sd, MPI_BYTE, np.cur, rc, rd, MPI_BYTE, MPI_COMM_WORLD);
                if (migrate_static) {          /* ship the static layers of moved rows (rows we keep were copied locally) */
                    sc[rank] = 0; rc[rank] = 0;
                    MPI_Alltoallv(p.blk.veg,  sc, sd, MPI_BYTE,  np.blk.veg,  rc, rd, MPI_BYTE,  MPI_COMM_WORLD);
                    MPI_Alltoallv(p.blk.den,  sc, sd, MPI_BYTE,  np.blk.den,  rc, rd, MPI_BYTE,  MPI_COMM_WORLD);
                    MPI_Alltoallv(p.blk.elev, sc, sd, MPI_FLOAT, np.blk.elev, rc, rd, MPI_FLOAT, MPI_COMM_WORLD);
                }
                memcpy(np.nxt, np.cur, (size_t)(nn + 2) * M);
                part_free(&p); p = np;
                memcpy(bounds, nbounds, sizeof(int) * (P + 1));
                n_reb++;
                free(sc); free(sd); free(rc); free(rd);
            } else {
                memset(p.rw, 0, 2 * sizeof(int32_t) * ((size_t)p.nrows + 2));
            }
            free(mycost); free(cost); free(cnt); free(dsp);
            t_reb += MPI_Wtime() - tr0;
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);
    double t2 = MPI_Wtime();
    if (csv) fclose(csv);

    /* ---- reassemble the final grid on rank 0 and verify/print ---- */
    double tg0 = MPI_Wtime();
    gather_state(&p, bounds, P, rank, M, full);
    double t_gather = MPI_Wtime() - tg0;

    double mine[5] = { t_comp, t_halo, t_red, t_reb, (double)p.nrows }, *all = NULL;
    if (!rank) all = malloc(sizeof(double) * 5 * P);
    MPI_Gather(mine, 5, MPI_DOUBLE, all, 5, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    double t_init_local = t1 - t0, t_init;
    MPI_Reduce(&t_init_local, &t_init, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    if (!rank) {
        long burned = 0;
        for (long q = 0; q < (long)M * M; q++) if (full[q] == FG_BURNED || full[q] == FG_BURNING) burned++;
        uint64_t cs = fg_checksum(full, (long)M * M);
        double cmax = 0, csum = 0, commsum = 0;
        for (int r = 0; r < P; r++) { double c = all[5 * r]; csum += c; if (c > cmax) cmax = c; commsum += all[5 * r + 1] + all[5 * r + 2]; }
        char extra[512];
        snprintf(extra, sizeof extra, "threads=%d halo=%s overlap=%d balance=%s rebalance_every=%d rebalances=%d rows_moved=%ld "
                 "comp_max=%.6f comp_mean=%.6f imbalance=%.4f comm_mean=%.6f t_gather=%.6f",
                 nthreads, halo_nb ? "nb" : "sendrecv", overlap, dyn ? "dynamic" : "static", K, n_reb, rows_moved,
                 cmax, csum / P, csum > 0 ? cmax / (csum / P) : 1.0, commsum / P, t_gather);
        fg_print_result(impl, &cfg, P, steps_run, burned, cs, t_init, t2 - t1, extra);
        for (int r = 0; r < P; r++)
            printf("RANKSTAT rank=%d rows=%d comp=%.6f halo_wait=%.6f allreduce=%.6f rebalance=%.6f idle=%.6f\n",
                   r, (int)all[5 * r + 4], all[5 * r], all[5 * r + 1], all[5 * r + 2], all[5 * r + 3], cmax - all[5 * r]);
        if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, steps_run, full, NULL, NULL);
        if (opt.evac) {
            uint8_t *pi = malloc((size_t)M * M), *fl = malloc((size_t)M * M); FGEvac e;
            if (!fg_evac_analyze(&cfg, full, 10, &e, pi, fl)) {
                fg_evac_print(&e, &cfg);
                if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, 99999, full, pi, fl);
            }
            free(pi); free(fl);
        }
        free(all); free(full);
    }
    part_free(&p); free(bounds); free(nbounds);
    MPI_Finalize();
    return 0;
}
