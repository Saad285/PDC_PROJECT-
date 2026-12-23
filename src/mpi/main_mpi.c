/* ============================================================
 * File   : src/mpi/main_mpi.c
 * Author : Aqsa Nazakat (232391)
 *
 * Lines        Function
 * 73-73        part_free()
 * 78-129       part_setup()
 * 133-159      compute_rows()
 * 163-185      balance_bounds()
 * 187-194      max_rank_cost()
 * 198-207      gather_state()
 * 210-598      main()
 * ============================================================ */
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
/* Shared header */
#include "../common/fg.h"
/* MPI library */
#include <mpi.h>
/* malloc and free */
#include <stdlib.h>
/* memcpy and memset */
#include <string.h>
/* Only in the hybrid build */
#ifdef FG_HYBRID
/* include OpenMP */
#include <omp.h>
/* End of condition */
#endif

/* Everything one process owns */
typedef struct {
    /* Its first row and row count */
    int row0, nrows;
    /* Its block of terrain */
    FGBlock blk;
    /* Current and next state */
    uint8_t *cur, *nxt;
    /* Work counters for load balancing */
    int32_t *rw;              /* accumulated fire work per local row since last rebalance */
/* End of structure */
} Part;

/* Free all memory of a part */
static void part_free(Part *p) { fg_block_free(&p->blk); free(p->cur); free(p->nxt); free(p->rw); memset(p, 0, sizeof *p); }

/* `old` != NULL: reuse already generated static-layer rows of the previous strip
 * (only rows newly acquired by this rank are generated) -- used after a rebalance. */
/* Build the data of one process */
static int part_setup(Part *p, const FGConfig *cfg, int row0, int nrows, int gen_state, const Part *old, int defer_owned) {
    /* Clear the structure */
    memset(p, 0, sizeof *p);
    /* Store first row and row count */
    p->row0 = row0; p->nrows = nrows;
    /* Allocate the terrain layers */
    if (fg_block_alloc(&p->blk, cfg, row0, nrows)) return -1;
    /* Grid width */
    const int M = cfg->M;
    /* Cells including two ghost rows */
    size_t n = (size_t)(nrows + 2) * M;
    /* Allocate the state grids and work counters */
    p->cur = malloc(n); p->nxt = malloc(n); p->rw = calloc(2 * ((size_t)nrows + 2), sizeof(int32_t));
    /* Fail if memory ran out */
    if (!p->cur || !p->nxt || !p->rw) return -1;
    /* Generate the state only on first setup */
    uint8_t *st = gen_state ? p->cur : NULL;
/* In the hybrid build */
#ifdef FG_HYBRID
    /* generate rows with several threads */
    #pragma omp parallel for schedule(static)
/* End of condition */
#endif
    /* For each local row */
    for (int l = 0; l < nrows + 2; l++) {
        /* Its global row number */
        int g = row0 + l - 1;
        /* Row already held before rebalancing */
        if (old && g >= old->row0 - 1 && g <= old->row0 + old->nrows) {
            /* Source and destination positions */
            size_t o = (size_t)(g - old->row0 + 1) * M, k = (size_t)l * M;
            /* Copy vegetation */
            memcpy(p->blk.veg + k, old->blk.veg + o, M);
            /* Copy density */
            memcpy(p->blk.den + k, old->blk.den + o, M);
            /* Copy elevation */
            memcpy(p->blk.elev + k, old->blk.elev + o, (size_t)M * sizeof(float));
        /* New row that another process will send */
        } else if (defer_owned && l >= 1 && l <= nrows) {
            /* owned row newly acquired from another rank: its static layers arrive by MPI_Alltoallv
             * (cheaper than regenerating the noise-based terrain, ~0.2 us per cell) */
        /* Otherwise */
        } else {
            /* generate it */
            fg_block_gen_rows(&p->blk, st, l, l + 1);
        }
    }
    /* Copy the state into the second grid */
    if (gen_state) memcpy(p->nxt, p->cur, n);
    /* Success */
    return 0;
}

/* compute local rows [l0,l1) of one step; OpenMP-parallel in the hybrid build */
/* Advance a range of rows */
static void compute_rows(Part *p, int l0, int l1, int step, FGCounts *c, int track) {
    /* Nothing to do for an empty range */
    if (l1 <= l0) return;
/* Hybrid build */
#ifdef FG_HYBRID
    /* Local counters for the threads */
    long nb = 0, nd = 0, nu = 0;
    /* Split the rows between threads and sum the counts */
    #pragma omp parallel for schedule(runtime) reduction(+:nb,nd,nu)
    /* For each row */
    for (int l = l0; l < l1; l++) {
        /* Counts of this row */
        FGCounts k = {0, 0, 0};
        /* Advance it */
        fg_step_rows(&p->blk, p->cur, p->nxt, l, l + 1, step, &k, track ? p->rw : NULL);
        /* Add to totals */
        nb += k.burning; nd += k.burned; nu += k.unburned;
    }
    /* Return the totals */
    c->burning += nb; c->burned += nd; c->unburned += nu;
/* Plain MPI build */
#else
    /* One call for all rows */
    fg_step_rows(&p->blk, p->cur, p->nxt, l0, l1, step, c, track ? p->rw : NULL);
/* End of condition */
#endif
}

/* ---- equal-cost partition of M rows into P strips (min 1 row each) ---- */
/* Choose new row boundaries with equal cost */
static void balance_bounds(const double *cost, int M, int P, int *nb) {
    /* Total cost of all rows */
    double total = 0; for (int i = 0; i < M; i++) total += cost[i];
    /* First and last boundary */
    nb[0] = 0; nb[P] = M;
    /* Running cost */
    double cum = 0; int i = 0;
    /* For each boundary */
    for (int r = 1; r < P; r++) {
        /* Cost that should lie before it */
        double target = total * r / P;
        /* Add rows until the target is reached */
        while (i < M && cum + cost[i] * 0.5 < target) { cum += cost[i]; i++; }
        /* Candidate boundary */
        int b = i;
        /* Every process gets at least one row */
        if (b < nb[r - 1] + 1) b = nb[r - 1] + 1;
        /* Leave rows for the remaining processes */
        if (b > M - (P - r)) b = M - (P - r);
        /* Store it */
        nb[r] = b;
    }
}
/* Cost of the busiest process */
static double max_rank_cost(const double *cost, const int *b, int P) {
    /* Current maximum */
    double mx = 0;
    /* Sum each process's rows and keep the largest */
    for (int r = 0; r < P; r++) { double s = 0; for (int i = b[r]; i < b[r + 1]; i++) s += cost[i]; if (s > mx) mx = s; }
    /* Return it */
    return mx;
}

/* gather the whole grid on rank 0 (rows owned by each rank) */
/* Collect the full grid on rank 0 */
static void gather_state(const Part *p, const int *bounds, int P, int rank, int M, uint8_t *full) {
    /* Counts and offsets per process */
    int *cnt = malloc(sizeof(int) * P), *dsp = malloc(sizeof(int) * P);
    /* Fill them from the boundaries */
    for (int r = 0; r < P; r++) { cnt[r] = (bounds[r + 1] - bounds[r]) * M; dsp[r] = bounds[r] * M; }
    /* Gather everyone's owned rows */
    MPI_Gatherv(p->cur + M, cnt[rank], MPI_BYTE, full, cnt, dsp, MPI_BYTE, 0, MPI_COMM_WORLD);
    /* Free the arrays */
    free(cnt); free(dsp);
}

/* Program entry point */
int main(int argc, char **argv) {
    /* Process number and process count */
    int rank, P;
/* Hybrid build */
#ifdef FG_HYBRID
    /* Thread support level given by MPI */
    int provided = 0;
/* End of condition */
#endif
/* Hybrid build */
#ifdef FG_HYBRID
    /* Start MPI, only the main thread will call it */
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    /* Stop if threads are not supported */
    if (provided < MPI_THREAD_FUNNELED) { fprintf(stderr, "MPI_THREAD_FUNNELED not available\n"); MPI_Abort(MPI_COMM_WORLD, 3); }
    /* Name printed in results */
    const char *impl = "hybrid";
/* Plain build */
#else
    /* Start MPI */
    MPI_Init(&argc, &argv);
    /* Name printed in results */
    const char *impl = "mpi";
/* End of condition */
#endif
    /* Which process am I */
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    /* How many processes */
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    /* Configuration and options */
    FGConfig cfg; FGOpts opt = {0};
    /* Load defaults */
    fg_config_default(&cfg);
    /* Communication, balancing and thread settings */
    int halo_nb = 1, overlap = 1, dyn = 0, K = 20, nthreads = 0, migrate_static = 1;
    /* Weights of the cost model */
    double heavy = 0.1, scan_w = 20.0;   /* cost-model weights, see rebalance */
    /* Read arguments */
    for (int i = 1; i < argc; i++) {
        /* Help */
        if (!strcmp(argv[i], "--help")) {
            /* Only rank 0 prints */
            if (!rank) { printf("%s [--halo nb|sendrecv] [--overlap 0|1] [--balance static|dynamic]\n"
                                /* rest of the usage line */
                                "  [--rebalance-every K] [--heavy W] [--threads T (hybrid)] [common options]\n", impl); fg_usage_common(); }
            /* Close MPI and exit */
            MPI_Finalize(); return 0;
        }
        /* Halo exchange method */
        if (!strcmp(argv[i], "--halo") && i + 1 < argc) halo_nb = strcmp(argv[++i], "sendrecv") != 0;
        /* Overlap communication with computation */
        else if (!strcmp(argv[i], "--overlap") && i + 1 < argc) overlap = atoi(argv[++i]);
        /* Static or dynamic balancing */
        else if (!strcmp(argv[i], "--balance") && i + 1 < argc) dyn = !strcmp(argv[++i], "dynamic");
        /* Rebalancing period */
        else if (!strcmp(argv[i], "--rebalance-every") && i + 1 < argc) K = atoi(argv[++i]);
        /* Weight of fire work */
        else if (!strcmp(argv[i], "--heavy") && i + 1 < argc) heavy = atof(argv[++i]);
        /* Weight of scanned rows */
        else if (!strcmp(argv[i], "--scan-weight") && i + 1 < argc) scan_w = atof(argv[++i]);
        /* Send terrain or regenerate it */
        else if (!strcmp(argv[i], "--migrate-static") && i + 1 < argc) migrate_static = atoi(argv[++i]);
        /* Threads per process */
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        /* Common options */
        else if (!fg_parse_common(&cfg, &opt, argc, argv, &i)) {
            /* Report unknown option once */
            if (!rank) fprintf(stderr, "unknown option %s\n", argv[i]);
            /* Stop all processes */
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
    }
/* Hybrid build */
#ifdef FG_HYBRID
    /* Use the requested thread count */
    if (nthreads > 0) omp_set_num_threads(nthreads);
    /* Record the real count */
    nthreads = omp_get_max_threads();
/* Plain build */
#else
    /* One thread */
    nthreads = 1;
/* End of condition */
#endif
    /* Grid size */
    const int M = cfg.M;
    /* Period at least 1 */
    if (K < 1) K = 1;
    /* Cannot have more processes than rows */
    if (P > M) { if (!rank) fprintf(stderr, "more ranks (%d) than rows (%d)\n", P, M); MPI_Abort(MPI_COMM_WORLD, 2); }

    /* Old and new row boundaries */
    int *bounds = malloc(sizeof(int) * (P + 1)), *nbounds = malloc(sizeof(int) * (P + 1));
    /* Start with equal strips */
    for (int r = 0; r <= P; r++) bounds[r] = (int)((long)M * r / P);

    /* Start together */
    MPI_Barrier(MPI_COMM_WORLD);
    /* Start time */
    double t0 = MPI_Wtime();
    /* This process's data */
    Part p;
    /* Build it */
    if (part_setup(&p, &cfg, bounds[rank], bounds[rank + 1] - bounds[rank], 1, NULL, 0)) { fprintf(stderr, "alloc failed\n"); MPI_Abort(MPI_COMM_WORLD, 1); }
    /* CSV file */
    FILE *csv = NULL;
    /* Only rank 0 writes it */
    if (!rank) fg_csv_open(&csv, opt.csv);
    /* Wait until everyone is ready */
    MPI_Barrier(MPI_COMM_WORLD);
    /* End of setup */
    double t1 = MPI_Wtime();

    /* Time spent computing, exchanging, reducing and rebalancing */
    double t_comp = 0, t_halo = 0, t_red = 0, t_reb = 0;
    /* Rebalance count and rows moved */
    int n_reb = 0; long rows_moved = 0;
    /* Steps done */
    int steps_run = 0;
    /* Full grid, only on rank 0 */
    uint8_t *full = (!rank) ? malloc((size_t)M * M) : NULL;

    /* Time-step loop */
    for (int step = 1; step <= cfg.steps; step++) {
        /* Neighbour processes above and below */
        const int up = rank > 0 ? rank - 1 : MPI_PROC_NULL, down = rank < P - 1 ? rank + 1 : MPI_PROC_NULL;
        /* Rows I own */
        const int nr = p.nrows;
        /* Local counts */
        FGCounts k = {0, 0, 0};
        /* Count work only when balancing */
        const int track = dyn;
        /* Timer */
        double ta;

        /* Non-blocking exchange */
        if (halo_nb) {
            /* Four requests */
            MPI_Request rq[4];
            /* Start timer */
            ta = MPI_Wtime();
            /* Receive the ghost row from above */
            MPI_Irecv(p.cur,                      M, MPI_BYTE, up,   11, MPI_COMM_WORLD, &rq[0]);   /* ghost above <- last row of rank-1 */
            /* Receive the ghost row from below */
            MPI_Irecv(p.cur + (size_t)(nr + 1) * M, M, MPI_BYTE, down, 10, MPI_COMM_WORLD, &rq[1]); /* ghost below <- first row of rank+1 */
            /* Send my first row up */
            MPI_Isend(p.cur + (size_t)1 * M,      M, MPI_BYTE, up,   10, MPI_COMM_WORLD, &rq[2]);
            /* Send my last row down */
            MPI_Isend(p.cur + (size_t)nr * M,     M, MPI_BYTE, down, 11, MPI_COMM_WORLD, &rq[3]);
            /* Add communication time */
            t_halo += MPI_Wtime() - ta;
            /* Compute while messages travel */
            if (overlap) {
                /* Interior rows need no ghost data */
                ta = MPI_Wtime(); compute_rows(&p, 2, nr, step, &k, track); t_comp += MPI_Wtime() - ta;
            }
            /* Wait for the ghost rows */
            ta = MPI_Wtime(); MPI_Waitall(4, rq, MPI_STATUSES_IGNORE); t_halo += MPI_Wtime() - ta;
            /* Start timer */
            ta = MPI_Wtime();
            /* Now compute the two edge rows */
            if (overlap) { compute_rows(&p, 1, 2, step, &k, track); if (nr > 1) compute_rows(&p, nr, nr + 1, step, &k, track); }
            /* Or compute everything after waiting */
            else compute_rows(&p, 1, nr + 1, step, &k, track);
            /* Add compute time */
            t_comp += MPI_Wtime() - ta;
        /* Blocking alternative */
        } else {
            /* Start timer */
            ta = MPI_Wtime();
            /* Exchange with both sides without deadlock, first direction */
            MPI_Sendrecv(p.cur + (size_t)1 * M, M, MPI_BYTE, up, 10, p.cur + (size_t)(nr + 1) * M, M, MPI_BYTE, down, 10, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            /* and second direction */
            MPI_Sendrecv(p.cur + (size_t)nr * M, M, MPI_BYTE, down, 11, p.cur, M, MPI_BYTE, up, 11, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            /* Add communication time */
            t_halo += MPI_Wtime() - ta;
            /* Compute all rows */
            ta = MPI_Wtime(); compute_rows(&p, 1, nr + 1, step, &k, track); t_comp += MPI_Wtime() - ta;
        }

        /* global statistics + termination + round synchronisation */
        /* Local counts and global totals */
        long loc[3] = { k.burning, k.burned, k.unburned }, glob[3];
        /* Start timer */
        ta = MPI_Wtime();
        /* Sum the counts over all processes */
        MPI_Allreduce(loc, glob, 3, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
        /* Add reduction time */
        t_red += MPI_Wtime() - ta;
        /* Swap the grids */
        uint8_t *t = p.cur; p.cur = p.nxt; p.nxt = t;
        /* Steps done */
        steps_run = step;
        /* Rank 0 writes output */
        if (!rank) {
            /* Global counts */
            FGCounts g = { glob[0], glob[1], glob[2] };
            /* CSV row */
            fg_csv_row(csv, step, &g);
            /* Progress now and then */
            if (!opt.quiet && (step == 1 || step % 50 == 0))
                /* Progress line */
                printf("[%s] step %4d burning=%ld burned=%ld unburned=%ld\n", impl, step, glob[0], glob[1], glob[2]);
        }
        /* If frames are wanted */
        if (opt.dump_dir && opt.dump_every > 0 && step % opt.dump_every == 0) {
            /* gather the grid */
            gather_state(&p, bounds, P, rank, M, full);
            /* and save it */
            if (!rank) fg_dump_frame(opt.dump_dir, M, step, full, NULL, NULL);
        }
        /* Stop when the fire is out everywhere */
        if (glob[0] == 0) break;

        /* ---------------- dynamic repartitioning ---------------- */
        /* Time to rebalance */
        if (dyn && P > 1 && step % K == 0) {
            /* Start timer */
            double tr0 = MPI_Wtime();
            /* Rows before rebalancing */
            const int nr0 = p.nrows;
            /* per-row cost model (units of one "quiet" row = memchr + copy):
             *   cost = 1 + (scan_w * scanned_steps + heavy * interactions) / K          */
            /* Cost of each of my rows */
            double *mycost = malloc(sizeof(double) * (nr0 > 0 ? nr0 : 1));
            /* For each row */
            for (int l = 1; l <= nr0; l++)
                /* Estimate from the work counters */
                mycost[l - 1] = 1.0 + (scan_w * (double)p.rw[2 * l] + heavy * (double)p.rw[2 * l + 1]) / (double)K;
            /* Costs of all rows */
            double *cost = malloc(sizeof(double) * M);
            /* Counts and offsets */
            int *cnt = malloc(sizeof(int) * P), *dsp = malloc(sizeof(int) * P);
            /* One block per process */
            for (int r = 0; r < P; r++) { cnt[r] = bounds[r + 1] - bounds[r]; dsp[r] = bounds[r]; }
            /* Share all row costs with everyone */
            MPI_Allgatherv(mycost, nr0, MPI_DOUBLE, cost, cnt, dsp, MPI_DOUBLE, MPI_COMM_WORLD);
            /* Everyone computes the same new boundaries */
            balance_bounds(cost, M, P, nbounds);
            /* Busiest cost before and after */
            double before = max_rank_cost(cost, bounds, P), after = max_rank_cost(cost, nbounds, P);
            /* Only move if at least 5% better */
            int changed = (after < 0.95 * before);        /* migrate only if it pays off */
            /* Migrate rows */
            if (changed) {
                /* Send counts and offsets */
                int *sc = calloc(P, sizeof(int)), *sd = calloc(P, sizeof(int));
                /* Receive counts and offsets */
                int *rc = calloc(P, sizeof(int)), *rd = calloc(P, sizeof(int));
                /* My new range */
                int nlo = nbounds[rank], nhi = nbounds[rank + 1], nn = nhi - nlo;
                /* For every process */
                for (int q = 0; q < P; q++) {
                    /* First row I send to it */
                    int a = bounds[rank] > nbounds[q] ? bounds[rank] : nbounds[q];
                    /* End of that range */
                    int b = bounds[rank + 1] < nbounds[q + 1] ? bounds[rank + 1] : nbounds[q + 1];
                    /* Record what to send */
                    if (b > a) { sc[q] = (b - a) * M; sd[q] = (a - bounds[rank] + 1) * M; if (q != rank) rows_moved += b - a; }
                    /* First row I receive from it */
                    a = bounds[q] > nlo ? bounds[q] : nlo;
                    /* End of that range */
                    b = bounds[q + 1] < nhi ? bounds[q + 1] : nhi;
                    /* Record what to receive */
                    if (b > a) { rc[q] = (b - a) * M; rd[q] = (a - nlo + 1) * M; }
                }
                /* New data for my new range */
                Part np;
                /* Build it */
                if (part_setup(&np, &cfg, nlo, nn, 0, &p, migrate_static)) MPI_Abort(MPI_COMM_WORLD, 1);
                /* Ghost rows start as no fuel */
                memset(np.cur, FG_NOFUEL, (size_t)(nn + 2) * M);
                /* Exchange the state rows */
                MPI_Alltoallv(p.cur, sc, sd, MPI_BYTE, np.cur, rc, rd, MPI_BYTE, MPI_COMM_WORLD);
                /* Optionally send terrain too */
                if (migrate_static) {          /* ship the static layers of moved rows (rows we keep were copied locally) */
                    /* Rows I keep need no transfer */
                    sc[rank] = 0; rc[rank] = 0;
                    /* Vegetation */
                    MPI_Alltoallv(p.blk.veg,  sc, sd, MPI_BYTE,  np.blk.veg,  rc, rd, MPI_BYTE,  MPI_COMM_WORLD);
                    /* Density */
                    MPI_Alltoallv(p.blk.den,  sc, sd, MPI_BYTE,  np.blk.den,  rc, rd, MPI_BYTE,  MPI_COMM_WORLD);
                    /* Elevation */
                    MPI_Alltoallv(p.blk.elev, sc, sd, MPI_FLOAT, np.blk.elev, rc, rd, MPI_FLOAT, MPI_COMM_WORLD);
                }
                /* Fill the second grid */
                memcpy(np.nxt, np.cur, (size_t)(nn + 2) * M);
                /* Replace the old data */
                part_free(&p); p = np;
                /* Adopt the new boundaries */
                memcpy(bounds, nbounds, sizeof(int) * (P + 1));
                /* Count the rebalance */
                n_reb++;
                /* Free temporary arrays */
                free(sc); free(sd); free(rc); free(rd);
            /* Otherwise */
            } else {
                /* just reset the work counters */
                memset(p.rw, 0, 2 * sizeof(int32_t) * ((size_t)p.nrows + 2));
            }
            /* Free temporary arrays */
            free(mycost); free(cost); free(cnt); free(dsp);
            /* Add rebalancing time */
            t_reb += MPI_Wtime() - tr0;
        }
    }
    /* Wait for all processes */
    MPI_Barrier(MPI_COMM_WORLD);
    /* End time */
    double t2 = MPI_Wtime();
    /* Close the CSV */
    if (csv) fclose(csv);

    /* ---- reassemble the final grid on rank 0 and verify/print ---- */
    /* Time the final gather */
    double tg0 = MPI_Wtime();
    /* Collect the final grid */
    gather_state(&p, bounds, P, rank, M, full);
    /* Gather time */
    double t_gather = MPI_Wtime() - tg0;

    /* My timing values */
    double mine[5] = { t_comp, t_halo, t_red, t_reb, (double)p.nrows }, *all = NULL;
    /* Rank 0 receives everyone's values */
    if (!rank) all = malloc(sizeof(double) * 5 * P);
    /* Gather them */
    MPI_Gather(mine, 5, MPI_DOUBLE, all, 5, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    /* My setup time */
    double t_init_local = t1 - t0, t_init;
    /* Keep the slowest setup time */
    MPI_Reduce(&t_init_local, &t_init, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    /* Rank 0 prints results */
    if (!rank) {
        /* Burned count */
        long burned = 0;
        /* Count burned cells */
        for (long q = 0; q < (long)M * M; q++) if (full[q] == FG_BURNED || full[q] == FG_BURNING) burned++;
        /* Fingerprint */
        uint64_t cs = fg_checksum(full, (long)M * M);
        /* Slowest, total and communication time */
        double cmax = 0, csum = 0, commsum = 0;
        /* Add them up */
        for (int r = 0; r < P; r++) { double c = all[5 * r]; csum += c; if (c > cmax) cmax = c; commsum += all[5 * r + 1] + all[5 * r + 2]; }
        /* Text buffer */
        char extra[512];
        /* Format the extra statistics */
        snprintf(extra, sizeof extra, "threads=%d halo=%s overlap=%d balance=%s rebalance_every=%d rebalances=%d rows_moved=%ld "
                 /* second half of the format */
                 "comp_max=%.6f comp_mean=%.6f imbalance=%.4f comm_mean=%.6f t_gather=%.6f",
                 /* Values */
                 nthreads, halo_nb ? "nb" : "sendrecv", overlap, dyn ? "dynamic" : "static", K, n_reb, rows_moved,
                 /* Imbalance and communication time */
                 cmax, csum / P, csum > 0 ? cmax / (csum / P) : 1.0, commsum / P, t_gather);
        /* Print the RESULT line */
        fg_print_result(impl, &cfg, P, steps_run, burned, cs, t_init, t2 - t1, extra);
        /* For each process */
        for (int r = 0; r < P; r++)
            /* print its timing line */
            printf("RANKSTAT rank=%d rows=%d comp=%.6f halo_wait=%.6f allreduce=%.6f rebalance=%.6f idle=%.6f\n",
                   /* Values */
                   r, (int)all[5 * r + 4], all[5 * r], all[5 * r + 1], all[5 * r + 2], all[5 * r + 3], cmax - all[5 * r]);
        /* Save the final frame */
        if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, steps_run, full, NULL, NULL);
        /* Evacuation if requested */
        if (opt.evac) {
            /* Image buffers */
            uint8_t *pi = malloc((size_t)M * M), *fl = malloc((size_t)M * M); FGEvac e;
            /* Analyse */
            if (!fg_evac_analyze(&cfg, full, 10, &e, pi, fl)) {
                /* Print the report */
                fg_evac_print(&e, &cfg);
                /* Save the frame */
                if (opt.dump_dir) fg_dump_frame(opt.dump_dir, M, 99999, full, pi, fl);
            }
            /* Free buffers */
            free(pi); free(fl);
        }
        /* Free rank 0 arrays */
        free(all); free(full);
    }
    /* Free my data */
    part_free(&p); free(bounds); free(nbounds);
    /* Close MPI */
    MPI_Finalize();
    /* Success */
    return 0;
}
