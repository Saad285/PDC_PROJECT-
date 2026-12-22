/* main_ensemble.c -- MPI master-worker task farm: ensemble wildfire risk analysis.
 *
 * Task-parallel complement to the data-parallel simulations:
 *   An emergency planner does not run ONE fire; they run many scenarios (different
 *   ignition seed, wind speed/direction, forecast horizon) and look at the spread of
 *   outcomes.  Each scenario is an independent sequential simulation + evacuation
 *   analysis, but scenarios have very different costs (the horizon varies 100..600
 *   steps and strong wind produces more burning cells), so how tasks are handed out matters.
 *
 *   rank 0   = master (only coordinates and aggregates)
 *   rank 1.. = workers (compute)
 *
 *   --mode static  : master pre-assigns contiguous blocks of tasks to the workers
 *                    (static decomposition: zero scheduling messages during the run
 *                    but it cannot react to uneven task cost)
 *   --mode dynamic : a worker gets a new task only when it returns a result
 *                    (work queue; costs one request/response round trip per task)
 *   Both use the same worker code and produce identical aggregate results.     */
#include "../common/fg.h"
#include <mpi.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define TAG_TASK 1
#define TAG_RES  2
#define TAG_MASK 3

typedef struct { int task; int steps_run; long burned; long pop_at_risk; long pop_in_fire; double secs; } Res;

static double h01(unsigned a, unsigned b) {
    unsigned h = a * 374761393u + b * 668265263u;
    h = (h ^ (h >> 13)) * 1274126177u; h ^= h >> 16;
    return (double)h / 4294967295.0;
}
static void scenario(int k, int M, FGConfig *c) {
    fg_config_default(c);
    c->M = M;
    c->seed = 1000u + (unsigned)k;
    c->wind_speed = (float)(3.0 + 17.0 * h01(7, (unsigned)k));
    c->wind_dir = (float)(360.0 * h01(13, (unsigned)k));
    double u = h01(29, (unsigned)k);
    c->steps = 100 + (int)(500.0 * u * u);      /* skewed: many short, a few long horizons */
}
static int cmp_long(const void *a, const void *b) { long x = *(const long *)a, y = *(const long *)b; return (x > y) - (x < y); }

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank, P;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);
    int N = 64, M = 256, dynamic = 1; const char *out = NULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--tasks") && i + 1 < argc) N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--size") && i + 1 < argc) M = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mode") && i + 1 < argc) dynamic = strcmp(argv[++i], "static") != 0;
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) out = argv[++i];
        else {
            if (!rank) fprintf(stderr, "usage: fg_ensemble [--tasks N] [--size M] [--mode static|dynamic] [--out DIR]\n");
            int rc = strcmp(argv[i], "--help") ? 2 : 0;       /* --help is not an error (used by the UI system check) */
            MPI_Finalize(); return rc;
        }
    }
    if (P < 2) { if (!rank) fprintf(stderr, "need at least 2 ranks (1 master + workers)\n"); MPI_Finalize(); return 2; }
    const int W = P - 1;
    const long cells = (long)M * M;

    double busy = 0; int ntasks = 0;
    Res *results = NULL; uint16_t *prob = NULL; double *summary = NULL;

    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();
    if (rank == 0) {
        results = calloc(N, sizeof(Res)); prob = calloc(cells, sizeof(uint16_t));
        uint8_t *mask = malloc(cells);
        int next = 0, stop = -1;
        if (dynamic) {
            for (int w = 1; w < P; w++) {
                if (next < N) { MPI_Send(&next, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD); next++; }
                else MPI_Send(&stop, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD);
            }
        } else {                                              /* static: contiguous blocks, sent up-front */
            for (int w = 1; w < P; w++) {
                int lo = (int)((long)N * (w - 1) / W), hi = (int)((long)N * w / W);
                for (int k = lo; k < hi; k++) { MPI_Send(&k, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD); }
                MPI_Send(&stop, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD);
            }
            next = N;
        }
        int received = 0;
        while (received < N) {
            Res r; MPI_Status st;
            MPI_Recv(&r, (int)sizeof r, MPI_BYTE, MPI_ANY_SOURCE, TAG_RES, MPI_COMM_WORLD, &st);
            MPI_Recv(mask, (int)cells, MPI_BYTE, st.MPI_SOURCE, TAG_MASK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            results[r.task] = r; received++;
            for (long q = 0; q < cells; q++) prob[q] += mask[q];
            if (dynamic) {
                if (next < N) { MPI_Send(&next, 1, MPI_INT, st.MPI_SOURCE, TAG_TASK, MPI_COMM_WORLD); next++; }
                else MPI_Send(&stop, 1, MPI_INT, st.MPI_SOURCE, TAG_TASK, MPI_COMM_WORLD);
            }
        }
        free(mask);
    } else {
        for (;;) {
            int k;
            MPI_Recv(&k, 1, MPI_INT, 0, TAG_TASK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            if (k < 0) break;
            double ts = MPI_Wtime();
            FGConfig c; scenario(k, M, &c);
            FGOpts o = {0}; o.quiet = 1;
            FGResult fr; FGEvac ev;
            if (fg_run_serial(&c, &o, &fr)) MPI_Abort(MPI_COMM_WORLD, 1);
            fg_evac_analyze(&c, fr.state, 10, &ev, NULL, NULL);
            uint8_t *mask = malloc(cells);
            for (long q = 0; q < cells; q++) mask[q] = (fr.state[q] == FG_BURNED || fr.state[q] == FG_BURNING);
            Res r = { k, fr.steps_run, fr.burned_total, ev.pop_at_risk, ev.pop_in_fire, 0.0 };
            double el = MPI_Wtime() - ts; r.secs = el; busy += el; ntasks++;
            MPI_Send(&r, (int)sizeof r, MPI_BYTE, 0, TAG_RES, MPI_COMM_WORLD);
            MPI_Send(mask, (int)cells, MPI_BYTE, 0, TAG_MASK, MPI_COMM_WORLD);
            free(mask); free(fr.state);
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);
    double wall = MPI_Wtime() - t0;
    double mine[2] = { busy, (double)ntasks };
    if (rank == 0) summary = malloc(sizeof(double) * 2 * P);
    MPI_Gather(mine, 2, MPI_DOUBLE, summary, 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        double bmax = 0, bsum = 0, serial_equiv = 0;
        for (int w = 1; w < P; w++) { double b = summary[2 * w]; bsum += b; if (b > bmax) bmax = b; }
        for (int k = 0; k < N; k++) serial_equiv += results[k].secs;
        uint64_t cs = 1469598103934665603ull;                       /* order-independent aggregate fingerprint */
        long sb = 0, sr = 0, sf = 0;
        long *risk = malloc(sizeof(long) * N);
        for (int k = 0; k < N; k++) {
            sb += results[k].burned; sr += results[k].pop_at_risk; sf += results[k].pop_in_fire; risk[k] = results[k].pop_at_risk + results[k].pop_in_fire;
            cs = (cs ^ (uint64_t)results[k].burned) * 1099511628211ull; cs = (cs ^ (uint64_t)results[k].steps_run) * 1099511628211ull;
            cs = (cs ^ (uint64_t)results[k].pop_at_risk) * 1099511628211ull; cs = (cs ^ (uint64_t)results[k].pop_in_fire) * 1099511628211ull;
        }
        uint8_t *img = malloc(cells);
        for (long q = 0; q < cells; q++) { img[q] = (uint8_t)((long)prob[q] * 255 / N); cs = (cs ^ prob[q]) * 1099511628211ull; }
        qsort(risk, N, sizeof(long), cmp_long);
        printf("RESULT impl=ensemble mode=%s tasks=%d size=%d workers=%d wall=%.6f busy_max=%.6f busy_mean=%.6f imbalance=%.4f "
               "sum_task_time=%.6f checksum=%016llx mean_burned_frac=%.4f mean_pop_in_fire=%.1f mean_pop_at_risk=%.1f p95_pop_exposed=%ld\n",
               dynamic ? "dynamic" : "static", N, M, W, wall, bmax, bsum / W, bsum > 0 ? bmax / (bsum / W) : 1.0, serial_equiv,
               (unsigned long long)cs, (double)sb / N / cells, (double)sf / N, (double)sr / N, risk[(int)(0.95 * (N - 1))]);
        for (int w = 1; w < P; w++)
            printf("WORKER rank=%d tasks=%d busy=%.6f idle=%.6f\n", w, (int)summary[2 * w + 1], summary[2 * w], wall - summary[2 * w]);
        if (out) fg_dump_frame(out, M, 0, img, NULL, NULL);
        free(img); free(risk); free(results); free(prob); free(summary);
    }
    MPI_Finalize();
    return 0;
}
