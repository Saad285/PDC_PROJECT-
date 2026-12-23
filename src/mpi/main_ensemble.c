/* ============================================================
 * File   : src/mpi/main_ensemble.c
 * Author : Aqsa Nazakat (232391)
 *
 * Lines        Function
 * 51-58        h01()
 * 60-75        scenario()
 * 77-77        cmp_long()
 * 80-281       main()
 * ============================================================ */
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
/* Shared header */
#include "../common/fg.h"
/* MPI library */
#include <mpi.h>
/* malloc and free */
#include <stdlib.h>
/* memory and string functions */
#include <string.h>
/* Math functions */
#include <math.h>

/* Message type: task number */
#define TAG_TASK 1
/* Message type: result */
#define TAG_RES  2
/* Message type: burned mask */
#define TAG_MASK 3

/* Result of one scenario */
typedef struct { int task; int steps_run; long burned; long pop_at_risk; long pop_in_fire; double secs; } Res;

/* Repeatable random number */
static double h01(unsigned a, unsigned b) {
    /* Mix the inputs */
    unsigned h = a * 374761393u + b * 668265263u;
    /* Scramble */
    h = (h ^ (h >> 13)) * 1274126177u; h ^= h >> 16;
    /* Scale to 0-1 */
    return (double)h / 4294967295.0;
}
/* Build the settings of scenario k */
static void scenario(int k, int M, FGConfig *c) {
    /* Start from defaults */
    fg_config_default(c);
    /* Grid size */
    c->M = M;
    /* Its own seed */
    c->seed = 1000u + (unsigned)k;
    /* Its own wind speed */
    c->wind_speed = (float)(3.0 + 17.0 * h01(7, (unsigned)k));
    /* Its own wind direction */
    c->wind_dir = (float)(360.0 * h01(13, (unsigned)k));
    /* Random value for the length */
    double u = h01(29, (unsigned)k);
    /* Its number of steps */
    c->steps = 100 + (int)(500.0 * u * u);      /* skewed: many short, a few long horizons */
}
/* Comparison function for sorting */
static int cmp_long(const void *a, const void *b) { long x = *(const long *)a, y = *(const long *)b; return (x > y) - (x < y); }

/* Program entry point */
int main(int argc, char **argv) {
    /* Start MPI */
    MPI_Init(&argc, &argv);
    /* Rank and process count */
    int rank, P;
    /* Which process am I */
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    /* How many processes */
    MPI_Comm_size(MPI_COMM_WORLD, &P);
    /* Default tasks, size and mode */
    int N = 64, M = 256, dynamic = 1; const char *out = NULL;
    /* Read arguments */
    for (int i = 1; i < argc; i++) {
        /* Number of scenarios */
        if (!strcmp(argv[i], "--tasks") && i + 1 < argc) N = atoi(argv[++i]);
        /* Grid size */
        else if (!strcmp(argv[i], "--size") && i + 1 < argc) M = atoi(argv[++i]);
        /* Static or dynamic */
        else if (!strcmp(argv[i], "--mode") && i + 1 < argc) dynamic = strcmp(argv[++i], "static") != 0;
        /* Output folder */
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) out = argv[++i];
        /* Anything else */
        else {
            /* print usage */
            if (!rank) fprintf(stderr, "usage: fg_ensemble [--tasks N] [--size M] [--mode static|dynamic] [--out DIR]\n");
            /* Help is not an error */
            int rc = strcmp(argv[i], "--help") ? 2 : 0;       /* --help is not an error (used by the UI system check) */
            /* Close and exit */
            MPI_Finalize(); return rc;
        }
    }
    /* A master and at least one worker are needed */
    if (P < 2) { if (!rank) fprintf(stderr, "need at least 2 ranks (1 master + workers)\n"); MPI_Finalize(); return 2; }
    /* Number of workers */
    const int W = P - 1;
    /* Cells per grid */
    const long cells = (long)M * M;

    /* Worker busy time and task count */
    double busy = 0; int ntasks = 0;
    /* Buffers used by rank 0 */
    Res *results = NULL; uint16_t *prob = NULL; double *summary = NULL;

    /* Start together */
    MPI_Barrier(MPI_COMM_WORLD);
    /* Start time */
    double t0 = MPI_Wtime();
    /* Master code */
    if (rank == 0) {
        /* Result list and burn counter per cell */
        results = calloc(N, sizeof(Res)); prob = calloc(cells, sizeof(uint16_t));
        /* Buffer for one mask */
        uint8_t *mask = malloc(cells);
        /* Next task and stop signal */
        int next = 0, stop = -1;
        /* Dynamic mode */
        if (dynamic) {
            /* Give each worker one task */
            for (int w = 1; w < P; w++) {
                /* Send a task */
                if (next < N) { MPI_Send(&next, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD); next++; }
                /* or tell it to stop */
                else MPI_Send(&stop, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD);
            }
        /* Static mode */
        } else {                                              /* static: contiguous blocks, sent up-front */
            /* For each worker */
            for (int w = 1; w < P; w++) {
                /* Its block of tasks */
                int lo = (int)((long)N * (w - 1) / W), hi = (int)((long)N * w / W);
                /* Send them all */
                for (int k = lo; k < hi; k++) { MPI_Send(&k, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD); }
                /* Then the stop signal */
                MPI_Send(&stop, 1, MPI_INT, w, TAG_TASK, MPI_COMM_WORLD);
            }
            /* All tasks handed out */
            next = N;
        }
        /* Results received */
        int received = 0;
        /* Until all are back */
        while (received < N) {
            /* One result and its status */
            Res r; MPI_Status st;
            /* Receive from whichever worker finishes */
            MPI_Recv(&r, (int)sizeof r, MPI_BYTE, MPI_ANY_SOURCE, TAG_RES, MPI_COMM_WORLD, &st);
            /* Receive its burned mask */
            MPI_Recv(mask, (int)cells, MPI_BYTE, st.MPI_SOURCE, TAG_MASK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            /* Store the result */
            results[r.task] = r; received++;
            /* Count burns per cell */
            for (long q = 0; q < cells; q++) prob[q] += mask[q];
            /* In dynamic mode */
            if (dynamic) {
                /* give that worker the next task */
                if (next < N) { MPI_Send(&next, 1, MPI_INT, st.MPI_SOURCE, TAG_TASK, MPI_COMM_WORLD); next++; }
                /* or stop it */
                else MPI_Send(&stop, 1, MPI_INT, st.MPI_SOURCE, TAG_TASK, MPI_COMM_WORLD);
            }
        }
        /* Free the buffer */
        free(mask);
    /* Worker code */
    } else {
        /* Loop until told to stop */
        for (;;) {
            /* Task number */
            int k;
            /* Receive it */
            MPI_Recv(&k, 1, MPI_INT, 0, TAG_TASK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            /* Negative means stop */
            if (k < 0) break;
            /* Start timer */
            double ts = MPI_Wtime();
            /* Build the scenario */
            FGConfig c; scenario(k, M, &c);
            /* Quiet options */
            FGOpts o = {0}; o.quiet = 1;
            /* Result structures */
            FGResult fr; FGEvac ev;
            /* Run the simulation */
            if (fg_run_serial(&c, &o, &fr)) MPI_Abort(MPI_COMM_WORLD, 1);
            /* Run the evacuation analysis */
            fg_evac_analyze(&c, fr.state, 10, &ev, NULL, NULL);
            /* Burned mask */
            uint8_t *mask = malloc(cells);
            /* Mark burned cells */
            for (long q = 0; q < cells; q++) mask[q] = (fr.state[q] == FG_BURNED || fr.state[q] == FG_BURNING);
            /* Pack the result */
            Res r = { k, fr.steps_run, fr.burned_total, ev.pop_at_risk, ev.pop_in_fire, 0.0 };
            /* Record the time */
            double el = MPI_Wtime() - ts; r.secs = el; busy += el; ntasks++;
            /* Send the result */
            MPI_Send(&r, (int)sizeof r, MPI_BYTE, 0, TAG_RES, MPI_COMM_WORLD);
            /* Send the mask */
            MPI_Send(mask, (int)cells, MPI_BYTE, 0, TAG_MASK, MPI_COMM_WORLD);
            /* Free memory */
            free(mask); free(fr.state);
        }
    }
    /* Wait for all */
    MPI_Barrier(MPI_COMM_WORLD);
    /* Total wall time */
    double wall = MPI_Wtime() - t0;
    /* My busy time and task count */
    double mine[2] = { busy, (double)ntasks };
    /* Rank 0 buffer */
    if (rank == 0) summary = malloc(sizeof(double) * 2 * P);
    /* Collect them */
    MPI_Gather(mine, 2, MPI_DOUBLE, summary, 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    /* Rank 0 reports */
    if (rank == 0) {
        /* Slowest, total and sequential-equivalent time */
        double bmax = 0, bsum = 0, serial_equiv = 0;
        /* Find the busiest worker */
        for (int w = 1; w < P; w++) { double b = summary[2 * w]; bsum += b; if (b > bmax) bmax = b; }
        /* Sum of all task times */
        for (int k = 0; k < N; k++) serial_equiv += results[k].secs;
        /* Fingerprint of all results */
        uint64_t cs = 1469598103934665603ull;                       /* order-independent aggregate fingerprint */
        /* Totals */
        long sb = 0, sr = 0, sf = 0;
        /* People exposed per scenario */
        long *risk = malloc(sizeof(long) * N);
        /* For each scenario */
        for (int k = 0; k < N; k++) {
            /* Add its totals */
            sb += results[k].burned; sr += results[k].pop_at_risk; sf += results[k].pop_in_fire; risk[k] = results[k].pop_at_risk + results[k].pop_in_fire;
            /* Mix into the fingerprint */
            cs = (cs ^ (uint64_t)results[k].burned) * 1099511628211ull; cs = (cs ^ (uint64_t)results[k].steps_run) * 1099511628211ull;
            /* Mix more values */
            cs = (cs ^ (uint64_t)results[k].pop_at_risk) * 1099511628211ull; cs = (cs ^ (uint64_t)results[k].pop_in_fire) * 1099511628211ull;
        }
        /* Probability map */
        uint8_t *img = malloc(cells);
        /* Convert counts to 0-255 */
        for (long q = 0; q < cells; q++) { img[q] = (uint8_t)((long)prob[q] * 255 / N); cs = (cs ^ prob[q]) * 1099511628211ull; }
        /* Sort exposures to find the 95th percentile */
        qsort(risk, N, sizeof(long), cmp_long);
        /* Print the summary */
        printf("RESULT impl=ensemble mode=%s tasks=%d size=%d workers=%d wall=%.6f busy_max=%.6f busy_mean=%.6f imbalance=%.4f "
               /* rest of the format */
               "sum_task_time=%.6f checksum=%016llx mean_burned_frac=%.4f mean_pop_in_fire=%.1f mean_pop_at_risk=%.1f p95_pop_exposed=%ld\n",
               /* Values */
               dynamic ? "dynamic" : "static", N, M, W, wall, bmax, bsum / W, bsum > 0 ? bmax / (bsum / W) : 1.0, serial_equiv,
               /* More values */
               (unsigned long long)cs, (double)sb / N / cells, (double)sf / N, (double)sr / N, risk[(int)(0.95 * (N - 1))]);
        /* For each worker */
        for (int w = 1; w < P; w++)
            /* print its tasks and times */
            printf("WORKER rank=%d tasks=%d busy=%.6f idle=%.6f\n", w, (int)summary[2 * w + 1], summary[2 * w], wall - summary[2 * w]);
        /* Save the probability map */
        if (out) fg_dump_frame(out, M, 0, img, NULL, NULL);
        /* Free memory */
        free(img); free(risk); free(results); free(prob); free(summary);
    }
    /* Close MPI */
    MPI_Finalize();
    /* Success */
    return 0;
}
