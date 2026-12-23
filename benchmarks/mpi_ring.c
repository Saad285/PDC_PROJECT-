/* ============================================================
 * File   : benchmarks/mpi_ring.c
 * Author : Muhammad Saad Zia (232394) and Aqsa Nazakat (232391)
 *
 * Lines        Function
 * 16-50        main()
 * ============================================================ */
/* mpi_ring.c -- ring communication with MPI_Isend/MPI_Irecv (deadlock-free by design:
 * all receives are posted before the sends complete).  A token travels the ring
 * `laps` times; reports time per hop.  Models the neighbour pattern of the halo exchange. */
/* MPI library */
#include <mpi.h>
/* Printing */
#include <stdio.h>
/* Program entry point */
int main(int argc, char **argv) {
    /* Start MPI */
    MPI_Init(&argc, &argv);
    /* Find rank and process count */
    int rank, P; MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &P);
    /* Neighbours in the ring, and number of laps */
    int left = (rank + P - 1) % P, right = (rank + 1) % P, laps = 2000;
    /* Value to pass on, value received, running total */
    long token = rank, in = -1, sum = 0;
    /* Start all processes together */
    MPI_Barrier(MPI_COMM_WORLD);
    /* Start the timer */
    double t = MPI_Wtime();
    /* One iteration per hop */
    for (int i = 0; i < laps * P; i++) {
        /* Two request handles: one receive, one send */
        MPI_Request rq[2];
        /* Post the non-blocking receive from the left neighbour */
        MPI_Irecv(&in, 1, MPI_LONG, left, 0, MPI_COMM_WORLD, &rq[0]);
        /* Post the non-blocking send to the right neighbour */
        MPI_Isend(&token, 1, MPI_LONG, right, 0, MPI_COMM_WORLD, &rq[1]);
        /* Wait until both finish */
        MPI_Waitall(2, rq, MPI_STATUSES_IGNORE);
        /* Forward what was received and add it to the total */
        token = in; sum += in;
    }
    /* Elapsed time */
    t = MPI_Wtime() - t;
    /* Add all ranks' totals on rank 0 as a correctness check */
    long tot; MPI_Reduce(&sum, &tot, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    /* Rank 0 prints time per hop */
    if (!rank) printf("ranks=%d hops=%d time_per_hop_us=%.3f (checksum %ld)\n", P, laps * P, t / (laps * P) * 1e6, tot);
    /* Close MPI and exit */
    MPI_Finalize(); return 0;
}
