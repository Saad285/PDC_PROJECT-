/* ============================================================
 * File   : benchmarks/mpi_pingpong.c
 * Author : Muhammad Saad Zia (232394) and Aqsa Nazakat (232391)
 *
 * Lines        Function
 * 18-53        main()
 * ============================================================ */
/* mpi_pingpong.c -- point-to-point latency/bandwidth between ranks 0 and 1
 * (MPI_Send/MPI_Recv).  Gives the alpha-beta model  T(n) = alpha + n/B  used in
 * docs/performance_analysis.md to predict halo-exchange cost.  Run with >= 2 ranks. */
/* MPI library */
#include <mpi.h>
/* Printing */
#include <stdio.h>
/* calloc and free */
#include <stdlib.h>
/* Program entry point */
int main(int argc, char **argv) {
    /* Start MPI */
    MPI_Init(&argc, &argv);
    /* Find this process number (rank) and the number of processes */
    int rank, P; MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &P);
    /* Ping-pong needs at least two processes */
    if (P < 2) { if (!rank) fprintf(stderr, "need 2 ranks\n"); MPI_Finalize(); return 1; }
    /* Repetitions for small messages */
    int reps = 2000;
    /* Message buffer of 4 MB */
    char *buf = calloc(1 << 22, 1);
    /* Rank 0 prints the CSV header */
    if (!rank) printf("bytes,one_way_us,MB_per_s\n");
    /* Test message sizes from 1 byte to 4 MB, times 4 each step */
    for (int n = 1; n <= (1 << 22); n <<= 2) {
        /* Use fewer repetitions for large messages */
        int r = n > 65536 ? reps / 20 : reps;
        /* Make both ranks start together */
        MPI_Barrier(MPI_COMM_WORLD);
        /* Start the timer */
        double t = MPI_Wtime();
        /* Repeat the round trip */
        for (int i = 0; i < r; i++) {
            /* Rank 0 sends first, then waits for the reply */
            if (rank == 0) { MPI_Send(buf, n, MPI_BYTE, 1, 0, MPI_COMM_WORLD); MPI_Recv(buf, n, MPI_BYTE, 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE); }
            /* Rank 1 receives first, then sends back (avoids deadlock) */
            else if (rank == 1) { MPI_Recv(buf, n, MPI_BYTE, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE); MPI_Send(buf, n, MPI_BYTE, 0, 0, MPI_COMM_WORLD); }
        }
        /* Average one-way time: round trip divided by two */
        t = (MPI_Wtime() - t) / r / 2.0;
        /* Print size, latency in microseconds and bandwidth */
        if (!rank) printf("%d,%.3f,%.1f\n", n, t * 1e6, n / t / 1e6);
    }
    /* Close MPI, free the buffer and exit */
    MPI_Finalize(); free(buf); return 0;
}
