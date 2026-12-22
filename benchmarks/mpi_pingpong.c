/* mpi_pingpong.c -- point-to-point latency/bandwidth between ranks 0 and 1
 * (MPI_Send/MPI_Recv).  Gives the alpha-beta model  T(n) = alpha + n/B  used in
 * docs/performance_analysis.md to predict halo-exchange cost.  Run with >= 2 ranks. */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank, P; MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &P);
    if (P < 2) { if (!rank) fprintf(stderr, "need 2 ranks\n"); MPI_Finalize(); return 1; }
    int reps = 2000;
    char *buf = calloc(1 << 22, 1);
    if (!rank) printf("bytes,one_way_us,MB_per_s\n");
    for (int n = 1; n <= (1 << 22); n <<= 2) {
        int r = n > 65536 ? reps / 20 : reps;
        MPI_Barrier(MPI_COMM_WORLD);
        double t = MPI_Wtime();
        for (int i = 0; i < r; i++) {
            if (rank == 0) { MPI_Send(buf, n, MPI_BYTE, 1, 0, MPI_COMM_WORLD); MPI_Recv(buf, n, MPI_BYTE, 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE); }
            else if (rank == 1) { MPI_Recv(buf, n, MPI_BYTE, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE); MPI_Send(buf, n, MPI_BYTE, 0, 0, MPI_COMM_WORLD); }
        }
        t = (MPI_Wtime() - t) / r / 2.0;
        if (!rank) printf("%d,%.3f,%.1f\n", n, t * 1e6, n / t / 1e6);
    }
    MPI_Finalize(); free(buf); return 0;
}
