/* mpi_ring.c -- ring communication with MPI_Isend/MPI_Irecv (deadlock-free by design:
 * all receives are posted before the sends complete).  A token travels the ring
 * `laps` times; reports time per hop.  Models the neighbour pattern of the halo exchange. */
#include <mpi.h>
#include <stdio.h>
int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank, P; MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &P);
    int left = (rank + P - 1) % P, right = (rank + 1) % P, laps = 2000;
    long token = rank, in = -1, sum = 0;
    MPI_Barrier(MPI_COMM_WORLD);
    double t = MPI_Wtime();
    for (int i = 0; i < laps * P; i++) {
        MPI_Request rq[2];
        MPI_Irecv(&in, 1, MPI_LONG, left, 0, MPI_COMM_WORLD, &rq[0]);
        MPI_Isend(&token, 1, MPI_LONG, right, 0, MPI_COMM_WORLD, &rq[1]);
        MPI_Waitall(2, rq, MPI_STATUSES_IGNORE);
        token = in; sum += in;
    }
    t = MPI_Wtime() - t;
    long tot; MPI_Reduce(&sum, &tot, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    if (!rank) printf("ranks=%d hops=%d time_per_hop_us=%.3f (checksum %ld)\n", P, laps * P, t / (laps * P) * 1e6, tot);
    MPI_Finalize(); return 0;
}
