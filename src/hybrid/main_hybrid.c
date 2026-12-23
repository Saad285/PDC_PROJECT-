/* ============================================================
 * File   : src/hybrid/main_hybrid.c
 * Author : Aqsa Nazakat (232391)
 *
 * (header file: types and declarations, no function bodies)
 * ============================================================ */
/* main_hybrid.c -- hybrid MPI + OpenMP build.
 * The driver is shared with the pure-MPI version (src/mpi/main_mpi.c); defining FG_HYBRID
 * switches on (a) MPI_Init_thread(MPI_THREAD_FUNNELED) and (b) OpenMP row loops inside each rank
 * (see compute_rows() and part_setup()).  Keeping one source avoids two copies of the
 * halo-exchange / load-balancing logic drifting apart. */
/* Switch on the hybrid parts (MPI thread support + OpenMP loops) */
#define FG_HYBRID 1
/* Reuse the MPI driver source so the logic exists only once */
#include "../mpi/main_mpi.c"
