/* main_hybrid.c -- hybrid MPI + OpenMP build.
 * The driver is shared with the pure-MPI version (src/mpi/main_mpi.c); defining FG_HYBRID
 * switches on (a) MPI_Init_thread(MPI_THREAD_FUNNELED) and (b) OpenMP row loops inside each rank
 * (see compute_rows() and part_setup()).  Keeping one source avoids two copies of the
 * halo-exchange / load-balancing logic drifting apart. */
#define FG_HYBRID 1
#include "../mpi/main_mpi.c"
