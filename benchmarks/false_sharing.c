/* false_sharing.c -- Week 7: per-thread counters in ONE cache line vs padded to separate lines.
 * Logically the threads never touch each other's data, yet the unpadded version is slower
 * because the cache-coherence protocol bounces the shared line between cores. */
#include <omp.h>
#include <stdio.h>
#include "../src/common/fg.h"
#define T 4
#define N 100000000L
typedef struct { volatile long v; char pad[56]; } Pad;
static volatile long plain[T]; static Pad padded[T];
int main(void) {
    omp_set_num_threads(T);
    double t = fg_now();
    #pragma omp parallel
    { int id = omp_get_thread_num(); for (long i = 0; i < N; i++) plain[id]++; }
    double a = fg_now() - t; t = fg_now();
    #pragma omp parallel
    { int id = omp_get_thread_num(); for (long i = 0; i < N; i++) padded[id].v++; }
    double b = fg_now() - t;
    printf("unpadded (same cache line): %.3f s\npadded   (64 B apart)     : %.3f s\nslowdown from false sharing: %.2fx\n", a, b, a / b);
    return 0;
}
