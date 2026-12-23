/* ============================================================
 * File   : benchmarks/false_sharing.c
 * Author : Muhammad Saad Zia (232394) and Aqsa Nazakat (232391)
 *
 * Lines        Function
 * 26-47        main()
 * ============================================================ */
/* false_sharing.c -- Week 7: per-thread counters in ONE cache line vs padded to separate lines.
 * Logically the threads never touch each other's data, yet the unpadded version is slower
 * because the cache-coherence protocol bounces the shared line between cores. */
/* OpenMP functions */
#include <omp.h>
/* Printing */
#include <stdio.h>
/* FireGrid header, used for the timer fg_now() */
#include "../src/common/fg.h"
/* Number of threads */
#define T 4
/* Increments done by each thread */
#define N 100000000L
/* A counter padded so that each one sits in its own cache line */
typedef struct { volatile long v; char pad[56]; } Pad;
/* Counters packed in one cache line, and padded counters */
static volatile long plain[T]; static Pad padded[T];
/* Program entry point */
int main(void) {
    /* Ask OpenMP for T threads */
    omp_set_num_threads(T);
    /* Start the timer */
    double t = fg_now();
    /* Run the next block on all threads */
    #pragma omp parallel
    /* Each thread increments its own counter in the SHARED cache line */
    { int id = omp_get_thread_num(); for (long i = 0; i < N; i++) plain[id]++; }
    /* Record the unpadded time and restart the timer */
    double a = fg_now() - t; t = fg_now();
    /* Run the next block on all threads */
    #pragma omp parallel
    /* Each thread increments its own PADDED counter */
    { int id = omp_get_thread_num(); for (long i = 0; i < N; i++) padded[id].v++; }
    /* Record the padded time */
    double b = fg_now() - t;
    /* Print both times and the slowdown caused by false sharing */
    printf("unpadded (same cache line): %.3f s\npadded   (64 B apart)     : %.3f s\nslowdown from false sharing: %.2fx\n", a, b, a / b);
    /* Exit successfully */
    return 0;
}
