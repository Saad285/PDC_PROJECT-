/* ============================================================
 * File   : benchmarks/race_demo.c
 * Author : Muhammad Saad Zia (232394) and Aqsa Nazakat (232391)
 *
 * Lines        Function
 * 40-40        w_racy()
 * 42-42        w_mutex()
 * 44-44        w_atomic()
 * 46-46        w_part()
 * 48-57        run()
 * 59-74        main()
 * ============================================================ */
/* race_demo.c -- Week 4: race condition vs mutex vs C11 atomic vs per-thread partial sums.
 * 4 threads each add 1 to a shared counter N times.  The unsynchronised version loses
 * updates (result < expected); the others are exact.  FireGrid itself uses the last
 * strategy (per-thread padded counters + one barrier), which needs no locking at all. */
/* POSIX threads and mutex */
#include <pthread.h>
/* intptr_t for safe pointer/integer casts */
#include <stdint.h>
/* C11 atomic types */
#include <stdatomic.h>
/* Printing */
#include <stdio.h>
/* Standard library */
#include <stdlib.h>
/* FireGrid header, used for the timer */
#include "../src/common/fg.h"
/* Number of threads */
#define T 4
/* Increments per thread */
static const long N = 5000000;
/* Three shared counters: unprotected, mutex-protected and atomic */
static volatile long racy = 0; static long locked = 0; static atomic_long atom = 0;
/* The mutex that protects the locked counter */
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
/* One padded partial counter per thread */
static struct { long v; char pad[56]; } part[T];
/* Unsafe: threads update racy at the same time and lose updates */
static void *w_racy(void *a) { (void)a; for (long i = 0; i < N; i++) racy++; return NULL; }
/* Safe: lock the mutex around every increment */
static void *w_mutex(void *a) { (void)a; for (long i = 0; i < N; i++) { pthread_mutex_lock(&mu); locked++; pthread_mutex_unlock(&mu); } return NULL; }
/* Safe: use one atomic add, no lock needed */
static void *w_atomic(void *a) { (void)a; for (long i = 0; i < N; i++) atomic_fetch_add_explicit(&atom, 1, memory_order_relaxed); return NULL; }
/* Fastest: count in a private variable, store it once at the end */
static void *w_part(void *a) { long id = (long)(intptr_t)a; long l = 0; for (long i = 0; i < N; i++) l++; part[id].v = l; return NULL; }
/* Run one worker function on T threads and time it */
static double run(void *(*f)(void *)) {
    /* Thread handles and start time */
    pthread_t th[T]; double t = fg_now();
    /* Create the threads, passing each its index */
    for (long i = 0; i < T; i++) pthread_create(&th[i], NULL, f, (void *)(intptr_t)i);
    /* Wait for all threads to finish */
    for (int i = 0; i < T; i++) pthread_join(th[i], NULL);
    /* Return the elapsed time */
    return fg_now() - t;
}
/* Program entry point */
int main(void) {
    /* The correct answer */
    printf("expected total = %ld\n", T * N);
    /* Test 1: no synchronisation */
    double t1 = run(w_racy);   printf("racy      : %ld  (%.3f s)  <- lost updates\n", (long)racy, t1);
    /* Test 2: mutex */
    double t2 = run(w_mutex);  printf("mutex     : %ld  (%.3f s)\n", locked, t2);
    /* Test 3: atomic */
    double t3 = run(w_atomic); printf("atomic    : %ld  (%.3f s)\n", (long)atom, t3);
    /* Test 4: partial sums, added after the threads join */
    double t4 = run(w_part);   long s = 0; for (int i = 0; i < T; i++) s += part[i].v;
    /* Print the partial-sum result */
    printf("partials  : %ld  (%.3f s)  <- private accumulation, summed after join\n", s, t4);
    /* Exit successfully */
    return 0;
}
