/* race_demo.c -- Week 4: race condition vs mutex vs C11 atomic vs per-thread partial sums.
 * 4 threads each add 1 to a shared counter N times.  The unsynchronised version loses
 * updates (result < expected); the others are exact.  FireGrid itself uses the last
 * strategy (per-thread padded counters + one barrier), which needs no locking at all. */
#include <pthread.h>
#include <stdint.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include "../src/common/fg.h"
#define T 4
static const long N = 5000000;
static volatile long racy = 0; static long locked = 0; static atomic_long atom = 0;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static struct { long v; char pad[56]; } part[T];
static void *w_racy(void *a) { (void)a; for (long i = 0; i < N; i++) racy++; return NULL; }
static void *w_mutex(void *a) { (void)a; for (long i = 0; i < N; i++) { pthread_mutex_lock(&mu); locked++; pthread_mutex_unlock(&mu); } return NULL; }
static void *w_atomic(void *a) { (void)a; for (long i = 0; i < N; i++) atomic_fetch_add_explicit(&atom, 1, memory_order_relaxed); return NULL; }
static void *w_part(void *a) { long id = (long)(intptr_t)a; long l = 0; for (long i = 0; i < N; i++) l++; part[id].v = l; return NULL; }
static double run(void *(*f)(void *)) {
    pthread_t th[T]; double t = fg_now();
    for (long i = 0; i < T; i++) pthread_create(&th[i], NULL, f, (void *)(intptr_t)i);
    for (int i = 0; i < T; i++) pthread_join(th[i], NULL);
    return fg_now() - t;
}
int main(void) {
    printf("expected total = %ld\n", T * N);
    double t1 = run(w_racy);   printf("racy      : %ld  (%.3f s)  <- lost updates\n", (long)racy, t1);
    double t2 = run(w_mutex);  printf("mutex     : %ld  (%.3f s)\n", locked, t2);
    double t3 = run(w_atomic); printf("atomic    : %ld  (%.3f s)\n", (long)atom, t3);
    double t4 = run(w_part);   long s = 0; for (int i = 0; i < T; i++) s += part[i].v;
    printf("partials  : %ld  (%.3f s)  <- private accumulation, summed after join\n", s, t4);
    return 0;
}
