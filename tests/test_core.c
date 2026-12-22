/* test_core.c -- unit/invariant tests of the model kernel (single process).
 *  - border cells are always NO_FUEL
 *  - legal state transitions only (NOFUEL, BURNED absorbing; BURNING->BURNING|BURNED; UNBURNED->UNBURNED|BURNING)
 *  - per-step counts sum to a constant (number of fuel cells) -> no lost / duplicated cells
 *  - determinism, and equivalence of the optimised (skip quiet rows) and naive kernels
 *  - block decomposition: stepping two half-blocks with an explicit halo copy equals stepping the whole grid
 *  - evacuation analysis conservation laws                                                   */
#include "../src/common/fg.h"
#include <stdlib.h>
#include <string.h>
static int fails = 0;
#define CHECK(c, ...) do { if (!(c)) { fails++; printf("  FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)

static void invariants(int M, unsigned seed, float ws, float wd) {
    FGConfig c; fg_config_default(&c); c.M = M; c.seed = seed; c.wind_speed = ws; c.wind_dir = wd;
    FGBlock b; fg_block_alloc(&b, &c, 0, M);
    size_t n = (size_t)(M + 2) * M;
    uint8_t *A = malloc(n), *B = malloc(n), *prev = malloc(n);
    fg_block_init_state(&b, A); memcpy(B, A, n);
    long fuel = 0;
    for (int l = 1; l <= M; l++) for (int j = 0; j < M; j++) { uint8_t s = A[(size_t)l * M + j]; if (s != FG_NOFUEL && l > 1 && l < M && j > 0 && j < M - 1) fuel++; }
    for (int step = 1; step <= 120; step++) {
        memcpy(prev, A, n);
        FGCounts k = {0, 0, 0};
        fg_step_rows(&b, A, B, 1, M + 1, step, &k, NULL);
        for (int l = 1; l <= M; l++) for (int j = 0; j < M; j++) {
            uint8_t o = prev[(size_t)l * M + j], s = B[(size_t)l * M + j];
            if (l == 1 || l == M || j == 0 || j == M - 1) CHECK(s == FG_NOFUEL, "border cell (%d,%d) not NOFUEL", l - 1, j);
            if (o == FG_NOFUEL) CHECK(s == FG_NOFUEL, "NOFUEL changed");
            if (o == FG_BURNED) CHECK(s == FG_BURNED, "BURNED changed");
            if (o == FG_BURNING) CHECK(s == FG_BURNING || s == FG_BURNED, "illegal from BURNING");
            if (o == FG_UNBURNED) CHECK(s == FG_UNBURNED || s == FG_BURNING, "illegal from UNBURNED");
        }
        CHECK(k.burning + k.burned + k.unburned == fuel, "M=%d step %d: counts %ld != fuel cells %ld", M, step, k.burning + k.burned + k.unburned, fuel);
        uint8_t *t = A; A = B; B = t;
        if (k.burning == 0) break;
    }
    free(A); free(B); free(prev); fg_block_free(&b);
}

static uint64_t run_cs(int M, int skip, unsigned seed) {
    FGConfig c; fg_config_default(&c); c.M = M; c.steps = 80; c.seed = seed;
    int old = fg_skip_quiet; fg_skip_quiet = skip;
    FGResult r; fg_run_serial(&c, NULL, &r); fg_skip_quiet = old;
    uint64_t cs = r.checksum; free(r.state); return cs;
}

/* two blocks (rows [0,h) and [h,M)) with manual halo copies must equal the single-block run */
static void block_equivalence(int M, int h) {
    FGConfig c; fg_config_default(&c); c.M = M; c.steps = 60;
    FGResult ref; fg_run_serial(&c, NULL, &ref);
    FGBlock b0, b1; fg_block_alloc(&b0, &c, 0, h); fg_block_alloc(&b1, &c, h, M - h);
    size_t n0 = (size_t)(h + 2) * M, n1 = (size_t)(M - h + 2) * M;
    uint8_t *a0 = malloc(n0), *x0 = malloc(n0), *a1 = malloc(n1), *x1 = malloc(n1);
    fg_block_init_state(&b0, a0); fg_block_init_state(&b1, a1); memcpy(x0, a0, n0); memcpy(x1, a1, n1);
    int done = 0;
    for (int step = 1; step <= c.steps; step++) {
        memcpy(a0 + (size_t)(h + 1) * M, a1 + M, M);              /* halo exchange */
        memcpy(a1, a0 + (size_t)h * M, M);
        FGCounts k = {0, 0, 0};
        fg_step_rows(&b0, a0, x0, 1, h + 1, step, &k, NULL);
        fg_step_rows(&b1, a1, x1, 1, M - h + 1, step, &k, NULL);
        uint8_t *t = a0; a0 = x0; x0 = t; t = a1; a1 = x1; x1 = t;
        done = step;
        if (k.burning == 0) break;
    }
    CHECK(done == ref.steps_run, "block run steps %d vs %d", done, ref.steps_run);
    CHECK(!memcmp(a0 + M, ref.state, (size_t)h * M) && !memcmp(a1 + M, ref.state + (size_t)h * M, (size_t)(M - h) * M), "split blocks differ from single block (M=%d h=%d)", M, h);
    free(a0); free(x0); free(a1); free(x1); free(ref.state); fg_block_free(&b0); fg_block_free(&b1);
}

int main(void) {
    int sizes[] = { 16, 17, 33, 64, 129 };
    for (int i = 0; i < 5; i++) {
        invariants(sizes[i], 42, 8.0f, 135.0f);
        invariants(sizes[i], 7, 0.0f, 0.0f);       /* no wind */
        invariants(sizes[i], 3, 25.0f, 270.0f);    /* strong wind */
    }
    printf("[core] state-transition / conservation invariants done\n");
    CHECK(run_cs(100, 1, 5) == run_cs(100, 1, 5), "not deterministic");
    CHECK(run_cs(100, 1, 5) == run_cs(100, 0, 5), "skip-quiet-rows kernel differs from naive kernel");
    CHECK(run_cs(100, 1, 5) != run_cs(100, 1, 6), "different seeds gave identical result");
    printf("[core] determinism + optimisation equivalence done\n");
    block_equivalence(64, 32); block_equivalence(65, 1); block_equivalence(65, 64); block_equivalence(100, 37);
    printf("[core] block/halo decomposition equivalence done\n");
    { FGConfig c; fg_config_default(&c); c.M = 128; c.steps = 100; FGResult r; fg_run_serial(&c, NULL, &r);
      FGEvac e; fg_evac_analyze(&c, r.state, 10, &e, NULL, NULL);
      CHECK(e.pop_in_fire + e.pop_at_risk <= e.population_total, "evac: partition exceeds total");
      CHECK(e.pop_unreachable <= e.pop_at_risk, "evac: unreachable > at-risk");
      CHECK(e.population_total > 0, "evac: no population"); free(r.state); }
    printf("[core] evacuation conservation done\n");
    if (fails) { printf("test_core: %d FAILURES\n", fails); return 1; }
    printf("test_core: ALL PASSED\n");
    return 0;
}
