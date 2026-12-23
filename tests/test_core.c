/* ============================================================
 * File   : tests/test_core.c
 * Author : Muhammad Saad Zia (232394)
 *
 * Lines        Function
 * 30-77        invariants()
 * 80-89        run_cs()
 * 93-133       block_equivalence()
 * 136-180      main()
 * ============================================================ */
/* test_core.c -- unit/invariant tests of the model kernel (single process).
 *  - border cells are always NO_FUEL
 *  - legal state transitions only (NOFUEL, BURNED absorbing; BURNING->BURNING|BURNED; UNBURNED->UNBURNED|BURNING)
 *  - per-step counts sum to a constant (number of fuel cells) -> no lost / duplicated cells
 *  - determinism, and equivalence of the optimised (skip quiet rows) and naive kernels
 *  - block decomposition: stepping two half-blocks with an explicit halo copy equals stepping the whole grid
 *  - evacuation analysis conservation laws                                                   */
/* Shared FireGrid header */
#include "../src/common/fg.h"
/* malloc and free */
#include <stdlib.h>
/* memcpy, memcmp */
#include <string.h>
/* Number of failed checks */
static int fails = 0;
/* Macro: if a condition is false, count and print the failure */
#define CHECK(c, ...) do { if (!(c)) { fails++; printf("  FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)

/* Test the rules of the model on one configuration */
static void invariants(int M, unsigned seed, float ws, float wd) {
    /* Set up the configuration for this test */
    FGConfig c; fg_config_default(&c); c.M = M; c.seed = seed; c.wind_speed = ws; c.wind_dir = wd;
    /* Allocate one block covering the whole grid */
    FGBlock b; fg_block_alloc(&b, &c, 0, M);
    /* Grid size in bytes including the two halo rows */
    size_t n = (size_t)(M + 2) * M;
    /* Current grid, next grid and a copy of the previous one */
    uint8_t *A = malloc(n), *B = malloc(n), *prev = malloc(n);
    /* Create the initial state in both buffers */
    fg_block_init_state(&b, A); memcpy(B, A, n);
    /* Count of cells that can burn */
    long fuel = 0;
    /* Count every interior cell that has fuel */
    for (int l = 1; l <= M; l++) for (int j = 0; j < M; j++) { uint8_t s = A[(size_t)l * M + j]; if (s != FG_NOFUEL && l > 1 && l < M && j > 0 && j < M - 1) fuel++; }
    /* Simulate up to 120 steps */
    for (int step = 1; step <= 120; step++) {
        /* Remember the state before the step */
        memcpy(prev, A, n);
        /* Counters for this step */
        FGCounts k = {0, 0, 0};
        /* Advance the grid by one step */
        fg_step_rows(&b, A, B, 1, M + 1, step, &k, NULL);
        /* Check every cell */
        for (int l = 1; l <= M; l++) for (int j = 0; j < M; j++) {
            /* Old and new state of this cell */
            uint8_t o = prev[(size_t)l * M + j], s = B[(size_t)l * M + j];
            /* Border cells must never burn */
            if (l == 1 || l == M || j == 0 || j == M - 1) CHECK(s == FG_NOFUEL, "border cell (%d,%d) not NOFUEL", l - 1, j);
            /* No-fuel cells never change */
            if (o == FG_NOFUEL) CHECK(s == FG_NOFUEL, "NOFUEL changed");
            /* Burned cells stay burned */
            if (o == FG_BURNED) CHECK(s == FG_BURNED, "BURNED changed");
            /* Burning cells can only keep burning or become burned */
            if (o == FG_BURNING) CHECK(s == FG_BURNING || s == FG_BURNED, "illegal from BURNING");
            /* Unburned cells can only stay or ignite */
            if (o == FG_UNBURNED) CHECK(s == FG_UNBURNED || s == FG_BURNING, "illegal from UNBURNED");
        }
        /* No cell may be lost or counted twice */
        CHECK(k.burning + k.burned + k.unburned == fuel, "M=%d step %d: counts %ld != fuel cells %ld", M, step, k.burning + k.burned + k.unburned, fuel);
        /* Swap current and next grids */
        uint8_t *t = A; A = B; B = t;
        /* Stop when the fire is out */
        if (k.burning == 0) break;
    }
    /* Free all memory */
    free(A); free(B); free(prev); fg_block_free(&b);
}

/* Run a short simulation and return the checksum of the result */
static uint64_t run_cs(int M, int skip, unsigned seed) {
    /* Configuration with the given size and seed */
    FGConfig c; fg_config_default(&c); c.M = M; c.steps = 80; c.seed = seed;
    /* Switch the quiet-row optimisation on or off */
    int old = fg_skip_quiet; fg_skip_quiet = skip;
    /* Run it, then restore the previous setting */
    FGResult r; fg_run_serial(&c, NULL, &r); fg_skip_quiet = old;
    /* Return the checksum */
    uint64_t cs = r.checksum; free(r.state); return cs;
}

/* two blocks (rows [0,h) and [h,M)) with manual halo copies must equal the single-block run */
/* Splitting the grid into two blocks must give the same result */
static void block_equivalence(int M, int h) {
    /* Common configuration */
    FGConfig c; fg_config_default(&c); c.M = M; c.steps = 60;
    /* Reference run with a single block */
    FGResult ref; fg_run_serial(&c, NULL, &ref);
    /* Two blocks: rows before h, and rows from h onwards */
    FGBlock b0, b1; fg_block_alloc(&b0, &c, 0, h); fg_block_alloc(&b1, &c, h, M - h);
    /* Buffer sizes of both blocks */
    size_t n0 = (size_t)(h + 2) * M, n1 = (size_t)(M - h + 2) * M;
    /* Two buffers per block */
    uint8_t *a0 = malloc(n0), *x0 = malloc(n0), *a1 = malloc(n1), *x1 = malloc(n1);
    /* Initial state for both blocks */
    fg_block_init_state(&b0, a0); fg_block_init_state(&b1, a1); memcpy(x0, a0, n0); memcpy(x1, a1, n1);
    /* Steps actually simulated */
    int done = 0;
    /* Time-step loop */
    for (int step = 1; step <= c.steps; step++) {
        /* Copy the lower block's first row into the upper block's halo */
        memcpy(a0 + (size_t)(h + 1) * M, a1 + M, M);              /* halo exchange */
        /* Copy the upper block's last row into the lower block's halo */
        memcpy(a1, a0 + (size_t)h * M, M);
        /* Counters shared by both blocks */
        FGCounts k = {0, 0, 0};
        /* Step the upper block */
        fg_step_rows(&b0, a0, x0, 1, h + 1, step, &k, NULL);
        /* Step the lower block */
        fg_step_rows(&b1, a1, x1, 1, M - h + 1, step, &k, NULL);
        /* Swap buffers in both blocks */
        uint8_t *t = a0; a0 = x0; x0 = t; t = a1; a1 = x1; x1 = t;
        /* Remember the last step */
        done = step;
        /* Stop when the fire is out */
        if (k.burning == 0) break;
    }
    /* Both runs must stop at the same step */
    CHECK(done == ref.steps_run, "block run steps %d vs %d", done, ref.steps_run);
    /* Both halves must equal the single-block result */
    CHECK(!memcmp(a0 + M, ref.state, (size_t)h * M) && !memcmp(a1 + M, ref.state + (size_t)h * M, (size_t)(M - h) * M), "split blocks differ from single block (M=%d h=%d)", M, h);
    /* Free all memory */
    free(a0); free(x0); free(a1); free(x1); free(ref.state); fg_block_free(&b0); fg_block_free(&b1);
}

/* Test program entry point */
int main(void) {
    /* Grid sizes to test, including odd ones */
    int sizes[] = { 16, 17, 33, 64, 129 };
    /* For each size run three weather cases */
    for (int i = 0; i < 5; i++) {
        /* Default wind */
        invariants(sizes[i], 42, 8.0f, 135.0f);
        /* No wind */
        invariants(sizes[i], 7, 0.0f, 0.0f);       /* no wind */
        /* Strong wind */
        invariants(sizes[i], 3, 25.0f, 270.0f);    /* strong wind */
    }
    /* Report progress */
    printf("[core] state-transition / conservation invariants done\n");
    /* The same input must give the same output */
    CHECK(run_cs(100, 1, 5) == run_cs(100, 1, 5), "not deterministic");
    /* The optimised kernel must equal the naive one */
    CHECK(run_cs(100, 1, 5) == run_cs(100, 0, 5), "skip-quiet-rows kernel differs from naive kernel");
    /* A different seed must change the result */
    CHECK(run_cs(100, 1, 5) != run_cs(100, 1, 6), "different seeds gave identical result");
    /* Report progress */
    printf("[core] determinism + optimisation equivalence done\n");
    /* Test several split positions, including one-row blocks */
    block_equivalence(64, 32); block_equivalence(65, 1); block_equivalence(65, 64); block_equivalence(100, 37);
    /* Report progress */
    printf("[core] block/halo decomposition equivalence done\n");
    /* Run a simulation for the evacuation check */
    { FGConfig c; fg_config_default(&c); c.M = 128; c.steps = 100; FGResult r; fg_run_serial(&c, NULL, &r);
      /* Analyse the final state */
      FGEvac e; fg_evac_analyze(&c, r.state, 10, &e, NULL, NULL);
      /* Parts must not exceed the total population */
      CHECK(e.pop_in_fire + e.pop_at_risk <= e.population_total, "evac: partition exceeds total");
      /* Unreachable people are part of the at-risk group */
      CHECK(e.pop_unreachable <= e.pop_at_risk, "evac: unreachable > at-risk");
      /* There must be people in the scenario */
      CHECK(e.population_total > 0, "evac: no population"); free(r.state); }
    /* Report progress */
    printf("[core] evacuation conservation done\n");
    /* Fail with a non-zero exit code if any check failed */
    if (fails) { printf("test_core: %d FAILURES\n", fails); return 1; }
    /* Otherwise report success */
    printf("test_core: ALL PASSED\n");
    /* Exit successfully */
    return 0;
}
