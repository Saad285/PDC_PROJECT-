/* ============================================================
 * File   : src/common/fg_evac.c
 * Author : Aqsa Nazakat (232391)
 *
 * Lines        Function
 * 34-43        h01()
 * 46-60        pop_cell()
 * 63-240       fg_evac_analyze()
 * 243-252      fg_evac_print()
 * ============================================================ */
/* fg_evac.c -- emergency-response extension (secondary feature).
 *
 * Synthetic, deterministic population + shelters on top of the fire state:
 *   - population: a few Gaussian "towns" placed by hashing the seed
 *   - hazard zone: unburned cells within `hazard_radius` (Chebyshev) of a burning cell
 *   - evacuation route: shortest 8-neighbour path (BFS, unit cost) from a cell
 *     to the nearest shelter, never crossing a BURNING cell
 * This is an illustrative planning aid, NOT a validated evacuation model.     */
/* Shared header */
#include "fg.h"
/* malloc and free */
#include <stdlib.h>
/* memset */
#include <string.h>
/* exp function */
#include <math.h>

/* Number of synthetic towns */
#define N_TOWNS 6
/* Number of shelters */
#define N_SHELTERS 4

/* Repeatable random number from two integers */
static double h01(unsigned a, unsigned b) {
    /* Mix the inputs */
    unsigned h = a * 374761393u + b * 668265263u;
    /* Scramble */
    h = (h ^ (h >> 13)) * 1274126177u;
    /* Scramble again */
    h ^= h >> 16;
    /* Scale to 0-1 */
    return (double)h / 4294967295.0;
}

/* Population of one cell */
static int pop_cell(const FGConfig *c, int i, int j, const double tw[N_TOWNS][4]) {
    /* Start with nobody */
    double p = 0.0;
    /* For each town */
    for (int t = 0; t < N_TOWNS; t++) {
        /* Distance to the town centre */
        double dx = i - tw[t][0], dy = j - tw[t][1];
        /* Bell-shaped population around it */
        p += tw[t][3] * exp(-(dx * dx + dy * dy) / (2.0 * tw[t][2] * tw[t][2]));
    }
    /* Configuration is not needed here */
    (void)c;
    /* Round to whole people */
    return (int)(p + 0.5);
}

/* Run the evacuation analysis */
int fg_evac_analyze(const FGConfig *c, const uint8_t *state, int R, FGEvac *out,
                    /* Optional output images */
                    uint8_t *pop_img, uint8_t *flags_img) {
    /* Grid size */
    const int M = c->M;
    /* Number of cells */
    const long N = (long)M * M;
    /* Town data: row, column, size, density */
    double tw[N_TOWNS][4];
    /* Create each town */
    for (int t = 0; t < N_TOWNS; t++) {
        /* Row position */
        tw[t][0] = M * (0.15 + 0.70 * h01(c->seed + 11u, (unsigned)t));       /* row   */
        /* Column position */
        tw[t][1] = M * (0.15 + 0.70 * h01(c->seed + 23u, (unsigned)t + 50u)); /* col   */
        /* Spread of the town */
        tw[t][2] = M * (0.020 + 0.020 * h01(c->seed + 37u, (unsigned)t));     /* sigma */
        /* People per cell at the centre */
        tw[t][3] = 20.0 + 40.0 * h01(c->seed + 41u, (unsigned)t);             /* people per cell at centre */
    }
    /* Clear the report */
    memset(out, 0, sizeof *out);
    /* Store the hazard radius */
    out->hazard_radius = R;
    /* Store the shelter count */
    out->n_shelters = N_SHELTERS;

    /* Distance to fire and distance to shelter */
    int32_t *dfire = malloc(N * sizeof(int32_t)), *droute = malloc(N * sizeof(int32_t));
    /* Queue for breadth-first search */
    int32_t *q = malloc(N * sizeof(int32_t));
    /* Population of every cell */
    int *pop = malloc(N * sizeof(int));
    /* Stop if memory ran out */
    if (!dfire || !droute || !q || !pop) { free(dfire); free(droute); free(q); free(pop); return -1; }

    /* Mark all distances as unknown */
    for (long k = 0; k < N; k++) { dfire[k] = -1; droute[k] = -1; }
    /* The eight neighbour offsets */
    const int di8[8] = {-1,-1,-1,0,0,1,1,1}, dj8[8] = {-1,0,1,-1,1,-1,0,1};

    /* hazard distance: multi-source BFS from burning cells, depth <= R */
    /* Queue head and tail */
    long qh = 0, qt = 0;
    /* Start the search from every burning cell */
    for (long k = 0; k < N; k++) if (state[k] == FG_BURNING) { dfire[k] = 0; q[qt++] = (int32_t)k; }
    /* Process the queue */
    while (qh < qt) {
        /* Take the next cell */
        int32_t cur = q[qh++];
        /* Do not go beyond the hazard radius */
        if (dfire[cur] >= R) continue;
        /* Its row and column */
        int ci = cur / M, cj = cur % M;
        /* For each neighbour */
        for (int d = 0; d < 8; d++) {
            /* Neighbour position */
            int ni = ci + di8[d], nj = cj + dj8[d];
            /* Skip if outside the grid */
            if (ni < 0 || nj < 0 || ni >= M || nj >= M) continue;
            /* Neighbour index */
            long nk = (long)ni * M + nj;
            /* Skip if already visited */
            if (dfire[nk] >= 0) continue;
            /* One step farther from fire */
            dfire[nk] = dfire[cur] + 1;
            /* Add to the queue */
            q[qt++] = (int32_t)nk;
        }
    }

    /* shelters: deterministic, well away from the centre where the fire starts */
    /* Shelter positions */
    int sh[N_SHELTERS][2];
    /* Place each shelter */
    for (int s = 0; s < N_SHELTERS; s++) {
        /* Near one of the four corners */
        int ri = (s & 1) ? 7 * M / 8 : M / 8, rj = (s & 2) ? 7 * M / 8 : M / 8;
        /* Small row shift */
        sh[s][0] = ri + (int)(h01(c->seed + 91u, (unsigned)s) * (M / 16.0));
        /* Small column shift */
        sh[s][1] = rj - (int)(h01(c->seed + 97u, (unsigned)s) * (M / 16.0));
        /* Keep inside the top edge */
        if (sh[s][0] < 1) { sh[s][0] = 1; }
        /* Keep inside the bottom edge */
        if (sh[s][0] > M - 2) sh[s][0] = M - 2;
        /* Keep inside the left edge */
        if (sh[s][1] < 1) { sh[s][1] = 1; }
        /* Keep inside the right edge */
        if (sh[s][1] > M - 2) sh[s][1] = M - 2;
    }
    /* route distance: BFS from shelters over cells that are not burning */
    /* Reset the queue */
    qh = qt = 0;
    /* Start the search from all shelters */
    for (int s = 0; s < N_SHELTERS; s++) {
        /* Shelter index */
        long k = (long)sh[s][0] * M + sh[s][1];
        /* Distance zero */
        if (droute[k] < 0) { droute[k] = 0; q[qt++] = (int32_t)k; }
    }
    /* Process the queue */
    while (qh < qt) {
        /* Next cell */
        int32_t cur = q[qh++];
        /* Row and column */
        int ci = cur / M, cj = cur % M;
        /* For each neighbour */
        for (int d = 0; d < 8; d++) {
            /* Neighbour position */
            int ni = ci + di8[d], nj = cj + dj8[d];
            /* Stay inside the grid */
            if (ni < 0 || nj < 0 || ni >= M || nj >= M) continue;
            /* Neighbour index */
            long nk = (long)ni * M + nj;
            /* Skip visited cells and fire */
            if (droute[nk] >= 0 || state[nk] == FG_BURNING) continue;
            /* One step farther from a shelter */
            droute[nk] = droute[cur] + 1;
            /* Add to the queue */
            q[qt++] = (int32_t)nk;
        }
    }

    /* Largest population, for image scaling */
    int maxpop = 1;
    /* For every cell */
    for (int i = 0; i < M; i++) for (int j = 0; j < M; j++) {
        /* Population here */
        int p = pop_cell(c, i, j, tw);
        /* Store it */
        pop[(long)i * M + j] = p;
        /* Update the maximum */
        if (p > maxpop) maxpop = p;
    }
    /* Totals for the average route */
    double route_sum = 0.0; long route_n = 0;
    /* Classify every cell */
    for (long k = 0; k < N; k++) {
        /* People here */
        int p = pop[k];
        /* Add to total population */
        out->population_total += p;
        /* Flags for the image */
        uint8_t fl = 0;
        /* People inside the fire */
        if (state[k] == FG_BURNING || state[k] == FG_BURNED) out->pop_in_fire += p;
        /* People near the fire */
        else if (dfire[k] >= 0) {                      /* unburned/no-fuel within hazard radius */
            /* Count them as at risk */
            out->pop_at_risk += p; fl |= 1;
            /* No route means unreachable */
            if (droute[k] < 0) { out->pop_unreachable += p; fl |= 4; }
            /* Otherwise a route exists */
            else {
                /* Add weighted route length */
                route_sum += (double)p * droute[k]; route_n += p;
                /* Track the longest route */
                if (droute[k] > out->max_route_cells) out->max_route_cells = droute[k];
            }
        }
        /* Population image */
        if (pop_img) pop_img[k] = (uint8_t)((long)p * 255 / maxpop);
        /* Flag image */
        if (flags_img) flags_img[k] = fl;
    }
    /* Average route length */
    out->mean_route_cells = route_n ? route_sum / (double)route_n : 0.0;
    /* If an image is wanted */
    if (flags_img)
        /* mark the shelters */
        for (int s = 0; s < N_SHELTERS; s++) flags_img[(long)sh[s][0] * M + sh[s][1]] |= 2;

    /* Free memory */
    free(dfire); free(droute); free(q); free(pop);
    /* Success */
    return 0;
}

/* Print the report */
void fg_evac_print(const FGEvac *e, const FGConfig *c) {
    /* Format string */
    printf("EVAC hazard_radius=%d cells (%.0f m) shelters=%d population=%ld in_fire=%ld at_risk=%ld "
           /* Format string continued */
           "unreachable=%ld mean_route_cells=%.1f max_route_cells=%d\n",
           /* First values */
           e->hazard_radius, e->hazard_radius * (double)c->cell, e->n_shelters, e->population_total,
           /* Remaining values */
           e->pop_in_fire, e->pop_at_risk, e->pop_unreachable, e->mean_route_cells, e->max_route_cells);
}
