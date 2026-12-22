/* fg_evac.c -- emergency-response extension (secondary feature).
 *
 * Synthetic, deterministic population + shelters on top of the fire state:
 *   - population: a few Gaussian "towns" placed by hashing the seed
 *   - hazard zone: unburned cells within `hazard_radius` (Chebyshev) of a burning cell
 *   - evacuation route: shortest 8-neighbour path (BFS, unit cost) from a cell
 *     to the nearest shelter, never crossing a BURNING cell
 * This is an illustrative planning aid, NOT a validated evacuation model.     */
#include "fg.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N_TOWNS 6
#define N_SHELTERS 4

static double h01(unsigned a, unsigned b) {
    unsigned h = a * 374761393u + b * 668265263u;
    h = (h ^ (h >> 13)) * 1274126177u;
    h ^= h >> 16;
    return (double)h / 4294967295.0;
}

static int pop_cell(const FGConfig *c, int i, int j, const double tw[N_TOWNS][4]) {
    double p = 0.0;
    for (int t = 0; t < N_TOWNS; t++) {
        double dx = i - tw[t][0], dy = j - tw[t][1];
        p += tw[t][3] * exp(-(dx * dx + dy * dy) / (2.0 * tw[t][2] * tw[t][2]));
    }
    (void)c;
    return (int)(p + 0.5);
}

int fg_evac_analyze(const FGConfig *c, const uint8_t *state, int R, FGEvac *out,
                    uint8_t *pop_img, uint8_t *flags_img) {
    const int M = c->M;
    const long N = (long)M * M;
    double tw[N_TOWNS][4];
    for (int t = 0; t < N_TOWNS; t++) {
        tw[t][0] = M * (0.15 + 0.70 * h01(c->seed + 11u, (unsigned)t));       /* row   */
        tw[t][1] = M * (0.15 + 0.70 * h01(c->seed + 23u, (unsigned)t + 50u)); /* col   */
        tw[t][2] = M * (0.020 + 0.020 * h01(c->seed + 37u, (unsigned)t));     /* sigma */
        tw[t][3] = 20.0 + 40.0 * h01(c->seed + 41u, (unsigned)t);             /* people per cell at centre */
    }
    memset(out, 0, sizeof *out);
    out->hazard_radius = R;
    out->n_shelters = N_SHELTERS;

    int32_t *dfire = malloc(N * sizeof(int32_t)), *droute = malloc(N * sizeof(int32_t));
    int32_t *q = malloc(N * sizeof(int32_t));
    int *pop = malloc(N * sizeof(int));
    if (!dfire || !droute || !q || !pop) { free(dfire); free(droute); free(q); free(pop); return -1; }

    for (long k = 0; k < N; k++) { dfire[k] = -1; droute[k] = -1; }
    const int di8[8] = {-1,-1,-1,0,0,1,1,1}, dj8[8] = {-1,0,1,-1,1,-1,0,1};

    /* hazard distance: multi-source BFS from burning cells, depth <= R */
    long qh = 0, qt = 0;
    for (long k = 0; k < N; k++) if (state[k] == FG_BURNING) { dfire[k] = 0; q[qt++] = (int32_t)k; }
    while (qh < qt) {
        int32_t cur = q[qh++];
        if (dfire[cur] >= R) continue;
        int ci = cur / M, cj = cur % M;
        for (int d = 0; d < 8; d++) {
            int ni = ci + di8[d], nj = cj + dj8[d];
            if (ni < 0 || nj < 0 || ni >= M || nj >= M) continue;
            long nk = (long)ni * M + nj;
            if (dfire[nk] >= 0) continue;
            dfire[nk] = dfire[cur] + 1;
            q[qt++] = (int32_t)nk;
        }
    }

    /* shelters: deterministic, well away from the centre where the fire starts */
    int sh[N_SHELTERS][2];
    for (int s = 0; s < N_SHELTERS; s++) {
        int ri = (s & 1) ? 7 * M / 8 : M / 8, rj = (s & 2) ? 7 * M / 8 : M / 8;
        sh[s][0] = ri + (int)(h01(c->seed + 91u, (unsigned)s) * (M / 16.0));
        sh[s][1] = rj - (int)(h01(c->seed + 97u, (unsigned)s) * (M / 16.0));
        if (sh[s][0] < 1) { sh[s][0] = 1; }
        if (sh[s][0] > M - 2) sh[s][0] = M - 2;
        if (sh[s][1] < 1) { sh[s][1] = 1; }
        if (sh[s][1] > M - 2) sh[s][1] = M - 2;
    }
    /* route distance: BFS from shelters over cells that are not burning */
    qh = qt = 0;
    for (int s = 0; s < N_SHELTERS; s++) {
        long k = (long)sh[s][0] * M + sh[s][1];
        if (droute[k] < 0) { droute[k] = 0; q[qt++] = (int32_t)k; }
    }
    while (qh < qt) {
        int32_t cur = q[qh++];
        int ci = cur / M, cj = cur % M;
        for (int d = 0; d < 8; d++) {
            int ni = ci + di8[d], nj = cj + dj8[d];
            if (ni < 0 || nj < 0 || ni >= M || nj >= M) continue;
            long nk = (long)ni * M + nj;
            if (droute[nk] >= 0 || state[nk] == FG_BURNING) continue;
            droute[nk] = droute[cur] + 1;
            q[qt++] = (int32_t)nk;
        }
    }

    int maxpop = 1;
    for (int i = 0; i < M; i++) for (int j = 0; j < M; j++) {
        int p = pop_cell(c, i, j, tw);
        pop[(long)i * M + j] = p;
        if (p > maxpop) maxpop = p;
    }
    double route_sum = 0.0; long route_n = 0;
    for (long k = 0; k < N; k++) {
        int p = pop[k];
        out->population_total += p;
        uint8_t fl = 0;
        if (state[k] == FG_BURNING || state[k] == FG_BURNED) out->pop_in_fire += p;
        else if (dfire[k] >= 0) {                      /* unburned/no-fuel within hazard radius */
            out->pop_at_risk += p; fl |= 1;
            if (droute[k] < 0) { out->pop_unreachable += p; fl |= 4; }
            else {
                route_sum += (double)p * droute[k]; route_n += p;
                if (droute[k] > out->max_route_cells) out->max_route_cells = droute[k];
            }
        }
        if (pop_img) pop_img[k] = (uint8_t)((long)p * 255 / maxpop);
        if (flags_img) flags_img[k] = fl;
    }
    out->mean_route_cells = route_n ? route_sum / (double)route_n : 0.0;
    if (flags_img)
        for (int s = 0; s < N_SHELTERS; s++) flags_img[(long)sh[s][0] * M + sh[s][1]] |= 2;

    free(dfire); free(droute); free(q); free(pop);
    return 0;
}

void fg_evac_print(const FGEvac *e, const FGConfig *c) {
    printf("EVAC hazard_radius=%d cells (%.0f m) shelters=%d population=%ld in_fire=%ld at_risk=%ld "
           "unreachable=%ld mean_route_cells=%.1f max_route_cells=%d\n",
           e->hazard_radius, e->hazard_radius * (double)c->cell, e->n_shelters, e->population_total,
           e->pop_in_fire, e->pop_at_risk, e->pop_unreachable, e->mean_route_cells, e->max_route_cells);
}
