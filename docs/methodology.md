# Methodology

## 1. Simulation model (a simulation, not a forecast)
FireGrid simulates fire spread with a **probabilistic cellular automaton** following Alexandridis et al. (2008), on a **synthetic**, procedurally generated landscape. It is a teaching model used to create a realistic *computational workload*. It is **not** a calibrated wildfire prediction tool and its output must not be used for real-world decisions.

Grid: `M x M` cells of `cell` metres (default 30 m). Cell states:

| Code | State | Notes |
|---|---|---|
| 1 | NO_FUEL | grid border, a winding "river", a vertical "road": never burns, absorbing |
| 2 | UNBURNED | vegetation (type: agricultural/shrub/coniferous from elevation bands; density: sparse/normal/dense from a noise layer) |
| 3 | BURNING | burns for a geometric number of steps |
| 4 | BURNED | absorbing |

(The task statement lists "protected terrain" as a possible state; NO_FUEL cells play that role - fire never crosses them.)

Transition rules, per time step, using only the **previous** state (double buffering):
1. NO_FUEL and BURNED never change.
2. BURNING stays BURNING with probability 0.5, else becomes BURNED.
3. UNBURNED cell, for each of its 8 BURNING neighbours: ignites with probability
   `p = p_h (1+p_veg)(1+p_den) p_wind p_slope`, clamped to [0,1], where `p_h = 0.58`,
   `p_wind = exp(c1 V) exp(V c2 (cos(theta) - 1))` (`c1=0.045, c2=0.131`, V = wind speed, theta = angle between wind and spread direction),
   `p_slope = exp(a atan(dE / L))` (`a=0.078`, dE elevation difference, L = 30 m or 30*sqrt(2) m for diagonals).
   The cell ignites if any neighbour's independent draw succeeds.
4. Randomness is a stateless integer hash of (global row, column, step, purpose). **No generator state is shared or advanced**, so the result is a pure function of the configuration.

Boundary handling: the outermost ring of cells is NO_FUEL and is never updated; the kernel updates global rows/columns `1..M-2` only, so no out-of-range access occurs. Ghost rows outside the grid (needed only by blocks at the global edge) are initialised NO_FUEL.

Initial condition: a disc of BURNING cells (radius `max(2, M/50)`) centred left of the middle. Everything else follows from `--seed`, `--wind-speed`, `--wind-dir`, `--size`, `--steps`.

Memory: 1 byte/cell for state, 1+1 for vegetation/density, 4 for elevation = 7 bytes/cell (the original used 20).

## 2. Why the workload is irregular
Every step each cell's state is read, but the expensive part (a PRNG draw, `expf`, `atanf`, branches) only happens for BURNING cells and for UNBURNED cells next to fire - the **fire front** - which is a tiny fraction of the grid and moves. Per-row cost therefore varies by orders of magnitude and over time. Two consequences: a static equal-rows partition leaves workers that do not own the front idle (visible as load imbalance), and any scheduler must balance *work*, not *rows*.

The sequential kernel has a one-line optimisation found by profiling the structure of the work: a row whose 3-row neighbourhood contains no burning cell cannot change, so it is copied instead of scanned (`memchr` over three rows). This is bit-identical (tested) and makes the cost even more concentrated at the front, which is exactly what makes load balancing interesting. `--no-skip` restores the naive full scan used by the original repository, so both can be compared.

## 3. Correctness methodology
Because results are a pure function of the configuration, **every parallel version must equal the sequential one bit for bit**. `tests/run_tests.sh` checks, for six grid configurations (16^2 to 257^2, odd sizes, zero/strong wind, different seeds) and for pthreads (1-8 threads, static/dynamic), OpenMP (3 schedules), MPI (1-8 ranks, non-blocking/blocking halo, overlap on/off, static/dynamic balancing every 3 steps) and hybrid (2x2, 3x2, 4x1): the final-state checksum **and** the per-step CSV (burning/burned/unburned counts) are identical to the sequential run. Further tests: state-transition legality, conservation of cell counts (no lost/duplicated cells), border invariants, determinism, naive == optimized kernel, split-block == whole-grid with explicit halo copy, evacuation conservation laws, ensemble static == dynamic aggregate, error handling (more ranks than rows, bad options). The same binary is also checked against the **original repository's** results (17646 burned for 256^2/100 steps, 126078 for 1024^2/200 steps).

Tools that were NOT available: AddressSanitizer / ThreadSanitizer / UBSan do not exist for the MinGW toolchain on Windows (`-lasan`, `-ltsan`, `-lubsan` not found), and no Valgrind. Races and memory errors are therefore excluded by design (disjoint row ownership, double buffering, one barrier per step, per-thread padded counters), by `-Wall -Wextra` cleanliness, and by the bit-exact equivalence tests (a race or lost halo update would change the checksum). Running the suite under TSan/ASan on Linux (`make CC="gcc -fsanitize=thread"`) is listed as future work and was **not** done.

## 4. Benchmark methodology
* Timed region: `t_sim` = the time-step loop only. Terrain generation (`t_init`), frame dumps, final gather and evacuation analysis are excluded and reported separately. Rendering never runs inside a timed region.
* `steps` is fixed (200, or as stated) and the runs reach it (the fire does not extinguish), so every implementation does identical work (verified by identical checksums).
* Each configuration is repeated 3 times, with repetitions as the *outer* loop to spread thermal/background drift; figures show the median with min-max bars.
* Speedup `S(p) = T_seq / T(p)` uses the **optimized sequential** time of the same grid as `T(1)`, so speedups are against the best sequential code, not a handicapped baseline. Efficiency `E = S/p`. Imbalance = max over workers of compute time / mean compute time (1.0 = perfect).
* MPI imbalance uses per-rank compute time (excluding halo wait and allreduce); idle time = max compute time - own compute time.
* Weak scaling: cells per worker constant (512^2 each); because the fire's front length and burn duration do not grow in proportion to the grid, per-cell work is only approximately constant - stated as a limitation.
