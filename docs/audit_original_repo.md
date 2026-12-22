# Audit of the starting-point repository

Repository: <https://github.com/Vinnu124/WildFire-Simulation-IPC> (13 commits, last commit 2026-05-03 at clone time).
Cloned **unmodified** to `../original-WildFire-Simulation-IPC`. Everything below was checked against the code, not the README.

## Languages and files
| Item | Finding |
|---|---|
| `src/*.c`, `src/wildfire.h` | Plain C (C11). 5 programs: serial, OpenMP, MPI, hybrid MPI+OpenMP, plus 3 shared C files (`common.c`, `terrain_gen.c`, `output.c`). |
| `src/wildfire_cuda.cu` | CUDA (nvcc, C++-style dialect). **Not buildable here** (no NVIDIA GPU, no `nvcc`); it was not touched. All FireGrid code is strict C. |
| `scripts/benchmark.sh`, `scripts/plot_results.py` | Shell + Python plotting. |
| `LICENSE` | **None.** Without a license file all rights stay with the author(s). FireGrid therefore only *adapts* the model/terrain/PRNG code with attribution for coursework (see `NOTICE.md`) and must not be republished publicly without the original authors' permission. |
| Tests | **None.** No unit, correctness or sanitizer tests. |
| pthreads | **Missing** (course Weeks 3-5 content). |

## Build and run results (this machine: i5-8350U 4 cores / 8 threads, Windows 11, MSYS2 gcc 16.2, MS-MPI)
The Makefile assumes Linux (`mkdir -p`, `mpicc`, `nvidia-smi`), so the four CPU programs were compiled by hand with the same flags and an MS-MPI import library.

| Program | Result |
|---|---|
| serial / OpenMP (4T) / MPI (4 ranks) / hybrid (2x2), 256x256, 100 steps, seed 42 | all print **17646 burned cells (26.93 %)** - the README's claim of identical results is TRUE for this case |
| serial 1024x1024, 500 steps | 491 613 burned cells, 20.7 s here (one run; the README reports 5.60 s on a Xeon, so this laptop is ~3.7x slower / thermally limited) |
| serial / OpenMP 4T / MPI 4 ranks, 1024x1024, 200 steps (measured by a helper session on the same machine) | 7.6 s / 2.5 s / 6.3 s |
| CUDA | not built (no GPU) |

The MS-MPI header triggers harmless `-Wstringop-overflow` warnings on `MPI_Waitall`; no errors.

## What is genuine
* Cellular automaton implementing Alexandridis et al. (2008): Moore neighbourhood, wind factor, slope factor, vegetation/density factors. Deterministic hash-based PRNG keyed on *global* (i, j, step), so results are independent of the number of threads/ranks. This property is the foundation of FireGrid's exact-equivalence testing.
* OpenMP: `parallel for`, `reduction`, `default(none)`, double buffering. Genuine, but only `schedule(static)`.
* MPI: row-strip decomposition, `MPI_Isend/Irecv` halo exchange with compute/communication overlap, `MPI_Allreduce`, `MPI_Gatherv`. Genuine message passing.
* Hybrid: `MPI_Init_thread(FUNNELED)` + OpenMP inside each rank. Genuine.

## What is weak, wrong or only claimed
1. **"Uniform workload" claim is wrong.** The README and `wildfire_openmp.c` justify `schedule(static)` by "uniform workload". Work is concentrated at the fire front (only cells next to a burning cell evaluate `expf`/`atanf`/PRNG). With a localized fire, the strips that own the front do more work. FireGrid measures this (see `docs/performance_analysis.md`).
2. **Static data re-sent every step.** `wildfire_mpi.c` exchanges halos of the *immutable* vegetation/density/elevation layers (12 extra non-blocking messages) **inside the time-step loop** (lines ~229-242). These layers never change; one exchange at start (or none, if regenerated locally) is enough. FireGrid regenerates static layers locally and only sends 1-byte state rows.
3. **Rank 0 builds the whole terrain and scatters it** (`MPI_Scatterv` x4) and gathers everything at the end: a serial initialization phase and a full-size copy on rank 0. FireGrid generates each rank's terrain in parallel.
4. **State stored as 32-bit `int`** (4 bytes per cell for a 4-value state): 4x the memory traffic and message volume of FireGrid's `uint8_t`.
5. No dynamic load balancing, no master-worker, no pthreads, no tests, no sanitizer runs, no correctness checks beyond one printed number, no scaling analysis (Amdahl/Gustafson), no weak scaling, no emergency/evacuation features.
6. The README performance table (T4 GPU 110x, MPI 0.8x, hybrid 0.7x) comes from a Lightning.ai AWS Xeon + T4 machine and cannot be reproduced here; FireGrid neither reuses nor quotes those numbers. (MPI/hybrid being *slower* than serial is plausible given point 2 and the 32-bit messages.)
7. The `Makefile` is Linux-only; `make benchmark` uses the OpenMPI-specific `--oversubscribe` flag.

## Mapping to the course syllabus
| Week | In original? | In FireGrid |
|---|---|---|
| 1 sequential baseline, timing | serial (`clock_gettime`) | sequential reference + naive vs optimized kernel |
| 2 hardware inventory, Flynn | no | `docs/architecture.md`, `results/system.txt` |
| 3 pthreads, thread lifecycle | no | `src/pthreads` (create/join time measured) |
| 4 races, mutex, atomics | no | `benchmarks/race_demo.c` (measured); sanitizers unavailable on this toolchain |
| 5 barriers, synchronization | no | `pthread_barrier_t` per step, C11 atomic work queue |
| 6-7 OpenMP, scheduling, false sharing | static only | static/dynamic/guided + chunk study + `false_sharing.c` |
| 8-10 MPI, collectives | partly | Isend/Irecv/Sendrecv, Allreduce, Allgatherv, Alltoallv, Gatherv, Barrier |
| 9 ping-pong, ring | no | `benchmarks/mpi_pingpong.c`, `mpi_ring.c` |
| 11 load balancing, master-worker | no | dynamic row migration + MPI master-worker ensemble |
| 12 speedup/efficiency/Amdahl/Gustafson | partial | `docs/performance_analysis.md` |
| 13 CUDA | yes (not runnable here) | out of scope (no GPU); original kept for reference |
| 14 checkpointing / parallel I/O | no | **not implemented** (listed as future work) |
| 15 profiling / tuning | no | measured hot spot -> quiet-row skipping (see analysis) |
