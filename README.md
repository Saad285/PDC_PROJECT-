# FireGrid: A Parallel and Distributed Wildfire Simulation and Emergency Response System

A Parallel and Distributed Computing (PDC) semester project in **strict C**: one wildfire cellular-automaton model, implemented sequentially, with **pthreads**, **OpenMP**, **MPI**, and **hybrid MPI + OpenMP**, with **dynamic load balancing**, an **MPI master-worker ensemble** for emergency-risk analysis, exact correctness tests and a reproducible benchmark suite.

> The wildfire model is a *simulation on synthetic terrain*, not an accurate real-world fire predictor. The wildfire is the use case; the PDC engineering is the contribution.

![fire spread](docs/img/fire_spread.gif)

## 1. Real-world motivation
Emergency planners need many fast "what if" fire runs (different wind, ignition, horizon) on large grids. One sequential run on a fine grid is slow; hundreds of scenarios are impossible without parallel hardware.

## 2. Problem statement
Simulate fire spread on an `M x M` grid for many time steps, correctly and fast, on shared-memory and distributed-memory machines; show *why* parallelization is non-trivial (the work is concentrated at the moving fire front) and how to fix it.

## 3. Objectives
Sequential reference; pthreads; OpenMP with static/dynamic/guided scheduling; MPI domain decomposition with halo exchange; hybrid; dynamic load balancing (row migration + master-worker); evacuation analysis; rigorous benchmarks (speedup, efficiency, Amdahl/Gustafson); visualization; bit-exact correctness tests.

## 4. PDC concepts demonstrated (course weeks)
| Week | Where |
|---|---|
| 1 sequential baseline, timing | `src/sequential`, `fg_now()` (monotonic clock) |
| 2 architecture, Flynn, shared vs distributed | `docs/architecture.md`, `results/system.txt` |
| 3 threads, lifecycle, overhead | `src/pthreads` (create/join timing in `results/thread_create.txt`) |
| 4 races, mutex, atomics | `benchmarks/race_demo.c` (measured results in `results/micro.txt`) |
| 5 barriers, work queue | `pthread_barrier_t`, C11 `atomic_fetch_add` queue |
| 6-7 OpenMP, schedules, reduction, false sharing | `src/openmp`, `benchmarks/false_sharing.c` |
| 8-10 MPI, collectives | `src/mpi/main_mpi.c` (Isend/Irecv, Sendrecv, Allreduce, Allgatherv, Alltoallv, Gatherv, Barrier) |
| 9 ping-pong, ring | `benchmarks/mpi_pingpong.c`, `mpi_ring.c` |
| 11 load balancing, master-worker | dynamic row migration; `src/mpi/main_ensemble.c` |
| 12 speedup/efficiency/Amdahl/Gustafson | `docs/performance_analysis.md` |
| 15 profiling and tuning | quiet-row skipping (2.1x-4.8x sequential), static-layer migration |
| **Not done:** 13 CUDA, 14 checkpoint/parallel I/O | no GPU here; listed as future work |

## 5. Architecture (details in `docs/architecture.md`)
```
 src/common  fg.c fg_evac.c   <- ONE kernel fg_step_rows(), terrain, PRNG, evacuation  (shared by all)
 sequential | pthreads | openmp | mpi (+hybrid) | mpi ensemble   <- thin drivers
 key property: result = pure function of (global cell, step, config)  =>  every parallel version == sequential, bit for bit
```
* **Pthreads:** persistent threads, row strips (static) or atomic work queue (dynamic), 1 barrier per step, padded per-thread counters.
* **OpenMP (shared memory):** one parallel region, `omp for schedule(runtime)`, `reduction`, `default(none)`.
* **MPI (distributed memory):** row strips with ghost rows, non-blocking halo exchange overlapped with interior compute, `MPI_Allreduce` per round, optional dynamic repartitioning, `MPI_Gatherv` at the end. Each rank generates only its own terrain.
* **Hybrid:** same driver with `-DFG_HYBRID`: `MPI_Init_thread(FUNNELED)` + OpenMP inside each rank.
* **Ensemble:** rank 0 master / ranks 1.. workers, static blocks vs dynamic task queue.

## 6. Technologies
C11 (GNU extensions), POSIX threads (winpthreads on Windows), OpenMP (libgomp), MPI (Microsoft MPI on Windows / any MPI such as OpenMPI or MPICH on Linux), GNU make, Python 3 + matplotlib + numpy + Pillow for plots/visualization only.

## 7. Installation
**Windows (the setup used for all results):**
```bash
winget install MSYS2.MSYS2 Microsoft.msmpi Microsoft.msmpisdk
# in an MSYS2 shell:  pacman -S mingw-w64-x86_64-gcc mingw-w64-x86_64-make mingw-w64-x86_64-python-matplotlib mingw-w64-x86_64-python-numpy
export PATH=/c/msys64/mingw64/bin:/c/msys64/usr/bin:$PATH
sh scripts/setup_msmpi_windows.sh        # creates third_party/msmpi/libmsmpi.a for MinGW
```
**Linux:** `sudo apt install build-essential openmpi-bin libopenmpi-dev python3-matplotlib python3-numpy` (the Makefile then uses `mpicc`/`mpiexec`; *not tested by me* - only Windows was available).

## 8. Build
```bash
mingw32-make all        # (Linux: make all)  builds everything into bin/
mingw32-make sequential | pthreads | openmp | mpi | hybrid | ensemble | micro | unittest
```

## 9. Run
Common options: `--size N --steps N --seed S --wind-speed V --wind-dir D --csv file --dump-dir dir --dump-every N --evac --no-skip --quiet`.
```bash
./bin/fg_seq.exe      --size 1024 --steps 200 --seed 42
./bin/fg_pthreads.exe --size 1024 --steps 200 --threads 4 --sched dynamic --chunk 8
OMP_NUM_THREADS=4 ./bin/fg_omp.exe --size 1024 --steps 200 --sched dynamic --chunk 8      # or --threads 4
mpiexec -n 4 ./bin/fg_mpi.exe    --size 1024 --steps 200 --balance dynamic --rebalance-every 10
mpiexec -n 2 ./bin/fg_hybrid.exe --size 1024 --steps 200 --threads 4 --balance dynamic    # 2 ranks x 4 threads
mpiexec -n 5 ./bin/fg_ensemble.exe --tasks 64 --size 256 --mode dynamic --out results/ensemble_prob   # 1 master + 4 workers
```
(On Windows `mpiexec` is `"C:/Program Files/Microsoft MPI/Bin/mpiexec.exe"`.) Every program prints one `RESULT ...` line with time and an FNV-1a checksum of the final grid; equal checksums mean identical simulations.

## 9b. Graphical user interface (enter parameters, then watch the simulation)
```bash
start_ui.bat                 # double-click on Windows, or:  python ui/server.py   (then open http://127.0.0.1:8765)
```
A local web page (Python standard library only, listens on 127.0.0.1) where you enter the grid size, steps, seed, wind speed/direction, the implementation (sequential / pthreads / OpenMP / MPI / hybrid), threads or ranks, scheduling or load-balancing mode, and press **Run**. The server launches the real C program from `bin/`, and the page plays the fire animation, shows the statistics chart, per-rank compute/idle timing for MPI, and the evacuation map. Other tabs: **Compare** (runs all implementations on your scenario and checks that every checksum is identical), **Emergency ensemble** (MPI master-worker, burn-probability map) and **System check** (tells you if Windows blocked a program).

## 9c. Environmental factors (wind, temperature, humidity, fuel) - added to the existing model
Any of these flags switches the environmental model on in **every** implementation (sequential, pthreads, OpenMP, MPI, hybrid, dynamic balancing); without them the original model runs unchanged (17646 / 126078 reference results still reproduced).
```bash
./bin/fg_omp.exe --size 400 --steps 150 --wind-kmh 35 --wind-from SW --temp 34 --rh 22 --fuel mixed --ign 50 38
mpiexec -n 4 ./bin/fg_mpi.exe --size 400 --steps 150 --wind-kmh 35 --wind-from SW --temp 34 --rh 22 --fuel grass --balance dynamic
./bin/fg_env.exe --size 256 --temp 30 --rh 25 --wind-kmh 40 --wind-from NE --dump-dir out   # prints EMC, damping, ignition probabilities; writes fuel/risk maps
```
Inputs and ranges: wind 0-100 km/h, direction N/NE/E/SE/S/SW/W/NW (the direction the wind blows **from**), temperature -10..50 degC, relative humidity 0..100 %, fuel `grass | shrub | forest | dense | mixed`, ignition location in % of the grid. Ignition probability per burning neighbour = `p_h * k_fuel * eta(moisture) * p_wind * w_distance * p_slope`; dead-fuel moisture comes from the Fosberg/Simard equilibrium-moisture regression of temperature and humidity. **Equations, assumptions, parameter table, references and limitations (what is verified and what is an assumption): [docs/environment_model.md](docs/environment_model.md).** It is a simplified CA, not Rothermel, and not validated against real fires.

Tests (`tests/test_env.c`, `tests/run_tests.sh` sections 3b/3c; last run: **439 passed, 0 failed** in the whole suite): high vs low wind, with vs against wind (all 8 compass directions), high vs low humidity, different temperatures, dry grass vs forest vs dense forest, mixed fuels and extreme cases (403 behaviour checks, 5 seeds averaged), plus 148 environmental-model comparisons proving every parallel implementation gives the **same checksum** as the sequential code on 4 weather/fuel configurations.

The UI (section 9b) exposes all of these inputs, a wind compass, temperature/humidity/moisture gauges, the vegetation map (click to place the ignition), a fire-risk heatmap, the live propagation, the final burned-area map and a fire-arrival-time map. If Python cannot start (Windows Smart App Control), `start_ui.bat` falls back to the PowerShell backend `ui/server.ps1` (same UI, same C programs).

**Known environment issue (Windows):** Smart App Control blocks freshly built unsigned `.exe`/`.pyd` files unpredictably ("Application Control policy has blocked this file"). Rebuilding (`mingw32-make <target>`) usually helps; the System-check tab shows which program is affected; the permanent fixes are signing the binaries or turning Smart App Control off (your decision), or using Linux/WSL.

## 10. Visualization (separate from timing)
```bash
./bin/fg_seq.exe --size 400 --steps 80 --seed 42 --quiet --dump-dir results/frames/run --dump-every 4 --evac
python visualization/render_frames.py anim  results/frames/run docs/img/fire_spread.gif
python visualization/render_frames.py sheet results/frames/run docs/img/fire_progression.png
python visualization/render_frames.py evac  results/frames/run/frame_99999.fgf docs/img/evacuation.png
python visualization/render_frames.py prob  results/ensemble_prob/frame_00000.fgf docs/img/ensemble_burn_probability.png
```
![progression](docs/img/fire_progression.png)
![evacuation](docs/img/evacuation.png)

## Screenshots
![simulation](docs/screenshots/01_simulation.png)
![maps](docs/screenshots/02_maps.png)
![compare](docs/screenshots/04_compare.png)

## 11. Tests
```bash
mingw32-make test        # = sh tests/run_tests.sh  (about 4 minutes)
```
Last run on this machine: **439 passed, 0 failed.** What is checked: state-transition, conservation and border invariants (`tests/test_core.c`); identical results to the **original repository** (17646 burned for 256^2/100 steps, 126078 for 1024^2/200 steps); for 6 grid/seed/wind configurations (16^2..257^2, odd sizes) the final checksum **and the per-step CSV** of pthreads (1-8 threads, static/dynamic), OpenMP (3 schedules), MPI (1-8 ranks, non-blocking/blocking halo, overlap on/off, dynamic balancing) and hybrid equal the sequential reference (47 configurations each); ensemble static == dynamic; error handling. Sanitizers (ASan/TSan/UBSan) are **not available** for MinGW; see `docs/methodology.md`.

## 12. Benchmarks
```bash
mingw32-make benchmark                    # == sh scripts/run_benchmarks.sh 3   (about 1 hour)
sh scripts/run_benchmarks.sh 5 mpi-pass   # re-run only MPI/hybrid/ensemble jobs (5 reps)
mingw32-make plots                        # figures in results/figures/, tables in results/summary.csv
```

## 13. Results (1024 x 1024, 200 steps, median of repetitions; full tables in `docs/performance_analysis.md`)
| implementation | 1 | 2 | 4 | 8 workers |
|---|---|---|---|---|
| optimized sequential | 2.17 s | | | |
| pthreads static strips | 1.04x | 1.29x | 1.44x | 1.60x |
| pthreads dynamic queue | 1.04x | 1.50x | 2.52x | **4.04x** |
| OpenMP dynamic | 1.00x | 1.36x | 2.43x | 3.46x |
| MPI static strips | 1.05x | 1.24x | 1.30x | 1.12x |
| MPI dynamic rebalancing | 1.04x | 1.29x | 2.13x | 1.51x |
| hybrid (2 ranks x 4 threads) | | | | 3.16x |

Speedup is against the *optimized* sequential code. Highlights: static contiguous decomposition suffers load imbalance 2.0-3.3 (the fire front is concentrated); dynamic balancing reduces MPI imbalance to 1.05 and its 4-rank time from 1.67 s to 1.02 s; the master-worker ensemble is 12 % faster dynamic than static at 7 workers; profiling the sequential kernel gave 2.1x-4.8x; false sharing costs 2.5x; an unsynchronized counter loses 57 % of updates. Limits: 4 physical cores, small grids are overhead-dominated (some MPI runs slower than sequential), 8-rank MPI is noisy.

![strong scaling](docs/img/02_strong_scaling_speedup.png)
![load balancing](docs/img/06_mpi_load_balancing.png)

## 14. Limitations
Synthetic terrain and a simplified CA (not a validated fire model); evacuation module is illustrative; one laptop (4C/8T, throttling) and MPI over shared memory only; 1-D row decomposition; no CUDA, checkpointing or parallel I/O; no sanitizer/TSan runs; no `fork()` comparison (Windows); Linux build untested; weak-scaling work per worker only approximately constant.

## 15. Future work
2-D decomposition; checkpoint/restart with MPI-IO; CUDA kernel (the original repo has one); run on a real cluster; TSan/ASan on Linux; real terrain (DEM/land cover) input; sparse "active-front" data structures.

## 16. Team contributions
| Member | Contribution (50% each) |
|---|---|
| M Saad Zia | Simulation core, sequential, pthreads, OpenMP, environmental model, core tests, shared-memory analysis |
| Aqsa Nazakat | MPI, hybrid, dynamic load balancing, ensemble, evacuation module, web UI and visualization |

## 17. References and attribution
* Starting point: <https://github.com/Vinnu124/WildFire-Simulation-IPC> (no license file upstream; adapted model/terrain/PRNG code is attributed in `NOTICE.md`; audit in `docs/audit_original_repo.md`). Do not publish this repository without the original authors' permission.
* Alexandridis, A. et al. (2008). A cellular automata model for forest fire spread prediction. *Applied Mathematics and Computation* 204(1), 191-201.
* MPI Forum, *MPI: A Message-Passing Interface Standard*; OpenMP Architecture Review Board, *OpenMP API*; Microsoft MPI documentation.
* Amdahl (1967); Gustafson (1988).
