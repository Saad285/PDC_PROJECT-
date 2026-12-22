# Performance analysis

All numbers below are **measured** on one laptop (Intel i5-8350U, 4 cores / 8 hardware threads, 16 GB, Windows 11, gcc 16.2 `-O2`, MS-MPI shared-memory transport). Raw data: `results/benchmarks_pass1.csv` (all implementations, 3 repetitions), `results/benchmarks_mpi_pass2.csv` (MPI/hybrid/ensemble re-run on a quiet machine after an optimisation, 5 repetitions), `results/benchmarks_merged.csv` (what the figures use), `results/summary.csv`, `results/ensemble.csv`, `results/micro.txt`. Each cell of every table is the **median** of the repetitions; error bars in the figures are min-max. Time = `t_sim` (time-step loop only), 200 steps, seed 42, wind 8 m/s from 135 degrees. Every implementation produced the *same checksum* in every run (`make_plots.py` checks this), so all columns do identical work.

Caveats that apply to everything: (1) a laptop CPU with thermal throttling - single runs vary by +-10-20 %; (2) only 4 physical cores, so "8 workers" are 8 hardware threads sharing 4 cores and **the ideal speedup is not 8**; (3) MPI ranks live on one machine, so MPI never crosses a real network here.

Speedup `S(p) = T_seq / T(p)` where `T_seq` is the optimized sequential code on the same grid (0.25 s, 0.64 s, 2.17 s for 256^2, 512^2, 1024^2). Efficiency `E = S/p`.

## 1. Profiling and tuning of the sequential kernel (Week 15)
`results/figures/01_kernel_optimization.png`

| grid | naive full scan (original algorithm) | skip quiet rows | gain |
|---|---|---|---|
| 256^2 | 0.52 s | 0.25 s | 2.1x |
| 512^2 | 2.65 s | 0.64 s | 4.1x |
| 1024^2 | 10.4 s | 2.17 s | 4.8x |

Bottleneck: the naive kernel examines the 8 neighbours of *every* unburned cell although fire exists only near the front. Skipping rows with no burning cell within +-1 row (a `memchr` over 3 rows) is bit-identical (tested) and the gain grows with grid size because the quiet area grows quadratically while the front grows linearly. **All speedups below are against this already-optimized baseline**, so they are harder to obtain than against the naive code.

## 2. Strong scaling, 1024 x 1024 (`02_strong_scaling_speedup.png`, `03_efficiency.png`)

| implementation | p=1 | p=2 | p=4 | p=8 |
|---|---|---|---|---|
| pthreads, static strips | 2.09 s (S 1.04) | 1.68 (1.29) | 1.51 (1.44) | 1.36 (1.60) |
| **pthreads, dynamic queue** | 2.09 (1.04) | 1.44 (1.50) | 0.86 (2.52) | **0.54 (4.04)** |
| OpenMP static,8 (block-cyclic) | 2.47 (0.88) | 1.74 (1.25) | 0.97 (2.24) | 0.71 (3.03) |
| OpenMP dynamic,8 | 2.18 (1.00) | 1.59 (1.36) | 0.89 (2.43) | 0.63 (3.46) |
| OpenMP guided,8 | 2.42 (0.90) | 1.72 (1.26) | 1.41 (1.54) | 0.95 (2.28) |
| MPI, static strips | 2.06 (1.05) | 1.75 (1.24) | 1.67 (1.30) | 1.93 (1.12) |
| **MPI, dynamic rebalancing** | 2.08 (1.04) | 1.68 (1.29) | **1.02 (2.13)** | 1.44 (1.51) |
| hybrid (ranks x threads) | | | 1x4: 0.96 (2.26), 2x2: 1.00 (2.17), 4x1: 1.09 (1.98) | 2x4: **0.69 (3.16)**, 4x2: 0.76 (2.84) |

Reading the table honestly:
* Best result: pthreads with a dynamic work queue, **4.0x on 8 threads (E = 0.50)**. On 4 physical cores E = 0.50 at p=8 is the realistic ceiling, since SMT adds roughly 20-40 % for this kind of code, not 100 %.
* **Contiguous static strips scale badly** (pthreads static: 1.6x at p=8; imbalance 3.3 = the slowest thread works 3.3x more than the average). Because the fire occupies a minority of the rows, most strips finish early and idle at the barrier. This *refutes* the original repository's claim that the workload is uniform.
* OpenMP `static,8` looks good only because a chunk size turns it into a **block-cyclic** (interleaved) schedule, which spreads the front over all threads - an accidental form of load balancing. Plain `schedule(static)` (contiguous) at 2048^2: 1.77 s vs 1.01 s for dynamic on 4 threads (see section 5).
* Guided is the slowest OpenMP schedule here (0.95 s vs 0.63 s at 8 threads). Its per-thread busy time is balanced (imbalance 1.08), so the loss is not explained by imbalance; I did not isolate the cause (candidate: more scheduler synchronization per step). Reported as measured, not explained.
* MPI static decomposition has the same imbalance problem (2.05 at 4 ranks, 3.28 at 8 ranks) and gets almost no speedup. **Dynamic rebalancing brings the imbalance to 1.05 / 1.10 and the 4-rank time from 1.67 s to 1.02 s** (see section 4).
* MPI is below the threaded versions (2.1x vs 2.5x at 4 workers). Communication is small (see section 4) but each step ends in an `MPI_Allreduce`, a strict synchronization point, and the rebalancing itself costs time. At 8 ranks the 8 processes oversubscribe 4 physical cores and MS-MPI's waiting ranks compete with computing ones; the run-to-run spread is large (see error bars), e.g. in the first pass the same 256^2 / 8-rank case took 3.0 s, 2.1 s and 0.9 s in successive repetitions and 0.41 s when run alone on an idle machine. That is why MPI/hybrid were re-measured in a quiet-machine pass with 5 repetitions; **p=8 MPI numbers remain the least reliable in this report.**
* Hybrid 2 ranks x 4 threads is the best MPI-based configuration (3.16x, E = 0.40) - fewer ranks means fewer synchronizing `Allreduce` participants and no oversubscribed MPI progress engines while threads supply the extra parallelism. Hybrid 1x4 (a single rank with 4 threads) beats 4x1 pure MPI, i.e. threads are cheaper than processes here.

### Small grids
For 256^2 the best speedup is 3.05x (pthreads dynamic, p=8) and several MPI configurations are *slower than sequential* (e.g. MPI dynamic, 8 ranks: S = 0.44). Each step performs only ~0.5 ms of work, comparable to a barrier / `Allreduce` / halo exchange (~0.1-1 ms), so parallel overhead dominates: a textbook case of the surface-to-volume effect and of Amdahl's law with a per-step serial component.

## 3. Amdahl's and Gustafson's laws (`04_amdahl.png`, `08_weak_scaling.png`)
* **Amdahl.** Fitting `S(p) = 1 / (f + (1-f)/p)` to the OpenMP-dynamic 1024^2 speedups relative to 1 thread gives a serial fraction **f = 0.19**, an asymptotic limit 1/f = 5.2. The fit is crude (8 threads share 4 cores, so the model is mis-specified), but it is plausible: per step there is a barrier, a reduction, buffer swap and the thread-0 bookkeeping, and `t_init` (terrain generation) is parallelized but the allocation/first-touch is not. Larger grids have a smaller serial share per cell: at 2048^2 OpenMP dynamic reaches S = 3.9 on 8 threads (2.60 s -> 0.67 s) versus 3.5 at 1024^2 and 1.7 at 256^2.
* **Gustafson (weak scaling).** Work per worker was kept at ~512^2 cells (512, 724, 1024, 1448 for p = 1, 2, 4, 8). OpenMP-dynamic time stayed 0.52-0.59 s: weak-scaling efficiency `T(1)/T(8)` = 0.90, scaled speedup `p E` = 7.2 on 8 threads. **This must not be over-interpreted**: with a fixed number of steps the burning front (which carries the expensive work) does not grow with the grid area, so total work grows slower than the cell count and the "constant work per worker" assumption only holds roughly. MPI weak scaling is worse (0.45 s -> 1.02 s at p = 8, efficiency 0.44) for the reasons already given (oversubscription, synchronization, rebalancing). Gustafson's law says that if the problem grows with p the serial fraction matters less; the OpenMP result is consistent with that, the MPI result shows that communication/synchronization overhead can still dominate.

## 4. MPI: communication overhead and dynamic load balancing (`06_mpi_load_balancing.png`, `10_*.png`, `09_mpi_pingpong.png`)
* **Ping-pong** (2 ranks, shared-memory transport): ~0.9-1.1 us one-way latency for messages up to 1 KB, ~3 GB/s peak bandwidth for >= 256 KB. A halo row of a 1024^2 grid is 1 KB, so a halo exchange costs on the order of microseconds. The ring test gives 1.9 us/hop (4 ranks) and 3.2 us/hop (8 ranks). Modeled as `T(n) = alpha + n/B` with alpha ~ 1 us this predicts negligible halo cost; the measured `halo_wait` per rank is indeed ~0.002 s over 200 steps. **The visible overhead is not bandwidth, it is synchronization**: `allreduce` time (0.1-0.17 s per rank in the balanced runs) is mainly *waiting for the slowest rank*, i.e. residual imbalance.
* **Static vs dynamic decomposition, 1024^2, 4 ranks:** per-rank compute time with static strips was 0.08 / 1.29 / 1.68 / 0.08 s (ranks 0 and 3 own no fire and idle ~1.6 s each; imbalance 2.07). With dynamic rebalancing every 10 steps all four ranks compute for ~0.68 s and idle < 0.06 s (imbalance 1.05). Total `t_sim` 1.67 s -> 1.02 s. The strips become very uneven in *rows* (433 / 105 / 105 / 381 rows) because the cost is concentrated at the front: this is the point of balancing work instead of rows.
* **Cost of balancing.** Migrating rows requires moving state *and* the immutable terrain layers. A first version regenerated the terrain of acquired rows (noise evaluation, ~0.2 us/cell) and spent ~0.33 s of 1.27 s in rebalancing; shipping the static layers with `MPI_Alltoallv` instead cut `t_sim` from **1.27 s to 1.02 s** (`--migrate-static 0|1`, suite `migrate`). The rebalancing period matters (suite `period`, 4 ranks): K = 2, 5, 10, 25, 50 gave 1.02, 1.03, 1.00, 0.90, 1.13 s - frequent rebalancing wastes time, rare rebalancing lets imbalance return (K = 50: 1.13 s). The optimum lies between K = 10 and 25 on this workload; differences of < 10 % are within noise.
* **Halo variants** (4 ranks, static strips): non-blocking with overlap 1.64 s, without overlap 1.64 s, blocking `MPI_Sendrecv` 1.67 s. There is **no measurable benefit of communication/computation overlap here**, because the messages take microseconds and MS-MPI only progresses communication inside MPI calls. The overlap design would matter on a real network; I do not claim it helps on this machine.
* **Master-worker ensemble** (64 scenarios, 256^2, workers = ranks - 1; `11_ensemble_master_worker.png`). Median wall time static / dynamic: 1 worker 13.56 / 12.61 s; 2 workers 7.32 / 7.35 s; 4 workers 4.51 / 4.48 s; 7 workers **3.07 / 2.70 s**. Imbalance (max/mean busy) at 7 workers: 1.107 static vs 1.045 dynamic. So dynamic scheduling is ~12 % faster at 7 workers because task costs differ (forecast horizon 100-600 steps, wind 3-20 m/s); with few workers and 64 tasks the law of large numbers evens things out, hence no difference at 2-4 workers. Dynamic costs one request/response per task, negligible here (each task takes ~0.2 s). Static and dynamic return bit-identical aggregates (tested). Speedup beyond 4 workers is limited by the 4 physical cores.

## 5. OpenMP scheduling study (`05_openmp_scheduling.png`)
1024^2, 4 threads (median): static (contiguous) 1.51 s; dynamic chunk 1 / 4 / 16 / 64 rows: 0.85 / 0.84 / 0.87 / 1.04 s; guided chunk 1 / 64: 1.41 / 1.45 s. **Why:** the work per row is highly uneven (a few rows contain the front). Contiguous static puts the whole front into one thread's strip; dynamic hands out small chunks to whichever thread is free. Chunk 64 is too coarse (a chunk of 64 rows can still contain the whole front), chunk 1-16 are all fine; scheduling overhead (one atomic per chunk) is not visible at chunk >= 1 because a row costs microseconds-to-milliseconds. At 2048^2 contiguous-static / dynamic: 1.77 s / 1.01 s (4 threads), 1.67 s / 0.67 s (8 threads).

**False sharing** (`benchmarks/false_sharing.c`, 4 threads, 1e8 increments each, measured): counters in one cache line 0.95 s vs 64 bytes apart 0.38 s = **2.5x slower**. FireGrid avoids the problem by using `reduction` clauses (OpenMP) and cache-line-padded per-thread slots (pthreads).

## 6. Threads vs processes, races, synchronization
* **Thread creation** (measured, pthreads driver): creating T threads took about 164 / 290 / 590 / 1030 us for T = 1 / 2 / 4 / 8 (~130 us per thread). It is paid once per run because workers are persistent; creating threads every time step would cost more than the whole step for small grids. `fork()` does not exist on Windows, so a process-vs-thread creation comparison was **not** measured (MPI process start is outside the timed region).
* **Race condition demo** (`benchmarks/race_demo.c`, 4 threads x 5,000,000 increments): unsynchronized `volatile long` ended at 8.56 M instead of 20 M (57 % of updates lost); mutex 2.46 s; C11 atomic 0.95 s; per-thread partial sums 0.001 s - all three correct versions give exactly 20 M. Lesson used in FireGrid: no shared counters; per-thread partials plus a barrier.
* TSan could not be run (see methodology); correctness evidence is the bit-exact equivalence suite.

## 7. Summary of conclusions
1. The workload is *irregular by nature* (work concentrated at a moving front); balancing work, not rows, is what makes parallel versions scale.
2. Best shared-memory result: 4.0x on 8 threads (1024^2, pthreads dynamic); best MPI-based: 3.2x (hybrid 2x4); pure MPI with dynamic rebalancing 2.1x at 4 ranks (static: 1.3x).
3. Speedups are modest in absolute terms because the baseline was optimized first, the machine has 4 physical cores, and small steps are dominated by synchronization.
4. On this machine communication *bandwidth* is irrelevant; synchronization and load balance are what limit MPI.
5. Not done / not measured: CUDA, parallel I/O and checkpointing, 2-D decomposition, multi-node MPI, NUMA effects (single UMA node), TSan/ASan, process-vs-thread creation via `fork`.
