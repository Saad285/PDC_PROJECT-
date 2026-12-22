# FireGrid architecture

## 1. Hardware used for all measurements (Week 2 inventory)
| Item | Value (queried from the OS) |
|---|---|
| Machine | HP EliteBook 840 G5 laptop (thermally limited; timings fluctuate, so every figure uses repeated runs) |
| CPU | Intel Core i5-8350U, 1 socket, **4 cores / 8 hardware threads** (hyper-threading), 1.7 GHz base, 1.9 GHz reported max |
| Cache | 1 MB L2 total (256 KB/core), 6 MB shared L3 |
| Memory | 16 GB DDR4-2400, single UMA node (so NUMA is *not* a factor on this machine) |
| GPU | none usable for CUDA |
| OS / toolchain | Windows 11, MSYS2 mingw64 gcc 16.2 (`-O2`), winpthreads, libgomp, Microsoft MPI (shared-memory transport) |

Consequences: the maximum speedup is bounded by 4 physical cores (~4-5x with SMT help); "8 workers" means 8 hardware threads sharing 4 cores; MPI "nodes" are processes on the same machine, so MPI messages travel through shared memory, not a network (see ping-pong results).

**Flynn's taxonomy.** One process executing one cell update is SISD. The compiler may use SIMD (SSE2) inside the cell loops. The multi-threaded and multi-process versions are **MIMD**: every thread/rank runs its own instruction stream on its own rows. Pthreads/OpenMP = *shared-memory* MIMD; MPI = *distributed-memory* MIMD; hybrid = MPI between address spaces, threads inside each.

## 2. Components
```mermaid
flowchart TB
  subgraph core["src/common  (shared, strict C)"]
    FG["fg.c / fg.h<br/>model kernel fg_step_rows()<br/>terrain, PRNG, CSV, frames"]
    EV["fg_evac.c<br/>population, hazard zone,<br/>shelters, BFS routes"]
  end
  SEQ["sequential<br/>fg_seq (reference)"] --> FG
  PT["pthreads<br/>persistent threads + barrier<br/>static strips | atomic work queue"] --> FG
  OMP["openmp<br/>omp for schedule(runtime)<br/>reduction"] --> FG
  MPI["mpi / hybrid<br/>row strips + halo exchange<br/>dynamic row migration<br/>(+ OpenMP inside rank)"] --> FG
  ENS["mpi ensemble<br/>master-worker task farm"] --> FG
  ENS --> EV
  SEQ & PT & OMP & MPI --> EV
  FG -- "FGF1 frames" --> VIZ["visualization/render_frames.py<br/>(separate from timing)"]
  BENCH["scripts/run_benchmarks.sh<br/>scripts/make_plots.py"] -.drives.-> SEQ & PT & OMP & MPI & ENS
  TEST["tests/run_tests.sh<br/>test_core.c"] -.checks bit-exact equality.-> SEQ & PT & OMP & MPI
```
The key abstraction is the **block**: a strip of `nrows` consecutive rows plus one ghost row above and below. One kernel function `fg_step_rows(block, cur, next, l0, l1, step, ...)` updates any row range of any block. Sequential, pthreads and OpenMP use a single block covering the whole grid; MPI gives each rank its own block. Because the kernel and the PRNG depend only on **global** coordinates, a cell gets the same random numbers whoever computes it, which is why all versions are bit-identical (and the tests verify this on 290 configurations).

## 3. Parallelization strategy
```
Sequential          one thread, rows 1..M-2, double buffer cur -> next, swap

Pthreads / OpenMP   (shared memory: ONE copy of the grid, many workers)
   cur (read-only in a step)         next (each worker writes only its own rows)
   +--------------------+            +--------------------+
   | rows of worker 0   |  ------->  | rows of worker 0   |
   | rows of worker 1   |  ------->  | rows of worker 1   |   one barrier per step
   | ...                |            | ...                |   (then swap pointers)
   static strips   OR   chunks of rows pulled from a shared atomic counter (dynamic)

MPI                 (distributed memory: each rank has ITS OWN strip, nothing is shared)
   rank 0  [ ghost | rows ........ | ghost ]
   rank 1  [ ghost | rows ........ | ghost ]      <- halo exchange of one row each way per step
   rank 2  [ ghost | rows ........ | ghost ]
   rank 3  [ ghost | rows ........ | ghost ]

Hybrid              MPI strips between processes, `omp parallel for` over the rows of the strip
```
Why row strips: a 1-D decomposition is the simplest correct domain decomposition for a 3x3-neighbourhood stencil; communication per rank is 2 rows (2M bytes) independent of the number of ranks. A 2-D block decomposition would reduce the communication/computation ratio for very many ranks but needs corner exchanges and more complex migration; with <= 8 ranks the 1-D version is adequate.

## 4. MPI communication (one simulation round)
```mermaid
sequenceDiagram
  participant R0 as rank r-1
  participant R1 as rank r
  participant R2 as rank r+1
  Note over R1: step t begins, cur[] valid for owned rows
  R1->>R0: Isend first owned row (tag 10)
  R1->>R2: Isend last owned row (tag 11)
  R0->>R1: Isend its last row (tag 11) -> ghost above
  R2->>R1: Isend its first row (tag 10) -> ghost below
  Note over R1: Irecv x2 posted first, then compute INTERIOR rows (no ghost needed)
  R1->>R1: MPI_Waitall(4)
  Note over R1: compute the 2 EDGE rows (need ghosts)
  R1->>R1: MPI_Allreduce(burning, burned, unburned)  = global stats, termination test, round barrier
  Note over R1: every K steps (dynamic mode): MPI_Allgatherv(row costs), identical new bounds on all ranks, MPI_Alltoallv(row migration)
```
Collectives used and why: `MPI_Allreduce` (global statistics + a consistent stop decision on every rank), `MPI_Allgatherv` (every rank needs every row's cost to compute the same new partition), `MPI_Alltoallv` (rows move between arbitrary pairs of ranks when boundaries shift), `MPI_Gatherv` (reassemble the final grid on rank 0), `MPI_Barrier` (start/stop of timed region), `MPI_Gather`/`MPI_Reduce` (per-rank statistics). `MPI_Sendrecv` (`--halo sendrecv`) is the blocking, deadlock-free alternative. A naive "everybody `MPI_Send` first, then `MPI_Recv`" would deadlock for large messages, which is why it is not used.

**Master-worker ensemble** (`fg_ensemble`): rank 0 only hands out scenario ids with `MPI_Send` and collects results with `MPI_Recv(MPI_ANY_SOURCE)`; workers loop receive-task / compute / send-result. *Dynamic*: one task per request. *Static*: contiguous blocks assigned up front.

## 5. Dynamic load balancing design
Cost model per row (units of one "quiet" row): `1 + scan_w * scanned_steps/K + heavy * interactions/K` (defaults `scan_w=20`, `heavy=0.1`, from the observed ~20x cost of a fully scanned row versus a quiet row). Work counters are collected by the kernel at almost no cost. Every K steps (default 20) all ranks `Allgatherv` their row costs, compute **identical** new boundaries by equalizing the prefix sum of cost, and migrate only if the predicted bottleneck drops by more than 5 %. Rows that stay on a rank keep their static terrain layers; only newly acquired rows are regenerated (terrain is a pure function of the coordinates). Correctness is unaffected because results do not depend on who computes a row.

## 6. Emergency-response extension (secondary)
`fg_evac.c` adds a deterministic synthetic population (6 Gaussian "towns" derived from the seed), 4 shelters, a hazard zone (unburned cells within R = 10 cells = 300 m of a burning cell) and shortest 8-neighbour BFS evacuation routes that never cross a burning cell. Outputs: people inside the fire perimeter, people at risk, unreachable people, mean/max route length. It is an illustrative planning aid on synthetic data, **not** a validated evacuation model.
