# Likely instructor questions and technically correct answers

**Q1. How do you know your parallel versions are correct?**
The simulation is a pure function of (cell, step, config): terrain and random numbers are hashed from *global* coordinates, so no result depends on thread/rank or order. Every parallel run must equal the sequential one exactly. `tests/run_tests.sh` compares final checksums and the per-step burning/burned/unburned counts over 6 configurations x ~47 parallel setups, plus the original repository's published numbers. It is stronger than "looks similar".

**Q2. Isn't OpenMP distributed computing?**
No. OpenMP threads share one address space (shared-memory parallelism). MPI ranks have separate address spaces and must send data explicitly (distributed memory). Hybrid combines both.

**Q3. Why is the workload irregular, and why did static scheduling fail?**
Only burning cells and unburned cells next to fire do expensive work (random draw, `expf`, `atanf`). That is the moving fire front, a small part of the grid. A contiguous static partition gives the strip containing the front all the work: measured imbalance 2.05 (4 ranks) and 3.3 (8 threads). Dynamic scheduling/work queues or rebalancing equalize *work*.

**Q4. Why is `schedule(static,8)` fast in your tables but contiguous static slow?**
A chunk size makes `static` block-cyclic: rows are dealt round-robin in blocks of 8, which spreads the front over all threads. Plain `schedule(static)` gives each thread one contiguous block. (At 2048^2 contiguous static was 1.77 s vs dynamic 1.01 s.)

**Q5. What is a halo (ghost) row and why exchange it every step?**
A cell update needs its 8 neighbours. Cells in a rank's first/last row have neighbours owned by the adjacent rank, so each rank keeps one ghost row on each side holding a copy of the neighbour's edge row. Fire state changes every step, so it is refreshed every step. The immutable terrain is not exchanged (the original repo re-sent it every step - we found that in the audit).

**Q6. Can your MPI code deadlock?**
Not by design. Non-blocking `Irecv`/`Isend` + `Waitall` never waits on an unposted partner; the alternative `--halo sendrecv` uses `MPI_Sendrecv`, which is deadlock-free by construction. A plain "everyone `Send` then `Recv`" would deadlock for large messages, so it is not used. Tested with 1-8 ranks, odd sizes and ranks > rows (clean error).

**Q7. Why `MPI_Init_thread(FUNNELED)`?**
In the hybrid version OpenMP threads compute, but MPI is only called by the main thread outside parallel regions, which is exactly the FUNNELED guarantee. `MPI_THREAD_MULTIPLE` would be unnecessary overhead.

**Q8. Which MPI collectives do you use and why?**
`Allreduce` (global counts + same stop decision everywhere + round synchronization), `Allgatherv` (everyone needs every row's cost to compute identical new boundaries), `Alltoallv` (rows move between arbitrary rank pairs when boundaries shift), `Gatherv` (final grid to rank 0), `Barrier` (timing), `Gather/Reduce` (statistics). None is decorative.

**Q9. How does your dynamic load balancing work? Is it worth its cost?**
Every K steps each rank turns kernel counters (rows fully scanned, fire interactions) into a per-row cost, all ranks `Allgatherv` them, compute identical new strip boundaries (equal prefix-sum of cost), and migrate rows (state plus static terrain) with `Alltoallv`, only if the predicted bottleneck drops by > 5 %. It cut 4-rank time from 1.67 to 1.02 s and imbalance from 2.05 to 1.05. Its own overhead was 0.33 s until we shipped the terrain instead of regenerating it (-> 0.09 s). Too frequent (K=2) or too rare (K=50) rebalancing is worse than K~10-25.

**Q10. Why is MPI slower than OpenMP in your results?**
Threads share memory and the barrier is cheap; MPI adds an `Allreduce` every step, halo exchange and rebalancing, and 8 ranks oversubscribe 4 physical cores (waiting ranks compete with computing ones; results are noisy). Communication bandwidth is not the limit (ping-pong ~1 us latency); synchronization and imbalance are. On a real cluster the trade-offs differ.

**Q11. Explain speedup and efficiency from your numbers.**
`S = T_seq/T(p)`, `E = S/p`. pthreads dynamic at 1024^2: T_seq = 2.17 s, T(8) = 0.54 s -> S = 4.0, E = 0.50. E = 0.5 is expected on 4 physical cores (8 hardware threads).

**Q12. What does Amdahl's law say here?**
`S(p) = 1/(f + (1-f)/p)`. Fitting OpenMP-dynamic 1024^2 gives f ~ 0.19 -> max ~5.2x. The serial part per step is barrier, reduction, swap, thread bookkeeping; larger grids amortize it better (3.9x at 2048^2). The fit is crude because 8 threads share 4 cores.

**Q13. And Gustafson's law?**
If the problem grows with the machine, the serial fraction matters less. Our weak-scaling OpenMP run (~512^2 cells per worker) kept time nearly flat (efficiency 0.90). Caveat: with fixed steps the front (the expensive part) doesn't grow with area, so work per worker is only roughly constant. MPI weak scaling was worse (0.44).

**Q14. Why were some parallel runs slower than sequential?**
On 256^2 a step costs ~0.5 ms, similar to a barrier or an `Allreduce`; parallel overhead exceeds the saved compute (surface-to-volume effect). Reported, not hidden.

**Q15. What is false sharing and did you measure it?**
Different threads writing different variables in the same cache line make the line bounce between cores. `benchmarks/false_sharing.c`: unpadded counters 0.95 s vs padded 0.38 s (2.5x). FireGrid uses reductions / padded slots.

**Q16. What is a race condition? Show one.**
Two threads read-modify-write shared data without synchronization. `race_demo`: 4 threads x 5M increments gave 8.56M instead of 20M. Fix with mutex (2.5 s), atomic (0.95 s) or - best - private partials summed after join (0.001 s).

**Q17. Why a barrier per step in pthreads, and why only one?**
Step t+1 reads what all threads wrote in step t, so all must finish first. Per-thread stats are in double-buffered padded slots and each thread sums them itself after the barrier, so no second barrier or mutex is needed for the termination decision.

**Q18. How does master-worker differ from your domain decomposition?**
Domain decomposition is *data* parallelism on one big simulation (workers communicate every step). The ensemble is *task* parallelism: independent scenarios, no communication except task/result messages; the master hands out tasks on demand (dynamic) or in blocks (static). Dynamic was 12 % faster at 7 workers because scenario costs vary.

**Q19. What is Flynn's taxonomy classification of your code?**
Per core: SISD (with compiler SIMD possible). Pthreads/OpenMP/MPI/hybrid: MIMD (shared-memory MIMD vs distributed-memory MIMD).

**Q20. What did you NOT do?**
CUDA (no GPU here), checkpointing/parallel I/O, TSan/ASan (not available for MinGW), `fork()` vs thread timing (Windows), multi-node MPI, 2-D decomposition. The model is synthetic and not validated against real fires.

**Q21. What is original in your project versus the repository you started from?**
Kept (attributed): Alexandridis probability formulas, terrain generator, hash PRNG. New: block/halo abstraction, pthreads version, OpenMP scheduling study, MPI with local terrain generation and one-byte state, dynamic row migration, ensemble master-worker, evacuation module, exact-equivalence test suite, benchmark framework, visualization, the quiet-row optimization, and the audit that found the original's wrong "uniform workload" claim and per-step terrain halo re-send.

**Q22. Can you publish the repo?**
Not without the original authors' permission: the upstream repository has no license file (see `NOTICE.md`).
