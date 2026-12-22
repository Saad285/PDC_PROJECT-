# Technical report outline (suggested 8-12 pages)

1. **Abstract** - problem, approach (5 implementations + dynamic load balancing), headline results (4.0x pthreads dynamic on 8 threads; MPI imbalance 2.05 -> 1.05; sequential tuning 2.1-4.8x), main limitation (synthetic model, one 4-core laptop).
2. **Introduction** - wildfire planning needs many fast scenarios; contributions list.
3. **Background** - cellular automaton model (Alexandridis 2008); shared vs distributed memory; Flynn; Amdahl/Gustafson. (`docs/methodology.md` sections 1-2)
4. **Audit of the starting repository** - what was genuine, what was wrong (uniform-workload claim, per-step terrain halo re-send, rank-0 terrain scatter), what was missing. (`docs/audit_original_repo.md`)
5. **Design** - pure-function model and exact-equivalence principle; block/halo abstraction; pthreads, OpenMP, MPI, hybrid, load balancing, ensemble, evacuation. (`docs/architecture.md`)
6. **Experimental setup** - hardware, toolchain, timing methodology, repetitions, what is excluded from timing. (`docs/methodology.md` section 4, `docs/performance_analysis.md` header)
7. **Correctness evaluation** - test suite, 290 checks, original-repo cross-check, tools not available.
8. **Performance results** - kernel tuning; strong scaling; scheduling study; MPI communication and load balancing; hybrid; ensemble; weak scaling; Amdahl fit. (`docs/performance_analysis.md`, figures in `results/figures/`)
9. **Discussion** - why static decompositions fail; threads vs MPI on one node; why overlap did not help here; small-grid overhead; noise and oversubscription.
10. **Limitations and threats to validity** - synthetic terrain; laptop throttling; MPI over shared memory; 8-rank noise; weak-scaling assumption; no sanitizers; Linux untested.
11. **Future work** - 2-D decomposition, MPI-IO checkpointing, CUDA, cluster runs, TSan, real terrain.
12. **Conclusion**
13. **References** - see README section 17.
14. **Appendix** - build/run commands, file map, raw data files, team contribution table (names to be filled).
