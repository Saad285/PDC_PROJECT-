# Attribution

FireGrid is a university coursework project that **starts from**
<https://github.com/Vinnu124/WildFire-Simulation-IPC> (authors: Vinnu124, Snehil Shah).

Adapted from that repository (re-implemented in a new data layout, but kept numerically identical so results can be
checked against the original's outputs, e.g. 17646 burned cells for 256x256 / 100 steps / seed 42):
* the Alexandridis et al. (2008) probability formulas and constants (`src/common/fg.c`: `fg_wind_init`, `fg_step_rows`),
* the procedural terrain generator (value-noise fBm, river, road, ignition disc) (`terrain_cell`),
* the hash-based stateless PRNG.

That repository contains **no license file**. Its code is therefore used here only as an attributed academic starting
point; do not republish FireGrid publicly without checking with the original authors. All parallel implementations, the
block/halo abstraction, dynamic load balancing, the ensemble master-worker, the evacuation module, tests, benchmarks and
documentation are new work for this course project.

Model reference: Alexandridis, A. et al. (2008), "A cellular automata model for forest fire spread prediction: the case of
the wildfire that swept through Spetses Island in 1990", Applied Mathematics and Computation 204(1), 191-201.

Microsoft MPI headers (`third_party/msmpi/mpi.h`) are copied locally from the user's MS-MPI SDK install by
`scripts/setup_msmpi_windows.sh` and are not part of the repository (see `.gitignore`).
