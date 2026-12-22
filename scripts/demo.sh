#!/bin/sh
# FireGrid live demonstration: runs every implementation for real on a small grid, then renders the visuals.
# Usage (from an MSYS2/Git bash shell):  sh scripts/demo.sh
cd "$(dirname "$0")/.." || exit 1
export PATH=/c/msys64/mingw64/bin:/c/msys64/usr/bin:$PATH
EXE=""; [ -f bin/fg_seq.exe ] && EXE=".exe"
MPIEXEC="${MPIEXEC:-C:/Program Files/Microsoft MPI/Bin/mpiexec.exe}"
D=results/demo; rm -rf $D; mkdir -p $D docs/img
A="--size 512 --steps 150 --seed 42 --quiet"
hdr() { echo; echo "=================================================================="; echo "== $1"; echo "=================================================================="; }
show() { grep -E '^(RESULT|EVAC|WORKER)' | sed 's/ checksum=/\n      checksum=/; s/ threads=/\n      threads=/; s/ sched=/\n      sched=/' ; }

[ -f bin/fg_seq$EXE ] || { echo "building..."; mingw32-make all >/dev/null || exit 1; }

hdr "1. SEQUENTIAL reference (512x512, 150 steps)"
./bin/fg_seq$EXE $A | show
hdr "2. PTHREADS, 4 threads (dynamic work queue)"
if ./bin/fg_pthreads$EXE --help >/dev/null 2>&1; then
  ./bin/fg_pthreads$EXE $A --threads 4 --sched dynamic --chunk 8 | show
else
  echo "!! fg_pthreads$EXE could not be started on this machine (Windows Code Integrity / Smart App Control"
  echo "!! can block freshly built unsigned executables). Skipping this step; see README troubleshooting."
fi
for s in static dynamic guided; do
  hdr "3. OPENMP, 4 threads, schedule=$s"
  ./bin/fg_omp$EXE $A --threads 4 --sched $s --chunk 8 | show
done
hdr "4. MPI, 4 ranks (static strips, halo exchange)  -> note the imbalance"
"$MPIEXEC" -n 4 ./bin/fg_mpi$EXE $A --balance static | grep -E '^(RESULT|RANKSTAT)' | sed 's/ checksum=/\n      checksum=/; s/ threads=/\n      threads=/'
hdr "5. HYBRID MPI+OpenMP, 2 ranks x 2 threads"
"$MPIEXEC" -n 2 ./bin/fg_hybrid$EXE $A --threads 2 --balance dynamic | show
hdr "6. DYNAMIC LOAD BALANCING, 4 ranks (rows migrate between ranks)"
"$MPIEXEC" -n 4 ./bin/fg_mpi$EXE $A --balance dynamic --rebalance-every 10 | grep -E '^(RESULT|RANKSTAT)' | sed 's/ checksum=/\n      checksum=/; s/ threads=/\n      threads=/'
echo; echo ">>> all of the runs above must print the SAME checksum (identical simulation)."
hdr "7. EMERGENCY ENSEMBLE, master + 4 workers, 24 scenarios, dynamic vs static"
for m in dynamic static; do
  echo "--- mode=$m"; "$MPIEXEC" -n 5 ./bin/fg_ensemble$EXE --tasks 24 --size 192 --mode $m --out $D/ensemble_$m | show
done
hdr "8. VISUALIZATION: run with frame dump + evacuation analysis, then render"
./bin/fg_seq$EXE --size 400 --steps 80 --seed 42 --quiet --dump-dir $D/frames --dump-every 4 --evac | show
python visualization/render_frames.py anim  $D/frames docs/img/demo_fire_spread.gif
python visualization/render_frames.py sheet $D/frames docs/img/demo_fire_progression.png
python visualization/render_frames.py evac  $D/frames/frame_99999.fgf docs/img/demo_evacuation.png
python visualization/render_frames.py prob  $D/ensemble_dynamic/frame_00000.fgf docs/img/demo_ensemble_burn_probability.png
echo; echo "Generated: docs/img/demo_fire_spread.gif demo_fire_progression.png demo_evacuation.png demo_ensemble_burn_probability.png"
