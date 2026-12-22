#!/bin/sh
# Reproducible benchmark driver.  Every number in results/*.csv comes from a real run of the binaries in bin/.
# Usage: sh scripts/run_benchmarks.sh [REPS] [quick|mpi-pass]   (default REPS=3; quick = smoke test; mpi-pass = re-run only the MPI/hybrid/ensemble jobs into results/benchmarks_mpi_pass2.csv)
# Reps are the OUTER loop, so slow thermal / background drift is spread over all configurations.
cd "$(dirname "$0")/.." || exit 1
REPS="${1:-3}"; MODE="$2"; QUICK=""; [ "$MODE" = quick ] && QUICK=1
EXE=""; [ -f bin/fg_seq.exe ] && EXE=".exe"
MPIEXEC="${MPIEXEC:-mpiexec}"
OUT=results; mkdir -p $OUT/raw
JOBS=$OUT/raw/jobs.txt; : > $JOBS
STEPS=200
SIZES="256 512 1024"; [ -n "$QUICK" ] && SIZES="256"
WORKERS="1 2 4 8"; [ -n "$QUICK" ] && WORKERS="1 2"

job() { printf '%s|%s|%s|%s|%s|%s\n' "$1" "$2" "$3" "$4" "$5" "$6" >> $JOBS; }   # suite|impl|variant|size|workers|cmd

for S in $SIZES; do
  A="--size $S --steps $STEPS --seed 42 --quiet"
  job strong seq naive    $S 1 "./bin/fg_seq$EXE $A --no-skip"
  job strong seq optimized $S 1 "./bin/fg_seq$EXE $A"
  for W in $WORKERS; do
    for sch in static dynamic; do job strong pthreads $sch $S $W "./bin/fg_pthreads$EXE $A --threads $W --sched $sch --chunk 8"; done
    for sch in static dynamic guided; do job strong openmp $sch $S $W "./bin/fg_omp$EXE $A --threads $W --sched $sch --chunk 8"; done
    for bal in static dynamic; do job strong mpi $bal $S $W "\"$MPIEXEC\" -n $W ./bin/fg_mpi$EXE $A --balance $bal --rebalance-every 10"; done
  done
  if [ -z "$QUICK" ]; then
    job strong hybrid 1x4 $S 4 "\"$MPIEXEC\" -n 1 ./bin/fg_hybrid$EXE $A --threads 4 --balance dynamic"
    job strong hybrid 2x2 $S 4 "\"$MPIEXEC\" -n 2 ./bin/fg_hybrid$EXE $A --threads 2 --balance dynamic"
    job strong hybrid 4x1 $S 4 "\"$MPIEXEC\" -n 4 ./bin/fg_hybrid$EXE $A --threads 1 --balance dynamic"
    job strong hybrid 2x4 $S 8 "\"$MPIEXEC\" -n 2 ./bin/fg_hybrid$EXE $A --threads 4 --balance dynamic"
    job strong hybrid 4x2 $S 8 "\"$MPIEXEC\" -n 4 ./bin/fg_hybrid$EXE $A --threads 2 --balance dynamic"
  fi
done
if [ -z "$QUICK" ]; then
  # bigger grid, fewer configurations
  A="--size 2048 --steps 120 --seed 42 --quiet"
  job big seq optimized 2048 1 "./bin/fg_seq$EXE $A"
  for W in 4 8; do
    job big openmp static  2048 $W "./bin/fg_omp$EXE $A --threads $W --sched static"
    job big openmp dynamic 2048 $W "./bin/fg_omp$EXE $A --threads $W --sched dynamic --chunk 8"
    job big mpi static  2048 $W "\"$MPIEXEC\" -n $W ./bin/fg_mpi$EXE $A --balance static"
    job big mpi dynamic 2048 $W "\"$MPIEXEC\" -n $W ./bin/fg_mpi$EXE $A --balance dynamic --rebalance-every 10"
  done
  # weak scaling: cells per worker constant (512^2 per worker), fixed number of steps
  for pair in "1 512" "2 724" "4 1024" "8 1448"; do set -- $pair
    A="--size $2 --steps 150 --seed 42 --quiet"
    job weak openmp dynamic $2 $1 "./bin/fg_omp$EXE $A --threads $1 --sched dynamic --chunk 8"
    job weak mpi dynamic $2 $1 "\"$MPIEXEC\" -n $1 ./bin/fg_mpi$EXE $A --balance dynamic --rebalance-every 10"
  done
  # OpenMP chunk size / scheduling-overhead study, 4 threads, 1024^2
  A="--size 1024 --steps $STEPS --seed 42 --quiet"
  for c in 1 4 16 64; do job chunk omp-dynamic c$c 1024 4 "./bin/fg_omp$EXE $A --threads 4 --sched dynamic --chunk $c"; done
  for c in 1 4 16 64; do job chunk omp-guided c$c 1024 4 "./bin/fg_omp$EXE $A --threads 4 --sched guided --chunk $c"; done
  job chunk omp-static default 1024 4 "./bin/fg_omp$EXE $A --threads 4 --sched static"
  # MPI communication variants, 4 ranks
  job halo mpi nb-overlap 1024 4 "\"$MPIEXEC\" -n 4 ./bin/fg_mpi$EXE $A --halo nb --overlap 1"
  job halo mpi nb-nooverlap 1024 4 "\"$MPIEXEC\" -n 4 ./bin/fg_mpi$EXE $A --halo nb --overlap 0"
  job halo mpi sendrecv 1024 4 "\"$MPIEXEC\" -n 4 ./bin/fg_mpi$EXE $A --halo sendrecv"
  # rebalancing period study
  job migrate mpi regen-terrain 1024 4 "\"$MPIEXEC\" -n 4 ./bin/fg_mpi$EXE $A --balance dynamic --rebalance-every 10 --migrate-static 0"
  job migrate mpi ship-terrain 1024 4 "\"$MPIEXEC\" -n 4 ./bin/fg_mpi$EXE $A --balance dynamic --rebalance-every 10 --migrate-static 1"
  for k in 2 5 10 25 50; do job period mpi K$k 1024 4 "\"$MPIEXEC\" -n 4 ./bin/fg_mpi$EXE $A --balance dynamic --rebalance-every $k"; done
fi

CSV=$OUT/benchmarks.csv
if [ "$MODE" = mpi-pass ]; then
  CSV=$OUT/benchmarks_mpi_pass2.csv
  grep -E '\|(mpi|hybrid)\|' $JOBS > $JOBS.f; mv $JOBS.f $JOBS
fi
echo "suite,impl,variant,size,steps_run,workers,rep,t_init,t_sim,imbalance,burned,checksum" > $CSV
getkv() { echo "$1" | tr ' ' '\n' | sed -n "s/^$2=//p" | head -1; }
r=1
while [ $r -le $REPS ]; do
  while IFS='|' read -r suite impl variant size workers cmd; do
    line=$(eval "$cmd" </dev/null | grep -E '^(RESULT|RANKSTAT)' )
    res=$(echo "$line" | grep '^RESULT')
    if [ -z "$res" ]; then echo "FAILED: $cmd" >&2; continue; fi
    imb=$(getkv "$res" imbalance); [ -z "$imb" ] && imb=1
    echo "$suite,$impl,$variant,$size,$(getkv "$res" steps),$workers,$r,$(getkv "$res" t_init),$(getkv "$res" t_sim),$imb,$(getkv "$res" burned),$(getkv "$res" checksum)" >> $CSV
    if [ $r -eq 1 ] && [ "$impl" = mpi ] && { [ "$suite" = strong ] || [ "$suite" = period ]; } && [ "$size" = 1024 ] ; then
        { echo "### $suite $impl $variant size=$size workers=$workers"; echo "$line"; } >> $OUT/raw/rankstats.txt
    fi
  done < $JOBS
  echo "repetition $r/$REPS done" >&2
  r=$((r+1))
done

if [ -z "$QUICK" ]; then
  ECSV=$OUT/ensemble.csv
  echo "mode,workers,tasks,size,rep,wall,imbalance,busy_max,busy_mean,checksum" > $ECSV
  r=1
  while [ $r -le $REPS ]; do
    for np in 2 3 5 8; do for mode in static dynamic; do
      res=$("$MPIEXEC" -n $np ./bin/fg_ensemble$EXE --tasks 64 --size 256 --mode $mode | grep '^RESULT')
      echo "$mode,$(getkv "$res" workers),64,256,$r,$(getkv "$res" wall),$(getkv "$res" imbalance),$(getkv "$res" busy_max),$(getkv "$res" busy_mean),$(getkv "$res" checksum)" >> $ECSV
    done; done
    r=$((r+1))
  done
  "$MPIEXEC" -n 5 ./bin/fg_ensemble$EXE --tasks 64 --size 256 --mode dynamic --out $OUT/ensemble_prob > $OUT/raw/ensemble_dynamic.txt
  "$MPIEXEC" -n 5 ./bin/fg_ensemble$EXE --tasks 64 --size 256 --mode static > $OUT/raw/ensemble_static.txt
  [ "$MODE" = mpi-pass ] && { echo "mpi-pass done"; exit 0; }
  { echo "# race_demo"; ./bin/race_demo$EXE; echo "# false_sharing"; ./bin/false_sharing$EXE;
    echo "# mpi_pingpong (2 ranks, same node, shared memory transport)"; "$MPIEXEC" -n 2 ./bin/mpi_pingpong$EXE;
    echo "# mpi_ring"; "$MPIEXEC" -n 4 ./bin/mpi_ring$EXE; "$MPIEXEC" -n 8 ./bin/mpi_ring$EXE; } > $OUT/micro.txt 2>&1
  for t in 1 2 4 8; do ./bin/fg_pthreads$EXE --size 64 --steps 1 --threads $t --quiet | sed -n 's/.*workers=\([0-9]*\).*create_us=\([0-9.]*\).*/threads=\1 create_us=\2/p'; done > $OUT/thread_create.txt
fi
{ echo "date: $(date)"; echo "host: $(uname -a)"; gcc --version | head -1; "$MPIEXEC" -help 2>&1 | head -1; } > $OUT/system.txt 2>&1
echo "benchmarks complete -> $OUT/"
