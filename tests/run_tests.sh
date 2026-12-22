#!/bin/sh
# FireGrid integration tests.  Every parallel implementation must reproduce the sequential
# reference bit-for-bit: same final-state checksum AND identical per-step CSV statistics.
# Usage: sh tests/run_tests.sh   (after `make all`)   -- MPIEXEC may be set in the environment.
cd "$(dirname "$0")/.." || exit 1
EXE=""; [ -f bin/fg_seq.exe ] && EXE=".exe"
MPIEXEC="${MPIEXEC:-mpiexec}"
T=results/tmp; mkdir -p $T
# Sequential reference.  On Windows, Smart App Control may refuse to start a freshly built unsigned fg_seq.exe;
# the reference is then fg_omp with 1 thread (same kernel, different driver) and the test says so.
SEQ="./bin/fg_seq$EXE"
if ! $SEQ --help >/dev/null 2>&1; then
    SEQ="./bin/fg_omp$EXE --threads 1 --sched static"
    echo "NOTE: fg_seq could not be started on this machine; reference = fg_omp --threads 1"
fi
pass=0; fail=0
ok()  { pass=$((pass+1)); }
bad() { fail=$((fail+1)); echo "  FAIL: $*"; }
cs()  { sed -n 's/.*checksum=\([0-9a-f]*\).*/\1/p' | head -1; }

echo "== 1. unit / invariant tests"
./bin/test_core$EXE >$T/core.log 2>&1 && ok || { bad "test_core"; cat $T/core.log; }
tail -1 $T/core.log

echo "== 2. cross-check against the ORIGINAL repository (its published reference results)"
r=$($SEQ --size 256 --steps 100 --seed 42 --quiet | sed -n 's/.*burned=\([0-9]*\).*/\1/p')
[ "$r" = 17646 ] && ok || bad "256x256/100 steps: burned=$r expected 17646"
r=$($SEQ --size 1024 --steps 200 --seed 42 --quiet | sed -n 's/.*burned=\([0-9]*\).*/\1/p')
[ "$r" = 126078 ] && ok || bad "1024x1024/200 steps: burned=$r expected 126078"
echo "  burned cells match original: 17646 (256^2,100) and 126078 (1024^2,200)"

echo "== 3. parallel == sequential (checksum + per-step CSV), many sizes / seeds / winds"
compare() {  # compare <label> <ref_csv> <ref_cs> <csv> <output>
    c=$(echo "$5" | cs)
    if [ "$c" = "$3" ] && cmp -s "$2" "$4"; then ok; else bad "$1 (checksum $c vs $3)"; fi
}
for cfgline in "16 60 1 8 135" "17 80 42 8 135" "33 100 42 0 0" "100 150 7 20 200" "257 120 42 8 135" "128 120 3 12 45"; do
    set -- $cfgline; M=$1; S=$2; SEED=$3; WS=$4; WD=$5
    A="--size $M --steps $S --seed $SEED --wind-speed $WS --wind-dir $WD --quiet"
    ref=$($SEQ $A --csv $T/ref.csv); rc=$(echo "$ref" | cs)
    n=0
    for t in 1 2 3 4 8; do
        for sch in "static" "dynamic --chunk 3"; do
            out=$(./bin/fg_pthreads$EXE $A --threads $t --sched $sch --csv $T/o.csv); compare "pthreads M=$M t=$t $sch" $T/ref.csv $rc $T/o.csv "$out"; n=$((n+1))
        done
    done
    for t in 1 3 4; do
        for sch in "static" "dynamic --chunk 2" "guided --chunk 1"; do
            out=$(./bin/fg_omp$EXE $A --threads $t --sched $sch --csv $T/o.csv); compare "openmp M=$M t=$t $sch" $T/ref.csv $rc $T/o.csv "$out"; n=$((n+1))
        done
    done
    for np in 1 2 3 4 5 8; do
        [ $np -gt $M ] && continue
        for opts in "" "--halo sendrecv" "--overlap 0" "--balance dynamic --rebalance-every 3"; do
            out=$("$MPIEXEC" -n $np ./bin/fg_mpi$EXE $A $opts --csv $T/o.csv | grep RESULT); compare "mpi M=$M np=$np $opts" $T/ref.csv $rc $T/o.csv "$out"; n=$((n+1))
        done
    done
    for cfg2 in "2 2" "3 2" "4 1"; do
        set -- $cfg2
        out=$("$MPIEXEC" -n $1 ./bin/fg_hybrid$EXE $A --threads $2 --balance dynamic --rebalance-every 3 --csv $T/o.csv | grep RESULT); compare "hybrid M=$M ranks=$1 thr=$2" $T/ref.csv $rc $T/o.csv "$out"; n=$((n+1))
    done
    out=$($SEQ $A --no-skip --csv $T/o.csv); compare "seq --no-skip M=$M" $T/ref.csv $rc $T/o.csv "$out"; n=$((n+1))
    echo "  M=$M steps=$S seed=$SEED wind=$WS/$WD : $n configurations compared"
done

echo "== 3b. ENVIRONMENTAL model: every implementation == the sequential driver (same checksum), 4 configurations"
./bin/test_env$EXE --refsums > $T/refsums.txt 2>&1
getref() { sed -n "s/^REFSUM $1 checksum=\([0-9a-f]*\).*/\1/p" $T/refsums.txt; }
envcmp() {  # envcmp <name> <expected checksum> <label> <output>
    c=$(echo "$4" | cs); if [ -n "$2" ] && [ "$c" = "$2" ]; then ok; else bad "env $1 $3 (checksum $c vs $2)"; fi
}
envn=0
while read -r name flags; do
    [ -z "$name" ] && continue
    ref=$(getref $name)
    [ -z "$ref" ] && { bad "no reference checksum for $name"; continue; }
    out=$($SEQ $flags --quiet);                                  envcmp $name $ref "sequential driver" "$out"; envn=$((envn+1))
    for t in 1 2 3 4 8; do for sch in "static" "dynamic --chunk 3"; do
        out=$(./bin/fg_pthreads$EXE $flags --quiet --threads $t --sched $sch); envcmp $name $ref "pthreads t=$t $sch" "$out"; envn=$((envn+1))
    done; done
    for t in 1 3 4; do for sch in "static" "dynamic --chunk 2" "guided --chunk 1"; do
        out=$(./bin/fg_omp$EXE $flags --quiet --threads $t --sched $sch); envcmp $name $ref "openmp t=$t $sch" "$out"; envn=$((envn+1))
    done; done
    for np in 1 2 3 5 8; do for opts in "" "--halo sendrecv" "--balance dynamic --rebalance-every 3"; do
        out=$("$MPIEXEC" -n $np ./bin/fg_mpi$EXE $flags --quiet $opts </dev/null | grep RESULT); envcmp $name $ref "mpi np=$np $opts" "$out"; envn=$((envn+1))
    done; done
    for cfg2 in "2 2" "3 2"; do set -- $cfg2
        out=$("$MPIEXEC" -n $1 ./bin/fg_hybrid$EXE $flags --quiet --threads $2 --balance dynamic --rebalance-every 3 </dev/null | grep RESULT); envcmp $name $ref "hybrid ranks=$1 thr=$2" "$out"; envn=$((envn+1))
    done
    echo "  $name: compared (flags: $flags)"
done <<'ENVCFG'
E1 --size 128 --steps 100 --seed 7 --fuel mixed --temp 32 --rh 25 --wind-kmh 35 --wind-from SE
E2 --size 100 --steps 120 --seed 3 --fuel grass --temp 40 --rh 10 --wind-kmh 50 --wind-from W --ign 60 33
E3 --size 129 --steps 90 --seed 11 --fuel dense --temp 5 --rh 70 --wind-kmh 5 --wind-from N
E4 --size 96 --steps 100 --seed 5 --fuel shrub --temp 25 --rh 40 --wind-kmh 20 --wind-from NE --wind-model alexandridis
ENVCFG
echo "  $envn environmental-model comparisons"
echo "== 3c. environmental behaviour tests (high/low wind, with/against wind, humidity, temperature, fuels)"
./bin/test_env$EXE > results/env_test_output.txt 2>&1 && ok || { bad "test_env"; tail -20 results/env_test_output.txt; }
tail -2 results/env_test_output.txt

echo "== 4. ensemble master-worker: static and dynamic scheduling give identical aggregates"
a=$("$MPIEXEC" -n 4 ./bin/fg_ensemble$EXE --tasks 12 --size 96 --mode static | grep RESULT | cs)
b=$("$MPIEXEC" -n 4 ./bin/fg_ensemble$EXE --tasks 12 --size 96 --mode dynamic | grep RESULT | cs)
c=$("$MPIEXEC" -n 2 ./bin/fg_ensemble$EXE --tasks 12 --size 96 --mode dynamic | grep RESULT | cs)
[ -n "$a" ] && [ "$a" = "$b" ] && [ "$a" = "$c" ] && ok || bad "ensemble checksums differ: $a $b $c"

echo "== 5. error handling"
"$MPIEXEC" -n 20 ./bin/fg_mpi$EXE --size 16 --steps 5 --quiet >$T/e.log 2>&1 && bad "more ranks than rows should fail" || ok
$SEQ --bogus >$T/e.log 2>&1 && bad "unknown option should fail" || ok
$SEQ --size 4 --steps 3 --quiet | grep -q "size=16" && ok || bad "size clamp"

echo "== 6. evacuation analysis runs in every implementation and agrees"
e1=$($SEQ --size 200 --steps 80 --quiet --evac | grep EVAC)
e2=$(./bin/fg_omp$EXE --threads 3 --size 200 --steps 80 --quiet --evac | grep EVAC)
e3=$("$MPIEXEC" -n 3 ./bin/fg_mpi$EXE --size 200 --steps 80 --quiet --evac | grep EVAC)
[ -n "$e1" ] && [ "$e1" = "$e2" ] && [ "$e1" = "$e3" ] && ok || bad "EVAC reports differ"

echo
echo "TESTS: $pass passed, $fail failed"
[ $fail -eq 0 ]
