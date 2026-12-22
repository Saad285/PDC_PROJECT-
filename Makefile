# FireGrid Makefile -- GNU make.  Works with MSYS2 mingw64 (use mingw32-make) and Linux.
#   make all | sequential | pthreads | openmp | mpi | hybrid | ensemble | micro | unittest | envtool
#   make test | benchmark | plots | clean
CC      ?= gcc
CFLAGS  := -O2 -std=gnu11 -Wall -Wextra -ffp-contract=off
COMMON  := src/common/fg.c src/common/fg_evac.c
BIN     := bin

ifeq ($(OS),Windows_NT)
  EXE      := .exe
  MPI_INC  := -Ithird_party/msmpi -Wno-stringop-overflow
  MPI_LIB  := -Lthird_party/msmpi -lmsmpi
  MPICC    := $(CC)
  MPIEXEC  ?= C:/Program Files/Microsoft MPI/Bin/mpiexec.exe
  PY       ?= python
else
  EXE      :=
  MPI_INC  :=
  MPI_LIB  :=
  MPICC    := mpicc
  MPIEXEC  ?= mpiexec
  PY       ?= python3
endif
export MPIEXEC

.PHONY: all sequential pthreads openmp mpi hybrid ensemble micro unittest envtool test benchmark plots clean dirs

all: sequential pthreads openmp mpi hybrid ensemble micro unittest envtool

dirs:
	@mkdir -p $(BIN) results

sequential: dirs $(BIN)/fg_seq$(EXE)
pthreads:   dirs $(BIN)/fg_pthreads$(EXE)
openmp:     dirs $(BIN)/fg_omp$(EXE)
mpi:        dirs $(BIN)/fg_mpi$(EXE)
hybrid:     dirs $(BIN)/fg_hybrid$(EXE)
ensemble:   dirs $(BIN)/fg_ensemble$(EXE)
unittest:   dirs $(BIN)/test_core$(EXE) $(BIN)/test_env$(EXE)
envtool:    dirs $(BIN)/fg_env$(EXE)
micro:      dirs $(BIN)/race_demo$(EXE) $(BIN)/false_sharing$(EXE) $(BIN)/mpi_pingpong$(EXE) $(BIN)/mpi_ring$(EXE)

HDR := src/common/fg.h

$(BIN)/fg_seq$(EXE): src/sequential/main_seq.c $(COMMON) $(HDR)
	$(CC) $(CFLAGS) $< $(COMMON) -o $@ -lm
$(BIN)/fg_pthreads$(EXE): src/pthreads/main_pthreads.c $(COMMON) $(HDR)
	$(CC) $(CFLAGS) -pthread $< $(COMMON) -o $@ -lm
$(BIN)/fg_omp$(EXE): src/openmp/main_omp.c $(COMMON) $(HDR)
	$(CC) $(CFLAGS) -fopenmp $< $(COMMON) -o $@ -lm
$(BIN)/fg_mpi$(EXE): src/mpi/main_mpi.c $(COMMON) $(HDR)
	$(MPICC) $(CFLAGS) $(MPI_INC) $< $(COMMON) -o $@ $(MPI_LIB) -lm
$(BIN)/fg_hybrid$(EXE): src/hybrid/main_hybrid.c src/mpi/main_mpi.c $(COMMON) $(HDR)
	$(MPICC) $(CFLAGS) -fopenmp $(MPI_INC) src/hybrid/main_hybrid.c $(COMMON) -o $@ $(MPI_LIB) -lm
$(BIN)/fg_ensemble$(EXE): src/mpi/main_ensemble.c $(COMMON) $(HDR)
	$(MPICC) $(CFLAGS) $(MPI_INC) $< $(COMMON) -o $@ $(MPI_LIB) -lm
$(BIN)/fg_env$(EXE): src/env/main_env.c $(COMMON) $(HDR)
	$(CC) $(CFLAGS) $< $(COMMON) -o $@ -lm
$(BIN)/test_core$(EXE): tests/test_core.c $(COMMON) $(HDR)
	$(CC) $(CFLAGS) $< $(COMMON) -o $@ -lm
$(BIN)/test_env$(EXE): tests/test_env.c $(COMMON) $(HDR)
	$(CC) $(CFLAGS) $< $(COMMON) -o $@ -lm
$(BIN)/race_demo$(EXE): benchmarks/race_demo.c src/common/fg.c $(HDR)
	$(CC) $(CFLAGS) -pthread $< src/common/fg.c -o $@ -lm
$(BIN)/false_sharing$(EXE): benchmarks/false_sharing.c src/common/fg.c $(HDR)
	$(CC) -O1 -std=gnu11 -fopenmp $< src/common/fg.c -o $@ -lm
$(BIN)/mpi_pingpong$(EXE): benchmarks/mpi_pingpong.c
	$(MPICC) $(CFLAGS) $(MPI_INC) $< -o $@ $(MPI_LIB)
$(BIN)/mpi_ring$(EXE): benchmarks/mpi_ring.c
	$(MPICC) $(CFLAGS) $(MPI_INC) $< -o $@ $(MPI_LIB)

test: all
	sh tests/run_tests.sh

benchmark: all
	sh scripts/run_benchmarks.sh

plots:
	$(PY) scripts/make_plots.py

clean:
	rm -rf $(BIN) results/tmp
