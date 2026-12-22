#!/bin/sh
# Builds a MinGW-compatible import library for Microsoft MPI (MS-MPI) so that gcc can link MPI
# programs on Windows.  Prerequisites: MSYS2 mingw64 gcc (objdump, dlltool) + MS-MPI runtime and SDK
#   winget install Microsoft.msmpi Microsoft.msmpisdk
# Output: third_party/msmpi/{mpi.h,mpifptr.h,libmsmpi.a}
set -e
SDK="/c/Program Files (x86)/Microsoft SDKs/MPI"
OUT="$(dirname "$0")/../third_party/msmpi"
mkdir -p "$OUT"
cp "$SDK/Include/mpi.h" "$SDK/Include/x64/mpifptr.h" "$OUT/"
( echo "LIBRARY msmpi.dll"; echo EXPORTS
  objdump -p /c/Windows/System32/msmpi.dll | awk '/Ordinal   Hint Name/{f=1;next} f && $NF ~ /^[A-Za-z_]/ && $(NF-1) ~ /^[0-9a-f]+$/ {print $NF}' ) > "$OUT/msmpi.def"
dlltool -d "$OUT/msmpi.def" -l "$OUT/libmsmpi.a" -D msmpi.dll
echo "created $OUT/libmsmpi.a"
