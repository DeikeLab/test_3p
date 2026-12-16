#!/bin/bash
# Compile a Basilisk case in this folder.
#   ./compile.sh [file.c] [serial|omp|mpi] [extra qcc flags, e.g. -DTEND=7]
# Defaults: wave_threephase.c, omp. The executable is named after
# the source (wave_threephase.c -> ./wave_threephase).
# Cases that #include "view.h" are linked with Basilisk's offscreen GL libs.
set -e
cd "$(dirname "$0")"
SRC=${1:-wave_threephase.c}; MODE=${2:-omp}; shift $(( $# > 2 ? 2 : $# )) || true
EXE=${EXE:-${SRC%.c}}   # EXE=path overrides the output name
: "${BASILISK:=$HOME/numerical_codes/basilisk/src}"; export BASILISK PATH=$BASILISK:$PATH

LIBS="-lm"
if grep -q '^#include "view.h"' "$SRC"; then
  LIBS="-L$BASILISK/gl -lglutils -lfb_tiny -lm"
fi

case $MODE in
  serial) qcc -O2 -Wall -disable-dimensions "$@" "$SRC" -o "$EXE" $LIBS ;;
  omp)    qcc -O2 -Wall -fopenmp -disable-dimensions "$@" "$SRC" -o "$EXE" $LIBS ;;
  mpi)    CC99='/usr/bin/mpicc -std=c99' qcc -O2 -Wall -D_MPI=1 -disable-dimensions "$@" "$SRC" -o "$EXE" $LIBS ;;
  *) echo "mode must be serial|omp|mpi"; exit 1 ;;
esac
echo "built ./$EXE ($MODE)"
