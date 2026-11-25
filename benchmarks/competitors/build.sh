#!/bin/sh
# Build the drivers for the two FORTRAN competitors.
#
#   sh build.sh SANTAMARINA_DIR MUMUPY_FORTRAN_DIR OUT_DIR
#
# SANTAMARINA_DIR holds the unpacked CPC program ADQY (difofa.f and its helpers), from
#   https://data.mendeley.com/datasets/ddy58t53dz/1 (adqy_v1_0.tar.gz).
# MUMUPY_FORTRAN_DIR is code/FortranVersion of MuMuPy_REPRODUCIBLE.zip, from
#   https://data.mendeley.com/datasets/nr6y34yg29/1.
# Their sources are not redistributed with hydroff. Both are compiled with -O2.
set -e
SRC=$(cd "$(dirname "$0")" && pwd)
S=$1; M=$2; OUT=$3
mkdir -p "$OUT"
FFLAGS="-O2"
gfortran $FFLAGS -std=legacy -o "$OUT/difofa_driver" "$SRC/difofa_driver.f90" \
  "$S/difofa.f" "$S/dbinom.f" "$S/dclebg.f" "$S/djacpo.f" "$S/eugamm.f" "$S/gegenf.f"
gfortran $FFLAGS -std=legacy -o "$OUT/mumupy_driver" "$SRC/mumupy_driver.f90" "$M/crsmumu.f"
gfortran --version | head -1
