#!/bin/bash
# Build CM1 out-of-tree with gfortran + netCDF from the "cm1build" conda env.
#   usage:  ./build.sh serial|mpi  [srcdir]
#   RRTMGP_ROOT=/path  RTE+RRTMGP built with the same gfortran (radopt=3);
#                      default ~/opt/rrtmgp-gnu/cpu, "none" builds without it
# Result: build_<mode>/run/cm1.exe  (source tree is left untouched)
set -e
mode=${1:-serial}
here=$(cd "$(dirname "$0")" && pwd)
src=${2:-$here/src}
source ~/anaconda3/etc/profile.d/conda.sh
conda activate cm1build
NC=$CONDA_PREFIX
RRTMGP_ROOT=${RRTMGP_ROOT:-$HOME/opt/rrtmgp-gnu/cpu}
RDEF=""; RINC=""; RLIB=""
if [ "$RRTMGP_ROOT" != none ]; then
  RDEF="-DRRTMGP"; RINC="-I$RRTMGP_ROOT/include"
  RLIB="-L$RRTMGP_ROOT/lib64 -lrrtmgp_io -lrrtmgp -lrte"
fi
# HRRR GRIB2 input (ext_type='hrrr') needs ecCodes; used when the env has it
# (EXTGRIB=none builds without it)
GDEF=""; GLIB=""
if [ "${EXTGRIB:-auto}" != none ] && [ -f "$NC/lib/libeccodes_f90.so" ]; then
  GDEF="-DEXTGRIB"; GLIB="-leccodes_f90 -leccodes"
fi
# LQG storm-centering with automove = 1 (autotrans.F) needs FFTW; used when
# the env has it (FFTW=none builds without it)
FDEF=""; FLIB=""
if [ "${FFTW:-auto}" != none ] && [ -f "$NC/lib/libfftw3.so" ]; then
  FDEF="-DFFTW"; FLIB="-lfftw3"
fi
# Zarr + ZFP output (output_format = 3) needs the zfp C library; used when
# the env has it (ZFP=none builds without it)
ZDEF=""; ZLIB=""
if [ "${ZFP:-auto}" != none ] && [ -f "$NC/lib/libzfp.so" ]; then
  ZDEF="-DZARR"; ZLIB="-lzfp"
fi
bdir=$here/build_$mode
mkdir -p "$bdir/src" "$bdir/run"
rsync -a --delete --exclude '*.o' --exclude '*.mod' --exclude '*.f90' "$src/" "$bdir/src/"
cd "$bdir/src"
# No vector math library:  glibc's finclude/math-vector-fortran.h (pre-included
# by gfortran) lets the vectorizer call libmvec for **, exp, log, sin, ...,
# whose results differ in the last bit from the scalar libm calls used for
# the loop remainder.  Which points get which then depends on the subdomain
# width, so results change with the processor count (and a horizontally
# uniform state does not stay uniform).  -nostdinc drops that pre-include;
# the intrinsic modules (ieee_arithmetic, ...) are put back explicitly.
# Loops are still vectorized.
FINC=$(gfortran -print-file-name=finclude)
OPTS="-ffree-form -ffree-line-length-none -O2 -finline-functions --param=max-vartrack-size=0 -fallow-argument-mismatch -nostdinc -fintrinsic-modules-path=$FINC"
common=(OPTS="$OPTS" CPP="cpp -C -P -traditional -Wno-invalid-pp-token -ffreestanding"
        OUTPUTINC="-I$NC/include $RINC" OUTPUTLIB="-L$NC/lib -Wl,-rpath,$NC/lib"
        OUTPUTOPT="-DNETCDF -DNCFPLUS $GDEF $FDEF $ZDEF" LINKOPTS="$RLIB $GLIB $FLIB $ZLIB -lnetcdff -lnetcdf")
if [ "$mode" = mpi ]; then
  make -j8 FC=mpif90 DM="-DMPI $RDEF" "${common[@]}"
else
  make -j8 FC=gfortran DM="$RDEF" "${common[@]}"
fi
ls -l "$bdir/run/cm1.exe"
# check:  no CM1 object file may call libmvec (an incremental build keeps old
# objects:  after changing OPTS, delete build_<mode>/src/*.o first)
bad=$(for o in "$bdir"/src/*.o; do nm "$o" 2>/dev/null | grep -q _ZGV && basename "$o"; done; true)
if [ -n "$bad" ]; then
  echo "WARNING: these objects call libmvec (_ZGV*), so results depend on the processor count:" $bad
elif nm -D "$bdir/run/cm1.exe" 2>/dev/null | grep -q _ZGV; then
  echo "note: a linked library (RRTMGP?) calls libmvec;  with radopt = 3 results may depend on the processor count"
fi
