#!/bin/bash
# Build libmylo_cudapoa_shim.a against a GenomeWorks build tree.
# usage: GENOMEWORKS_DIR=/path/to/GenomeWorks GENOMEWORKS_BUILD=/path/to/GenomeWorks/build \
#        CUDA_HOME=/path/to/cuda gpu/build_shim.sh <out_dir>
# CXX must be a host compiler supported by that CUDA (GCC <= 11 for CUDA 11.8, GCC 13 for
# CUDA 12.6). Headers are searched in $CUDA_HOME/include and, for CUDA 12 conda packages,
# $CUDA_HOME/targets/x86_64-linux/include.
set -euo pipefail
out=${1:?out dir}
mkdir -p "$out"
here=$(cd "$(dirname "$0")" && pwd)
${CXX:-g++} -O2 -std=c++14 -fPIC -c "$here/cudapoa_shim.cpp" -o "$out/cudapoa_shim.o" \
  -I"$GENOMEWORKS_DIR/cudapoa/include" -I"$GENOMEWORKS_DIR/common/base/include" \
  -I"$GENOMEWORKS_BUILD/common/base" -I"$CUDA_HOME/include" -I"$CUDA_HOME/targets/x86_64-linux/include"
ar rcs "$out/libmylo_cudapoa_shim.a" "$out/cudapoa_shim.o"
cp "$GENOMEWORKS_BUILD/cudapoa/libcudapoa.a" "$GENOMEWORKS_BUILD/common/base/libgwbase.a" "$out/"
echo "Built $out/libmylo_cudapoa_shim.a. Build myloasm with:"
echo "  MYLOASM_GPU_LIB_DIR=$out CUDA_LIB_DIR=$CUDA_HOME/lib cargo build --release --features gpu"
