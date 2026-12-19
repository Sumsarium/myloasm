#!/usr/bin/env bash
# Create a conda environment with everything needed and install myloasm into it.
#
#   conda/install.sh                 # CPU build into env "myloasm"
#   conda/install.sh --gpu           # adds GPU polishing (--gpu-polish) into env "myloasm-gpu"
#
# Options:
#   -n, --name NAME       environment name (default: myloasm, or myloasm-gpu with --gpu)
#   -p, --prefix DIR      environment path instead of a name
#   --gpu                 build GenomeWorks cudapoa and myloasm with --features gpu
#   --cuda-arch LIST      GPU compute capabilities, e.g. 86 or "80;86;89" (default: the GPUs
#                         nvidia-smi reports, else 70;75;80;86;89;90)
#   --build-dir DIR       where GenomeWorks is cloned and built (default: target/genomeworks)
#   -j, --jobs N          parallel build jobs (default: all cores)
#
# Running it again updates the environment and rebuilds. Afterwards: conda activate <env>.
set -euo pipefail

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
gpu=0 name="" prefix="" arch="" build_dir="" jobs=$(nproc)
while [[ $# -gt 0 ]]; do
  case $1 in
    --gpu) gpu=1 ;;
    -n|--name) name=$2; shift ;;
    -p|--prefix) prefix=$2; shift ;;
    --cuda-arch) arch=$2; shift ;;
    --build-dir) build_dir=$2; shift ;;
    -j|--jobs) jobs=$2; shift ;;
    -h|--help) sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 1 ;;
  esac
  shift
done
[[ -n $name && -n $prefix ]] && { echo "give --name or --prefix, not both" >&2; exit 1; }

if [[ $gpu == 1 ]]; then
  env_file=$repo/conda/myloasm-gpu.yml; default_name=myloasm-gpu
else
  env_file=$repo/conda/myloasm.yml; default_name=myloasm
fi
if [[ -n $prefix ]]; then
  prefix=$(realpath -m "$prefix"); target=(-p "$prefix"); exists=$([[ -d $prefix/conda-meta ]] && echo 1 || echo 0)
else
  name=${name:-$default_name}; target=(-n "$name")
  exists=$(conda env list | awk '{print $1}' | grep -x "$name" >/dev/null && echo 1 || echo 0)
fi

command -v conda >/dev/null || { echo "conda not found on PATH" >&2; exit 1; }
if [[ $exists == 1 ]]; then
  echo "== Updating environment ${target[*]}"
  conda env update -q "${target[@]}" -f "$env_file"
else
  echo "== Creating environment ${target[*]}"
  conda env create -q "${target[@]}" -f "$env_file"
fi
eval "$(conda shell.bash hook)"
set +u; conda activate "${target[1]}"; set -u
echo "== Environment: $CONDA_PREFIX"

# src/rust-spoa is a git submodule
if [[ ! -f $repo/src/rust-spoa/Cargo.toml ]]; then
  echo "== Fetching git submodules"
  git -C "$repo" submodule update -q --init --recursive
fi

features=()
if [[ $gpu == 1 ]]; then
  gw_commit=baab566885cd9c631f4f941c99d0ce37f9b10ecf # last GenomeWorks commit (2021)
  build_dir=${build_dir:-$repo/target/genomeworks}
  gw=$build_dir/GenomeWorks
  export CUDA_HOME=$CONDA_PREFIX CUDA_TOOLKIT_ROOT_DIR=$CONDA_PREFIX CUDAHOSTCXX=$CXX
  export PATH=$CONDA_PREFIX/nvvm/bin:$PATH # nvcc needs cicc from conda's nvvm

  if [[ -z $arch ]]; then
    arch=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | tr -d '. ' | sort -u | paste -sd';' || true)
    if [[ -z $arch ]]; then
      arch="70;75;80;86;89;90"
      echo "== nvidia-smi found no GPU; building for compute capabilities $arch"
    else
      echo "== Building for this machine's GPU (compute capability $arch); use --cuda-arch for others"
    fi
  fi
  gencode=""
  IFS=';' read -ra archs <<<"$arch"
  for a in "${archs[@]}"; do gencode+=" -gencode arch=compute_$a,code=sm_$a"; done
  # PTX for the highest arch so newer GPUs can JIT-compile it
  hi=$(printf '%s\n' "${archs[@]}" | sort -n | tail -1)
  gencode+=" -gencode arch=compute_$hi,code=compute_$hi"

  if [[ ! -d $gw/.git ]]; then
    echo "== Cloning GenomeWorks into $gw"
    mkdir -p "$build_dir"
    git clone -q https://github.com/NVIDIA-Genomics-Research/GenomeWorks "$gw"
  fi
  git -C "$gw" checkout -q "$gw_commit"
  git -C "$gw" checkout -q -- CMakeLists.txt cudapoa/CMakeLists.txt
  git -C "$gw" submodule update -q --init --recursive
  # Only cudapoa is needed; the other modules don't build with current toolchains.
  sed -i -E 's/^add_subdirectory\((cudamapper|cudaaligner|cudaextender)\)/#&/' "$gw/CMakeLists.txt"
  sed -i "s/-arch=compute_60/$gencode/" "$gw/cudapoa/CMakeLists.txt"

  echo "== Building GenomeWorks cudapoa"
  rm -rf "$gw/build"
  cmake -S "$gw" -B "$gw/build" -DCMAKE_BUILD_TYPE=Release \
    -Dgw_enable_tests=OFF -Dgw_enable_benchmarks=OFF -Dgw_generate_docs=OFF \
    -Dgw_build_htslib=OFF -Dgw_optimize_for_native_cpu=OFF >"$build_dir/cmake.log" 2>&1 \
    || { tail -30 "$build_dir/cmake.log"; exit 1; }
  cmake --build "$gw/build" -j "$jobs" --target cudapoa >"$build_dir/build.log" 2>&1 \
    || { tail -30 "$build_dir/build.log"; exit 1; }

  echo "== Building the cudapoa shim"
  export MYLOASM_GPU_LIB_DIR=$CONDA_PREFIX/lib/myloasm-gpu CUDA_LIB_DIR=$CONDA_PREFIX/lib
  GENOMEWORKS_DIR=$gw GENOMEWORKS_BUILD=$gw/build "$repo/gpu/build_shim.sh" "$MYLOASM_GPU_LIB_DIR" >/dev/null
  features=(--features gpu)
fi

echo "== Building myloasm ${features[*]}"
cargo install -q --path "$repo" --root "$CONDA_PREFIX" --locked --force \
  --target-dir "$repo/target/conda-$([[ $gpu == 1 ]] && echo gpu || echo cpu)" "${features[@]}"

echo "== Installed $("$CONDA_PREFIX/bin/myloasm" --version)"
echo "Use it with: conda activate ${target[1]}"
[[ $gpu == 1 ]] && echo "GPU polishing: add --gpu-polish to the myloasm command."
exit 0
