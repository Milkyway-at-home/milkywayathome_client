#!/bin/bash

cd "$(dirname "$0")"
PathToMilkyWayAtHomeClientDirectory="$(pwd)"
echo "Path to milkywayathome_client directory: $PathToMilkyWayAtHomeClientDirectory"

mkdir -p output
mkdir -p input

# Conda's clang (typically 14) cannot parse the current macOS SDK libc++.
# <cmath> then fails with "expected identifier" inside _LIBCPP_BEGIN_NAMESPACE_STD
# and undeclared sqrt/acos. Pick a compiler that can compile against this SDK.
if [[ "$(uname -s)" == "Darwin" ]]; then
  _mw_cxx_ok() {
    printf '#include <cmath>\nint main(){return (int)std::sqrt(4.0);}\n' \
      | "$1" -x c++ -std=c++17 -c -o /dev/null - >/dev/null 2>&1
  }

  _mw_pick_cxx=""
  if [[ -n "${CXX:-}" ]] && _mw_cxx_ok "$CXX"; then
    _mw_pick_cxx="$CXX"
  else
    _mw_candidates=()
    if [[ -n "${CC:-}" && "${CC}" == *clang && -x "${CC}++" ]]; then
      _mw_candidates+=("${CC}++")
    fi
    if command -v brew >/dev/null 2>&1; then
      _mw_llvm_prefix="$(brew --prefix llvm 2>/dev/null || true)"
      if [[ -n "${_mw_llvm_prefix}" && -x "${_mw_llvm_prefix}/bin/clang++" ]]; then
        _mw_candidates+=("${_mw_llvm_prefix}/bin/clang++")
      fi
    fi
    _mw_candidates+=(
      /opt/homebrew/opt/llvm/bin/clang++
      /usr/local/opt/llvm/bin/clang++
      clang++
      /usr/bin/clang++
    )
    for _mw_candidate in "${_mw_candidates[@]}"; do
      if _mw_cxx_ok "${_mw_candidate}"; then
        _mw_pick_cxx="${_mw_candidate}"
        break
      fi
    done
  fi

  if [[ -z "${_mw_pick_cxx}" ]]; then
    echo "No C++ compiler on this Mac can parse the SDK libc++ (<cmath>)." >&2
    echo "Install a current LLVM, for example: brew install llvm" >&2
    exit 1
  fi

  if [[ "${_mw_pick_cxx}" == *clang++ ]]; then
    export CC="${_mw_pick_cxx%++}"
  fi
  export CXX="${_mw_pick_cxx}"
  echo "Using C compiler: ${CC}"
  echo "Using C++ compiler: ${CXX}"

  # Conda activation adds -isystem $CONDA_PREFIX/include, which hides SDK headers.
  if [[ -n "${CONDA_PREFIX:-}" ]]; then
    CFLAGS="${CFLAGS//-isystem ${CONDA_PREFIX}\/include/}"
    CXXFLAGS="${CXXFLAGS//-isystem ${CONDA_PREFIX}\/include/}"
    export CFLAGS CXXFLAGS
  fi
fi

rm -r build
mkdir build
cd build
cmake  -DCMAKE_BUILD_TYPE=Release -DNBODY_DEV_OPTIONS=ON -DNBODY_GL=OFF -DBOINC_APPLICATION=OFF -DSEPARATION=OFF -DDOUBLEPREC=ON -DNBODY_OPENMP=ON -DNBODY_OPENCL=OFF $PathToMilkyWayAtHomeClientDirectory/
make -j
