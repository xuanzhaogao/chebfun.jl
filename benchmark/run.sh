#!/usr/bin/env bash
set -euo pipefail

if (( $# < 1 || $# > 2 )) || [[ ${2:-} != "" && ${2:-} != "--quick" ]]; then
    echo "Usage: $0 OUTPUT_DIR [--quick]" >&2
    exit 2
fi
: "${CHEBFUN_MATLAB_PATH:?Set CHEBFUN_MATLAB_PATH to a MATLAB Chebfun checkout.}"
export CHEBFUN_MATLAB_PATH
julia_cmd=${JULIA_EXECUTABLE:-julia}
matlab_cmd=${MATLAB_EXECUTABLE:-matlab}
bench_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mkdir -p -- "$(dirname -- "$1")"
if ! mkdir -- "$1"; then
    echo "Benchmark output must be a new directory: $1" >&2
    exit 1
fi
out=$(cd -- "$1" && pwd)
scratch_root=${BENCHMARK_SCRATCH:-${TMPDIR:-/tmp}}
scratch=$(mktemp -d "$scratch_root/chebfun-benchmark.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT

quick=false
quick_arg=()
if [[ ${2:-} == --quick ]]; then
    quick=true
    quick_arg=(--quick)
fi

julia=("$julia_cmd" --startup-file=no --project="$bench_dir")
OPENBLAS_NUM_THREADS=1 "${julia[@]}" --threads=1 -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
OPENBLAS_NUM_THREADS=1 "${julia[@]}" --threads=1 "$bench_dir/prepare_matlab.jl" "$scratch"
export BENCH_MATLAB_DIR="$bench_dir/matlab"
export BENCH_MATLAB_CASES="$scratch"
export BENCH_QUICK="$quick"

failed=0
for config in single default; do
    dir="$out/$config"
    mkdir -p "$dir"
    export BENCH_CONFIG="$config" BENCH_OUT="$dir"
    threads=auto
    matlab_flags=()
    unset OPENBLAS_NUM_THREADS
    if [[ $config == single ]]; then
        threads=1
        matlab_flags=(-singleCompThread)
        export OPENBLAS_NUM_THREADS=1
    fi

    echo "Julia ($config) — $dir/julia.log"
    { time "${julia[@]}" --threads="$threads" "$bench_dir/run_julia.jl" \
          "$dir" "$config" "${quick_arg[@]}"; } > "$dir/julia.log" 2>&1 || failed=1

    echo "MATLAB ($config) — $dir/matlab.log"
    { time "$matlab_cmd" "${matlab_flags[@]}" -batch \
          'addpath(getenv("BENCH_MATLAB_DIR"),getenv("BENCH_MATLAB_CASES")); run_matlab(getenv("BENCH_OUT"),getenv("BENCH_CONFIG"),strcmp(getenv("BENCH_QUICK"),"true"))'; \
    } > "$dir/matlab.log" 2>&1 || failed=1

    if [[ -f $dir/julia.tsv && -f $dir/matlab.tsv &&
          -f $dir/julia_metadata.tsv && -f $dir/matlab_metadata.tsv ]]; then
        OPENBLAS_NUM_THREADS=1 "${julia[@]}" --threads=1 "$bench_dir/compare.jl" "$dir" || failed=1
    else
        echo "Missing benchmark results for $config. See $dir/julia.log and $dir/matlab.log." >&2
        failed=1
    fi
done
exit "$failed"
