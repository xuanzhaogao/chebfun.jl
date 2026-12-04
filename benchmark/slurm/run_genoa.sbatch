#!/bin/bash -l
#SBATCH --job-name=chebfun-bench
#SBATCH -p gen
#SBATCH -N 1
#SBATCH --exclusive
#SBATCH -C genoa&rocky9
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH -t 04:00:00
#SBATCH --output=benchmark/results/genoa-%j.log

# Flatiron Rusty paths and software modules.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit this script from the repository root.}"
export CHEBFUN_MATLAB_PATH=/mnt/home/xgao1/project/chebfun_jl/chebfun
export JULIA_EXECUTABLE=/mnt/home/xgao1/.juliaup/bin/julia

matlab_with_module() (
    module load matlab/R2025a || exit $?
    command matlab "$@"
)
export -f matlab_with_module
export MATLAB_EXECUTABLE=matlab_with_module

results="benchmark/results/$(hostname -s)-$(date -u +%Y%m%dT%H%M%SZ)"
bash benchmark/run.sh "$results"
