# Chebfun benchmark

The suite compares 86 paired numerical workloads in Chebfun.jl and MATLAB
Chebfun. [cases.toml](cases.toml) defines the workloads, inputs, and numerical
probes. It covers construction, arithmetic, calculus, roots, quasimatrices,
rational approximation, quadrature, transforms, differential operators, ODEs,
multivariate functions and PDEs, SPIN, and deterministic gallery examples.

## Run locally

Use Julia 1.11 or newer and a MATLAB installation. The benchmark
was developed against Julia 1.13 and MATLAB R2025a. Set
`CHEBFUN_MATLAB_PATH` to the root of a MATLAB Chebfun checkout. Start a quick run
from this repository's root.

```bash
export CHEBFUN_MATLAB_PATH=/path/to/matlab/chebfun
bash benchmark/run.sh benchmark/results/"$(hostname -s)-$(date -u +%Y%m%dT%H%M%SZ)" --quick
```

`--quick` records up to two warmed timing samples per case in each
process, with a 15-second sampling budget. Omit it for the full sampling run.
Set `JULIA_EXECUTABLE` or
`MATLAB_EXECUTABLE` to select a different executable. The launcher refreshes
the benchmark manifest to pick up dependency changes in the local checkout,
instantiates the environment, generates the MATLAB functions in temporary
storage, and runs the engines serially. Give the launcher a new output directory
for each run. `BENCHMARK_SCRATCH` overrides the
temporary directory root, which must already exist. The individual runners also
support a direct single-threaded invocation.

```bash
export OPENBLAS_NUM_THREADS=1
export BENCH_MATLAB_CASES="$(mktemp -d)"
export BENCH_MATLAB_DIR="$PWD/benchmark/matlab"
export BENCH_OUT="$PWD/benchmark/results/manual-single"
julia --startup-file=no --project=benchmark -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
julia --startup-file=no --project=benchmark benchmark/prepare_matlab.jl "$BENCH_MATLAB_CASES"
julia --startup-file=no --project=benchmark --threads=1 benchmark/run_julia.jl "$BENCH_OUT" single --quick
matlab -singleCompThread -batch 'addpath(getenv("BENCH_MATLAB_DIR"),getenv("BENCH_MATLAB_CASES")); run_matlab(getenv("BENCH_OUT"),"single",true)'
julia --startup-file=no --project=benchmark benchmark/compare.jl "$BENCH_OUT"
```

## Timing and output

Setup prepares operands, solver options, and input arrays before timing. Each
case's first call includes any JIT compilation it triggers in that process.
Earlier cases and setup can warm shared code. Package import, input setup, and
fingerprinting are outside the timed region. Both engines record the
median, minimum, and count of warmed samples. Each sample times one call
with one output. Julia uses BenchmarkTools and also records allocations
and bytes. MATLAB measures the calls with `tic`/`toc` so that the count
and wall-time budget are observable.

Full runs take up to 100 samples per case per engine, with a 30-second
sampling budget. The budget is checked between samples, so a call in progress
can extend the trial past the budget. Full-mode speedups require at least
five warmed samples on each side. If either engine falls short, the reports
show the sample counts and medians, flag insufficient samples, and omit
the case's speedup. Quick mode accepts one or two samples.

The launcher runs two configurations in separate processes.

- `single` uses MATLAB `-singleCompThread` and Julia `--threads=1`, one OpenBLAS
  thread, and one FFTW thread.
- `default` uses MATLAB's default settings and Julia `--threads=auto`. Julia
  sets the same physical-core budget for BLAS and its bundled FFTW, capped by
  the Julia thread count, before planning FFTs. Julia records both library
  thread settings. MATLAB manages its FFT threads internally and records its
  computational thread limit.

Each configuration directory contains the engines' TSV results, metadata, and
logs, plus `comparison.md` and `comparison.csv`. The reports show the MATLAB
median divided by the Julia median and the maximum absolute difference across
the sampled values. The comparison verifies that both engines used the same
configuration, sampling mode, and case-list SHA-256. Each engine records its
sampling budget and Chebfun checkout's Git HEAD, or `unavailable` when the
source has no accessible Git metadata. Fingerprints compare
integer structure (such as length, rank, or dimensions) exactly and compare
values using absolute and relative tolerances specified in the case list.
The default is `1e-10` for each term.
For cases marked `line_domain`, the shape is the number of pieces. The report
shows both coefficient counts and whether they match. Coefficient equality is
informational because library rounding can affect adaptive chopping. For
adaptive time integrators, the probe compares components at fixed physical
times because each solver can use a different internal mesh. QR and SVD probes
use sign-invariant summaries. Speedup geometric means include eligible,
agreeing cases. The summary reports how many cases contributed to each mean.
With both engines' results and metadata present, the comparison writes both
reports and exits with a failure status for any missing case, runtime error, or
fingerprint mismatch. If an engine fails to produce its result files, check the
configuration's logs. Treat quick mode as a pipeline check since so few samples
give a noisy timing estimate.

## Flatiron cluster

The [Genoa batch script](slurm/run_genoa.sbatch) targets one exclusive 96-core
node in the `gen` partition with a four-hour limit. Submit it from the
repository root after the required approval.

```bash
sbatch benchmark/slurm/run_genoa.sbatch
```

The script uses the Flatiron MATLAB R2025a module and the configured juliaup
executable. It runs both configurations in the same job. Results go to
`benchmark/results/<hostname>-<UTC-date>/`. The submission log goes to
`benchmark/results/genoa-<job-id>.log`.
