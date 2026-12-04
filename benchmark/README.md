# Chebfun benchmark

The suite compares 86 paired numerical workloads in Chebfun.jl and MATLAB
Chebfun. [cases.toml](cases.toml) defines the workloads, inputs, and numerical
probes. It covers construction, arithmetic, calculus, roots, quasimatrices,
rational approximation, quadrature, transforms, differential operators, ODEs,
multivariate functions and PDEs, SPIN, and deterministic gallery examples.

## Run locally

Use Julia 1.11 or newer and a MATLAB installation with `timeit`. The benchmark
was developed against Julia 1.13 and MATLAB R2025a. Set
`CHEBFUN_MATLAB_PATH` to the root of a MATLAB Chebfun checkout. Start a quick run
from this repository's root.

```bash
export CHEBFUN_MATLAB_PATH=/path/to/matlab/chebfun
bash benchmark/run.sh benchmark/results/"$(hostname -s)-$(date -u +%Y%m%dT%H%M%SZ)" --quick
```

`--quick` records two timed samples per case after the first call in each
process. Omit it for the full sampling run. Set `JULIA_EXECUTABLE` or
`MATLAB_EXECUTABLE` to select a different executable. The launcher instantiates
the isolated Julia environment, generates the MATLAB functions in temporary
storage, and runs the engines serially. Give the launcher a new output directory
for each run. `BENCHMARK_SCRATCH` overrides the
temporary directory root, which must already exist. The individual runners also
support a direct single-threaded invocation.

```bash
export OPENBLAS_NUM_THREADS=1
export BENCH_MATLAB_CASES="$(mktemp -d)"
export BENCH_MATLAB_DIR="$PWD/benchmark/matlab"
export BENCH_OUT="$PWD/benchmark/results/manual-single"
julia --startup-file=no --project=benchmark -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=benchmark benchmark/prepare_matlab.jl "$BENCH_MATLAB_CASES"
julia --startup-file=no --project=benchmark --threads=1 benchmark/run_julia.jl "$BENCH_OUT" single --quick
matlab -singleCompThread -batch 'addpath(getenv("BENCH_MATLAB_DIR"),getenv("BENCH_MATLAB_CASES")); run_matlab(getenv("BENCH_OUT"),"single",true)'
julia --startup-file=no --project=benchmark benchmark/compare.jl "$BENCH_OUT"
```

## Timing and output

Setup prepares operands, solver options, and input arrays before timing. Each
case's first call includes any JIT compilation it triggers in that process.
Earlier cases and setup can warm shared code. Package import, input setup, and
fingerprinting are outside the timed region. Full Julia runs record
BenchmarkTools median and minimum times and allocation counts and bytes, with
one evaluation per sample and up to 100 samples or roughly 3 seconds per case.
Full MATLAB runs use `timeit` with one output and report its median. Quick
MATLAB runs use two `tic`/`toc` samples and also report their minimum.
MATLAB allocation fields and full-mode sample count and minimum are blank.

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
configuration, sampling mode, and case-list SHA-256. Fingerprints compare
integer structure (such as length, rank, or dimensions) exactly and compare
values using absolute and relative tolerances specified in the case list.
The default is `1e-10` for each term.
For cases marked `line_domain`, the shape is the number of pieces. The report
shows both coefficient counts and whether they match. Coefficient equality is
informational because library rounding can affect adaptive chopping. For
adaptive time integrators, the probe compares components at fixed physical
times because each solver can use a different internal mesh. QR and SVD probes
use sign-invariant summaries. Speedup geometric means include agreeing cases.
With both engines' results and metadata present, the comparison writes both
reports and exits with a failure status for any missing case, runtime error, or
fingerprint mismatch. If an engine fails to produce its result files, check the
configuration's logs. Treat quick mode as a pipeline check since two samples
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
