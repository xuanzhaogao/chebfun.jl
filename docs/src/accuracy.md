# Accuracy and cost

## Accuracy against MATLAB

Chebfun.jl follows the MATLAB Chebfun algorithms and targets the same
numerical accuracy. The ported suites retain the upstream tolerance
expressions. When a test depends on particular random sample points, the
Julia test uses the original MATLAB draws. Targeted R2025a comparisons
check sampled values, roots, integrals, solver results, coefficients,
and adaptive lengths or ranks. [Validation](dev/validation.md).

The bundled FFTW can round transforms differently from MATLAB's
FFTW 3.3.8. To reproduce the FFT results bit for bit in the supported
single-threaded configuration, select an FFTW 3.3.8 SSE2/AVX build
through `FFTW_jll` preferences. Differences in elementary functions
and BLAS/LAPACK can also affect adaptive lengths or ranks.
[FFT parity setup](matlab_differences.md#Bit-for-bit-FFT-parity-with-MATLAB).

## Genoa benchmark

The run on 6 December 2026 (UTC), Slurm job `7621378`, used Chebfun.jl
commit `20762dd`, which includes Phase 2 and its follow-up fixes. It ran
on `worker7048`, a dual-socket AMD EPYC 9474F (Genoa) node with 96 physical
cores and 96 logical CPUs. The pre-Phase-2 run on 4 December 2026 (UTC)
used Chebfun.jl commit `fe249d0ca847c3a53e84b50e5cdf7c680f406811` on
`worker7138`, a node of the same model and core count.
[New single-thread CSV](https://github.com/xuanzhaogao/chebfun.jl/blob/main/docs/figures/data/genoa-single.csv) ·
[New default CSV](https://github.com/xuanzhaogao/chebfun.jl/blob/main/docs/figures/data/genoa-default.csv) ·
[Pre-Phase-2 single-thread CSV](https://github.com/xuanzhaogao/chebfun.jl/blob/main/docs/figures/data/genoa-pre-phase2-single.csv) ·
[Pre-Phase-2 default CSV](https://github.com/xuanzhaogao/chebfun.jl/blob/main/docs/figures/data/genoa-pre-phase2-default.csv).

The earlier run used Julia 1.13.0 and OpenBLAS 0.3.30 in both modes.
The new run used Julia 1.13.0 with OpenBLAS 0.3.30+0 in single-thread
mode and Julia 1.13.4 with OpenBLAS 0.3.30+1 in default mode. Both runs
used bundled FFTW 3.3.11 alongside MATLAB R2025a with MATLAB Chebfun commit
`7574c77680d7e82b79626300bf255498271a72df`, MKL 2024.1, and FFTW 3.3.8.

The single-thread configuration used one Julia, BLAS, FFTW, and MATLAB
computational thread. The launcher defaults configured 96 Julia, BLAS,
and FFTW threads on both nodes, with automatic MATLAB FFTW threading and
a 96-thread MATLAB computational limit. The FFTW setting is the configured
thread count. The follow-up selects the plan's thread count by operation
and size. [Follow-up fixes](@ref "Follow-up fixes").

A ratio is the warmed MATLAB median divided by the warmed Julia median.
Values above 1 favor Julia. A case agrees when its output shapes match and
its sampled values meet the absolute and relative tolerances. The timed
counts and geometric means include agreeing cases with at least five
warmed samples from each engine. Pairs give the new and pre-Phase-2
values in that order. A single count applies to both runs.

| Area | Cases | Single agree | Single timed | Single ratio | Default agree | Default timed | Default ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Construction | 9 | 9 | 9 | 3.12× / 2.66× | 9 | 9 | 3.01× / 0.432× |
| Arithmetic | 5 | 5 | 5 | 5.11× / 5.10× | 5 | 5 | 5.33× / 1.11× |
| Calculus | 6 | 6 | 6 | 4.84× / 3.96× | 6 | 6 | 4.98× / 1.63× |
| Roots | 3 | 3 | 3 | 1.58× / 1.50× | 3 | 3 | 1.65× / 0.850× |
| Quasimatrix | 3 | 3 | 3 | 2.91× / 3.51× | 3 | 3 | 0.821× / 0.115× |
| Approximation | 7 | 7 | 7 | 3.01× / 3.09× | 7 | 7 | 3.48× / 2.09× |
| Quadrature | 6 | 6 | 6 | 1.53× / 1.23× | 6 | 6 | 0.895× / 0.614× |
| Transforms | 7 | 7 | 7 | 1.81× / 0.648× | 7 | 7 | 2.49× / 0.108× |
| Discretization | 4 | 4 | 4 | 5.69× / 0.604× | 4 | 4 | 5.90× / 0.608× |
| Operators | 6 | 6 | 6 | 5.12× / 5.08× | 6 | 6 | 4.87× / 1.02× |
| ODE solvers | 3 | 3 | 3 | 0.753× / 0.739× | 3 | 3 | 0.724× / 0.424× |
| Chebfun2 | 7 | 7 | 7 | 3.07× / 2.74× | 7 | 7 | 3.31× / 0.203× |
| Chebfun3 | 3 | 3 | 3 | 1.42× / 1.52× | 3 | 3 | 1.81× / 0.475× |
| Sphere | 3 | 3 | 3 | 1.21× / 1.04× | 3 | 3 | 1.30× / 0.0831× |
| Disk | 3 | 3 | 3 | 0.557× / 0.463× | 3 | 3 | 0.330× / 0.0213× |
| Ball | 3 | 3 | 3 | 0.462× / 0.469× | 3 | 3 / 2 | 0.600× / 0.0136× |
| SPIN | 3 | 3 | 3 | 1.98× / 1.91× | 3 | 3 | 2.52× / 0.207× |
| Gallery | 5 | 5 | 5 | 2.27× / 2.16× | 5 | 5 | 2.35× / 0.267× |
| **Overall** | **86** | **86** | **86** | **2.37× / 1.85×** | **86** | **86 / 85** | **2.31× / 0.385×** |

The overall geometric mean rose from 1.85× to 2.37× on one thread and
from 0.385× to 2.31× at launcher defaults. All 86 cases agreed in both
modes in both runs. Transforms and discretization improved in both modes,
with large default-mode gains also in Chebfun2 and the curved-domain
areas. The geometric means still favored MATLAB for disk, ball, and
ODE cases in both modes, and for quadrature and quasimatrix cases at
launcher defaults. Individual quadrature cases such as `chebpts` were
slower in Julia even on one thread.

| Lowest new ratios, single thread | Lowest new ratios, launcher defaults |
| --- | --- |
| `diskfun_poisson` (0.316×) | `ballfun_cartesian` (0.142×) |
| `ballfun_cartesian` (0.332×) | `diskfun_helmholtz` (0.163×) |
| `ode113` (0.405×) | `diskfun_poisson` (0.163×) |
| `diskfun_helmholtz` (0.412×) | `chebpts_first` (0.284×) |
| `chebpts` (0.466×) | `hermpts` (0.300×) |

![Per-case MATLAB over Julia warmed median ratios by area and threading mode, with markers for both Genoa runs](assets/genoa-ratios.png)

Each case has the same vertical position in both runs. The dashed line
shows equal runtime. The open diamond marks the pre-Phase-2 default
`ballfun_cartesian` ratio from three Julia samples, which is excluded from
the geometric means.

### Genoa first-call times

Totals sum the recorded first calls to all 86 cases in each run and
mode. The three longest first calls are shown for each engine.

| Run | Mode | Julia total (s) | MATLAB total (s) | Slowest Julia calls | Slowest MATLAB calls |
| --- | --- | ---: | ---: | --- | --- |
| Pre-Phase 2 | Single | 139.51 | 8.02 | `jacpts` (14.933 s), `lagpts` (9.169 s), `spherefun_poisson` (7.542 s) | `nonlinear_bvp` (0.629 s), `linear_bvp_values` (0.579 s), `quasimatrix_gram` (0.575 s) |
| Pre-Phase 2 | Default | 176.34 | 8.48 | `ballfun_cartesian` (19.076 s), `jacpts` (15.214 s), `lagpts` (9.460 s) | `nonlinear_bvp` (0.704 s), `linear_bvp_values` (0.591 s), `quasimatrix_gram` (0.565 s) |
| After follow-up | Single | 137.25 | 8.04 | `lagpts` (8.156 s), `spherefun_poisson` (7.263 s), `chebfun3_classic` (6.475 s) | `nonlinear_bvp` (0.637 s), `linear_bvp_values` (0.585 s), `quasimatrix_gram` (0.553 s) |
| After follow-up | Default | 139.07 | 8.58 | `spherefun_poisson` (7.694 s), `lagpts` (7.407 s), `chebfun3_classic` (6.225 s) | `nonlinear_bvp` (0.731 s), `linear_bvp_values` (0.610 s), `quasimatrix_gram` (0.557 s) |

Julia's first-call cost is largely attributable to JIT compilation.
Each case runs in the same session as the other cases in its mode, so
earlier calls and input setup can already have compiled shared code.
These sums exclude import, setup, and fingerprinting. The CSVs record
elapsed time, and the compilation breakdown comes from separate local
probes. [First-call latency](@ref "First-call latency").

## Phase 2 on the local workstation

The Phase 2 summary at commit `800a849` records measurements on
`ccmlin078` (Intel Xeon Gold 6234) with Julia 1.13.0, OpenBLAS 0.3.30,
and FFTW 3.3.11. The baseline is `65aa9e8`, the Step 4 merge is
`13982b0`, and the end column is the Step 5 measurement recorded in the
summary. The machine was shared during these measurements.
[Phase 2 summary](dev/design/core.md#Phase-2-summary).

The precompile runs started with empty user compiled caches and installed
dependencies and artifacts, using two precompile workers. Import and
first-call times are medians over five fresh one-thread processes using
the resulting caches.

| Latency or cache size | Phase 2 start | Step 4 merge | Phase 2 end |
| --- | ---: | ---: | ---: |
| Strict umbrella precompile (s) | 300.4 | 522.8 | 707.8 |
| Core and extension package images (MB) | 29.97 | 124.93 | 125.59 |
| Local package images including umbrella and extensions (MB) | 143.32 | 225.47 | 224.84 |
| Cached `using Chebfun` (s) | 1.446 | 4.676 | 4.176 |
| First `chebfun(identity)` (ms) | 1,073 | 596 | 531 |
| First `jacpts(32768, 0.25, 0.75; nargout=2)` (ms) | 39,507 | 5,758 | 4,307 |
| First DCT-II (ms) | 552 | 7.59 | 5.33 |
| First `trigtech(cospi)` (ms) | 965 | 3,938 | 3,597 |
| First `approximate(Chebyshev2, cos)` (ms) | — | 119 | 77.0 |
| First `approximate(FourierSeries, cospi)` (ms) | — | 5.24 | 1.28 |

The local full-suite replay measured a warmed geometric-mean Julia
speedup of 1.19× from start to end with one thread, and 1.05× with eight
Julia, BLAS, and FFTW threads. All 86 single-thread cases agreed with
MATLAB at each revision. The local single-thread MATLAB/Julia geometric
means for the start, Step 4, and end were 2.44×, 2.68×, and 2.33×.
With eight threads, the means were 1.55×, 1.46×, and 1.31×. The last
two use 82 agreeing cases. Four output shapes differed while their sampled
values met the benchmark tolerances. Restricting the start to those same
82 cases gives 1.53×.

| Selected warmed Julia case, one thread | Start (ms) | End (ms) | Start / end |
| --- | ---: | ---: | ---: |
| Ultraspherical differentiation matrix | 17.73 | 0.634 | 28.0× |
| Chebyshev differentiation matrix | 124.21 | 9.64 | 12.9× |
| DCT-II | 23.50 | 3.36 | 6.99× |
| Chebyshev-to-Legendre conversion | 95.67 | 26.60 | 3.60× |
| Jacobi points | 255.11 | 79.39 | 3.21× |

### Local follow-up results

The local replay against `82a429b` used the same R2025a timings for both
revisions. The follow-up raised the MATLAB/Julia geometric mean from
2.69× to 3.07× on one thread and from 1.65× to 2.48× with eight Julia,
BLAS, and FFTW threads. Single-thread agreement stayed at 86/86, and
default-mode agreement rose from 82/86 to 86/86. The updated FFTW
plan policy preserved caller thread settings and restored the reference
output sizes for the four cases that had differed at eight threads.
[Follow-up fixes](@ref "Follow-up fixes").

| Selected warmed Julia case | Single before → after (ms) | Default before → after (ms) |
| --- | ---: | ---: |
| DCT-I | 24.18 → 23.60 | 173.43 → 6.27 |
| DCT-II | 3.52 → 3.40 | 48.94 → 1.48 |
| Chebfun2 roots | 17.99 → 16.27 | 59.19 → 19.11 |
| Cartesian BallFun construction | 178.90 → 181.85 | 713.79 → 215.31 |

The follow-up also moved the legacy Fourier and large Jacobi precompile
workloads to run after FastTransforms loads. In the fresh-process
comparison against `800a849`, the first `trigtech(cospi)` call fell from
6,147 to 602 ms and the large Jacobi call from 6,481 to 2,080 ms. In a
separate strict build pair against `82a429b`, with two workers and other
suites running concurrently, umbrella precompilation took 399 → 419 s and
the combined Core and extension compiler subprocesses took 184 → 160 s.
[Follow-up latency measurements](@ref "Follow-up fixes").

## First-call latency

First-call time includes compilation that remains after loading the
precompiled package. In the Phase 2 summary, the first large Jacobi
rule spent most of its 4.3 seconds recompiling. In the follow-up
baseline trace, the first legacy Fourier call spent 4.13 of its 4.63
seconds recompiling. These traces measure individual calls in fresh
local processes. For repeated work in one session, warmed timings
describe the execution cost after those first calls.
[Phase 2 summary](@ref "Phase 2 summary") · [Follow-up fixes](@ref "Follow-up fixes").

Constructors reuse compiled adaptive loops across callbacks. Julia still
compiles the small sampling kernel for a new callback type and any numerical
paths that the package's precompile workload did not exercise.
[First-call results](@ref "First-call results").

### Building a sysimage

A Julia sysimage can reduce import and first-call latency for repeated
sessions. Include a small execution script that exercises the operations
you use. PackageCompiler records compiled methods as it runs the script.
For example, save the following as `workload.jl`.

```julia
using Chebfun
f = chebfun(sin)
g = chebfun2((x, y) -> cos(x * y))
sum(f)
sum2(g)
N = chebop(u -> diff(u, 2) - u, [-1, 1], "dirichlet")
N \ 1
```

From the checkout, instantiate Chebfun and install PackageCompiler in a
separate environment. These commands name the Linux image explicitly.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=@chebfun-sysimage -e 'using Pkg; Pkg.add("PackageCompiler")'
julia --project=@chebfun-sysimage -e '
    using PackageCompiler
    create_sysimage(:Chebfun; project=pwd(),
        sysimage_path=abspath("ChebfunSysimage.so"),
        precompile_execution_file=abspath("workload.jl"))
'
julia --project=. --sysimage=ChebfunSysimage.so
```

The root Makefile can run the same build.

```sh
make sysimage SYSIMAGE=ChebfunSysimage.so SYSIMAGE_WORKLOAD=workload.jl
```

Start Julia with `--sysimage` and use `using Chebfun` as usual. Aim to exercise each
solver, representation, and numeric type you need in the execution script.
Julia can compile additional methods on their first call, including methods
for new callbacks. Rebuild the image after changing Julia or updating
Chebfun or its dependencies because the image embeds the versions used
at build time. [PackageCompiler sysimage manual](https://julialang.github.io/PackageCompiler.jl/stable/sysimages.html).
