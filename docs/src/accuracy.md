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

## Genoa benchmark before Phase 2

Measured on 4 December 2026 (UTC) on `worker7138`, a dual-socket AMD EPYC
9474F (Genoa) node with 96 physical and logical CPUs. The Julia run used
Julia 1.13.0, Chebfun.jl commit `fe249d0ca847c3a53e84b50e5cdf7c680f406811`,
OpenBLAS 0.3.30, and FFTW 3.3.11. The MATLAB run used R2025a, MATLAB
Chebfun commit `7574c77680d7e82b79626300bf255498271a72df`, MKL 2024.1,
and FFTW 3.3.8. These measurements predate Phase 2.
[Single-thread CSV](https://github.com/xuanzhaogao/chebfun.jl/blob/main/docs/figures/data/genoa-single.csv) ·
[Machine-default CSV](https://github.com/xuanzhaogao/chebfun.jl/blob/main/docs/figures/data/genoa-default.csv).

The single-thread configuration used one Julia, BLAS, FFTW, and MATLAB
computational thread. The benchmark launcher's default configuration
used 96 Julia, BLAS, and FFTW threads on this node, with automatic MATLAB
FFTW threading and a 96-thread MATLAB computational limit. A ratio is the
warmed MATLAB median divided by the warmed Julia median. Values above 1
favor Julia. A case agrees when its output shapes match and its sampled
values meet the absolute and relative tolerances. The geometric means include
agreeing cases with at least five warmed samples from each engine.

| Area | Cases | Single agree | Single timed | Single ratio | Default agree | Default timed | Default ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Construction | 9 | 9 | 9 | 2.66× | 9 | 9 | 0.432× |
| Arithmetic | 5 | 5 | 5 | 5.10× | 5 | 5 | 1.11× |
| Calculus | 6 | 6 | 6 | 3.96× | 6 | 6 | 1.63× |
| Roots | 3 | 3 | 3 | 1.50× | 3 | 3 | 0.850× |
| Quasimatrix | 3 | 3 | 3 | 3.51× | 3 | 3 | 0.115× |
| Approximation | 7 | 7 | 7 | 3.09× | 7 | 7 | 2.09× |
| Quadrature | 6 | 6 | 6 | 1.23× | 6 | 6 | 0.614× |
| Transforms | 7 | 7 | 7 | 0.648× | 7 | 7 | 0.108× |
| Discretization | 4 | 4 | 4 | 0.604× | 4 | 4 | 0.608× |
| Operators | 6 | 6 | 6 | 5.08× | 6 | 6 | 1.02× |
| ODE solvers | 3 | 3 | 3 | 0.739× | 3 | 3 | 0.424× |
| Chebfun2 | 7 | 7 | 7 | 2.74× | 7 | 7 | 0.203× |
| Chebfun3 | 3 | 3 | 3 | 1.52× | 3 | 3 | 0.475× |
| Sphere | 3 | 3 | 3 | 1.04× | 3 | 3 | 0.0831× |
| Disk | 3 | 3 | 3 | 0.463× | 3 | 3 | 0.0213× |
| Ball | 3 | 3 | 3 | 0.469× | 3 | 2 | 0.0136× |
| SPIN | 3 | 3 | 3 | 1.91× | 3 | 3 | 0.207× |
| Gallery | 5 | 5 | 5 | 2.16× | 5 | 5 | 0.267× |
| **Overall** | **86** | **86** | **86** | **1.85×** | **86** | **85** | **0.385×** |

![Per-case MATLAB over Julia warmed median ratios by area, for single-thread and default runs on the same log scale](assets/genoa-ratios.png)

Each mark represents one case. The dashed line shows equal runtime. The
open diamond shows the default `ballfun_cartesian` ratio from three
Julia samples, which is excluded from the geometric means.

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

## First-call latency

First-call time includes compilation that remains after loading the
precompiled package. In the Phase 2 runs, the first simple constructor and
DCT-II call got faster, while strict precompile, the cached umbrella import,
and the first legacy trigonometric construction took longer than at the
start. The first large Jacobi rule still took about 4.3 seconds, mostly
recompiling. For repeated work in one session, warmed timings describe
the execution cost after those first calls.
