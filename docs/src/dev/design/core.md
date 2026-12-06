# ChebfunCore design proposal

Phase 2a proposes typed local polynomial and Fourier representations and shared
numerical kernels in `ChebfunCore`. The monorepo dependency graph stays as
described in [Architecture](../architecture.md). The `Chebfun` umbrella keeps
the MATLAB-style API, and its ported tests retain their original tolerances.
Native kernels may change floating-point evaluation order when those tests
and the accuracy checks below pass.

## Current implementation

| Type or state | Declared storage and values used today |
| --- | --- |
| `OneFun → SmoothFun → ChebTech` | Abstract hierarchy. `ChebTech1` and `ChebTech2` are mutable. Both hold `coeffs::NumMat` and `ishappy::Bool`. |
| `NumMat` | `Union{Matrix{Float64},Matrix{ComplexF64}}`. `floatmat` converts numbers and vectors to matrices, promotes to double precision, and narrows all-real complex data. Scalar functions have one column. Empty default objects have a real 0 × 0 matrix. The union is small enough for Julia to split in some callers. |
| `TrigTech` | Mutable `values::NumMat`, `coeffs::NumMat`, `ishappy::Bool`, `isReal::Vector{Bool}`. Values and coefficients can have different element types. Real samples can produce complex Fourier coefficients. `isReal` is a per-column mask, including for mixed outputs. |
| `VecOp{F}`, `ValsCoeffs` | `VecOp.f::F` already stores the concrete callable. `ValsCoeffs.values::Any` and `coeffs::Any` hold optional numeric samples and coefficients, often `nothing` and a vector or matrix. |
| `ChebPref`, `ChebfunPref`, `TechPrefsProxy` | `ChebPref` is abstract. Mutable `ChebfunPref.prefList::MStruct` holds the MATLAB tree. `TechPrefsProxy.pref::ChebfunPref` resolves tech defaults and overrides on each property read. The defaults are in a lazily initialized `Ref{Union{Nothing,MStruct}}`. |
| `MStruct`, construction data | `MStruct.__dict::Dict{Symbol,Any}`. Tech preferences contain integers, Booleans, floating-point tolerances, strings and optional callbacks. Construction data defaults to `hscale=1.0`, `vscale=0.0`. Scale and tolerance code also handles per-column rows. `hscale`, `vscale` and `epslevel` live in construction data, queries or checks. They are absent from the technology fields today. |
| Function and plan storage | Core's operator hook is `Ref{Union{Nothing,Tuple{Function,Function,Type}}}`. The FFT cache uses abstract `Tuple` values containing a plan and buffers. The warning state and dense integration caches are also shared mutable dictionaries. `ChebStyle` is a fieldless broadcast marker. `ChebfunError` holds an identifier and a message. |

Adaptive construction in `chebtech/core.jl` and `trigtech/core.jl` repeatedly
samples, normalizes, transforms and checks coefficients. Each round can copy
samples and coefficients, create NaN/Inf masks, and recompute tolerances.
`evalop` stacks pointwise results and can fall back to complex evaluation on
a real-domain error. Legacy arithmetic copies mutable headers before assigning
fields and shares their arrays until it creates replacement storage.
`Chebfun1D` supplies scale and preference data and keeps technology objects
inside its local pieces. Higher packages also access the arrays directly.
For example, DiskFun and SphereFun calculus assign to technology coefficients.
The typed API must coexist with these call sites during migration.

### Genoa baseline

The [benchmark suite](https://github.com/xuanzhaogao/chebfun.jl/tree/fe249d0/benchmark)
ran on `worker7138` (AMD EPYC 9474F, 96 cores) with Julia 1.13.0, FFTW
3.3.11 and MATLAB R2025a. The report is
`worker7138-20261204T010826Z/{single,default}/comparison.{md,csv}`.
The baseline revision `fe249d0` predates the FFT thread fix and monorepo
split. All 86 numerical probes agreed in both modes. The overall geometric
mean MATLAB/Julia speedup was **1.85×** on one thread and **0.385×** at default
settings (85 eligible cases). The transforms means were **0.648×** and
**0.108×**, and discretization means were **0.604×** and **0.608×**. The
default run configured 96 Julia, BLAS and FFTW threads, so its slowdowns
combine several effects. The periodic differentiation matrix already beats
MATLAB in both modes.

| Case and size | Single Julia (ms) | MATLAB/Julia, single / default | Single Julia allocation (MB/call) |
| --- | ---: | ---: | ---: |
| `chebpts` 262,145; first kind 131,072 | 11.29 / 5.44 | 0.324 / 0.231; 1.17 / 0.231 | 31.5 / 17.3 |
| `legpts` 65,536 | 1.44 | 1.02 / 1.09 | 12.6 |
| `jacpts` 32,768, α=0.25, β=0.75 | 115.75 | 0.968 / 0.729 | 436.8 |
| DCT-II, inverse II, DCT-I, each with 16 columns of length 16,384 | 15.54 / 9.26 / 11.20 | 0.526 / 0.104; 1.15 / 0.158; 0.786 / 0.125 | 67.5 / 62.1 / 56.6 |
| `cheb2leg`, `leg2cheb`, each with 8 columns of length 4,096 | 51.62 / 59.68 | 0.489 / 0.023; 0.314 / 0.025 | 315.0 / 317.3 |
| NUFFT types 1 and 2, 32,768 | 14.23 / 11.61 | 0.791 / 0.393; 0.831 / 0.379 | 91.2 / 79.7 |
| `diffmat` Chebyshev, 1,024 × 1,024 | 86.48 | 0.232 / 0.212 | 117.6 |
| `ultraS_diffmat` 131,072, order 4 | 11.76 | 0.436 / 0.526 | 63.9 |
| `ultraS_convertmat` 65,536, orders 0:4 | 19.02 | 0.578 / 0.551 | 120.5 |

Allocation figures come from `single/julia.tsv` in the same report. The
Genoa `jacpts` first call took 14.93 s versus 0.116 s warmed. Its first call
was measured after preceding cases in the same process. It was timed
separately from package import.

### Current runtime and inference measurements

I profiled the same 14 numerical cases on revision `0f2d785` with Julia
1.13.0 on `ccmlin078` (Xeon Gold 6234). Each call was warmed before
profiling, with one pinned core, one BLAS thread, one FFTW thread and
`Profile` sampling at 0.2 ms. The counts below are inclusive samples
and can overlap. They identify hot paths on the post-fix code.

| Cases | Sampled hot paths and allocation source |
| --- | --- |
| `chebpts`, first kind | `quadwts` appears in 2,129/3,247 and 1,689/3,626 samples respectively. FFT butterflies, copies and GC are visible. The second-kind power-of-two inverse expands a half-spectrum and takes the complex path. |
| `legpts`, `jacpts` | Legendre spends 747/2,615 samples on `besselroots` and 590 on `polyval`. In Jacobi, `_jacpts_asy1` accounts for 6,574/6,651 across its four evaluator call sites. Broadcasts and slices build trigonometric terms and repeated matrices, contributing to 436.8 MB per call. |
| DCT-II, inverse II, DCT-I | Column FFT dispatch accounts for 2,284/3,738, 2,123/4,020 and 2,406/4,098 samples. Reversal, reflection, padding, copies across the FFT boundary and symmetry correction contribute to 57–68 MB per call. |
| `cheb2leg`, `leg2cheb` | The inverse-FFT calls inside the rank loop account for 2,133/4,660 and 2,306/4,128 samples. Repeated padded products, inverse transforms, output slicing and factor setup allocate about 315–317 MB. |
| NUFFT types 1 and 2 | The low-rank factors and their Chebyshev recurrence share time with apply and the FFT calls. Both consume tens of MB of intermediates per call, even at one input column. |
| Dense Chebyshev `diffmat` | The weight-ratio comprehension alone accounts for 1,742/2,326 samples. This route allocates 4,199,512 objects and 117.6 MB for an 8.4 MB result. The angle differences and dense rotation/reciprocal work also show up. |
| Ultraspherical matrices | Sparse superdiagonal assembly accounts for 2,240/3,538 samples in differentiation. Conversion repeatedly builds triplet vectors and multiplies banded sparse matrices. |

SnoopCompileCore 3.1.4 / SnoopCompile 3.2.10 on the same revision traced
fresh callers after package import, with the existing workloads enabled.
The isolated Jacobi benchmark call took **6.12 s**, including **5.73 s**
reported compilation and **1.71 s** of SnoopCompile inference. Broadcast
materialization (0.78 s exclusive) and the boundary evaluator
`_jacpts_feval_asy2` (0.34 s) led inference. The warm hotspot is the
interior evaluator. A fresh `chebtech2(x -> exp(-20x*x))` call spent
0.105 s in inference, with `populate`, `refine`, and both refinements
among the highest exclusive costs even with the default nested strategy.
These observations make branch-specific specialization and workload
coverage measurable.

Return-type probes in that process found `Any` for
`p.chebfuneps` on both `MStruct` and `ChebfunPref`,
`p.refinementFunction` on `MStruct`, and `chebpts(n; nargout=k)`
with runtime integers. The factory lookup inferred `Function`, and
`f.coeffs` on `ChebTech2` and `evalop(sin,x::Vector{Float64})`
inferred the real/complex matrix union. The return of the typed-vector
`_fft_exec` probe was concrete. Its shared plan cache still uses abstract
tuple storage and copies the result under a lock. Focus first on
dictionary reads and dynamic callbacks inside construction, arity-changing
forwarders, and array work before changing already-concrete leaf returns.

The earlier latency work (`274fc52`) traced the umbrella identity
constructor in a diagnostic build with its workload disabled. It
recorded roughly 31–35 s of inference after the annotations and function
barriers, down from 52.6 s. The trace included keyword parsing and
downstream constructor candidates as well as Core coefficient transforms.
Reproduce that experiment in a scratch checkout before assigning any
fraction of the time to Core. The workload-enabled identity path was
54 ms on Julia 1.13 in that work.

To repeat the probes, execute each selected case's `julia_setup` and
warm its `julia` body from `benchmark/cases.toml`. Sample repeated calls
with `Profile.init(delay=0.0002)` and record `@timed` bytes and allocation
counts after warmup. For cold analysis, import each package and
SnoopCompile first, then use `@snoop_inference` on the first call, record
`@timed` compilation separately and inspect `accumulate_by_source(Method,
flatten(trace))`. Use explicit callable signatures for inferred return
types.

## Typed representations and preferences

Use immutable `Chebyshev1{T,C,R,S}` and `Chebyshev2{T,C,R,S}` native
types in Core. Use `C<:Union{Vector{T},Matrix{T}}` for owned, contiguous
coefficient storage, vector for scalar outputs and matrix for array-valued
outputs. A one-column matrix explicitly represents a single-component
array-valued function. `R` is the real precision of `T`.
`FourierSeries{R,C,Q}` stores centered complex coefficients in a
`Vector{Complex{R}}` or `Matrix{Complex{R}}`. Its concrete `Q` records
scalar real/complex output or all-real/complex matrix output with column
metadata for mixed outputs. At real coordinates, a mixed matrix returns
complex storage with the real columns projected to zero imaginary part.
At complex coordinates, evaluate the complex continuation of every column.
Keep the current frequency order and even-length Nyquist convention.
Derive samples from coefficients on request. The existing `TrigTech`
retains both arrays and their assignment behavior. Its compatibility
methods keep the existing `feval` and `horner` mask handling.

| Metadata | Native representation and lifetime |
| --- | --- |
| `ishappy` | `Bool` in the series. Preserve empty, fixed-length and exhausted-refinement cases. |
| `hscale` | `R` in a typed construction context, shared across components. The local polynomial domain is fixed. |
| `vscale`, `epslevel` | `S` is `R` for scalars and `Vector{R}` for arrays. Keep running scales in construction state. Result metadata stores `vscale::S` and `epslevel::Union{Nothing,S}` where the convergence check produced an effective tolerance. Supplied values or coefficients can bypass the check. |
| Output component shape | Vector coefficients mean scalar output. Matrix coefficients mean flat components. For a batch, rows are points and columns are components. Compatibility and higher packages own matrix and tensor shapes, including flattening and restoring callback outputs. |
| Work arrays | Mutable typed refinement and evaluation workspaces, separate from the returned approximation. Reuse buffers within one operation or through explicit workspace ownership. |

Raw metadata and shapes are checked at construction. Inputs to public
constructors are copied or transferred through an internal ownership
path. Accessors return copies by default, and internal kernels may borrow
read-only views. Immutable headers keep a complex promotion or coefficient
replacement from invalidating scale or reality metadata. Arithmetic
builds a new result with the promoted type and fresh or invalidated
metadata. Coefficient lengths, column counts, thread counts and tolerance
values remain runtime data, which limits specialization growth. A mutable
parametric header would still need replacement to change storage type and
would retain the risk of stale metadata. The existing mutable MATLAB
objects provide compatibility for clients that rely on field assignment.

Phase 2 supports `Float64` and `ComplexF64` on the native series paths.
Add `Float32` end to end for construction, evaluation, coefficient
arithmetic and Chebyshev/Fourier transforms, including `ComplexF32` as the
Fourier storage and natural complex promotion type. Use typed constants,
`eps(R)`, and FFTW single-precision plans on those paths. Explicit input
precision or a typed constructor controls adaptive sampling. The first
successful batch selects scalar or array-valued storage and, when the
caller leaves it unspecified, real or complex output. Subsequent batches
must keep the component width and be convertible to the selected output
type, with a shape or conversion error on mismatch. Specify a complex
output type for callbacks that can start real and later return complex
values. Dispatch on the concrete callback in the sampling worker. Support
`BigFloat` and `Complex{BigFloat}` coordinates in direct evaluation of
stored series at the caller's active precision. This widens the evaluation
arithmetic for the stored coefficients. BigFloat series construction and
transforms are deferred pending a separate plan for arbitrary-precision
transforms. Specialized quadrature, roots, extrema and basis conversions
can use double precision until their single-precision paths are validated.
Legacy constructors still convert to double. The compatibility path retains
its runtime promotion, real narrowing and exception behavior.

### Preference normalization

`ApproximationOptions{R,E,F,H}` is immutable, with concrete tolerance
storage `E` and strategy types `F,H`. Use a small enum for built-in modes,
and concrete callable fields for custom modes. Keep independent
`ExecutionOptions` for workspace and thread policy. Merge legacy
preferences exactly once at a public adapter or construction boundary, then
dispatch to a worker with typed options. Copy per-column overrides before
starting computation. Preserve the precedence of factory, selected tech,
user tech, and per-call overrides, along with current unknown-option
warnings and MATLAB callback/error contracts.

| MATLAB property | Native option or owner |
| --- | --- |
| `chebfuneps` | `rtol::E` (real scalar or real vector), default `eps(R)`. Normalize per-column lengths in construction. Compatibility keeps `2^-52`. |
| `minSamples`, `maxLength` | `min_samples::Int`, `max_length::Int`, with defaults 17 and 65,537 (Chebyshev) or 65,536 (Fourier). |
| `fixedLength` | `fixed_length::Union{Nothing,Int}`; legacy `NaN` becomes `nothing`. |
| `extrapolate`, `sampleTest`, `useTurbo` | `extrapolate`, `sample_test`, `turbo` as `Bool`. Preserve technology-specific applicability and existing defaults. |
| `refinementFunction`, `happinessCheck` | `refinement::F` and `convergence::H`. Normalize built-in spellings (including `nested`, `resampling`, `standard`, `classic`, `strict`, `loose`, `plateau` where supported). A legacy custom callback can keep its original signature via a typed adapter or the legacy path. |
| `tech`, `techPrefs`, `gridType` | Choose the series family at entry. Normalize `techPrefs` into the options above. Treat TrigTech's `gridType` default 2 as a compatibility field unless a numerical consumer is identified. |
| `data.hscale`, `data.vscale`; `epslevel` | `hscale` and `vscale` in the construction context, `epslevel` computed by the convergence rule. |
| `domain`, `splitting`, `splitPrefs`, `blowup`, `blowupPrefs`, `enableDeltaFunctions`, `deltaPrefs`, `enableFunqui`, `cheb2Prefs`, `cheb3Prefs` | Higher-level compatibility preferences. `ChebfunPref` still exposes the MATLAB tree for its callers. Core receives only the local scale and technology options. |

The native defaults are ordinary values. The MATLAB defaults API still
presents a process-wide mutable preference interface. Snapshot under a
short lock if legacy defaults can be changed concurrently, then release it
before callbacks, planning or kernels. Keep arbitrary extras and
callback-specific data in compatibility state. Normalizing these options
must preserve the existing NaN, Inf, endpoint extrapolation and sample-test
behavior.

## Native API and compatibility

Core exports the new names below and adds methods to the existing Base
and LinearAlgebra generics. Distinct constructor and operation names let
old bindings stay available in the umbrella and during the downstream
transition. Independent operations give callers a stable result type.

| MATLAB-style call in `Chebfun` | Proposed `ChebfunCore` call and result |
| --- | --- |
| `chebtech1(op,data,pref)`, `chebtech2(...)`, `trigtech(...)` | `approximate(Chebyshev2, op; options, context, value_type)` and corresponding families. Accept callable structs as well as functions. `VecOp` remains available for batched sampling. |
| `chebtech2(values)`, `chebtech2(ValsCoeffs(nothing,c))` | `from_values(Chebyshev2, values)`, `from_coefficients(Chebyshev2, c)`. `coefficients(f)` and `samplevalues(f)` expose copies in native shape. |
| `feval(f,x)`, `feval_mat(f,x)`, `clenshaw`, `bary` | `f(x)`, `evaluate!(dest,f,x; workspace, execution)`, and `barycentric!` for interpolation data. For a batch vector of points, return a vector for scalar series and a points-by-components matrix otherwise. At a scalar point return a scalar or a component vector. Legacy adapters retain row and N-D layout rules. |
| `chebpts(n; nargout=1/2/3/4)`, `trigpts`, `legpts`, `jacpts`, other point families | `nodes(grid,n)`, `quadrature(grid,n) -> (x,w)`, `barycentric_weights(grid,n)`, and `angles(grid,n)` where defined. Use grid values such as `ChebyshevGrid{K,R}`, `LegendreGrid{R}` and `JacobiGrid{R}` with a typed interval. Put Jacobi parameters in the grid and method selection in a typed quadrature option. A shared worker can produce nodes plus auxiliary data in one pass when the legacy caller asks for several outputs. |
| `vals2coeffs`, `coeffs2vals`, `chebfun_dct/idct/dst/idst`, `leg2cheb/cheb2leg`, `chebfun_nufft` | `values_to_coefficients!`, `coefficients_to_values!`, `cosine_transform[!]`, analogous sine and inverse operations, `convert_basis[!]`, and typed plan/apply interfaces for reusable nonuniform transforms. Use explicit kinds, direction and normalization. |
| `standardChop`, `prolong`, `diffmat`, `ultraS_diffmat/convertmat` | `chop_index` with optional workspace, `resize_series`, `differentiation_matrix(grid,n; order)`. Core handles numerical collocation. Operators owns the ultraspherical public methods. |
| `plus`, `minus`, `mtimes`, `times`, `rdivide` | `+`, `-`, scalar multiplication/division and pointwise broadcast through the native series operations. The adapter handles MATLAB matrix products. |
| `diff(f,k,1)`, `cumsum(f)`, `sum(f,1)` | `diff(f,k)` (order defaults to 1), `cumsum(f)` (one primitive anchored at `−1`), `sum(f)` (integral over `[-1,1]`). The first two return a series of the same family and scalar/component layout. `sum` returns one number or a vector of component integrals, including a vector of length one for one-column storage. |
| `roots(f,...)` | `roots(f)` returns the sorted real roots in `[-1,1]`, initially as `Vector{Float64}` for a scalar series or `Vector{Vector{Float64}}` in component order. Use `[0.0]` for an identically zero component and an empty vector for a nonzero constant. Complex/out-of-domain roots and legacy option parsing stay on the compatibility path in this phase. |
| `minandmax`, `min`, `max` | `extrema(f)` returns `(lo, hi)` for real-valued series, with numbers for scalar output and vectors for component output. `minimum`/`maximum` return one of these values. `findmin`/`findmax` return `(value, coordinate)` with both entries scalar or both component vectors. Complex extrema by magnitude stay on the compatibility path in this phase. |
| `norm`, `vscale` | `LinearAlgebra.norm(f)` and `norm(f, 2)` return one real number, the square root of the integral of the sum of squared component magnitudes. Other norm orders and matrix/operator norms are deferred in Core. `vscale(f)` gives a real scalar or a vector of per-component sample scales. |
| `length`, `disp` | `length(f) == ncoefficients(f)` counts coefficient rows, including Fourier modes in the stored convention. `show(io, f)` and `show(io, MIME"text/plain"(), f)` summarize the family, coefficient count, component width and value type without sampling. |

Expose `eltype(f)` for its scalar value type at real coordinates and
`ncomponents(f)` for output width. Call the series to evaluate it. Index
and iterate over the array returned by `coefficients(f)`. Equality
compares the stored expansion and output kind. Use `isapprox` on values
to check sampled numerical agreement.

For `cumsum(f::FourierSeries)`, compare the magnitude of the zero-frequency
coefficient in each component `j` with `10 * vscale_j * eps(R)`. Signal
`DomainError` if any component exceeds the threshold, since its primitive
cannot remain periodic. Set accepted roundoff means to zero, divide the
nonzero-frequency modes by `im * π * k`, and choose the constant term so
the primitive is zero at `−1` in every component. Promote even-length
storage to an odd length when the resulting Nyquist sine requires
separate positive and negative modes. The Chebyshev primitive uses the
same anchor and supports nonzero means. `diff(f, 0)` returns `f`.

For native `diff(f::FourierSeries, k)` with even length `N = 2m`, the
stored Nyquist coefficient `a` represents `a * cos(π * m * x)`, including
when `a` is complex. For odd `k`, if any component has a nonzero Nyquist
coefficient, expand the series to length `N + 1`. Put `a / 2` in each of
the `−m` and `+m` modes for every component, then multiply each mode `j`
by `(im * π * j)^k`. The two differentiated Nyquist modes represent a
sine term. Even orders can keep the single cosine coefficient because
the two mode factors agree. A zero Nyquist row needs no expansion.

The compatibility adapter selects the continuous or column operation
before entering a worker. `diff(f,k,dim)` and `sum(f,dim)` use continuous
calculus for `dim=1`. Legacy `TrigTech` differentiation keeps MATLAB's
even-length storage and multiplies the stored Nyquist row by
`(im * π * (−N/2))^k`, with the existing real-column handling. The column
variants difference or reduce the columns to another legacy series.
`cumsum(f,2)` means a column prefix sum for `ChebTech`, where the second
argument is `dim`. For `TrigTech` it means order two of the continuous integral.
`cumsum(f,m,2)` on `TrigTech` applies `m` column prefix sums.
The legacy Fourier integral keeps its
order-specific mode factors and Nyquist treatment, checks the input mean,
anchors the returned primitive at `−1`, and preserves
`CHEBFUN:TRIGTECH:cumsum:meanNotZero`. The order-two call can succeed
when the first anchored primitive has nonzero mean, so preserve the
direct worker. The adapters restore integral and extrema rows,
`minandmax`'s two-row matrices and NaN-padded multicomponent roots.
`ChebFun` keeps its own norm methods.

Native mutating methods validate output shape and element type at entry.
They reject unsupported aliases between destination, coordinates,
coefficients and workspace. Use borrowed views or pack non-contiguous
input once into workspace when a kernel needs unit stride. Plan-taking
calls have a concrete return type. Keep runtime `nargout`, positional
strings, empty placeholders, MATLAB column/row conversions and
`MStruct` merges in adapters. A small typed request or dispatch on the grid
and output operation selects workers. Use a function barrier for a runtime
order or family. Avoid making arbitrary user integers type parameters.

## Performance plan

### Evaluation, chopping and coefficient operations

Native scalar points and homogeneous vectors accept `Float32`, `Float64`,
`BigFloat` and their complex counterparts. Convert fixed-width integer
coordinates to the coefficient's real precision. For floating coordinates
`X`, compute at `promote_type(R, real(X))`, where `R` is the real
coefficient type and `real(X)` denotes the real component type of `X`.
Use the complex counterpart for a complex coordinate type or complex output
kind. A Chebyshev series with `Float32` coefficients at `Float32` points
gives `Float32` output. One with `ComplexF32` coefficients at `Float64`
points gives `ComplexF64` output. `evaluate!` requires a destination of the
promoted value type. Apply the same precision rule to the direct Fourier
recurrence. Run the BigFloat recurrences serially.

Keep the scalar Clenshaw recurrence for single points and small batches.
For large batches, move the degree loop outside a cache-sized block of
points. Use `@simd` over the independent point updates, reusing the two
recurrence buffers. Write directly into output columns through views.
Use typed Clenshaw for all native Chebyshev inputs outside the initial
NDCT eligibility rule. Its constants, recurrence buffers and result use
the promoted types without a hard-coded `Float64` floor. Native NDCT is
eligible only for finite `Float64` coefficients and an entire `Float64`
coordinate batch of finite real points in `[-1,1]`, and only above a
verified crossover in coefficient count and batch size. Complex or mixed
precision, and batches containing any extrapolation or nonfinite point,
take Clenshaw. The current NDCT drops the imaginary part of `acos(x)` and
uses `ComplexF64` scratch. With `T₁(x) = x` padded to 4,001 coefficients
at 4,001 points, it returned approximately `1` at `1.5` and `0` at
`0.3im`, and narrowed `BigFloat` coordinates to `Float64`. Qualify any
future extension of the NDCT gate separately. Try explicit `muladd` in a
separate benchmark and gate it on the parity checks. The initial kernel
uses ordinary IEEE operations and Base SIMD. A new SIMD dependency would
require a measured benefit over that kernel.

In barycentric evaluation, use a blocked streaming loop with a denominator
per point and numerator per component. Hoist shared node and weight work.
Handle exact-node hits by copying the sample and avoid evaluating the
singular term. Preserve NaN behavior and arbitrary-grid weight ordering.
For a small number of points, retain the scalar path to avoid setup and
measure the current BLAS formulation separately. Preserve summation order
when tests are sensitive to cancellation.

In `standardChop`, fill a typed envelope workspace and normalize it in
place. Keep the reverse running maximum, plateau scan, first-minimum tie
handling and log-based scoring. These dependent parts benefit from
allocation removal. Vectorize independent magnitude/normalization passes
and parallelize across columns only for sufficiently large work. Buffer
slices in coefficient arithmetic, prolongation, differentiation and
integration should write directly to a fresh result or caller-provided
destination. Keep the input and output separate where recurrences depend
on old coefficients. Preserve exact parity zeros and endpoint handling.

### Transform plans

The [Phase 2 follow-up](@ref "Follow-up fixes") records the final FFTW threading
policy and supersedes the original planner restrictions below.

Keep the warm-plan reuse from `c4aeabe` and its follow-ups. The existing
FFT helper uses `num_threads=1` below `2^17` on supported backends. Replace
that planning path to meet the shared-settings contract below. Use the
legacy length threshold as a benchmark reference. Batched DCTs, real
transforms and conversions need their own thresholds.

| Path | Candidate change and numerical check |
| --- | --- |
| Chebyshev transforms and DCT/DST | Use typed FFTW real-to-real plans in the first dimension for the routes selected below. Fuse reversal, scaling and symmetry correction. Keep the existing algorithms for layouts where r2r regresses runtime and preserve the optional parity path's original grouping. Apply the planning contract to both numerical routes. |
| `chebpts` / Clenshaw–Curtis and Fejér | Write nodes and weights directly to requested outputs. Retain the corresponding quadrature formula. Avoid complex round trips and redundant spectrum expansion when the real/symmetric structure is known. Skip weights entirely for node-only calls. Verify weight sums, endpoint factors, symmetry and polynomial moments. |
| `leg2cheb`, `cheb2leg` | Retain fast Toeplitz–Hankel and direct branches. Separate setup (low-rank factors and Toeplitz spectrum) from apply. Reuse setup by size, direction, precision and normalization when callers opt into a reusable plan. Preallocate Cholesky columns and use typed, batched FFT workspaces across the rank terms and refill padding in place. Separate setup and apply timing. Verify both directions, normalization options and round trips near branch thresholds. |
| NDCT/NUFFT | Reuse plans, low-rank factors, phase arrays and dense-complex scratch on repeated applications to a fixed grid. Evaluate native typed plan objects through `mul!` or a typed equivalent. Preserve the legacy pair of apply/adjoint callbacks and solver stopping rules where requested. |

Use `FFTW.ESTIMATE` initially, and `mul!` or in-place execution when
layout and input ownership allow it. Typed plan/workspace structs carry
kind, sizes, precision, transformed dimensions, batch/strides, placement,
flags, applicable alignment and backend thread count. An explicit plan
workspace owns its buffers and permits one apply at a time. Use one workspace per
concurrent apply or independent execution buffers with a shared compatible
plan after verification. Offer allocation-free warmed kernels where
caller-owned output and scratch make that possible. Leaving a convenience
method with one result allocation is fine.

Keep any convenience cache process-local and bounded in entries and
bytes. Share immutable plan handles only within their layout/precision
contract. Hold its lock for bookkeeping and lease buffers exclusively,
then release it before planning or execution. Return leases in `finally`,
and copy results only when returning storage that would otherwise be
reused. Retain a strong plan reference throughout execution. Reuse a
compatible cached plan verified to use one thread regardless of the
caller's current setting. On a miss, the owning task uses `trylock` on
FFTW.jl's planner lock and checks the configured count under that lock.
Create a one-thread plan only when the backend can verify the count is
already one. Omit `num_threads` when planning. In FFTW.jl 1.10.0 that
keyword temporarily changes the shared count, even with the planner
lock held. Use a version-qualified lock binding or a supported upstream
API with the same guarantee. [FFTW.jl planner implementation](https://github.com/JuliaMath/FFTW.jl/blob/v1.10.0/src/fft.jl#L176-L201),
[FFTW thread safety](https://www.fftw.org/doc/Thread-safety.html).

On a miss with an unavailable lock or an unverifiable or non-one count,
use a serial transform kernel independent of FFTW and threaded BLAS.
Qualify this fallback for supported sizes and tolerances before enabling
the route. Existing FFT-based fallbacks need the same safe planning or
serial kernel. The owning task prepares all plans and buffers before
spawning workers. A caller's `FFTW.set_num_threads(f, n)` scope owns the
planner lock, so child tasks under that scope use prepared workspaces,
cached plans or the nonblocking serial fallback. Keep FFTW 3.3.8 on its
existing comparison backend with its original grouping and qualify any
use of that backend in a worker separately.

For acceptance, observe the caller's planner count from another task
throughout cold planning with the count set to one and again on a cold
miss with the count above one. Verify the count stays at its starting
value, BLAS settings stay fixed, and a cold miss completes while the
caller holds the lock and waits. Exercise concurrent misses and
prepared execution under the same scope. The four-thread scratch probe
observed only 1 during guarded planning and only 3 on the fallback
route. Its negative control using `num_threads=1` observed both 3 and 1.
The fallback probe used a small direct DCT-II reference.

### Work partitioning

Use a bounded number of contiguous range or column chunks with
`Threads.@spawn` on Julia's default pool, joined before returning. Each
chunk owns its scratch and writes disjoint destinations. Keep exceptions
observable and release temporary buffers even when a task fails.
Choose the axis with enough work and good memory locality. Use ordinary
worker functions and explicit workspace arguments so that task migration
cannot invalidate scratch ownership. A scheduler dependency such as
OhMyThreads can be reconsidered if the Base implementation has a measured
shortcoming. [Julia task migration](https://docs.julialang.org/en/v1.11/manual/multi-threading/#man-task-migration).

Core automatically partitions eligible work above a measured crossover
when `Threads.nthreads() > 1`. Cap each operation's chunk count at the
available default-pool threads. A process-wide Core switch and
`ExecutionOptions(threading=:serial)` can each force serial execution.
Snapshot the global switch at entry and propagate the resulting budget
through inner calls. Each chunk runs serially, uses prepared one-thread
FFT plans and avoids threaded BLAS. Work that needs internally threaded
backend calls stays outside chunk workers. A forced-serial path uses
serial kernels or verified one-thread plans. Core never sets global
FFTW or BLAS thread settings, including through a dependency's initialization.
Julia schedules the tasks alongside the caller's tasks. Callbacks remain
serial because they may mutate state or start their own tasks.

| Work | Initial policy to validate on Genoa |
| --- | --- |
| Clenshaw and barycentric batches | Sweep 4,096–65,536 points. Start with a serial cutoff of about 16,384 points and two million updates for four Clenshaw chunks. Use the same sweep to derive a separate barycentric threshold. Require enough output points per chunk in addition to the operation count. Tune against the speedup and task-allocation curves for real and complex data. |
| Multicolumn arithmetic, fits and transforms | Compare column chunks with point chunks and batching. Only create tasks when each chunk has enough work, starting near the same operation budget as evaluation. Use FFTW batches before adding tasks around independent small transforms. |
| Large `legpts` / `jacpts` | Measure the selected package defaults serially. For retained asymptotic paths, sweep 1,024, 4,096 and 16,384 nodes before partitioning independent interior work. Keep angular corrections and reflection. For Jacobi retain each half's stopping and final sign checks with barriers and deterministic max/first-tie reductions across chunks. |
| Large FFT / DCT | Measure across `2^14…2^20`, widths 1/4/16 and 1/2/4/8 Julia threads. Compare a serial batch with task chunks over independent columns using one-thread plans. Use the serial plan for a single transform until there is a verified decomposition with a measured crossover. Benchmark plan setup and application separately. |

For the retained Jacobi branches, start with typed `n::Int`, floating
parameters, fixed tuple returns and a function barrier after method and
special-case selection. Hoist `PHI` and other iteration-invariant terms. Replace slices,
`repeat` matrices and per-term small matrix products in
`_jacpts_feval_asy1` with typed loops over reusable buffers or per-node
blocks. Retain the hi/lo correction and convergence tests. Establish
serial gains first. For the selected default route, target
`jacpts(32768, 0.25, 0.75)` first-call latency below 1 s after package
import in a precompiled fresh process. Require warmed runtime at or
below the current one-thread baseline on the same hardware.

### Matrix construction and latency

Move the dense collocation hot loop behind a typed worker once weights and
angles are normalized. Fuse differences, reciprocal and weight ratio for
the first derivative and fill reflected entries without allocating a
rotated matrix. Preserve the angular difference formula, flipping trick
and negative row sum. Higher orders still need the recurrence inputs, so
reuse their buffers and retain the arithmetic until checked. Scale in
place and build the boundary rows separately. Keep rectangular, Legendre
and periodic routes working. Evaluate threading over contiguous output
columns for large first derivatives after removing boxing and temporary
matrices, with an independent deterministic diagonal reduction.

Keep the `ultraS` API in `ChebfunOperators`. For differentiation, fill
the known single superdiagonal directly in CSC format. For conversion,
evaluate the upper bands in sequence and write CSC columns with sorted
row indices. Preserve the inclusive `K1:K2` sequence, sparse shape,
nonzero policy and operation order where needed. Test full small matrices,
large applications to coefficient vectors and operator/solver regressions.
The direct first-derivative and sparse-band work can ship independently of
the series API.

Place PrecompileTools workloads after function barriers. Cover typed
real/complex construction and transforms, one vector and one batched
layout, and the selected Legendre and Jacobi paths on small inputs
that enter the relevant branches. Include both first-kind FFTW
adapters through their compatibility entry points. Precompile code
while leaving FFT plans and workspaces process-local. Retain the current
inference limit while auditing each transition. With the workload
disabled in a scratch snapshot, compare traces to expose dynamism that cached machine code
masks. With the workload enabled, measure package import, first call,
warmed runtime, clean precompile wall time and cache size independently.
Check a fresh callable type as well as the precompiled examples.

### Prototype results and acceptance targets

These are scratch measurements on the Xeon workstation above
(FFTW 3.3.11, OpenBLAS at one thread). BenchmarkTools measured 20–25
warmed samples of one call each, with the Clenshaw and DCT sweep pinned to
four physical cores on one socket. Dense differentiation and chop ran
pinned to one core. Buffers and plans were constructed before timing
where specified. Allocations include Julia-managed memory only.

| Case | Current median and allocation | Prototype median and allocation | Checked result |
| --- | ---: | ---: | --- |
| Clenshaw, 33 coefficients × 64 points | 3.60 µs, 576 B | 0.46 µs buffered SIMD, 0 B. Four tasks took 5.50 µs. | Elementwise identical for the tested inputs. |
| Clenshaw, 129 × 4,096 | 1,383 µs, 32.8 kB | 91.6 µs buffered SIMD, 0 B. Four tasks took 213 µs. | Same recurrence, blocking 64 points at a time. |
| Clenshaw, 129 × 16,384 | 5,583 µs, 131 kB | 366 µs buffered SIMD, 0 B. Four tasks took 213 µs, 2.0 kB. | Elementwise identical for the tested inputs. |
| Real DCT-II, 16 columns of length 16,384 | 27.0 ms, 67.5 MB | 2.24 ms preplanned batch on one thread, 0 B. Four FFT threads took 0.83 ms, 2.0 kB. | FFTW REDFT10 along dimension 1, scaled by ½. Max difference from the port was 1.82e-12. |
| First Chebyshev derivative, 1,024 × 1,024 | 144 ms, 117.6 MB | 17.9 ms fused assembly, 8.45 MB | Full matrix equal to `diffmat(1024)`, also checked at sizes 2, 3, 16 and 17. |
| Ultraspherical derivative, 131,072, order 4 | 36.6 ms, 63.9 MB | 0.67 ms direct CSC, 3.15 MB | Sparse matrix equal to `ultraS_diffmat(131072, 4)`. |
| `standardChop`, 16,384 with a roundoff tail | 223 µs, 429 kB | 71.8 µs reusable envelope, 8.9 kB | Same cutoff for tested zeros, constants, decays and decays with a roundoff tail. The ramp still allocates. |

The DCT prototype uses a batched FFTW `REDFT10` along dimension 1 with
the output scaled by one half. It covers one kind and input family. The `diffmat`
prototype covers an unbordered, default-interval first derivative.
Use these results to set initial same-host targets on the normal
entry points. Aim for at least 2× warmed improvement on the measured large
Clenshaw, DCT-II and dense derivative cases, and at least 5× for direct
sparse differentiation, with output-scale storage for both matrix
paths. Confirm the DCT timing with setup, then against the original
transform and coefficient/value tests. Apply the warmed speed target to
the full first-kind adapter and keep the second-kind route
layout-dependent. Add tasks only where they beat
serial SIMD or serial batching repeatably. The initial target is at
least 1.2× over the corresponding serial kernel above its chosen
threshold. A four-task REDFT10 probe on the Xeon, using independent
prepared one-thread plans and 16 columns, took 1.07 ms versus 2.09 ms
serial at length 16,384. It matched the serial result exactly, also at
1,024 and 65,536, and ran alongside a caller-owned quadrature task
without changing FFTW/BLAS settings. Include partitioning and setup
before setting the crossover. Aim for at least 2× warmed improvement
for the large default Legendre node/weight route on the same host.
Retain shape-specific fallbacks for DCT-I where the allocation reduction
yields little time savings. Measure the cost of the serial fallback with
a non-one caller planner count. Use the measured plan-apply times to guide
basis and NUFFT work, with separate end-to-end regression gates.

## Reuse of existing Julia packages

Accept a replacement at the original MATLAB-test tolerances. Preserve
observable ordering, normalization, shapes, method selections and auxiliary
outputs in the compatibility adapter. The default numerical kernel can
change. Keep the optional FFTW 3.3.8 parity path for comparisons that
explicitly request it.

### Evaluation

The scratch environment used revision `69b522a` on `ccmlin078` (Xeon
Gold 6234, Linux x86-64), Julia 1.13.0, FastGaussQuadrature 1.3.0,
FastTransforms 0.17.7, FastTransforms_jll 0.6.4+0, FFTW.jl 1.10.0
and active FFTW 3.3.11. Julia, FFTW, OpenBLAS and OpenMP each used one
thread for the single-thread timings. The harness restored the FFTW setting after
importing FastTransforms and capped its C library separately. Core must
meet its threading contract without these benchmark-only settings.

The scratch shim redirected call sites in the ported test files and kept
their fixtures, assertions and tolerances. The table names mixed routes
where an original method still supplied some results. Benchmarks returned
nodes and quadrature weights together, and timed setup plus apply unless a
reusable plan is specified. They used the input expressions in
`benchmark/cases.toml`, with affinity to logical CPU 11 for the paired
MATLAB cases and medians of up to nine warmed, one-call samples
(BenchmarkTools, `evals=1`, 0.8 s sampling budget). Use the replay
project and shell settings below. Run `tests_serial.jl --base`
for the baseline, `tests_serial.jl --parity` with `HERM_SCALE=1 TRANSPOSE=1`
for the package replay, and `fft_tests.jl --fft vals2coeffs coeffs2vals dct dst`
for direct FFTW. Run `dst_imag.jl` and `laguerre_gate.jl` for the additional
edge cases. The order probes are `laguerre_order.jl` and
`laguerre_matlab.jl` (fixture generated by `check.m`).
`quadrature_pointwise.jl` uses the fixtures from `quadrature_reference.m`
and the high-precision Chebyshev formulas. `laguerre_pointwise.jl` checks
the 1,000-node tail and the selected fallback. Run `dst_imag.m` in MATLAB
for the matching imaginary-input reference. Run `planner_cold.jl` with
`--threads=4`.

| Chebfun API | Candidate and Phase 2 decision | Original test checks and adapter |
| --- | --- | --- |
| `legpts` | **Wrap** `gausslegendre` for qualified default nodes and weights. | 30/30. The warmed gain supports adoption. Cover the full adapter in the precompile workload. Derive normalized alternating barycentric weights from `sqrt(w*(1-x)*(1+x))` on the reference interval, then map nodes and weights. At one million nodes the barycentric max difference was `1.1e-14` and the last angle from `acos(x)` had relative error `2.5e-6`. Keep the existing worker for the fourth output. |
| `jacpts` | **Wrap** `gaussjacobi` for validated Float64 defaults. | 30/30 with one-point, symmetric second-kind and method routes retained. Use the same barycentric identity, and scale interval weights by half-width to the power `α+β+1`. Keep symmetric special cases and fallbacks. With `α,β=(-0.99,-0.98)` the normalized first moment missed by `9.9e-12` at 42 nodes. At `max(α,β) ≥ 5` the package rejects `n > 4000`. |
| `hermpts` | **Keep our own**. | 15/16 with `gausshermite`. At `n=42` the second-moment error is `2.220446e-15` against a strict `< 2.220446e-15` bound even after mass normalization. For three outputs, `unweightedgausshermite` supplies the factor for `sqrt(w_unweighted)*exp(-x^2/2)` before underflow. Chebfun's `prob` scales physicist nodes **and** weights by `sqrt(2)`. The package's `normalize=true` gives unit mass. Both Chebfun convention checks passed through the scaling adapter. |
| `lagpts` | **Keep our own** for Phase 2. | 14/14 with the exploratory normalized, moment-gated adapter, including both semi-infinite interval orientations. At `n=1,000` for both α=0 and α=0.3, node 997 missed MATLAB and a 256-bit reference by `2.38e-8` despite passing the moment gate. Any future adapter must normalize by `gamma(α+1)/sum(w)` before forming alternating normalized `sqrt(x*w)`. For `[-Inf, b]` return `b - x`, `exp(b)*w` and the original barycentric weights in the original index order. All three ordered outputs agreed with MATLAB at `n=42, b=1`. |
| `radaupts` | **Keep our own** adapter over the selected Jacobi kernel. | 9/9 with `gaussradau(n)` and its weighted overload. Interior barycentric magnitudes are proportional to `sqrt(w*(1-x))`, with the endpoint recovered from the zero sum. The weighted package route uses a tridiagonal eigensolve. Keeping the existing shifted-Jacobi construction gives one implementation across weights and retains its endpoint formulas. |
| `lobpts` | **Keep our own** adapter over the selected Jacobi kernel. | 9/9 with `gausslobatto(n)` for Legendre and the existing weighted route. Interior barycentric magnitudes are proportional to `sqrt(w)`, with endpoints from the zeroth and first sums. The package has a Legendre rule, and its large unweighted case loses the port's symmetric ultraspherical fast path. |
| `chebpts` | **Keep our own** grids and Clenshaw–Curtis/Fejér formulas. **Adopt** `gausschebyshevt/u/v/w` for pointwise-qualified native weighted Gauss–Jacobi rules. | 22/22 substituting T nodes and U interior nodes plus endpoints while retaining the original integration and barycentric weights. The four Gaussian rules reproduced moments 0–2 of their respective Jacobi measures within `4.5e-16` absolute at 42 points. Preserve native angles, symmetry, domain and piecewise mapping. |
| `vals2coeffs` | **Wrap** FFTW REDFT10 for first kind with precompile coverage. **Keep our own** second-kind default and qualify REDFT00 per layout. | FastTransforms `chebyshevtransform` needs row reversal, dimension 1 and parity cleanup. The uncorrected second-kind shim failed the exact-zero assertion with residual `7.0e-17`. The direct FFTW shim with parity cleanup passed all 22 forward checks. |
| `coeffs2vals` | **Wrap** FFTW REDFT01 for first kind with precompile coverage. **Keep our own** second-kind default and qualify REDFT00 per layout. | All 22 inverse checks passed for `ichebyshevtransform` with order adaptation and for the direct FFTW shim. Restore increasing-node order, scale the constant and last modes as appropriate, and enforce real/imaginary and even/odd symmetry. Bypass the plan for empty and length-one inputs. |
| `chebfun_dct/idct` | **Wrap** FFTW REDFT00/10/01/11 for I–IV. | 32/32, including inverse and complex checks. Divide raw results by two and use the port's inverse scale. The shim retained the V–VIII branches. |
| `chebfun_dst/idst` | **Wrap** FFTW RODFT00/10/01/11 for I–IV. | 31/31 with the forward half-scale and existing inverse factors. For DST-I, extract the real part for real input and the imaginary part when the nonreal input satisfies `isreal(im .* u)`. IDST-I uses that result scaled by `2/(n+1)`. Both calls returned real values for `im .* [1, 2, 3]` in Julia and MATLAB. Retain the V–VIII branches and the existing IDST-VIII error. |
| `cheb2leg` | **Keep our own** pending a safe FastTransforms dependency route. | 12/12 with the library plan. Preserve the one-row no-op and map `norm*` to `normleg=true`. Plan reuse saves work and storage. |
| `leg2cheb` | **Keep our own** pending the same dependency change. | 14/14 including `transpose(plan_leg2cheb(...))` at lengths 10 and 514. Map `trans*` to the transpose, retain singleton scaling and validate combined normalization and transpose before migration. |
| `ultra2ultra` | **Keep our own** pending the same dependency change. | 4/4 with positive-parameter plans, including complex coefficients. Keep the Chebyshev limit at `λ=0` on the existing path. |
| `jac2jac` | **Keep our own** pending the same dependency change. | 4/4 including the existing fractional and integer order probes. The eight-column one-shot was 2.13× faster with FastTransforms. Plan by length and all four parameters. |
| `cheb2jac` | **Keep our own** pending the same dependency change. | 6/6. The eight-column one-shot was 2.03× faster with FastTransforms. At length 4,096 a seven-point polynomial evaluation against a BigFloat recurrence gave scaled errors `2.7e-8` for the port and `2.3e-13` for FastTransforms. Map the polynomial normalization and keep singleton behavior. |
| `jac2cheb` | **Keep our own** pending the same dependency change. | 4/4. The eight-column one-shot was 2.57× faster with FastTransforms. Reuse the inverse-direction plan where repeated sizes and parameters make setup worthwhile. |
| `chebfun_nufft` types 1, 2, 3 | **Keep our own** and reconsider FastTransforms as a plan backend. | 18/18 on the Ruiz-Antolín–Townsend family with the same negative Fourier sign and tolerance. The rectangular type-2 check used the existing kernel. Keep independent plan scratch, rectangular support, the compatibility closure and inverse solver. |
| `chebfun_nufft2` | **Keep our own**. | The FastTransforms 2D API takes two separable axes, while the original test uses arbitrary paired matrix coordinates. The port's check passed on its own. |
| `paduapts` | **Keep our own**, and use the result as an optimization reference. | 1/1 with `paduapoints`, covering ordering at degree 2, mapping a box, and construction at degrees 6 and 150. Odd degrees 1 and 7 initially differed by 2 in a coordinate. Reflecting the first coordinate and sorting the pairs in descending order brought both within `1.2e-16`. Supply the degree-zero case and checkerboard mask `isodd(i+j)` in the adapter. |

Preserve Legendre and Jacobi `GW`, `REC` and `ASY` selectors by
dispatching to the named port algorithms, including small-size and
special-case precedence. Preserve explicit `default` where the parser
distinguishes it from omission. Keep Hermite's `GW`, `REC`, `GLR`, `LAG`
and `ASY` and Laguerre's `GW`, `REC`, `GLR`, `RH` and `EXP`
routes, including compressed `RECW`, `RHW` and `EXPW` outputs. Keep
validation, warning IDs and argument defaults at that boundary.

#### Quadrature qualification

Qualify each backend version, numerical branch, size and parameter range
before enabling it. Keep the original tests and tolerances. Supplement
the moment checks with ordered, pointwise node and weight comparisons
against MATLAB or a higher-precision reference. Check every entry in
small rules and samples from both tails and the interior of large rules.
Cover transitions in size, method and parameters, and compare each
requested auxiliary output and mapped rule. Check every sampled node even
if its weight rounds to zero. Qualify these ranges offline and dispatch
to the port outside them. Include Radau and Lobatto outputs when switching
their underlying Jacobi kernel. Repeat the comparisons on backend upgrades.

The replay uses `abs(x[i] - xref[i]) ≤ tol * max(1, abs(xref[i]))`
and absolute weight error at most `tol` on the reference interval.
Here `tol` is `1e-14` for Legendre and native weighted Chebyshev,
`1e-12` for Jacobi and `1e3 * chebfunpref().chebfuneps` for Laguerre.
Also require each weight error to be at most `1e-10 * abs(wref[i])`,
with a floor of one Float64 subnormal spacing. Resolve discrepancies
with a higher-precision reference when MATLAB itself loses accuracy.
In the replay, all nine Legendre cases through one million and eleven
Jacobi cases through 200,000 met these bounds against R2025a. Jacobi
at `n=42, (α,β)=(-0.99,-0.98)` missed the absolute weight bound
by about two orders of magnitude. All twenty Chebyshev T/U/V/W cases
met the bounds against 256-bit formulas. At one million nodes U's
largest sampled relative weight error was `9.98e-11`. Check neighboring
large sizes before enabling a range there.

For Laguerre, after normalization require finite nodes and weights and
relative errors at most `tol` in moments 0–2, using `Γ(α+k+1)`
for moment `k`. A future adapter falls back before interval mapping if
either its inputs are outside a pointwise-qualified range or its runtime
moment check fails. The regression checks the last four nodes for both
1,000-node rules, including node 997 whose correctly rounded Float64
weight is zero. The port's node 997 errors against the 256-bit recurrence
were below `4e-12`. At `n=100, α=0` normalization corrected the raw
mass error of `4.11e-13`, while absolute first- and second-moment errors
were `4.08e-13` and `8.81e-13`. The prototype used the port for this
case and for nonfinite nodes at `n=2000, α=5`. At `n=8,192, α=0`,
weight 14 differed from MATLAB by `1.26e-11` and matched the 256-bit
reference to rounding accuracy. That size still needs independent
pointwise qualification across the rule.

### Workstation timings

The same pinned CPU ran MATLAB R2025a (25.1.0.2943329) separately
with one computational thread and nine samples per case. Times are
milliseconds. The right column divides the historical single-thread
Genoa MATLAB median by the Xeon candidate median. For Hermite and
Laguerre, the archived `worker7138-20261204T010826Z/single/comparison.csv`
gives MATLAB medians of 21.403 and 17.872 ms. The Laguerre row reports
the initial timing before normalization and the moment gate. Its
corrected end-to-end timing is reported separately below.

| Case | Julia port | Candidate | Reused plan apply | MATLAB, Xeon | Genoa MATLAB / Xeon candidate |
| --- | ---: | ---: | ---: | ---: | ---: |
| `chebpts`, 262,145 | 12.81 | 17.96 | — | 11.00 | 0.20× |
| `chebpts` first kind, 131,072 | 7.60 | 7.96 | — | 12.10 | 0.80× |
| `legpts`, 65,536 | 7.46 | 1.44 | — | 3.11 | 1.02× |
| `jacpts`, 32,768, (0.25, 0.75) | 230.29 | 163.39 | — | 290.93 | 0.69× |
| `hermpts`, 16,384 | 13.86 | 25.29 | — | 38.79 | 0.85× |
| `lagpts`, 8,192, α=0 | 5.90 | 5.48 | — | 73.77 | 3.26× |
| DCT-II, 16,384 × 16 | 67.77 | 2.49 | 2.25 | 13.91 | 3.28× |
| IDCT-II, 16,384 × 16 | 23.32 | 2.70 | 2.25 | 24.03 | 3.95× |
| DCT-I, 16,384 × 16 | 24.89 | 23.23 | 23.17 | 21.92 | 0.38× |
| `cheb2leg`, 4,096 × 8 | 142.11 | 160.33 | 17.35 | 80.49 | 0.16× |
| `leg2cheb`, 4,096 × 8 | 141.97 | 159.72 | 17.88 | 30.90 | 0.12× |
| NUFFT I, 32,768 | 23.65 | 26.65 | 5.64 | 25.27 | 0.42× |
| NUFFT II, 32,768 | 22.78 | 24.94 | 4.76 | 22.10 | 0.39× |

- Across the quadrature sweep at `10/100/1,000/10,000/100,000`
  nodes, port/candidate speedups were about
  `4.7/4.8/3.5/2.5/2.3×` for Legendre and
  `2.7/26/1.2/1.3/1.2×` for Jacobi at (0.25, 0.75).
  Jacobi at 100 nodes uses candidate recurrence and port asymptotics.
  Legendre at one million took 62.59/17.31 ms and allocated 192/32 MB.
  Hermite took 83/156 ms at 100,000.
- At 1,000 nodes Laguerre took 29.5/0.71 ms for α=0 and
  170/0.77 ms for α=0.3. At 100,000 the α=0 rule took 52.7/70.5 ms.
  The port raised its convergence error at (100,000, 0.3), where
  the candidate produced finite nodes and relative errors below
  `2.7e-14` in mass and first moment. Candidate-only timings at one
  million were 703/745 ms for α=0/0.3. At 10,000 points, Radau took
  81/64 ms and Lobatto 22/45 ms. The default switches should account
  for size, parameter range, speed and accuracy.
- In three pinned repeats, the Laguerre prototype with normalization
  and the moment gate had port / candidate medians of
  29.18 / 0.686 ms at `n=1,000, α=0`, 165.16 / 0.744 ms at
  `n=1,000, α=0.3`, and 6.00 / 5.55 ms at `n=8,192, α=0`.
  These timings describe the exploratory route. Keep the port for both
  1,000-node cases because of the tail-node failures. Reconsider a
  Laguerre rollout only for pointwise-qualified ranges with an
  end-to-end speedup and acceptable first-call cost.
- The standalone DCT-I candidate cut Julia allocation
  from 56.6 MB to 2.1 MB at 16,384 × 16. Direct FFTW DST I–IV took
  24.23/2.42/2.38/2.39 ms versus 33.08/68.89/27.08/90.67 ms.
- For single-column order 4,096, the port took 59/52/53/66 ms for
  `ultra2ultra/jac2jac/cheb2jac/jac2cheb`. The corresponding
  FastTransforms one-shots took 143–144 ms, including C plan setup.
  Prepared applies with input copied to a reusable destination took
  2.28–2.32 ms. Inputs use the Legendre benchmark's first component,
  λ from 0.5 to 1 and Jacobi parameters as in the Jacobi benchmark
  with target (0.4, 0.7) for Jacobi-to-Jacobi. For eight columns,
  port / FastTransforms medians were 356.14 / 167.05 ms for
  `jac2jac`, 336.88 / 165.65 ms for `cheb2jac` and 431.12 / 167.91 ms
  for `jac2cheb`. A pinned rerun preserved the ordering in all three
  cases (394–480 ms for the port, 159–166 ms for FastTransforms). The
  import side effect still defers adoption.
  NUFFT III (1,024) took 8.31/4.60 ms with a 2.79 ms prepared apply.
  At degree 150 Padua generation took 1.17/0.085 ms.

The direct FFTW Chebyshev adapter timings below include planning, row
reversal, endpoint scaling and symmetry handling on the same
16,384 × 16 Float64 input as the DCT benchmark. `bench_cheb_fftw.jl`
ran three times on CPU 11, with nine one-call samples per route per
run and the order reversed with the `reverse` flag on the second run.
Times are medians of
the three run medians in ms, with their ranges in parentheses.

| Chebyshev transform | Julia port | Direct FFTW adapter | Julia allocation, port / adapter |
| --- | ---: | ---: | ---: |
| First-kind values to coefficients | 49.28 (48.90–50.22) | 4.74 (3.89–5.41) | 63.3 / 10.5 MB |
| First-kind coefficients to values | 28.32 (18.39–28.35) | 3.31 (3.25–5.18) | 55.8 / 6.3 MB |
| Second-kind values to coefficients | 27.44 (25.64–30.88) | 24.65 (24.18–24.72) | 60.8 / 10.5 MB |
| Second-kind coefficients to values | 23.80 (23.66–25.01) | 24.16 (23.99–24.53) | 52.4 / 6.3 MB |

First-kind FFTW improved both directions even against the fastest
observed port samples (14.77 ms forward, 13.68 ms inverse). Second-kind
FFTW reduced allocation, while timings overlapped and the inverse
median was slightly higher. Keep the current second-kind algorithm as
the default at this layout pending repeatable end-to-end wins. The four
FFTW results differed from the port by at most `2.7e-16` in relative
max norm. In the original `bench.jl` run, the full FastTransforms
adapters took 3.92/2.88 ms forward/inverse for first kind and
24.90/23.94 ms for second kind. The paired port times in that run were
14.99/13.68 and 23.20/20.03 ms.

The original ordered first-call timings were plan-primed for the
transform candidates. The matched first-call medians below use three
fresh processes per route on CPU 11 via `cold_transforms.jl`, reversing
the route order in the second pair. Both routes for each case
import the same packages and prepare inputs before timing a single
`@time Base.invokelatest(f)`. The timed call includes JIT, plan creation
where applicable, the full adapter and application. Quadrature requests
nodes and weights (`nargout=2`), including normalization and the moment
gate in the exploratory Laguerre route. The first-kind rows use the full
direct FFTW adapters and the same matrices as the warmed runs. Times are
in seconds.

| Case | Ordered run, port / candidate | Fresh after import, port / candidate |
| --- | ---: | ---: |
| `legpts`, 65,536 | — | 7.31 / 7.77 |
| `lagpts`, 8,192, α=0 | — | 12.15 / 13.58 |
| `vals2coeffs`, first kind, 16,384 × 16 | — | 0.113 / 0.482 |
| `coeffs2vals`, first kind, 16,384 × 16 | — | 0.111 / 0.625 |
| DCT-II, 16,384 × 16 | 0.105 / 0.0032 | 1.05 / 1.16 |
| `cheb2leg`, 4,096 × 8 | 0.777 / 0.209 | 6.16 / 0.231 |
| NUFFT I, 32,768 | 2.06 / 0.43 | 2.67 / 4.19 |

The ordered Jacobi calls took 6.18/0.54 s. In separate fresh processes
the Jacobi port and direct `gaussjacobi` took 28.5/11.0 s after
import. Both need targeted precompile workload coverage for the 1 s
target. For Legendre, Laguerre and both first-kind conversions, the
candidate's higher first-call cost was dominated by compilation. Repeat
the full first-call measurements for rollout candidates after adding
adapter workload coverage.
Large GC-heavy cases varied. For example, the warmed DCT-II
port ranged from 17.15 to 73.71 ms in the original run and the
candidate from 2.45 to 2.64 ms.

Run the harnesses from the checkout root. Extract `review-round3.tar.gz`
to the directory assigned to `r` below. The archive contains the scripts,
fixtures and pinned scratch manifest. Use the default compiled-module
and package-image settings. The Laguerre timing scripts replay the
exploratory adapter.

```sh
r=/tmp/codex-core-design2/replay
p="$r/round2"
python3 "$r/rebase-project.py" "$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
j() { taskset -c 11 julia --project="$r/latest" --startup-file=no --threads=1 "$@"; }
j -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
j "$p/quadrature_pointwise.jl"
j "$p/laguerre_pointwise.jl"
j "$r/bench.jl"
j "$p/bench_cheb_fftw.jl"
j "$p/bench_cheb_fftw.jl" reverse
j "$p/bench_cheb_fftw.jl"
bash "$p/cold-series.sh" legpts lagpts vals2coeffs coeffs2vals dct cheb2leg nufft1
j "$p/jacbench.jl"
for trial in 1 2 3; do j "$p/bench_laguerre.jl"; done
for trial in 1 2 3; do j "$p/load.jl"; done
module load matlab/R2025a
mkdir -p "$p/matlab-prefs"
export CHEBFUN_MATLAB=/path/to/matlab-chebfun CHEBFUN_REPLAY_DIR="$p"
MATLAB_PREFDIR="$p/matlab-prefs" \
    taskset -c 11 matlab -singleCompThread -batch \
    "addpath(getenv('CHEBFUN_REPLAY_DIR')); quadrature_reference; check; run_candidates_matlab"
```

### Dependencies and execution

FastGaussQuadrature is MIT-licensed and pure Julia. It adds StaticArrays
and StaticArraysCore to Core's closure. Its registered 1.3.0 tree is
`4916117dd032ec5959b7633aedbbac408ca5ddeb` and upstream had commits in
2026. Its recurrence paths returned Float32 and BigFloat for the small
Legendre, Hermite, Laguerre, Jacobi, Radau and Chebyshev probes. Large
generic paths differ. In particular the Float64-specific Jacobi asymptotic
dispatch re-enters its generic promotion method for already-promoted
Float32 or BigFloat. Keep those types off that path. Dispatch large-parameter
eigensolves outside chunk tasks. [FastGaussQuadrature source and license](https://github.com/JuliaApproximation/FastGaussQuadrature.jl).

FastTransforms.jl and its C library are MIT-licensed. Version 0.17.7
was tagged in November 2026. Its extra dependencies include
BandedMatrices, ArrayLayouts, LazyArrays, ToeplitzMatrices, GenericFFT
and FastTransforms_jll, whose native closure includes OpenMP, MPFR and
OpenBLAS. The JLL's artifact manifest lists Linux x86-64/aarch64 with
glibc and musl, macOS x86-64/aarch64, and Windows x86-64/i686. It has
no Windows aarch64 entry. This evaluation loaded Linux x86-64 glibc.
[FastTransforms.jl v0.17.7](https://github.com/JuliaApproximation/FastTransforms.jl/tree/v0.17.7),
[C library license](https://github.com/MikaelSlevinsky/FastTransforms/blob/master/LICENSE),
[JLL artifact manifest](https://github.com/JuliaBinaryWrappers/FastTransforms_jll.jl/blob/FastTransforms-v0.6.4%2B0/Artifacts.toml).

The FastTransforms import changed the shared FFTW planner count from
1 to 16 in a one-Julia-thread process. Its initializer also sets the
C library's OpenMP count from host CPU count. NUFFT planning inherits
the configured FFTW count and its plans carry mutable scratch. Require
an upstream change or a separately verified backend that preserves caller
settings and can enforce one thread per worker before adding this
dependency to Core. Explicitly verify concurrent application with
independent workspaces. Keep serial outer execution for unsupported
native backends. [FastTransforms initialization and plan bindings](https://github.com/JuliaApproximation/FastTransforms.jl/blob/v0.17.7/src/libfasttransforms.jl),
[NUFFT plans](https://github.com/JuliaApproximation/FastTransforms.jl/blob/v0.17.7/src/nufft.jl).

The FastTransforms basis plans returned Float32 and MPFR-backed BigFloat
at length 32. Legendre round-trip errors were about `2.4e-7` and
`1.6e-76`, respectively. NUFFT I–III preserved both precisions at this
size. The first-kind Chebyshev transforms also round-tripped BigFloat
at `1.6e-76`, and the second kind raised `UndefRefError` forward and
`MethodError` inverse. FFTW.jl's native r2r transforms support Float32
and Float64 (plus their complex equivalents). Its generic entry converted
BigFloat to Float64 in the probe. Guard the native API against this
conversion. FFTW.jl 1.10.0 was tagged in September 2025 and upstream
had commits in 2026. It is an existing MIT-licensed dependency,
with the same FFTW binary license and no new imports for r2r.
[FFTW.jl plans and licensing](https://github.com/JuliaMath/FFTW.jl/tree/v1.10.0).

In three fresh precompiled processes, median sequential `@time using`
was 0.66 s for Core, then +0.20 s for FastGaussQuadrature and +2.01 s
for FastTransforms. The hard-dependency closures would add three manifest
entries including FastGaussQuadrature, then another 21 including
FastTransforms. In a scratch depot with installed sources and artifacts
and an empty compiled cache, sequential `Pkg.precompile` calls took
59.1 s for Core, +8.8 s for FastGaussQuadrature and +45.2 s for
FastTransforms. These increments measure the dependency code before
adding any Core adapter workload. FFTW r2r adds no dependency load.

To repeat the dependency precompile measurement, use the same scratch
project and shell settings as above. Use two precompile workers with
affinity to CPUs 2 and 3 on the same workstation.

```sh
cache=$(mktemp -d "$p/precompile-depot.XXXXXX")
installed=$(j -e 'print(first(Base.DEPOT_PATH))')
for dir in artifacts packages registries; do
    ln -s "$installed/$dir" "$cache/$dir"
done
JULIA_NUM_PRECOMPILE_TASKS=2 JULIA_DEPOT_PATH="$cache:" \
    taskset -c 2,3 julia --project="$r/latest" --startup-file=no --threads=1 -e '
        using Pkg
        Pkg.offline(true)
        for name in ("ChebfunCore", "FastGaussQuadrature", "FastTransforms")
            @time Pkg.precompile(name; strict=true)
        end
    '
```

| Later phase | Candidate and next gate |
| --- | --- |
| Ultraspherical operators | [BandedMatrices.jl](https://github.com/JuliaLinearAlgebra/BandedMatrices.jl) for banded assembly and solves. Check bandwidth, sparse API interoperability and boundary bordering. |
| ODE solvers | [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl) or its Verner sublibrary. Check the embedded pairs, dense values and derivatives, and controller behavior before switching. |
| Rational approximation | [BaryRational.jl](https://github.com/macd/BaryRational.jl) for AAA. Check support-point selection, cleanup, pole/residue outputs and tolerances. |
| Nonuniform transforms | [FINUFFT.jl](https://github.com/ludvigak/FINUFFT.jl) or [NFFT.jl](https://github.com/JuliaMath/NFFT.jl). Check grid and mode conventions, adjoints, plan reuse, accuracy and controllable threading. |

## Phase 2, step 2 implementation

FastTransforms 0.17.7 is a required Core dependency. Core starts it during
initialization. Core holds the FFTW.jl 1.10 planner lock while reading the
count, loading FastTransforms, and restoring the count. The import waits
for another task's scoped planner setting to expire before taking the
snapshot. Core's FFTW.jl compatibility bound follows the 1.10 lock API.
If FastTransforms is already loaded or the active backend lacks the
query (FFTW 3.3.8), Core restores FFTW.jl's fresh-load default of one thread.
The FastTransforms C library uses `CHEBFUN_FASTTRANSFORMS_THREADS` when set,
otherwise the first value of `OMP_NUM_THREADS`, with one thread as the
default. Its basis conversions run outside Julia chunk workers. Core's transform chunks use
prepared one-thread FFTW plans. The transform precompile workload runs in
the FastTransforms extension, after the dependency has added its methods
to the shared FFT and linear algebra generics. The FFTW 3.3.8 preference
also makes the selected system threading library's symbols visible to
FastTransforms, which links FFTW's base library.

The compatibility FFT and r2r caches lease process-local workspaces and
evict the least recently used idle workspace when they reach capacity.
New FFTW plans use the caller's existing one-thread setting. A cold miss
under a foreign planner lock or a non-one count uses the port with a serial
radix-2 or Bluestein FFT. The serial fallback scales extreme inputs by a
power of two to protect intermediates and clears imaginary roundoff on
forward transforms of circularly conjugate-symmetric inputs. A finite
impulse at the first sample returns its exact value at every frequency,
bypassing both scaling and phase arithmetic. Bluestein can mix real and
imaginary components that differ by hundreds of orders of magnitude.
For example, the cold length-37 transform of a second-sample impulse
`complex(1e308, 1e-300)` can lose the imaginary DC component.
The fallback transforms finite components once and adds exceptional
components at their DFT phases. Zero phase weights contribute zero.
At length 37, `fft([Inf; ones(36)])` returns infinities, including at DC,
as in R2025a. FFTW's butterfly schedules can change nonfinite propagation
at other layouts. The cold fallback can return a different pattern of
Inf and NaN components. The third bin of a real FFT of
`[1, 1, 1, Inf, 1]` is `complex(Inf, -Inf)` on the cold fallback and
`complex(NaN, -Inf)` with a warm FFTW plan and R2025a. On the bundled
FFTW, a length-32 real FFT of `[Inf; ones(31)]` gave 5 infinities and
12 NaNs with `ESTIMATE`. With `ESTIMATE | NO_SIMD`, all 17 bins were
infinite, as in the serial fallback. FFTW 3.3.8 keeps the original grouping and ported
algorithms for bit parity. DCT and DST I–IV use native r2r on the FFTW
provider, as do first-kind Chebyshev conversions. The MKL provider uses
the ported FFT adapters. Compatibility entry points pack offset axes
into one-based arrays before reaching either adapter. DCT-IV,
DST-IV, DCT-VII and DST-VI use the precision of MATLAB's double-precision
assignment work arrays. Their corresponding inverse branches inherit that
precision. The remaining DCT/DST routes preserve single precision through
the singleton and empty bypasses, native transforms and FFT fallbacks.
Singleton IDCT-I applies the port's real narrowing before the singular
inverse scale. First-kind adapters retain their compatibility double precision.
Second-kind transforms retain the port.

The six basis conversions use size-, parameter-, option- and
precision-specific FastTransforms plans. Cache entries lease the native
handle through the whole apply. BigFloat conversion packs both components
at the plan's precision before the in-place multiply. The combined
Legendre normalization and transpose applies the normalization diagonal
to the input, as in the port. The ultraspherical zero-parameter limit
retains its existing Jacobi scaling.

The fast Float64 Jacobi plans accept lengths through 128 with all
parameters in `[-0.99, 2]`, and lengths 129–4,096 with parameters in
`[-0.75, 1]`. Other finite inputs with valid Jacobi parameters, and
nonfinite fast results from finite inputs, use the source polynomial
recurrence in the target coefficient basis. This Clenshaw recurrence
uses linear workspace, skips exact trailing zeros, and avoids the
large gamma products in the port. At length 4,096 with `(25, 25)`, it
preserves padded constants exactly in both directions. On input
`c[k] = sin(k/7)/k^2` at the same length and parameters, the new
`cheb2jac` and `jac2cheb` coefficient errors against 256-bit reference
plans were `1.93e-18` and `4.51e-13` in relative max norm. The
corresponding errors on the base revision were `5.80e31` and `2.33e38`.

The recurrence forms small shifts directly from `1 + α` and `1 + β`.
For the first two Float64 exponents above −1, converting `T₁` gave a
maximum pointwise error of `5.55e-17` at 11 points in 256-bit evaluation.
The fallback retains its wider coefficients if narrowing would overflow.
For Float32 input `P₁₂₇` with `(α, β) = (50, 25)`, all 128 coefficients
were finite in Float64, with relative error `1.55e-15` at `x = 1`.

The round-three sweep used lengths 32, 512, 513, 1,024 and 4,096, and
all pairs from `{-0.95, -0.5, 0, 0.25, 0.75, 2, 5, 10, 25, 50}`.
All 1,000 conversions of the same decaying series returned finite
coefficients. At seven points, including both endpoints, 256-bit
evaluation used the error scale `max(1, |p(x)|, sum(abs, c .* basis(x)))`.
Against `65aa9e8`, the worst scaled errors fell from 1.00 to
`3.98e-13` for `cheb2jac` and from 1.00 to `3.83e-11` for
`jac2cheb`. At the largest parameters, severe cancellation can
still produce a large error relative to the value of the polynomial
at individual points in Float64.

At length 4,096 with `(α,β)=(0.25,0.75)`, seven pointwise comparisons
against a 256-bit recurrence, including both endpoints, gave scaled
`cheb2jac` errors of `2.69e-8` for the port, `2.69e-8` for MATLAB
R2025a and `1.35e-13` for the new adapter.

With a single FFTW/BLAS thread, the length-1,024 type-III NUFFT probe
took 9.34 ms on the port and 4.60 ms with FastTransforms, with seven
128-bit direct evaluations giving scaled errors of `6.25e-15` and
`6.08e-15`. A paired sweep at 1,024, 2,048, 4,096 and 8,192
points gave 2.3–3.1× speedups and scaled errors below `6.1e-15`
with the new adapter. The dispatch gate covers square Float64 grids
from 1,024 to 8,192 entries, with `x` in `[0,1]` and frequencies in
`[0,n]`. With zero-based index `k`, it requires
`abs(n*x[k] - k) ≤ 1/8` and `abs(ω[k] - k) ≤ 1/4`, with nonzero
jitter in each grid. A paired review sweep used sinusoidal, alternating
and mixed jitter, eleven lengths through 8,192, and nine samples
including planning. Median speedups were 1.2–3.2×. Errors at sampled
points against 128-bit direct sums were comparable to the port and below
`1.7e-12` in scaled maximum norm, including a highest-frequency-only input.
Other layouts and calls without guarded planning use the port. At length
2,048 the negative half-shifted frequency grid still has a maximum error
of `1.66e-3` on the port. The ordered Padua adapter took 0.026 ms at
degree 150 versus 1.22 ms for the port, and 0.067 ms at odd degree 151
versus 1.20 ms. The mapped coordinates agreed within `1.8e-15` across
degrees 1, 2, 6, 7, 150, 151 and 500. It restores the odd-degree order
and the original checkerboard mask. Its `Int` method lives alongside
the transforms so the generic port in `chebpts.jl` can remain with its
quadrature owner.

The port remains the default for NUFFT I and II. Three paired repeat
medians at length 32,768 were 30.18–31.54 ms for type I versus
27.78–28.90 ms with FastTransforms, including planning in both paths.
At length 1,024, the port was faster in two of three repeats. Type II
medians at length 32,768 were 21.10–27.27 ms versus 25.79–27.48 ms,
with a clearer advantage for the port at length 1,024. Both candidates
matched the port's pointwise error against a 128-bit direct DFT at the
large layout.

At 16,384 × 16 the eight-thread r2r sweep gave 3.44 ms for serial
DCT-II versus 2.48 ms with column chunks. At 65,536 × 16 it gave
19.21 versus 12.35 ms. All 15 tested serial and automatic layouts
agreed exactly. Small and single-column layouts stay serial.

### Transform measurements

The before revision was `65aa9e8`. Both runs used Julia 1.13.0, bundled
FFTW 3.3.11, one FFTW, OpenBLAS and OpenMP thread, and the Xeon Gold
6234 workstation `ccmlin078`. Julia ran on CPU 11 with one thread and
CPUs 10–17 with eight threads. The input cases are from
`benchmark/cases.toml`, with DST-II and the four coefficient adapters
using the same 16,384 × 16 matrix as DCT-II. Each cell gives the median
of 11 warmed single calls in ms, Julia MB allocated, allocation count,
and the ordered first call in ms. Timing ranges overlapped for several
unchanged kernels on the shared host.

| Case | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| DCT-II | 21.74 / 67.51 / 273 / 370 | 2.77 / 2.10 / 9 / 8 | 23.06 / 67.51 / 273 / 379 | 1.20 / 2.10 / 99 / 15 |
| IDCT-II | 26.46 / 62.14 / 296 / 513 | 2.67 / 2.10 / 9 / 7 | 25.25 / 62.14 / 296 / 516 | 1.23 / 2.10 / 99 / 6 |
| DCT-I | 22.48 / 56.63 / 341 / 38 | 23.43 / 2.10 / 9 / 33 | 28.13 / 56.63 / 341 / 40 | 6.77 / 2.10 / 99 / 16 |
| DST-II | 29.50 / 78.00 / 293 / 278 | 2.81 / 2.10 / 8 / 15 | 27.09 / 78.00 / 293 / 272 | 2.17 / 2.10 / 98 / 14 |
| `cheb2leg` | 137.83 / 315.00 / 8024 / 3057 | 20.10 / 0.26 / 9 / 168 | 124.51 / 315.00 / 8024 / 2985 | 20.77 / 0.26 / 9 / 177 |
| `leg2cheb` | 132.56 / 317.28 / 7728 / 1139 | 20.62 / 0.26 / 9 / 296 | 115.02 / 317.28 / 7728 / 1168 | 22.67 / 0.26 / 9 / 312 |
| NUFFT I | 32.98 / 91.24 / 405 / 2125 | 36.46 / 91.24 / 445 / 2200 | 25.51 / 91.24 / 405 / 2139 | 73.86 / 91.24 / 445 / 2300 |
| NUFFT II | 24.04 / 79.70 / 313 / 28 | 28.40 / 79.70 / 353 / 98 | 24.34 / 79.70 / 313 / 21 | 26.14 / 79.70 / 353 / 108 |
| `chebpts` | 20.92 / 31.46 / 96 / 163 | 18.55 / 31.46 / 97 / 166 | 24.54 / 31.46 / 96 / 173 | 19.24 / 31.46 / 97 / 171 |
| `chebpts`, first kind | 9.54 / 17.31 / 104 / 142 | 10.50 / 17.31 / 108 / 142 | 10.52 / 17.31 / 104 / 143 | 10.60 / 17.31 / 108 / 149 |
| First-kind values → coefficients | 20.18 / 63.32 / 263 / 25 | 2.82 / 2.10 / 9 / 9 | 18.98 / 63.32 / 263 / 22 | 1.23 / 2.10 / 99 / 8 |
| First-kind coefficients → values | 18.98 / 55.84 / 283 / 18 | 2.68 / 2.10 / 9 / 9 | 21.29 / 55.84 / 283 / 19 | 1.15 / 2.10 / 99 / 8 |
| Second-kind values → coefficients | 27.69 / 60.82 / 275 / 42 | 29.32 / 60.82 / 339 / 42 | 27.23 / 60.82 / 275 / 38 | 25.73 / 60.82 / 339 / 43 |
| Second-kind coefficients → values | 21.72 / 52.44 / 323 / 26 | 26.16 / 52.44 / 387 / 41 | 21.33 / 52.44 / 323 / 26 | 20.92 / 52.44 / 387 / 50 |

In three paired runs on CPU 0, the medians of the run medians for the
retained kernels were 30.84 → 31.30 ms for NUFFT I, 26.71 → 25.37 ms
for NUFFT II, and 13.77 → 13.87 ms for `chebpts`. The first NUFFT I
runs were much noisier (56.37 and 79.81 ms). The eight-thread repeat
gave 34.06 → 35.91 ms for NUFFT I, 27.21 → 28.68 ms for NUFFT II,
and 14.28 → 16.42 ms for `chebpts`, with overlapping timing ranges.
The fix-round eight-thread repeats on CPUs 10–17 gave 29.71 → 28.80 ms
for NUFFT I, 21.71 → 21.43 ms for NUFFT II, and 14.00 → 14.07 ms for
`chebpts`. This sweep measured the same retained kernels in isolation
from the allocation-heavy basis benchmarks.
The ordered first calls in the table include plan creation and any compilation left after package
precompilation. In three fresh one-thread processes after Core import
on CPU 22, the first-kind forward median fell from 123.9 to 6.4 ms.
The inverse median fell from 117.5 to 6.3 ms.

The clean `Pkg.precompile("ChebfunCore"; strict=true)` stage took
61.46 s before and 156.18 s with the new dependency and workload.
Both runs used two precompile workers with installed source and artifact
trees and separate empty package caches. After that stage, compiling
the remaining umbrella packages took another 180.13 s. The median
`@time using Chebfun` across three paired precompiled processes on
CPU 0 rose from 1.37 to 3.32 s. The timed import allocated 70.60 and
214.67 MiB respectively.

Late backend method additions also raised the first
`chebfun(identity)` call on CPU 0 from 0.051 to 2.97 s. A targeted
Chebfun1D extension compiles the constructors after FastTransforms
loads. It took 13.1 s to precompile and brought the first call down
to 0.38 s, including residual recompilation.

The fix-round rerun with cached package images on CPU 10 measured
median imports of 1.08 s before and 3.42 s after, and median first
`chebfun(identity)` calls of 54 ms and 401 ms. Fresh first-kind
forward and inverse calls went from 153/155 ms to 6.6/6.3 ms.
Clean Core precompilation with two workers on CPUs 10 and 11 took
60.62 s before and 158.15 s after.

The second review reran the transform cases against `65aa9e8` on the
same workstation during the test runs. Warmed DCT-II medians were
55.23 → 2.97 ms on CPU 12 with one Julia thread and 41.08 → 2.89 ms on
CPUs 12–19 with eight. Julia allocations fell from 67.51 to 2.10 MB per
call in both runs. In separate eight-thread repeats, the medians for
NUFFT I, NUFFT II and `chebpts` were 33.15 → 30.80 ms,
25.02 → 23.22 ms and 15.68 → 15.69 ms, respectively.

Median first-kind forward and inverse calls in fresh processes on CPU 12
were 159.8 → 9.5 ms and 124.9 → 9.9 ms. The median cached umbrella import
on CPU 15 was 1.05 → 3.44 s. Clean Core precompilation with two workers
on CPUs 10 and 11 took 98.47 → 213.50 s during the test runs.

The round-three warm DCT-II medians were 48.18 → 2.78 ms on CPU 14
and 30.81 → 1.14 ms on CPUs 0–7. The one-thread allocation fell from
67.51 MB in 273 allocations to 2.10 MB in 9. First calls in three
fresh Core sessions gave 115.7 → 6.3 ms for first-kind forward
and 109.1 → 6.2 ms for inverse. Clean Core precompilation took
79.33 → 202.75 s with two workers on the same workstation.
In an alternating one-thread rerun on CPU 15, second-kind forward
medians were 34.25 → 40.57 ms with GC and 32.36 → 32.99 ms after
subtracting GC. The 60.82 MB allocation total grew by about 1.5 kB.

In three alternating cached runs on CPU 15, the median import was
1.12 s on `65aa9e8` and 3.50 s after round three. The review revision
`ecc88b4` and the round-three revision measured 3.23 and 3.40 s in a
separate set of three alternating cached runs. Loading
FastTransforms and its dependencies first cost 2.39 s, followed by
1.04 s for Chebfun. In that split run Core's initializer took 6.1 ms,
and loading the two Chebfun workload extensions took 58.5 ms.
`--trace-compile` reported the initial thread-setter specialization
and no import-time recompilations. The first `chebfun(identity)`
still took about 0.41 s, including residual recompilation. An explicit
constructor precompile hint did not reduce it and was dropped.

### Upstream issue draft

**FastTransforms initialization changes the process-wide FFTW planner count**

FastTransforms.jl 0.17.7, FFTW.jl 1.10.0 and FFTW 3.3.11 on Linux x86-64.
Start a fresh Julia process with one Julia thread and run:

```julia
using FFTW
before = FFTW.get_num_threads()
import FastTransforms
@show before FFTW.get_num_threads() Sys.CPU_THREADS
```

On a process that reports 32 logical CPUs, `before` is 1 and
`FFTW.get_num_threads()` after import is 16. A caller-selected setting
is also overwritten. FastTransforms initializes its C FFTW interface
and then calls `ft_fftw_plan_with_nthreads(ceil(Int, Sys.CPU_THREADS/2))`.
The C library and FFTW.jl can share the same FFTW planner state. The
initializer also sets the C library's OpenMP count from the CPU count,
overriding its OpenMP environment default.

The C setter bypasses FFTW.jl's planner lock. Loading FastTransforms from
one task can therefore change the count while another task owns an active
`FFTW.set_num_threads(f, n)` scope.

Please preserve the caller's FFTW planner count when loading
FastTransforms and honor the OpenMP runtime default. An explicit
FastTransforms thread option could control plans that need a
different budget.

## Incremental migration and acceptance

Land independently revertible changes. Keep one set of legacy bindings
for all downstream consumers, including qualified `Chebfun` names.
Compatibility helpers may live in a Core internal module during the
transition so subpackages can still call them without a dependency on the
umbrella. The public compatibility facade is `Chebfun`. Move
implementations or import bindings only after auditing extensions of each
generic.

| Step | Files and integration boundary | Required checks |
| --- | --- | --- |
| 0. Record the post-fix baseline | Use the existing `benchmark/cases.toml` plus first-call and allocation probes. Record source revision, FFT library, Julia/compiler flags, hardware and affinity. | Separate the impact of the FFT fix from the Phase 2 changes. Establish numerical and performance baselines on the same hardware. |
| 1. Typed workers for point rules and matrices | Introduce FastGaussQuadrature adapters for pointwise-qualified default Legendre and Jacobi rules at the existing boundaries. Keep typed port fallbacks for remaining outputs, methods and ranges. Retain the Laguerre port. Land direct sparse changes separately in Operators' `linop/coeffsdiscretization.jl`. | Core `misc`, collocation and Operators tests, including BVP/eigenvalue tests when sparse assembly changes. Require pointwise tail-node and weight checks for each adopted quadrature family, including native weighted Chebyshev rules when introduced. Verify auxiliary outputs and mapped ordering. Time the full adapters and cover their first-call compilation in the precompile workload. |
| 2. Typed transform plans | Add guarded FFTW planning and qualify the serial fallback alongside `compat/fft.jl`. Start r2r with first-kind Chebyshev and eligible DCT/DST routes. Use second-kind r2r only after layout-specific gains. Use the qualified FastTransforms basis, NUFFT and Padua adapters described above. Keep separate setup and apply paths. | Transform, parity, round-trip, shape, complex input including purely imaginary DST-I/IDST-I, and concurrent workspace checks. Run the warm planner-lock and thread-count regressions in `lib/ChebfunMultivariate/test/chebfun3t/test_fftw_backend.jl`. Observe caller settings during cold planning and verify nonblocking fallback under the caller lock. Check fixed/adaptive constructions and benchmark full adapters and matched fresh-process calls. |
| 3. Native Chebyshev series | Add native types and options alongside `types_core.jl`, `compat/ops.jl` and `pref/chebfunpref.jl`. Start with numeric construction and evaluation. Adopt typed workers in `chebtech/{core,chebtech1,chebtech2}.jl` and `toplevel/{bary,standardChop}.jl`, then extend arithmetic, calculus and adaptive construction. | `chebtech`, `chebtech1`, `chebtech2`, preference, 1D/mixed operation suites. Check `@inferred` on concrete native calls and measure allocation for ordinary legacy and native entry points. |
| 4. Native Fourier series and parallel kernels | Apply the verified design in `trigtech/{core,feval,arith,calculus,misc}.jl`. Enable automatic task threading per kernel at the measured crossover after its serial version is accepted. Keep compatibility `values`, `coeffs`, `isReal` and copy-before-modify semantics. | TrigTech, geometry and SPIN suites. Check Nyquist, exact-node behavior, real/complex mixtures, concurrent calls, both serial controls, unchanged backend settings and bounded scratch. |
| 5. Facade and downstream adoption | Update `ChebfunCore.jl`, umbrella `src/{imports,exports}.jl` and `precompile.jl` in owners as each path lands. Run ported compatibility tests from the umbrella using its re-exported and qualified legacy bindings. Update their imports and runner ownership as needed, preserving assertions, tolerances and fixtures. Keep Core-only native/kernel tests standalone to avoid a test dependency cycle. In the next package phase, change the 1D local piece constructors and consumers to hold native series. | Run all numerical integration suites with original tolerances. Confirm legacy defaults, custom callbacks, warning/error IDs and direct field operations still work. Re-run benchmarks and precompile measurements. |

During steps 1–4, legacy technology objects pass their existing arrays to
the typed workers by dispatch, with read-only views where possible. Public
conversion between the old and new series copies once when needed,
handles one-column and empty shape conventions, and restores compatibility
narrowing on the way back. Repeated legacy evaluations call the worker directly. Where the observable behavior depends on legacy state, keep
the old branch until its correct adapter is available. Leave
`returnValsDisc` registration and its higher-package factory dispatch
outside numerical kernels. Preserve downstream calls until each package
has moved its consumers.

For each step, run the touched components and their direct downstream
numerical suites in one-thread mode, plus a multithreaded run for thread
or plan changes. Before integration, run the complete numerical umbrella
suites and package-owned native suites. Run the existing R2025a comparison
cases on representative unchanged inputs when investigating a difference.
Keep every ported tolerance, check shape and finite/nonfinite behavior,
and record changed adaptive lengths/ranks. Investigate threshold changes
against approximation error and downstream convergence. Count the
existing documented broken/skipped checks explicitly. The optional
FFTW 3.3.8 bit-parity test still exercises the compatibility backend.

For native evaluation, sweep coefficient count and batch size independently
below, at and above the legacy 4,000 cutoffs and any proposed crossover.
Compare NDCT with typed Clenshaw on identical inputs against a
higher-precision reference, including endpoints, grids clustered near them
and high-degree series. Use padded `T₁` and multicolumn series to check
route selection, values, shapes and promoted types across the crossover.
Include Float32 in both mixed-precision orders, BigFloat, complex
coefficients and coordinates, and batches with a single extrapolation or
nonfinite point. Include eligibility checks and setup in end-to-end
timings, and report plan reuse separately. Keep an input family on
Clenshaw until NDCT passes the accuracy checks and wins end to end.

For calculus and queries, verify scalar, one-column and multicomponent
shapes, the continuous/column dispatch, primitive anchoring and the
Fourier mean rejection boundary.
Differentiate the even-length Fourier series for `a * cos(π * x)`
directly, with `a = 1` and `a = 1 + 2im`. At off-grid points such as
`x = 1/4` and `x = 1/2`, check the native first and third derivatives
against `−a * π * sin(π * x)` and `a * π^3 * sin(π * x)`, respectively.
Check the second derivative against `−a * π^2 * cos(π * x)`. Compare
legacy `TrigTech` derivatives at the same points against MATLAB, including
the zero first derivative for the real Nyquist-only input at `x = 1/2`.
Verify that differentiating the native primitive recovers the even-length
Nyquist input and that legacy `cumsum(f,2)` still works when the anchored
first primitive has nonzero mean.

For timings, repeat warmed samples on a fixed host and environment,
including `single`, launcher `default` and a bounded native task
sweep with BLAS=1. Compare full-suite agreement and medians to step 0 and
report historical Genoa ratios separately. Track per-case time, bytes
and allocation count, together with median/sample count and variation
across runs. Report both latency and cost of planning or setup before
reporting a gain for reuse. Treat a reproducible regression above 10% on
an unaffected case as a review trigger and prefer small-case overhead
within measurement noise. Measure isolated cold calls after package
precompilation as well as the suite's ordered first calls. Use repeated
fresh processes and a clean compiled cache for precompile measurements.
Run inference tools on the worker signatures and watch for invalidations
and precompile growth.

### Step 1 implementation results

FastGaussQuadrature is pinned to 1.3.0. The Legendre adapter uses it for
default node and quadrature-weight calls with 21–850,000 points. Smaller
rules retain the recurrence because the one-ulp weight difference at
three points failed the rank-deficient 1D QR check. Calls requesting
barycentric weights or angles retain the port. Reconstructing barycentric
weights from the rounded backend nodes missed the `1e-14` tolerance at
850,000 points. The Jacobi adapter uses the backend's recurrence for
nonsymmetric Float64 defaults with 3–100 points
and both exponents in `[-0.75, 1.5]`, excluding the weighted Chebyshev
pairs. The typed port handles larger rules, symmetric special cases,
explicit methods and parameters outside those bounds. Native weighted
Gauss–Chebyshev T, U, V and W use the backend up to 65,536 points, with
closed-form rules outside that range. They compute barycentric magnitudes
from the quadrature weights and the sine of the angles indexed from the
nearest endpoint. The native Jacobi fallback uses reference-interval
nodes independently of `chebfunpref`. It maps non-double intervals in the
grid's precision, using double-precision kernels for general rules.
Near the integrability boundary, automatic selection falls back to
Golub–Welsch if Float64 parameter conversion reaches −1, weights are
non-finite, or the resulting nodes fail strict ordering within the
interval. The fallback uses an implicit QL solve and per-operation MPFR
precision to form weights before rounding the nodes. A rounded endpoint
is moved to its adjacent interior value. Explicit methods retain their
existing selection. An ordered, finite standard rule can still lose
relative weight accuracy near −1. At `n = 2`, `alpha = -1 + 2.0^-45` and
`beta = 0.5`, its relative mass error is about 0.392%. At the same
`alpha` with `beta = -1 + 2.0^-40`, it is about 28.3%.
The fused first derivative requires Float64 barycentric weights and angles.
Other types, including those produced by `BigInt` counts, use the
original collocation recurrence.

The qualification tests compare ordered nodes and weights, including both
tails, to 192- or 256-bit references and check moments 0–2. They also check
the ordered barycentric tails at the Legendre and weighted Chebyshev
cutoffs. Mapped outputs and auxiliary weights were checked against high
precision and MATLAB R2025a.
The separate 192-bit Legendre sweep covered 10,000, 65,536, 100,000 and the
850,000 transition. The nodes and sampled weights passed through one
million, but the backend branch above 850,000 exceeded the moment gate.
At 850,001 the mass error was `2.20e-13` against a `2e-14` bound.

The Jacobi interior evaluator reuses its coefficient tables and
workspace across Newton updates. Automatic execution allows two
independent half-rules from 32,768 points, each with its own stopping and
sign checks. The global switch and per-call serial setting give the same
outputs. Radau and Lobatto forward the per-call setting to Jacobi.
The spawned workers perform no FFTW or BLAS calls.

The round 2 replay compares `65aa9e8` with Step 1 on `ccmlin078` (Xeon
Gold 6234, Julia 1.13.0, FFTW 3.3.11, OpenBLAS and OpenMP at one thread).
The `benchmark/cases.toml` cases ran on CPU 14 in fresh Julia processes.
First call follows package import. The warmed median uses 11 one-call
samples, including garbage collection.

| Case | Median (ms) | First call (ms) | MB per call | Allocations per call |
| --- | ---: | ---: | ---: | ---: |
| `chebpts` | 18.625 → 17.111 | 63.691 → 222.575 | 31.46 → 22.81 | 96 → 93 |
| `chebpts_first` | 12.885 → 11.005 | 78.707 → 149.446 | 17.31 → 10.49 | 104 → 83 |
| `legpts` | 3.550 → 2.283 | 176.118 → 2.391 | 12.59 → 2.43 | 176 → 19 |
| `jacpts` | 353.280 → 55.602 | 5736.120 → 119.035 | 436.81 → 11.29 | 9,352 → 3,716 |
| `diffmat_cheb` | 118.163 → 10.937 | 131.136 → 69.230 | 117.59 → 8.45 | 4,199,512 → 59 |
| `ultras_diffmat` | 70.668 → 1.642 | 31.161 → 1.493 | 63.94 → 3.15 | 170 → 9 |
| `ultras_convert` | 90.519 → 5.683 | 60.329 → 5.758 | 120.54 → 9.44 | 519 → 13 |

The Chebyshev rules allocated less, with a higher first-call cost.
In 21 paired warmed repeats during round 1 on CPU 9, the Legendre adapter
took 3.35 ms against 7.46 ms for the retained asymptotic worker. In round 2,
Jacobi's warmed samples ranged from 207 to 397 ms before Step 1 and from
51.2 to 63.1 ms after it.

| Nodes | Legendre median (ms) | Jacobi (.25, .75) median (ms) |
| ---: | ---: | ---: |
| 10 | 0.004950 → 0.004708 | 0.007682 → 0.003333 |
| 100 | 0.01756 → 0.003043 | 6.659 → 0.231 |
| 1,000 | 0.09435 → 0.03032 | 19.22 → 4.724 |
| 1,024 | 0.09885 → 0.02760 | 10.36 → 4.725 |
| 4,096 | 0.3548 → 0.1211 | 43.37 → 12.23 |
| 8,192 | 0.6892 → 0.1964 | 73.06 → 19.89 |
| 10,000 | 0.5751 → 0.2451 | 86.86 → 23.53 |
| 16,384 | 0.9340 → 0.3891 | 100.7 → 30.09 |
| 32,768 | 1.741 → 1.109 | 224.5 → 53.48 |
| 100,000 | 5.498 → 3.410 | 1024 → 173.4 |

With eight Julia threads pinned to CPUs 16–23, the isolated Jacobi
case took 276.90 → 52.55 ms warmed, 5,651 → 150 ms on first call, and
436.81 → 11.28 MB in 9,352 → 3,731 allocations. The 11-sample sweep
checked exact agreement between automatic and forced serial execution.
The eight-thread tests compared FFTW and BLAS settings before and after
calling the parallel worker.

| Jacobi nodes | Baseline (ms) | Step 1 automatic (ms) | Step 1 forced serial (ms) |
| ---: | ---: | ---: | ---: |
| 1,024 | 11.32 | 4.68 | 4.61 |
| 4,096 | 47.03 | 11.94 | 11.53 |
| 8,192 | 78.84 | 19.27 | 18.63 |
| 16,384 | 117.60 | 30.05 | 28.06 |
| 32,768 | 260.70 | 42.00 | 52.30 |
| 100,000 | 796.80 | 148.90 | 168.80 |

Median `@time using Chebfun` over the seven isolated cases was 1.323 →
1.714 s. With empty user compiled caches and two workers on CPUs 6–7,
strict `Pkg.precompile` took 286.4 → 268.2 s in round 2. Core's share was
44.5 → 89.2 s, and its package image grew from 30.0 to 74.2 MB. Round 1
measured 262.1 → 289.4 s total on CPUs 4–5.

Round 2 passed 2,779 standalone Core checks, 2,405 standalone Operators
checks and 121 eight-thread point and matrix checks. The standalone 1D
suite passed 3,146 checks and failed the unseeded `smoothie` assertion for
the narrow interval. Replaying the failing RNG state gave the same
standard deviation, `0.09111430971879135`, on `65aa9e8` and Step 1.
All seven `smoothie` assertions passed in a targeted run with seed 0.
R2025a failed the same assertion with its Twister seed 0, giving a
standard deviation of `0.05550057462962716`.
The six-shard numerical umbrella passed 12,327 checks with zero failures
or errors. Julia counted the existing periodic ChebFun3 composition check
and the opt-in FFTW 3.3.8 parity skip as two broken checks. R2025a passed
174 assertions across seven affected reference files and a mapped
ultraspherical-angle probe. The original numerical tolerances were retained.

Round 3 passed 576 analytic mass and first-moment checks for native
Jacobi rules with exponents adjacent to −1, including reflected,
symmetric and mapped rules at 80, 256 and 512 bits. The qualified
recurrence and asymptotic evaluator passed 15 comparisons with the
baseline. R2025a passed 74 assertions across the Jacobi and
ultraspherical reference tests and the preferred-domain probe, which
covered one and four outputs of `ultrapts(3, 1)`.

A 17-point second-kind `chebpts` call in Core's workload covers the
two-output adapter. Three paired fresh processes on CPU 14 in round 3
measured a first-call median of 306.5 → 56.6 ms for the 262,145-point
case. The warmed median of 11-call medians was 23.2 → 25.0 ms, with
22.81 MB per call in 93 → 91 allocations. Median import was 1.940 →
2.111 s, measured from the archived `a0146ed` checkout and the patched
worktree. One paired replay of the 32,768-point Jacobi call measured
167.0 → 163.4 ms on first call and 73.4 → 75.7 ms warmed, with 11.28 →
11.29 MB per call in 3,716 allocations. With clean user compiled caches
and two workers on CPUs 4–5, strict precompile took 285.6 → 292.1 s
and Core's package image grew from 74.16 to 74.31 MB.

The standalone Core, 1D and Operators suites passed 2,812, 3,147 and
2,405 checks. The eight-thread point and matrix run passed 154 checks.
The six numerical umbrella shards passed 12,360 checks with the two
inherited broken entries and zero failures or errors.

Round 4 matched the usable `65aa9e8` endpoint rules, including the
explicit 20-point GW call, and recovered the invalid two- and three-point
rules. The fallback passed pointwise checks for nodes, quadrature weights
and barycentric weights against a 256-bit reference in both output
precisions. It also passed 576 analytic mass and first-moment checks
at 80, 256 and 512 bits. R2025a passed 76 assertions, including the
20-point GW probe. The standalone Core, 1D and Operators suites passed
2,849, 3,147 and 2,405 checks. The eight-thread run passed 169 checks,
and the numerical umbrella passed 12,397 with two inherited broken checks.

In a round 4 smoke run, fresh precompiled processes pinned to CPU 14
took 122 ms for the first 32,768-point `jacpts` call and 39 ms for the
first 262,145-point second-kind `chebpts` call. Warmed medians were
54.5 and 16.9 ms, respectively, over 11 calls each. Package import took
1.88 and 1.72 s.

## Step 3a results

Native first- and second-kind series preserve vector and matrix output
kinds, including one-column matrices. Conversion from `ChebTech2`
interprets one column as scalar output and preserves the row count of
zero-column empty series, including those padded by `prolong`. Data
constructors own the coefficient and metadata arrays.
Zero padding preserves construction metadata. Truncation recomputes the
sample scale and clears the convergence tolerance.

First-kind transforms use the step-2 guarded real-to-real plans. Native
single-precision second-kind transforms use REDFT00 with both endpoint
factors and the same parity cleanup. Single-precision constant columns retain exact
constant coefficients and samples. The double-precision second-kind
adapter retains the mirrored FFT and borrows packed legacy inputs before
transforming. At this step, a native single-precision plan miss used the
same Chebyshev FFT formulas with serial Float32 radix-2 or Bluestein work
arrays. The [Phase 2 follow-up](@ref "Follow-up fixes") records the move to
FFTW.jl plans for all transforms. The legacy FFTW 3.3.8 grouping remains
available for bit comparisons.

Native evaluation uses Clenshaw. The Xeon sweep crossed 3,999, 4,000,
4,001 and 8,193 coefficients independently with 3,999, 4,000, 4,001 and
16,384 points. The two columns were padded `T₁` and a decaying series
with a unit highest mode. The grid included endpoints and points
clustered near them. Against sampled 192-bit direct sums, the largest
absolute errors were `6.36e-11` for Clenshaw and `2.09e-12` for NDCT.
At 4,001 × 4,001, the one-thread medians were 9.99 and 20.60 ms.
At 8,193 × 16,384 they were 82.50 and 50.23 ms at one thread, and
23.01 and 38.42 ms at eight threads. NDCT did not establish a crossover
across the tested thread configurations. The legacy large-batch
selection remains in the compatibility adapter.

Automatic Clenshaw and barycentric evaluation use contiguous point
chunks with at least 4,096 points and 524,288 recurrence or interpolation
updates per chunk. A 129 × 16,384 real batch took 0.75 → 0.30 ms for
Clenshaw and 7.33 → 1.83 ms for barycentric interpolation with
eight available Julia threads. The complex-output sweeps at the same
size took 2.24 → 1.05 and 3.23 → 1.49 ms. Serial and automatic results
were equal across the tested layouts. At 16,384 × 16, the native
Float32 transform medians were 3.65 → 2.60 ms for first kind and
23.67 → 12.45 ms for second kind. The transform sweep verified round trips
and equal serial and automatic coefficient arrays. FFTW and BLAS both
retained a thread count of one. A separate cold planner-lock sweep of
both single-precision element types and families at seven lengths from
2 through 4,097 gave peak absolute round-trip and evaluation errors of
`2.02e-6` and `9.63e-7`. The caller's FFTW count of three and the
BLAS count were preserved.

Three R2025a comparisons of adaptive second-kind construction gave
lengths 63, 2,336 and 1,487 for the Gaussian, chirp and Runge peak.
Julia gave 65, 2,336 and 1,481 on both revisions. The sampled values
agreed with MATLAB within `1.3e-15` absolute. The chop cutoff was 18 in
both implementations. The sine interpolation probe at 16,384 points
gave the same `2.55e-15` maximum absolute error in MATLAB and Julia.

### Construction and evaluation timings

The comparison uses baseline `5d85960` and Step 3a on `ccmlin078`
(Xeon Gold 6234, Julia 1.13.0, FFTW 3.3.11, BLAS and OpenMP at one
thread). Julia ran on CPU 11 with one thread and CPUs 10–17 with
eight threads. Each cell gives the median of 15 warmed calls in ms,
Julia bytes and allocation count, and the ordered first call in ms
after a cached umbrella import.

The first eight cases use `benchmark/cases.toml`. For the direct
probes, the scalar and batch evaluation series has 129 coefficients
`sin(k/17)/k^2` and the batch has 16,384 uniform points. The barycentric
data are sine samples at 129 second-kind nodes. The transform inputs
are 16,384 × 16 matrices with entries `sin(i/13+j)`. Native `batch!`
uses a caller-owned workspace and serial execution in both modes.

| Case | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| `smooth_runge` | 2.294 / 3,328,176 / 3,845 / 557.6 | 2.086 / 3,046,576 / 3,709 / 471.5 | 2.238 / 3,332,848 / 3,845 / 476.1 | 2.05 / 3,046,576 / 3,709 / 469.2 |
| `smooth_piecewise` | 20.62 / 22,355,600 / 290,105 / 314.5 | 17.08 / 21,316,880 / 280,849 / 268.2 | 16.68 / 22,355,600 / 290,105 / 271.2 | 15.91 / 21,316,848 / 280,849 / 268.2 |
| `oscillatory_long` | 4.087 / 6,000,360 / 4,201 / 155.3 | 3.706 / 5,470,072 / 4,047 / 125.8 | 3.869 / 6,000,360 / 4,201 / 120.6 | 3.661 / 5,470,072 / 4,047 / 121.9 |
| `fixed_vector` | 8.484 / 18,070,456 / 5,484 / 1424 | 4.334 / 17,021,112 / 5,476 / 824.8 | 6.222 / 18,070,392 / 5,484 / 816.5 | 5.591 / 17,021,112 / 5,476 / 825.4 |
| `split_breakpoints` | 1.658 / 1,362,720 / 24,271 / 2957 | 1.597 / 1,321,872 / 24,035 / 1838 | 1.736 / 1,363,712 / 24,271 / 1815 | 1.341 / 1,320,880 / 24,035 / 1885 |
| `endpoint_exponents` | 0.2886 / 238,840 / 4,095 / 2283 | 0.2797 / 229,768 / 4,049 / 1374 | 0.3075 / 238,840 / 4,095 / 1374 | 0.2982 / 229,864 / 4,049 / 1388 |
| `unbounded_gaussian` | 0.3146 / 485,416 / 2,575 / 245.8 | 0.3043 / 451,528 / 2,499 / 138.5 | 0.3101 / 485,448 / 2,575 / 134.1 | 0.3095 / 451,560 / 2,499 / 161.6 |
| `unbounded_rational` | 0.2776 / 309,976 / 3,263 / 200.9 | 0.2706 / 291,688 / 3,205 / 153.8 | 0.2727 / 309,976 / 3,263 / 179.7 | 0.2671 / 291,688 / 3,205 / 152.2 |
| `chebtech2/callback` | 3.564 / 5,472,312 / 3,617 / 185.6 | 3.185 / 4,979,448 / 3,465 / 110.7 | 3.398 / 5,472,344 / 3,617 / 110.3 | 3.195 / 4,979,416 / 3,465 / 110.6 |
| `chebtech2/scalar` | 0.000706 / 192 / 6 / 46.2 | 0.00047 / 16 / 1 / 72.83 | 0.000532 / 192 / 6 / 27.27 | 0.00047 / 16 / 1 / 75.56 |
| `clenshaw/batch` | 5.756 / 131,144 / 3 / 80.06 | 0.4162 / 133,416 / 8 / 15.32 | 5.551 / 131,144 / 3 / 46.52 | 0.3284 / 142,184 / 53 / 15.55 |
| `chebtech2/batch` | 5.788 / 262,368 / 8 / 13.28 | 0.4214 / 133,496 / 10 / 5.501 | 5.564 / 262,368 / 8 / 10.71 | 0.2103 / 142,392 / 55 / 4.937 |
| `chop` | 0.5279 / 524,608 / 14 / 25.67 | 0.1907 / 262,320 / 8 / 8.539 | 0.3909 / 524,608 / 14 / 14.53 | 0.212 / 262,320 / 8 / 8.122 |
| `bary` | 12.32 / 17,448,784 / 541 / 12.82 | 3.542 / 136,720 / 14 / 8.438 | 8.068 / 17,448,784 / 541 / 14.82 | 2.328 / 148,528 / 53 / 5.922 |
| `vals2coeffs/1` | 2.857 / 2,097,432 / 8 / 10.45 | 2.776 / 2,097,448 / 8 / 16.82 | 3.034 / 2,102,952 / 98 / 20.54 | 1.759 / 2,103,208 / 98 / 23.52 |
| `vals2coeffs/2` | 38.02 / 60,824,592 / 338 / 47.9 | 37.82 / 56,630,656 / 332 / 106.6 | 36.46 / 60,824,592 / 338 / 40.78 | 33.14 / 56,630,112 / 332 / 122.2 |
| `coeffs2vals/1` | 2.929 / 2,097,432 / 8 / 12.5 | 2.655 / 2,097,448 / 8 / 18.62 | 2.736 / 2,102,952 / 98 / 9.784 | 1.971 / 2,103,208 / 98 / 15.4 |
| `coeffs2vals/2` | 30.63 / 52,436,912 / 386 / 34.09 | 19.71 / 48,242,432 / 380 / 35.09 | 29.59 / 52,436,912 / 386 / 30.33 | 24.78 / 48,242,432 / 380 / 36.57 |

| Native call | 1 thread | 8 threads |
| --- | ---: | ---: |
| `scalar` | 0.000448 / 64 / 2 / 4.482 | 0.000444 / 64 / 2 / 4.357 |
| `batch` | 0.4176 / 133,480 / 9 / 7.264 | 0.4147 / 142,248 / 54 / 7.522 |
| `batch!` | 0.4255 / 96 / 1 / 98.72 | 0.3962 / 96 / 1 / 96.4 |
| `from_coefficients` | 0.01323 / 29,456 / 145 / 6.166 | 0.01325 / 29,456 / 145 / 6.634 |
| `values/1` | 3.783 / 2,097,800 / 14 / 15.03 | 3.533 / 2,103,560 / 104 / 12.56 |
| `values/2` | 23.7 / 56,630,480 / 338 / 32.97 | 26.08 / 56,630,480 / 338 / 33.79 |
| `chop!` | 0.1683 / 64 / 3 / 73.75 | 0.1684 / 64 / 3 / 76.98 |
| `bary!` | 3.593 / 3,312 / 4 / 7.745 | 2.733 / 15,120 / 43 / 5.042 |

The one- and eight-thread cached imports were 3.72 → 3.51 s and
3.24 → 3.39 s. With two precompile workers on CPUs 10–11, the isolated
Core and extension compiler subprocess times summed to 144.5 → 192.8 s.
Their combined package images grew from 92.22 to 100.54 MB. The remaining
umbrella precompile stage took 192.5 → 205.5 s. The baseline Core
precompile command also compiled cold third-party dependencies. The
subprocess comparison isolates Core and its extension from that stage.

Three fresh one-thread processes on CPU 14 measured median cached
umbrella imports of 3.82 → 3.55 s and first 16,384-point
`feval` calls of 13.91 → 4.33 ms. Isolating the first scalar
`feval` call gave 27.92 → 72.91 ms, even though its warmed
allocation fell from 192 to 16 bytes. A fresh second-kind forward
transform gave 131.71 → 132.42 ms. Its ordered first-call difference
in the table depends on which other transforms and constructors ran
earlier in that process.

### Verification

With Julia's default flags and the original tolerances, Core passed
786 `chebtech`, 63 `chebtech1`, 68 `chebtech2` and 2,453 `misc`
checks. The preferences component passed 38. The standalone native
suite passed 448 checks on one thread and again on eight, including
concrete inference for all four storage types and evaluation at 160-bit
coordinates against a 320-bit reference. Chebfun1D and ChebfunOperators
passed 3,147 and 2,405 checks. The 46 numerical umbrella components
passed 13,332 checks with zero failures or errors. Julia counted two
existing broken checks: periodic ChebFun3 composition and the opt-in
FFTW 3.3.8 parity skip.

The first review round restored MATLAB's horizontal layout for
multicomponent barycentric interpolation at matrix points. For multiple
components, point arrays with more than two dimensions raise
`CHEBFUN:bary:evalArrayAtNDArray`. The legacy series conversion preserves
the padded empty shape and happiness flag. Per-call preferences are checked
against the requested technology after inheriting the selected technology's
defaults and stored preferences.
R2025a passed the 14 upstream `bary` checks and six targeted checks.
The 3 × 4 point matrix with two components returned a 3 × 8 matrix with
maximum absolute error `3.55e-15` against the polynomial values.
Julia passed 3,844 standalone Core checks, including 468 native checks,
and repeated those 468 native checks with eight threads. Chebfun1D and
ChebfunOperators passed 3,147 and 2,405 checks. The 46 numerical umbrella
components passed 13,338 checks, including 38 preference checks, with
the two inherited broken entries and zero failures or errors.

Two review-round benchmark replays against `5d85960` used the same
15-call medians and CPU affinities as above. The warmed 16,384-point
legacy `feval` medians were 5.52–5.55 → 0.43–0.68 ms on one thread and
5.55–5.58 → 0.34–0.48 ms on eight. Ordered first calls were
10.43–11.52 → 5.20–7.32 ms and 10.73–10.89 → 5.46–5.70 ms,
respectively. The call allocated 262,368 → 133,496 bytes in 8 → 10
allocations on one thread, and 262,368 → 142,392 bytes in 8 → 55
allocations on eight. Native `batch!` used 96 bytes in one allocation
with either thread count. Across both thread counts, ordered legacy scalar
first calls were 27.51–29.84 → 74.59–112.80 ms. Cached umbrella imports
ranged from 3.59 to 3.70 s on the baseline and from 3.93 to 6.00 s on the
review revision.

The second review round confirmed that MATLAB's `bary` interpolates
valid sample columns when other columns contain NaNs and copies the
sample row at exact nodes. When every column contains a NaN, `bary`
returns NaNs before checking for exact nodes. The constant and NaN
shortcuts return flattened columns for matrix points. R2025a passed
14 upstream `bary` checks and 11 targeted assertions. Legacy option
normalization applies `useTurbo` to the requested Chebyshev family only
and preserves the TrigTech unknown-option warning for per-call overrides.
Standalone Core passed 3,864 checks, including 478 native checks. The
native suite passed all 478 checks again with eight threads. Preferences,
Chebfun1D and ChebfunOperators passed 38, 3,147 and 2,405 checks. The
46 numerical umbrella components passed 13,348 checks, with two inherited
broken entries and zero failures or errors.

The Core extension workload now includes scalar `feval` on `ChebTech2`.
In three fresh cached processes per revision pinned to CPU 14, the
median first call fell from 70.79 to 5.25 ms and its allocation from
3,766,456 to 28,096 bytes. Median cached umbrella import was 3.85 s
before the review fixes and 3.90 s after. Strict Core precompilation
with two workers and clean package caches took 199.5 and 208.9 s
in one run per revision, with numerical tests running during the second
run. The combined Core and extension images grew by 0.14 MB.

A replay of the construction and evaluation cases against `5d85960`
used the same 15-call medians and CPU affinities as the earlier runs.
Warmed 16,384-point legacy `feval` took 5.78 → 0.66 ms on one thread
and 5.55 → 0.35 ms on eight. The corresponding `bary` medians were
8.31 → 6.72 ms and 7.40 → 1.96 ms. Legacy `feval` allocated
262,368 → 133,496 bytes on one thread and 262,368 → 142,392 bytes on
eight. Native `batch!` used 96 bytes in one allocation in both runs.

## Step 3b results

Both Chebyshev families support typed adaptive construction, arithmetic,
calculus and queries. Callbacks run serially and specialize on the callable
type. Built-in refinement and convergence share workers with the legacy
constructors when the options and callback contracts agree. The legacy
callback and turbo branches retain their state and calling conventions.
Native calculus preserves scalar, one-column and multicomponent layouts.
Differentiation and primitives refresh the sample scales and clear the
convergence tolerance. Definite integration compensates the sum of the
Chebyshev moments. Roots and extrema use double precision for Float32
series. The continuous 2-norm uses a quadrature grid that integrates the
squared expansion over the reference interval.

R2025a passed all 70 upstream definite integral, primitive and derivative
checks and all 40 upstream roots and extrema checks. In 24 adaptive
comparisons, FFTW 3.3.8 matched the MATLAB lengths and happiness flags for
both the native and legacy paths. The largest error at the five reference
points was `4.97e-16`. The bundled FFTW retained the baseline lengths, with
first-kind Runge, near-singular and complex lengths of 151, 140 and 20 versus
147, 146 and 19 in MATLAB. Both MATLAB families raise the same
`looseCheck:notDone` error for loose convergence. The per-column tolerance
case gave length 18 in both implementations and both families.
Native strict convergence follows the documented magnitude cutoff. The
legacy strict option preserves MATLAB's signed cutoff.

For three real/complex components sampled at eleven points, the Julia
primitive and definite integral differed from R2025a by at most
`5.56e-16` and `4.45e-16`, respectively. The native and legacy second
derivatives agreed exactly in Julia, with maximum absolute difference
`1.06e-9` from R2025a after differentiating the separately sampled fits.

The arithmetic comparisons covered 22 real, complex, scalar and
multicomponent product and quotient cases. The bundled FFTW matched 20
lengths with a maximum sampled value error of `5.33e-15`. FFTW 3.3.8 matched
21 lengths with a maximum error of `2.29e-16`. The remaining second-kind
complex quotient had length 13 in R2025a and 14 in Julia on both revisions.
Its operands agreed bitwise with FFTW 3.3.8. The complex division rounded
differently, and replaying MATLAB's quotient samples recovered length 13.

An eight-thread root-subdivision experiment compared paired 11-call
medians with one FFTW and one BLAS thread. At degrees 514, 1,024, 2,048
and 3,999, Clenshaw sampling speedups were 0.96×, 1.43×, 1.68× and 2.22×.
End-to-end speedups were 1.00×, 1.01×, 1.07× and 1.15×. These fell below
the 1.2× threshold for introducing parallel root subdivision.

Multicolumn construction inherits the guarded transform threshold from
Step 3a. A fixed-length `VecOp` sweep measured the entire fit including
sample ownership and metadata. For 16 columns, the crossover was between
4,096 and 8,192 rows. At 8,192 and 16,384 rows, first-kind Float64 fits
took 2.81 → 1.84 and 5.81 → 3.55 ms, respectively, with eight Julia
threads. The second-kind Float32 fits took 11.29 → 8.36 and 24.69 → 12.30
ms. The numbers are medians of three paired runs of 15 calls per mode.
The four-column cases stayed serial up to 16,384 rows. Serial and
automatic coefficients and scales agreed exactly in all 16 layouts, with
the original FFTW and BLAS thread settings preserved.

### Timings

The comparison uses `7cd4482` and Step 3b on `ccmlin078` (Xeon Gold 6234,
Julia 1.13.0, FFTW 3.3.11, OpenBLAS and OpenMP at one thread). Julia ran
on CPU 8 with one thread and CPUs 8–15 with eight. Numerical tests ran
on the other socket during the Step 3b measurements. Each cell gives
the warmed median of 15 calls in ms, bytes, allocation count, and the
ordered first call in ms. The first 23 rows use the setup and operation
from `benchmark/cases.toml`.

| Case | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| `smooth_runge` | 2.14 / 3,048,304 / 3,721 / 365 | 1.95 / 2,662,848 / 2,740 / 596 | 3.23 / 3,048,144 / 3,721 / 627 | 1.97 / 2,662,272 / 2,740 / 635 |
| `smooth_piecewise` | 27.5 / 21,316,816 / 280,849 / 212 | 16.7 / 18,347,664 / 231,240 / 486 | 38.9 / 21,316,848 / 280,849 / 351 | 18.4 / 18,347,664 / 231,240 / 509 |
| `oscillatory_long` | 2.02 / 5,471,224 / 4,047 / 100 | 1.76 / 4,746,072 / 2,935 / 361 | 3.1 / 5,471,608 / 4,047 / 153 | 1.82 / 4,746,232 / 2,935 / 380 |
| `fixed_vector` | 5.08 / 17,021,208 / 5,476 / 828 | 4.18 / 16,226,032 / 5,490 / 808 | 6.92 / 17,022,712 / 5,476 / 1,382 | 4.23 / 16,226,096 / 5,490 / 875 |
| `split_breakpoints` | 1.87 / 1,320,832 / 24,026 / 2,397 | 0.977 / 980,400 / 10,220 / 2,277 | 2.73 / 1,320,736 / 24,026 / 3,140 | 1.06 / 980,272 / 10,220 / 2,407 |
| `endpoint_exponents` | 0.291 / 229,736 / 4,048 / 1,394 | 0.244 / 173,416 / 2,013 / 1,554 | 0.29 / 229,768 / 4,048 / 2,280 | 0.254 / 173,352 / 2,013 / 1,671 |
| `unbounded_gaussian` | 0.481 / 451,752 / 2,499 / 159 | 0.302 / 383,536 / 1,936 / 328 | 0.548 / 451,560 / 2,499 / 175 | 0.317 / 383,440 / 1,936 / 362 |
| `unbounded_rational` | 0.497 / 291,784 / 3,205 / 183 | 0.275 / 254,064 / 2,802 / 322 | 0.528 / 291,720 / 3,205 / 197 | 0.289 / 254,032 / 2,802 / 343 |
| `trig_periodic` | 3.23 / 6,378,272 / 4,911 / 6,666 | 2.28 / 6,378,688 / 4,911 / 4,655 | 3.59 / 6,378,528 / 4,911 / 5,403 | 2.6 / 6,378,496 / 4,911 / 4,938 |
| `add` | 2.37 / 1,305,520 / 26,725 / 1,049 | 0.986 / 1,275,312 / 26,277 / 562 | 2.37 / 1,305,520 / 26,725 / 624 | 1.03 / 1,275,312 / 26,277 / 588 |
| `multiply` | 3.91 / 2,990,032 / 32,368 / 4,943 | 1.69 / 2,447,808 / 25,776 / 192 | 1.85 / 2,990,032 / 32,368 / 2,906 | 1.67 / 2,447,808 / 25,776 / 190 |
| `divide` | 8.75 / 8,602,992 / 130,543 / 3,096 | 6.33 / 6,874,064 / 102,055 / 6,346 | 8.48 / 8,603,088 / 130,543 / 2,237 | 6.58 / 6,874,032 / 102,055 / 6,333 |
| `compose_exp` | 14.3 / 6,767,328 / 123,826 / 219 | 4.33 / 5,785,312 / 74,866 / 1,196 | 5.96 / 6,767,328 / 123,826 / 205 | 4.21 / 5,785,312 / 74,866 / 1,175 |
| `compose_binary` | 7.79 / 8,620,144 / 150,774 / 275 | 5.48 / 7,515,344 / 95,682 / 305 | 7.3 / 8,620,144 / 150,774 / 256 | 5.37 / 7,515,344 / 95,682 / 305 |
| `sum` | 0.12 / 158,032 / 4,113 / 314 | 0.0247 / 41,472 / 1,169 / 15 | 0.119 / 158,032 / 4,113 / 293 | 0.0246 / 41,472 / 1,169 / 14.5 |
| `cumsum` | 3.87 / 4,268,392 / 61,014 / 605 | 3.26 / 3,636,648 / 51,570 / 446 | 3.81 / 4,268,392 / 61,014 / 565 | 3.22 / 3,636,680 / 51,570 / 450 |
| `diff_second` | 0.935 / 1,022,160 / 17,967 / 1,676 | 0.711 / 666,352 / 12,847 / 1,268 | 0.887 / 1,022,160 / 17,967 / 1,601 | 0.707 / 666,352 / 12,847 / 1,261 |
| `norm_l2` | 1.9 / 3,219,952 / 40,591 / 271 | 1.86 / 3,219,952 / 40,591 / 252 | 1.81 / 3,219,952 / 40,591 / 256 | 1.86 / 3,219,952 / 40,591 / 261 |
| `max` | 9.69 / 3,962,592 / 62,938 / 661 | 7.48 / 2,852,752 / 43,018 / 1,021 | 9.46 / 3,962,560 / 62,938 / 613 | 6.91 / 2,852,752 / 43,018 / 1,041 |
| `min` | 9.63 / 3,962,624 / 62,938 / 10.4 | 6.94 / 2,852,720 / 43,018 / 7.54 | 9.51 / 3,962,560 / 62,938 / 9.81 | 6.76 / 2,852,784 / 43,018 / 7.18 |
| `roots_many` | 13 / 7,564,496 / 9,331 / 258 | 9.35 / 1,177,896 / 1,730 / 238 | 12.8 / 7,564,432 / 9,331 / 235 | 9.11 / 1,177,896 / 1,730 / 233 |
| `roots_trig` | 6.83 / 3,939,800 / 7,641 / 3,314 | 5.4 / 953,488 / 1,744 / 1,645 | 6.64 / 3,939,736 / 7,641 / 3,122 | 5.32 / 953,520 / 1,744 / 1,645 |
| `roots_piecewise` | 10.6 / 4,432,032 / 65,977 / 332 | 8.55 / 3,552,864 / 50,706 / 307 | 10.9 / 4,432,032 / 65,977 / 317 | 9.34 / 3,552,864 / 50,706 / 308 |
| `legacy/construct` | 1.92 / 4,979,416 / 3,465 / 99.6 | 1.86 / 4,254,072 / 2,337 / 348 | 2.55 / 4,979,384 / 3,465 / 94.5 | 2.79 / 4,254,168 / 2,337 / 347 |
| `legacy/add` | 0.0229 / 72,352 / 299 / 5 | 0.0217 / 69,936 / 292 / 5.03 | 0.0224 / 72,352 / 299 / 4.01 | 0.0212 / 69,936 / 292 / 3.92 |
| `legacy/times` | 0.172 / 280,984 / 418 / 10.6 | 0.153 / 228,344 / 307 / 10.8 | 0.163 / 280,984 / 418 / 10.2 | 0.166 / 228,408 / 307 / 10 |
| `legacy/divide` | 2.4 / 8,922,216 / 4,256 / 6.43 | 2.05 / 7,926,720 / 3,258 / 6.12 | 2.71 / 8,922,184 / 4,256 / 5.76 | 2.04 / 7,926,688 / 3,258 / 5.71 |
| `legacy/sum` | 0.00137 / 3,664 / 17 / 3.93 | 0.000271 / 112 / 3 / 4.46 | 0.00115 / 3,664 / 17 / 3.95 | 0.000207 / 112 / 3 / 3.75 |
| `legacy/cumsum` | 0.0452 / 103,328 / 301 / 6.25 | 0.0395 / 85,952 / 233 / 6.3 | 0.0439 / 103,328 / 301 / 6.06 | 0.0402 / 85,952 / 233 / 6.4 |
| `legacy/diff` | 0.00335 / 15,248 / 43 / 4.78 | 0.000549 / 2,304 / 5 / 5.5 | 0.00282 / 15,248 / 43 / 4.81 | 0.000666 / 2,304 / 5 / 4.57 |
| `legacy/roots` | 11.3 / 7,434,464 / 8,432 / 15.3 | 8.57 / 1,050,528 / 822 / 151 | 11 / 7,434,464 / 8,432 / 14.5 | 8.6 / 1,050,528 / 822 / 147 |

The direct probes construct a chirp `sin(2200x + 80x^2)` and operate on
`sin(80x)` and `2 + cos(70x)`. The roots input is `sin(320x + 0.125)`.
The Step 3a revision provides the legacy equivalents for these probes.

| Native call | 1 thread | 8 threads |
| --- | ---: | ---: |
| `construct` | 1.08 / 2,641,104 / 1,022 / 166 | 1.03 / 2,641,072 / 1,022 / 163 |
| `add` | 0.0119 / 29,048 / 141 / 5.73 | 0.0115 / 29,048 / 141 / 5.85 |
| `times` | 0.195 / 271,768 / 448 / 6.39 | 0.193 / 271,768 / 448 / 5.9 |
| `divide` | 1.71 / 6,226,304 / 2,516 / 16.8 | 1.65 / 6,226,304 / 2,516 / 15.9 |
| `sum` | 0.00018 / 0 / 0 / 5.16 | 0.000178 / 0 / 0 / 4.55 |
| `cumsum` | 0.0529 / 114,480 / 362 / 6.95 | 0.0531 / 114,480 / 362 / 6.8 |
| `diff` | 0.0158 / 33,952 / 143 / 9.61 | 0.0153 / 33,952 / 143 / 9.07 |
| `roots` | 8.64 / 967,768 / 675 / 23.4 | 8.5 / 967,768 / 675 / 23.3 |

Cached umbrella imports were 4.00 → 5.73 s with one thread and
6.04 → 4.01 s with eight.
The medians of three fresh Core imports were 3.31 → 3.40 s
with one thread and 3.23 → 3.24 s with eight.

In three alternating fresh Core processes per revision on CPU 8, the
median isolated first call for the legacy chirp fit went from 2.71 to
1.73 s. First-call allocation increased from 255 to 454 MB. The isolated
root solve on the fitted oscillatory input went from 2.43 to 0.88 s and
from 419 to 187 MB. In the ordered benchmark, earlier cases warm some
shared methods. The chirp, composition and umbrella divide cases have
higher ordered first-call times on Step 3b.

With clean Core and extension caches, cached dependency images and two
precompile workers on CPUs 6–7, strict Core precompilation took 228.1 →
300.6 s. The Core and extension package images totaled 100.56 → 121.94
MB. This includes the workload for adaptive construction, arithmetic,
calculus and queries. Double-precision multiplication retains the circulant
scheme's overflow limit for coefficients near the ends of the floating
point exponent range.

### Verification

With default Julia flags and the original ported tolerances, the
standalone Core suite passed 5,273 checks. The native suite passed
1,456 checks with eight Julia threads. A separate sweep passed 64
checks across both families, all four element types and standard,
classic, strict and plateau convergence. These runs had zero failures,
errors or broken checks.

The 46 numerical umbrella components ran individually with the default
flags and one BLAS thread. They passed 13,368 checks with zero failures
or errors and two inherited broken checks. The periodic ChebFun3
composition check retains its original tolerance, and the bundled FFTW
run skips the opt-in FFTW 3.3.8 parity check.

| Component | Pass | Broken | Component | Pass | Broken |
| --- | ---: | ---: | --- | ---: | ---: |
| `adchebfun` | 379 | 0 | `fun` | 7 | 0 |
| `ballfun` | 185 | 0 | `functionalBlock` | 11 | 0 |
| `ballfunv` | 116 | 0 | `linop` | 255 | 0 |
| `bndfun` | 126 | 0 | `misc` | 2863 | 0 |
| `cheb` | 161 | 0 | `odesolvers` | 603 | 0 |
| `chebfun` | 2271 | 1 | `operatorBlock` | 12 | 0 |
| `chebfun2` | 585 | 0 | `singfun` | 169 | 0 |
| `chebfun2v` | 245 | 0 | `spherefun` | 519 | 0 |
| `chebfun3` | 810 | 0 | `spherefunv` | 109 | 0 |
| `chebfun3t` | 188 | 1 | `spinop` | 10 | 0 |
| `chebfun3v` | 158 | 0 | `spinop2` | 11 | 0 |
| `chebmatrix` | 73 | 0 | `spinop3` | 7 | 0 |
| `chebop` | 676 | 0 | `spinopsphere` | 6 | 0 |
| `chebop2` | 250 | 0 | `spinpref` | 8 | 0 |
| `chebpref` | 38 | 0 | `spinpref2` | 9 | 0 |
| `chebtech` | 832 | 0 | `spinpref3` | 9 | 0 |
| `chebtech1` | 63 | 0 | `spinprefsphere` | 7 | 0 |
| `chebtech2` | 68 | 0 | `spinscheme` | 12 | 0 |
| `classicfun` | 140 | 0 | `stringParser` | 123 | 0 |
| `deltafun` | 120 | 0 | `treeVar` | 201 | 0 |
| `diskfun` | 304 | 0 | `trigspec` | 4 | 0 |
| `diskfunv` | 108 | 0 | `trigtech` | 425 | 0 |
| `domain` | 14 | 0 | `unbndfun` | 78 | 0 |

### Review round 1

Native primitives keep all coefficients from the integration recurrence so
that differentiation recovers the resolved modes. For native products, the
sum of the magnitudes of the discarded coefficients in each column must
fit within machine epsilon times that column's largest coefficient
magnitude. This bounds the truncation error on the reference interval.
In 192-bit evaluation of the real and complex single-precision regression
cases, the maximum absolute errors were `4.48e-11` for the primitive,
`1.63e-9` for its derivative and `3.72e-7` for the product. Both families
kept all 18 primitive coefficients and discarded one product coefficient
within the error bound. R2025a kept 18 coefficients in both operations.

Native pointwise sampling captures each array before the next callback
invocation. Legacy resampling resumes the compatibility loop with the
sampled batch and accumulated scales when the component count changes.
Both families produced a happy length-3 fit in R2025a and Julia after
sampling 17 scalar values and then 33 two-component values. With FFTW
3.3.8, the replay matched all 24 R2025a adaptive lengths and happiness
flags for each constructor path. The largest sampled error was `4.97e-16`.

The eight-thread transform replay agreed exactly with forced serial
execution in all 16 construction layouts and preserved the FFTW and BLAS
thread counts. The measured crossover for 16 columns remained between
4,096 and 8,192 samples. At 8,192 samples, first-kind Float64 fits took
2.80 → 1.83 ms and second-kind Float32 fits took 11.09 → 7.73 ms.

The direct probes above were replayed against `766ed8f` with 15 warmed
calls per case. The one-thread runs used CPU 12 and the eight-thread
runs used CPUs 8–15. Each cell gives the median in ms, bytes, allocation
count and ordered first call in ms.

| Native call | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| `times` | 0.171 / 271,800 / 448 / 6.13 | 0.171 / 277,224 / 448 / 7.07 | 0.290 / 271,800 / 448 / 6.02 | 0.280 / 277,256 / 448 / 6.36 |
| `cumsum` | 0.0509 / 114,480 / 362 / 6.86 | 0.0139 / 33,424 / 145 / 10.02 | 0.0723 / 114,512 / 362 / 6.46 | 0.0143 / 33,424 / 145 / 8.83 |

Three alternating cached Core imports per revision had medians of
3.40 → 3.39 s with one thread and 3.21 s on both revisions with eight
threads. Two clean paired precompile runs with two workers on CPUs 6–7
took 176.1 → 198.3 s and 185.6 → 218.6 s, with numerical tests
overlapping parts of the runs. The combined Core and extension images grew
from 121.84 to 122.09 MB. The one-thread legacy roots probe allocated
7.43 MB on Step 3a and 1.05 MB after this round.

The 39 umbrella and direct benchmark cases were replayed in both thread
configurations. In two isolated one-thread replays, the warmed
`roots_many` medians from 25 calls were 8.46–8.47 → 8.30–8.31 ms. The
native chirp fit with eight threads still returned 2,336 coefficients.
With default options, its medians after the first batch were
0.920–0.942 ms before and 0.925–0.940 ms after at roughly 2.64 MB per call.

Standalone Core passed 5,307 checks and the eight-thread native suite
passed 1,490 checks with the bundled FFTW and default compiler settings.
The 46 numerical umbrella components passed 13,368 checks with the two
inherited broken entries and zero failures or errors. The independent
192-bit and scale-preservation probes passed 22 checks. R2025a passed 243
upstream checks. The separate FFTW 3.3.8 fixture run passed 72 assertions.
The full adaptive inference check with FFTW 3.3.8 reports the same Float64
inference error on `766ed8f` and `c260f3e`.

### Review round 2

Native quotients widen the operands' coefficient precision before the
refinement transforms, preserving each operand's real or complex layout.
For the same polynomial stored in Float64 and Float32, both families now
produce a happy, one-coefficient quotient with zero sampled error. The
previous fits exhausted the 65,537-coefficient cap with sampled error up
to `1.65e-7`. The promoted reciprocals both use 14 coefficients and agree
with the analytic values within `2.22e-16`.

The legacy sample test broadcasts the original tolerance row. With
`chebfuneps=[eps() 1e-4]`, the second-kind constructor now refines the
aliased first batch to the same happy, 33-coefficient fit as R2025a.
On FFTW 3.3.8, the native and legacy constructor replays each matched all
24 R2025a lengths and happiness flags with maximum sampled error
`4.97e-16`.

The native transform wrapper preserves the concrete coefficient container
type through the compatibility FFT. All native inference assertions pass
with FFTW 3.3.8. Its two inherited ComplexF32 round-trip failures reproduce
the baseline values at the original tolerance.

The paired mixed-precision probe compares `c260f3e` with this round using
bundled FFTW and one BLAS thread. Each entry gives the median of 15 warmed
calls in ms, bytes, allocation count and the ordered first call in ms.
Julia used CPU 12 for one thread and CPUs 8–15 for eight threads.

| Mixed-precision call | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| First-kind quotient | 39.04 / 12,568,320 / 1,374 / 984 | 0.0149 / 4,400 / 83 / 1,285 | 41.28 / 12,568,128 / 1,374 / 995 | 0.0147 / 4,400 / 83 / 761 |
| Second-kind quotient | 29.84 / 67,424,904 / 3,460 / 628 | 0.0208 / 23,936 / 382 / 51 | 31.96 / 67,423,912 / 3,460 / 582 | 0.0228 / 23,936 / 382 / 28 |
| First-kind reciprocal | 27.19 / 8,974,704 / 1,038 / 362 | 0.0233 / 7,680 / 119 / 926 | 27.63 / 8,974,640 / 1,038 / 367 | 0.0376 / 7,680 / 119 / 453 |
| Second-kind reciprocal | 19.44 / 42,200,264 / 1,594 / 424 | 0.0322 / 41,200 / 477 / 804 | 20.69 / 42,200,104 / 1,594 / 339 | 0.0379 / 41,200 / 477 / 395 |

Clean Core precompilation with two workers on CPUs 6–7 took
175.8 → 181.6 s. The combined Core and extension images occupied
122.01 → 122.13 MB. Three alternating cached imports per revision took
3.40 s at both revisions on CPU 23 and 3.28 → 3.31 s on CPUs 16–23 with
eight threads.

The 39 construction, arithmetic, calculus and query cases were replayed
at both thread counts. A pinned one-thread repeat measured native
construction at 1.038 → 1.028 ms and 2,641,232 → 2,640,528 bytes
in 1,022 → 994 allocations. Its first call took 173 → 97 ms.
Legacy roots used 1.05 MB per call at both revisions with either thread
count. Native `cumsum` used roughly 33.4 kB per call. Three alternating
eight-thread repeats of the same-precision native quotient produced
the same 1,972 coefficients in 2,516 → 2,498 allocations and median
times of 3.63 → 3.61 ms across the repeats.

With the bundled FFTW, standalone Core passed 5,328 checks and the
eight-thread native suite passed 1,511. The FFTW 3.3.8 native run passed
1,502 checks with the two inherited failures and zero errors. R2025a
passed 443 upstream checks and both tolerance-row assertions. The
192-bit mixed-precision probe passed eight checks, with maximum sampled
error `1.71e-16`. The threading probe passed 40 checks, including exact
serial and automatic agreement and preservation of FFTW and BLAS settings.
The 46 numerical umbrella components passed 13,368 checks with zero
failures or errors and the two inherited broken entries.

### Review round 3

The legacy sample test broadcasts a single callback row across both probe
points and raises `DimensionMismatch` for incompatible row counts after
one probe call. Both Chebyshev families agree with R2025a on the singleton
constant, the second-point check and the three-row rejection. Native
zero-length interpolation returns a happy empty series. Pointwise
component results have zero columns because there are no samples to
establish their width. Batched callbacks can supply the width directly.

FFTW 3.3.8 disables the real-to-real path. The mirrored FFTs at first-kind
length 257 and second-kind length 64 use the ComplexF32 Bluestein fallback.
The inherited test used a fixed Frobenius-norm bound and accumulated
roundoff over the sample matrix. Forcing the same fallback with bundled
FFTW reproduced both errors. The native regression now bounds absolute
error at each node by eight Float32 epsilons against the analytic
expansion evaluated at 192-bit precision. Across both families and five
lengths, the largest pointwise round-trip errors were 3.01 Float32
epsilons on bundled FFTW 3.3.11 and 4.54 on FFTW 3.3.8. All MATLAB-ported
checks use their original tolerances.

Standalone Core passed 5,374 checks. The native suite passed 1,557 checks
with eight Julia threads on bundled FFTW and 1,550 with one thread on
FFTW 3.3.8. The 46 numerical umbrella components passed 13,368 checks
with the two inherited broken entries and zero failures or errors.
R2025a passed 1,030 upstream ChebTech checks and six sample-test
regressions. With FFTW 3.3.8, both Julia constructor paths matched all 24
R2025a lengths and happiness flags. The largest sampled error was
`4.97e-16`.

With the same Core source and clean Core and extension caches, the
Step 3b workload added 33.4 s to the FastTransforms extension stage
(48.7 → 82.1 s). Total Core precompile took 155.1 → 185.7 s. This pair
used bundled FFTW, one BLAS thread, two precompile workers on CPUs 6–7,
and cached dependencies. In three fresh processes per case on CPU 6,
the workload reduced median first calls for a Float32 sine fit from
5.70 s to 176 ms, a second-kind quotient from 2.38 s to 15.4 ms, and
first-kind Float32 roots from 1.36 s to 3.87 ms. The workload was retained.

## Step 4 results

`FourierSeries` owns centered complex coefficients and derives samples
on demand. Scalar and component fits preserve Float32 or Float64.
Complex component matrices carry a reality mask that projects the
specified columns at real coordinates. Complex coordinates evaluate
the continuation stored in every column. Coefficient constructors
default to complex output, with `real_output` available for a scalar or
per-column declaration. Scalar and batched evaluations at exact real
nodes in the series precision use the corresponding derived samples.
Sample generation evaluates the left endpoint directly to preserve
the exact integral anchor, and uses the inverse transform for the
remaining nodes. A mixed batch transforms once for node hits and
evaluates the other points by recurrence.

Native construction uses the TrigTech refinement sizes, endpoint average,
paired coefficient chop and off-grid sample checks. Legacy constructors
retain their preliminary reality probe, callback state and sampling grids
while sharing the typed refinement, transform and convergence workers.
Native odd derivatives and primitives split a nonzero even-length
Nyquist cosine into two modes. Legacy derivatives and direct order-two
primitives retain their MATLAB mode factors and stored-row handling.

### Kernel crossovers

The eight-thread sweep ran on CPUs 16–23 of `ccmlin078` (Xeon Gold 6234,
Julia 1.13.0, FFTW 3.3.11 and one BLAS thread). Each Fourier table entry
is the median of 33 paired single calls, in milliseconds. The transforms
include the public constructor or sample accessor. At 8,192 × 16 the
forward speedup was 0.84× in Float64 and 1.05× in Float32. The Fourier
transform tasks start at 262,144 total entries, with at least 4,096
rows and two column chunks. Each task reuses one leased FFT buffer pair.

| Kernel and layout | Serial | Automatic |
| --- | ---: | ---: |
| Fourier forward, 16,384 × 16 Float64 | 3.69 | 2.31 |
| Fourier inverse, 16,384 × 16 Float64 | 4.04 | 2.33 |
| Fourier forward, 16,384 × 16 Float32 | 2.28 | 1.60 |
| Fourier inverse, 16,384 × 16 Float32 | 2.68 | 1.52 |
| Native Fourier evaluation, 129 modes × 16,384 points | 1.26 | 0.91 |
| Native Fourier evaluation, 1,025 modes × 16,384 points | 7.33 | 4.22 |
| Chebyshev root kernel, 33 coefficients × 4 columns | 1.49 | 0.66 |
| Chebyshev root kernel, 129 coefficients × 8 columns | 45.85 | 17.36 |

Batched Fourier evaluation uses a SIMD loop over contiguous scratch for
real coordinates. A 129-mode, 8,192-point sweep gained 1.14×, so
native batches require 2,097,152 total mode updates. Each chunk needs
4,096 points and 524,288 updates. Legacy Horner keeps its operation order and
requires a 16,384-point batch before partitioning. Independent Chebyshev
root columns can partition at 33–513 rows, four or more columns, and
a caller BLAS count of one. Fourier root calls use the same solver after
preparing the Chebyshev interpolants on the caller. In a separate
11-call end-to-end sweep, 33 Fourier modes across four columns took
2.25 → 1.77 ms and 129 modes across eight columns took 23.26 → 9.71 ms.
The scalar subdivision measurements from Step 3b stay below the
adoption target.

For second-kind Float64 Chebyshev data with at least four columns and
length `2^k+1 ≥ 4,097`, the REDFT00 kernel replaces the mirrored FFT on
the bundled backend. At 16,385 × 16, the 11-call forward medians were
30.74 ms for the mirrored FFT, 4.72 ms for serial REDFT00 and 3.51 ms
with column tasks. Inverse medians were 15.74, 4.61 and 2.53 ms.
The largest pointwise difference against the mirrored route was
`8.89e-16` across the sweep. The legacy FFTW 3.3.8 grouping remains
active on the comparison backend. Both serial controls use the same
coefficient and evaluation algorithms as automatic execution.

### Timings

The paired replay compares `1797b6b` with Step 4 under Julia 1.13.0 and
FFTW 3.3.11 on `ccmlin078`, with one FFTW, BLAS and OpenMP thread.
The one-thread runs used CPU 12 and the eight-thread runs used CPUs
8–15. Cells report the warmed median in ms, Julia bytes, allocation
count, and ordered first-call time in ms. The median is taken across
three batches of up to 30 one-call samples. The Step 4 snapshot includes
the final timed kernels and workload. Later compatibility-only edits
restored the original Horner entry points and corrected the value cache
when converting a single-precision series to TrigTech.

The direct probes compare the original TrigTech calls with the new
Fourier API on the same data. Construction and the 1,025-sample forward
transform use `sinpi(23x) + 0.2sinpi(58x)`. The evaluation, inverse and
calculus inputs use `cis(k)/(1+k)^2` for positive modes, conjugate
negative modes and a zero mean. Each evaluation batch uses 16,384 points
in `[-0.999, 0.999]`. The roots input is `cospi(60x) + 0.1sinpi(9x)`.
The sampled fingerprints differed by at most `1.11e-14`.

| Call | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| `approximate` | 0.2657 / 486,368 / 2,263 / 5977 | 0.03305 / 39,208 / 206 / 259.8 | 0.268 / 486,368 / 2,263 / 5725 | 0.03257 / 39,208 / 206 / 261.2 |
| `forward` | 0.1215 / 201,280 / 124 / 8.236 | 0.02016 / 33,328 / 16 / 13.56 | 0.1192 / 201,280 / 124 / 8.47 | 0.02039 / 33,328 / 16 / 13.16 |
| `inverse` | 0.0557 / 176,440 / 111 / 9.35 | 0.02231 / 25,104 / 15 / 5.351 | 0.05426 / 176,440 / 111 / 8.874 | 0.02248 / 25,104 / 15 / 5.24 |
| `evaluate_129` | 3.647 / 265,696 / 15 / 7.709 | 0.9143 / 137,960 / 16 / 13.31 | 3.592 / 265,696 / 15 / 7.217 | 0.4368 / 160,360 / 85 / 12.51 |
| `evaluate_1025` | 27.35 / 287,528 / 20 / 31.45 | 5.017 / 137,928 / 16 / 16.33 | 27.18 / 287,528 / 20 / 30.84 | 2.366 / 160,360 / 85 / 14.06 |
| `diff` | 0.07494 / 226,184 / 123 / 281.4 | 0.03875 / 66,456 / 24 / 130.8 | 0.07217 / 226,184 / 123 / 256.2 | 0.04229 / 66,456 / 24 / 134.5 |
| `cumsum` | 0.7731 / 2,156,224 / 927 / 1442 | 0.0505 / 41,688 / 20 / 66.97 | 0.7232 / 2,156,224 / 927 / 1292 | 0.05042 / 41,688 / 20 / 70.26 |
| `roots` | 5.571 / 896,608 / 1,122 / 2920 | 5.311 / 858,424 / 882 / 1083 | 5.342 / 896,608 / 1,122 / 2558 | 5.379 / 858,424 / 882 / 1275 |

The equivalent legacy calls matched the baseline fingerprints exactly at
both thread counts. With one thread, the legacy adaptive fit took
0.266 → 0.102 ms and allocated 486,368 → 143,648 bytes. The forward
transform took 0.121 → 0.0183 ms and allocated 201,280 → 16,776 bytes.
Inside the eight-thread process, the native 129-mode and 1,025-mode
batches took 0.855 → 0.437 ms and 4.958 → 2.366 ms with automatic
chunking. Reusing a caller-owned native workspace and destination
allocated 80 bytes in three allocations under forced serial execution.

The umbrella replay used the existing cases in `benchmark/cases.toml`.
All 14 shapes and sampled fingerprints matched the baseline exactly on
one and eight threads.

| Call | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| `trig_periodic` | 3.597 / 6,377,248 / 4,909 / 6658 | 1.891 / 1,885,728 / 1,974 / 6161 | 2.551 / 6,377,760 / 4,909 / 5703 | 1.38 / 1,885,728 / 1,974 / 4592 |
| `roots_trig` | 9.642 / 953,200 / 1,734 / 3814 | 4.932 / 928,624 / 1,643 / 2661 | 4.965 / 953,200 / 1,734 / 2244 | 5.671 / 928,624 / 1,643 / 2356 |
| `spherefun_adaptive` | 20.56 / 33,537,272 / 375,723 / 9703 | 15.1 / 22,024,800 / 366,573 / 5298 | 18.54 / 33,537,272 / 375,723 / 5576 | 15.7 / 22,024,864 / 366,573 / 5429 |
| `spherefun_poisson` | 28.27 / 27,992,920 / 34,772 / 1.6e+04 | 15.48 / 22,894,824 / 25,912 / 1.19e+04 | 15.65 / 27,995,272 / 34,772 / 1.326e+04 | 15.53 / 22,895,800 / 25,912 / 1.208e+04 |
| `spherefun_helmholtz` | 25.26 / 27,343,928 / 20,313 / 2113 | 13.79 / 22,557,776 / 15,205 / 1378 | 13.76 / 27,341,576 / 20,046 / 1227 | 22.86 / 22,557,184 / 15,205 / 1407 |
| `diskfun_adaptive` | 18.15 / 23,445,048 / 163,890 / 1.168e+04 | 12.26 / 19,210,192 / 160,440 / 6669 | 11.67 / 23,444,984 / 163,890 / 6897 | 11.57 / 19,210,256 / 160,440 / 8409 |
| `diskfun_poisson` | 93.59 / 132,962,472 / 266,992 / 1.053e+04 | 56.62 / 114,314,176 / 255,151 / 6642 | 61.72 / 132,962,520 / 266,992 / 6260 | 57.35 / 114,314,512 / 255,151 / 6558 |
| `diskfun_helmholtz` | 76.61 / 104,292,736 / 193,741 / 367.1 | 47.48 / 88,498,464 / 183,262 / 225.7 | 50.73 / 104,292,256 / 193,741 / 223.5 | 47.26 / 88,498,656 / 183,262 / 227.5 |
| `ballfun_cartesian` | 270.7 / 325,992,816 / 2,791,022 / 1.294e+04 | 168.4 / 325,432,048 / 2,787,410 / 8556 | 257.4 / 325,993,232 / 2,791,022 / 8341 | 263.9 / 325,432,368 / 2,787,410 / 8522 |
| `ballfun_poisson` | 30.14 / 59,020,312 / 104,618 / 5243 | 30.53 / 58,391,352 / 102,818 / 4760 | 32.88 / 59,020,472 / 104,618 / 4305 | 33.75 / 58,391,288 / 102,818 / 4823 |
| `ballfun_helmholtz` | 20.98 / 48,072,704 / 83,109 / 221.7 | 20.75 / 47,476,192 / 81,241 / 222.9 | 22.6 / 48,072,736 / 83,109 / 214 | 23.53 / 47,476,224 / 81,241 / 224.5 |
| `spin_kdv` | 33.54 / 38,234,304 / 42,399 / 1.314e+04 | 33.4 / 37,873,184 / 40,538 / 1.351e+04 | 31.4 / 38,234,304 / 42,399 / 1.315e+04 | 32.87 / 37,873,184 / 40,538 / 1.384e+04 |
| `spin_ac` | 24.01 / 25,624,096 / 44,901 / 4283 | 24.33 / 25,423,552 / 43,568 / 4497 | 22.46 / 25,624,096 / 44,901 / 3953 | 23.74 / 25,423,552 / 43,568 / 4382 |
| `spin_ch` | 19.3 / 20,333,856 / 57,385 / 809.2 | 18.86 / 20,071,376 / 55,024 / 814.8 | 22.79 / 20,333,856 / 57,385 / 777.7 | 25.34 / 20,071,376 / 55,024 / 823.4 |

The initial eight-thread increases varied with caller placement. With the
caller pinned to CPU 12 and the worker pool on CPUs 8–15, two paired
`spherefun_helmholtz` replays measured 15.11 → 13.86 and 14.14 → 13.48 ms.
The same pairs measured `roots_trig` at 5.72 → 5.70 and 5.02 → 5.64 ms,
and `trig_periodic` at 2.27 → 1.99 and 2.69 → 1.87 ms. A focused
`spin_ch` replay took 20.10 → 19.68 ms. All repeated fingerprints agreed
exactly.

The medians of three cached Core imports were 3.443 → 3.335 s on
one thread and 3.215 → 3.335 s on eight. Cached umbrella imports were
4.024 → 3.808 s and 3.696 → 3.735 s. Clean precompilation used cached
third-party dependencies and two workers on CPUs 0 and 5. The Core
compiler durations were 100.0 → 100.1 s, and the FastTransforms extension
durations were 81.2 → 83.5 s. Their combined package images grew from
122.87 to 125.30 MB.

An isolated rebuild reused the same Core image and removed only the
new Fourier workload from the extension. Adding the workload increased
extension compilation from 77.4 to 83.5 s and the extension image from
41.55 to 43.56 MB. These first-call medians use three fresh Core processes
per configuration, after package import.

| Call | Workload disabled (ms) | Workload enabled (ms) |
| --- | ---: | ---: |
| `approximate(FourierSeries, cospi)` | 1,454 | 48.4 |
| Float64 adaptive fit with a fresh callable | 1,545 | 486.6 |
| ComplexF32 two-column construction, sampling and evaluation | 914.6 | 13.4 |

### MATLAB and pointwise verification

R2025a passed 451 checks in 53 upstream TrigTech files. With the exact
MATLAB callback samples replayed in batch order, both Julia APIs matched
all 53 lengths, happiness flags and reality masks with bundled FFTW
and with `/lib64/libfftw3_threads.so.3`. With FFTW 3.3.8, all
coefficients matched exactly. With bundled FFTW the largest scaled
coefficient error was `2.42e-16`. The largest scaled off-grid error
was `1.07e-14` for the native fit and `8.88e-16` for TrigTech.
Direct callback evaluation reproduced the four baseline TrigTech length
differences of two modes due to elementary-function rounding. One
native resampling case also differed by two modes because the two
sampling grids round differently.

The native derivative checks used both `a = 1` and `a = 1 + 2im` in
`a * cos(π * x)` at `x = 1/4` and `x = 1/2`, through order three.
Differentiating the native primitive recovered the original Nyquist
cosine. R2025a and legacy Julia returned zero for the first derivative
of the real Nyquist-only input at `x = 1/2`. The first primitive of
`sin(π * x)` had mean `-1/π` after anchoring. Its direct order-two
legacy primitive still agreed with `-sin(π * x)/π²`.
The separate 192-bit DFT tests passed 128 assertions across four lengths
and both precision and reality layouts. The centered SIMD evaluator
returns exact values for a constant padded to 4,097 coefficients.
At very large imaginary coordinates, the fixed-precision complex
recurrence can overflow an unused phase even for a padded or one-sided
series.

### Julia test suites

The standalone Core suite passed 5,884 checks with bundled FFTW and
5,720 with FFTW 3.3.8. The eight-thread `Pkg.test` native suite passed
2,071 checks with bundled FFTW. These runs reported zero failures,
errors or broken checks at the original ported tolerances. The native
checks include both serial controls, concurrent calls, FFTW and BLAS
thread counts, precision promotion and concrete return-type inference.

All 46 umbrella numerical components ran individually with one BLAS
thread. They passed 13,368 checks with zero failures or errors. The two
inherited broken entries are the periodic ChebFun3 composition check
and the FFTW 3.3.8 fixture skipped on the bundled backend.

| Component | Pass | Broken | Component | Pass | Broken |
| --- | ---: | ---: | --- | ---: | ---: |
| `adchebfun` | 379 | 0 | `fun` | 7 | 0 |
| `ballfun` | 185 | 0 | `functionalBlock` | 11 | 0 |
| `ballfunv` | 116 | 0 | `linop` | 255 | 0 |
| `bndfun` | 126 | 0 | `misc` | 2863 | 0 |
| `cheb` | 161 | 0 | `odesolvers` | 603 | 0 |
| `chebfun` | 2271 | 1 | `operatorBlock` | 12 | 0 |
| `chebfun2` | 585 | 0 | `singfun` | 169 | 0 |
| `chebfun2v` | 245 | 0 | `spherefun` | 519 | 0 |
| `chebfun3` | 810 | 0 | `spherefunv` | 109 | 0 |
| `chebfun3t` | 188 | 1 | `spinop` | 10 | 0 |
| `chebfun3v` | 158 | 0 | `spinop2` | 11 | 0 |
| `chebmatrix` | 73 | 0 | `spinop3` | 7 | 0 |
| `chebop` | 676 | 0 | `spinopsphere` | 6 | 0 |
| `chebop2` | 250 | 0 | `spinpref` | 8 | 0 |
| `chebpref` | 38 | 0 | `spinpref2` | 9 | 0 |
| `chebtech` | 832 | 0 | `spinpref3` | 9 | 0 |
| `chebtech1` | 63 | 0 | `spinprefsphere` | 7 | 0 |
| `chebtech2` | 68 | 0 | `spinscheme` | 12 | 0 |
| `classicfun` | 140 | 0 | `stringParser` | 123 | 0 |
| `deltafun` | 120 | 0 | `treeVar` | 201 | 0 |
| `diskfun` | 304 | 0 | `trigspec` | 4 | 0 |
| `diskfunv` | 108 | 0 | `trigtech` | 425 | 0 |
| `domain` | 14 | 0 | `unbndfun` | 78 | 0 |

### Review round 1

Native Fourier norms measure the projected real-axis expansion for declared-real
columns. Arithmetic projects those operands before their result column becomes
complex, and both root paths classify zero and constant columns from the same
expansion. The legacy transforms route union-element matrices through the
compatibility path, as on the base revision. The ported TrigTech arithmetic tests
use matrix infinity norms wherever the corresponding MATLAB checks do.

Standalone Core passed 5,950 checks with bundled FFTW and 5,786 with
FFTW 3.3.8. The eight-thread native suite passed 2,137 checks. R2025a passed
all 451 upstream TrigTech checks. Both Julia constructors matched all
53 MATLAB lengths, happiness flags and reality masks when replaying the
sample batches on either FFTW backend. FFTW 3.3.8 also matched every
coefficient array exactly.

All 46 numerical umbrella components passed on the final checkout in the
isolated depot. The total was 13,370 checks, including 427 TrigTech checks,
with the two inherited broken entries and zero failures or errors.

The combined Core and extension package images grew by 0.63 MB against
`8d02c1c`. The median of three cached Core imports was 3.31 → 3.35 s.
Strict precompile with clean Core caches and two workers pinned to CPUs
0 and 5 took 187.0 → 217.8 s, with more numerical tests running during
the final build. The final build also took 179.8 s in the separate
unpinned umbrella precompile run.

Native evaluation timings compare the same revisions on CPU 12 with one
Julia thread and CPUs 8–15 with eight. Each entry gives the median of 33
warmed calls in milliseconds, bytes, allocation count, and the first
call after constructing the series in milliseconds.

| Call | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| 1,025 modes, 16,384 off-grid points | 5.22 / 137,960 / 16 / 18.12 | 5.16 / 137,928 / 16 / 5.22 | 3.45 / 160,392 / 85 / 3.94 | 1.57 / 160,360 / 85 / 4.04 |
| 4,097 modes, half of 4,097 points on the grid | 4.99 / 39,720 / 16 / 4.88 | 2.72 / 196,680 / 46 / 2.68 | 4.73 / 39,688 / 16 / 7.11 | 2.76 / 196,680 / 46 / 4.00 |
| 4,097 modes, one interior node | 0.0079 / 0 / 0 / 0.0082 | 0.230 / 98,864 / 16 / 0.245 | 0.0079 / 0 / 0 / 0.0081 | 0.228 / 98,864 / 16 / 0.248 |

An isolated interior node hit now derives the grid samples to match a
full-grid evaluation exactly. The warmed scalar off-grid call remained
at about 0.008 ms with zero allocations in both thread configurations.
Eight-thread off-grid batch timings varied across runs on the shared host.

The review replay of `trig_periodic`, `roots_trig`, the disk, ball and sphere
construction cases, and `spin_kdv` matched every shape and sampled value
at both thread counts. For `trig_periodic`, warmed medians were
2.03 → 2.08 ms on one thread and 1.25 → 1.28 ms on eight, with
1,885,728 bytes and 1,974 allocations per call in all four runs.

### Review round 2

Converting a native Fourier series to `TrigTech` projects each declared-real
column into conjugate-symmetric coefficients before deriving legacy values.
Converting in the other direction computes `vscale` from the native projected
samples. The real Nyquist-only legacy derivative now converts with zero scale.
Adding `eps()` to that derivative gives a converted series with scale `eps()`
whose primitive raises `DomainError`.

The FFTW 3.3.8 adapter tries the planner lock before creating a grouped plan.
When the lock is occupied, the column paths can apply cached plans or use the
serial fallback. The 129 × 4 regression covers real and complex forward
transforms and both symmetric and nonsymmetric inverses while a caller task
holds the planner lock.

Float64 adaptive fits now sample the top-level MATLAB `trigpts` grid for the
initial batch, nested refinement and resampling. Fixed-length interpolation
uses the class grid. The direct `cos(53πx)` resampling regression retains
111 modes on both FFTW backends and in R2025a. Both Julia constructors
matched all 53 MATLAB lengths, happiness flags and reality masks when
replaying the callback samples. FFTW 3.3.8 also matched all 53 coefficient
arrays exactly for each constructor. The four direct callback length
differences due to elementary-function rounding remain in both Julia APIs.

Standalone Core passed 5,979 checks on bundled FFTW and 5,821 on
FFTW 3.3.8. The eight-thread native `Pkg.test` passed 2,166 checks.
The system FFTW fixture passed 107 checks, the independent numerical
and planner probes passed 207, and R2025a passed 451 upstream TrigTech
checks. These runs reported zero failures, errors or broken checks.
All 46 numerical umbrella components passed 13,370 checks with zero
failures or errors. Julia counted two inherited broken checks for the
periodic ChebFun3 composition and the system FFTW fixture skipped in the
bundled run.

Clean Core precompilation against `1d7fd11` took 182.0 → 183.9 s
with two workers and cached third-party dependencies on `ccmlin078`.
The combined Core and FastTransforms extension images grew from
125.83 to 125.95 MB. Median cached Core imports across three fresh
processes per revision were 3.56 → 3.57 s with one Julia thread and
3.42 → 3.47 s with eight.

The replay used CPU 12 for one Julia thread and CPUs 8–15 for eight,
with one FFTW and one BLAS thread. Each cell gives the warmed median in
ms, bytes, allocation count, and the ordered first call in ms. The
median combines three batches of up to 30 calls. All 14 umbrella and
eight legacy fingerprints agreed exactly at both thread counts. The 14
native fingerprints agreed in shape and differed by at most `4.22e-15`.

| Call | 1 thread before | 1 thread after | 8 threads before | 8 threads after |
| --- | ---: | ---: | ---: | ---: |
| Legacy TrigTech fit | 0.1012 / 143,648 / 747 / 3166 | 0.0966 / 143,648 / 747 / 3153 | 0.0973 / 143,648 / 747 / 3171 | 0.0985 / 143,648 / 747 / 3243 |
| Legacy forward transform | 0.01795 / 16,776 / 12 / 8.99 | 0.01795 / 16,776 / 12 / 9.02 | 0.0182 / 16,776 / 12 / 8.82 | 0.0179 / 16,776 / 12 / 8.97 |
| Native Fourier fit | 0.0310 / 39,208 / 206 / 251 | 0.0331 / 52,224 / 236 / 259 | 0.0310 / 39,208 / 206 / 249 | 0.0313 / 52,224 / 236 / 259 |
| Native evaluation, 1,025 modes | 4.83 / 137,928 / 16 / 17.08 | 4.89 / 137,928 / 16 / 17.06 | 4.19 / 160,360 / 85 / 13.50 | 4.24 / 160,360 / 85 / 13.91 |
| `spherefun_adaptive` | 13.08 / 22,024,896 / 366,573 / 4925 | 13.04 / 22,024,928 / 366,573 / 4930 | 13.40 / 22,025,056 / 366,573 / 4895 | 13.42 / 22,025,088 / 366,573 / 4912 |
| `diskfun_adaptive` | 9.69 / 19,210,192 / 160,440 / 6140 | 9.49 / 19,210,288 / 160,440 / 6126 | 9.36 / 19,210,192 / 160,440 / 6075 | 9.54 / 19,210,192 / 160,440 / 6118 |
| `ballfun_cartesian` | 158.4 / 325,432,112 / 2,787,410 / 7882 | 164.5 / 325,432,080 / 2,787,410 / 7881 | 172.0 / 325,432,304 / 2,787,410 / 7842 | 178.9 / 325,432,528 / 2,787,410 / 7902 |
| `spin_ch` | 16.25 / 20,071,376 / 55,024 / 755 | 16.34 / 20,071,376 / 55,024 / 755 | 21.21 / 20,071,376 / 55,024 / 769 | 18.14 / 20,071,376 / 55,024 / 754 |

The ordered eight-thread `trig_periodic` replay measured 1.22 → 1.80 ms.
Two focused replays measured 1.22 → 1.23 and 1.22 → 1.38 ms. In six
additional 30-call batches per revision, the median of the medians was
1.23 → 1.25 ms with GC enabled and 1.24 → 1.27 ms with GC disabled.

## Phase 2 summary

The umbrella exposes the 29 native Core names through the original
bindings, including the existing qualified `Chebfun.angles` binding.
The step-4 legacy exports and qualified names retained their binding
owners. The umbrella runner exercises the ported tests through those
bindings and the standalone package runners continue to use their
package environments. The native suites include inference and threading
checks, including preservation of the caller's FFTW and BLAS settings.

R2025a returned a happy three-mode TrigTech with the per-column
tolerances and sample testing enabled. For an aliased term in the second
column, Julia accepts the fit with the relaxed second tolerance in either
a row or a vector. R2025a returned happy empty Chebyshev fits with turbo
disabled and raised an indexing error with turbo enabled. Native
zero-length interpolation returns a happy empty series in either mode.
An unknown pointwise or batched output width gives `0 × 0` coefficients.
Known scalar and explicit zero-row batch layouts require a scale vector
with one entry per component when a vector is supplied.

The local comparisons use `ccmlin078` (Xeon Gold 6234), Julia 1.13.0,
OpenBLAS 0.3.30 and bundled FFTW 3.3.11. The two baselines came from
archives of `65aa9e8` and the Step 4 merge `13982b0`. Timings on this
shared workstation include variation from concurrent test and build work.

The clean runs used empty user compiled caches, installed dependencies
and artifacts, and two precompile workers on CPUs 0 and 5. Each
import and first-call row is the median of five fresh one-thread
processes using those caches. The import row uses the processes that
subsequently called `chebfun(identity)`. DCT-II used a
`16_384 × 16` matrix with entries `sin(i/13 + j)` prepared before timing.

| Latency or cache size | Phase 2 start | Step 4 merge | Phase 2 end |
| --- | ---: | ---: | ---: |
| Strict umbrella precompile (s) | 300.4 | 522.8 | 707.8 |
| Core and its extension package images (MB) | 29.97 | 124.93 | 125.59 |
| Local package images including umbrella and extensions (MB) | 143.32 | 225.47 | 224.84 |
| Cached `@time using Chebfun` (s) | 1.446 | 4.676 | 4.176 |
| First `chebfun(identity)` (ms) | 1,073 | 596 | 531 |
| First `jacpts(32768, 0.25, 0.75; nargout=2)` (ms) | 39,507 | 5,758 | 4,307 |
| First DCT-II (ms) | 552 | 7.59 | 5.33 |
| First `trigtech(cospi)` (ms) | 965 | 3,938 | 3,597 |
| First `approximate(Chebyshev2, cos)` (ms) | — | 119 | 77.0 |
| First `approximate(FourierSeries, cospi)` (ms) | — | 5.24 | 1.28 |

The cached umbrella import ranges were 1.31–2.53 s at the start,
4.08–5.99 s at Step 4 and 3.75–5.98 s at the end. The isolated Jacobi
call still exceeds the one-second target and spends most of its time
recompiling. The Step 5 Core and extension images grew by 0.66 MB.

A matched Core-only rebuild reused third-party package images and used
two workers on CPUs 2 and 4. Its wall time was 215.4 s at Step 4 and
244.1 s at the end. The compiler subprocess times were 104.1 → 141.0 s
for Core and 110.2 → 102.1 s for its FastTransforms extension.
The native grid workload changes were measured in three alternating
fresh processes per revision on CPU 5. Median first calls fell from
6.70 to 0.060 ms for 17 second-kind nodes, from 792 to 776 ms for a
64-point Legendre rule, and from 4,789 to 4,024 ms for a 42-point
Jacobi rule with exponents `(0.25, 0.75)`.

`benchmark/run.sh` ran all 86 cases in both modes on CPUs 8–15.
The launcher used one Julia, BLAS and FFTW thread in `single` mode
and eight each in `default` mode. The MATLAB reference was R2025a.
The full sampling policy allowed up to 100 calls per median and
required five for timing ratios. Raw timings, first calls, allocations
and numerical comparisons are in `/tmp/codex-p2s5/bench-{start,step4,end-isolated}`.

The single-thread comparisons each agreed with MATLAB on all 86 cases.
The geometric means of the MATLAB/Julia ratios were 2.44×, 2.68× and
2.33×, respectively. Direct Julia-to-Julia warmed ratios put the end
at 1.19× the start and 0.942× Step 4. All sampled fingerprints, shapes
and coefficient counts agreed exactly between Step 4 and the end.

The following single-thread cells give the warmed median in ms,
Julia MB allocated per call and allocation count.

| Case | Phase 2 start | Step 4 merge | Phase 2 end |
| --- | ---: | ---: | ---: |
| `trig_periodic` | 2.38 / 6.60 / 4,885 | 1.41 / 1.89 / 1,980 | 1.70 / 1.89 / 1,980 |
| `chebpts` | 15.20 / 31.46 / 96 | 13.89 / 22.81 / 97 | 12.09 / 22.81 / 97 |
| `legpts` | 3.63 / 12.59 / 176 | 2.28 / 2.43 / 19 | 1.51 / 2.43 / 19 |
| `jacpts` | 255.11 / 436.81 / 9,352 | 53.65 / 11.28 / 3,660 | 79.39 / 11.28 / 3,660 |
| DCT-II | 23.50 / 67.51 / 272 | 5.32 / 2.10 / 8 | 3.36 / 2.10 / 8 |
| `cheb2leg` | 95.67 / 314.99 / 8,029 | 33.40 / 0.262 / 8 | 26.60 / 0.262 / 8 |
| `diffmat_cheb` | 124.21 / 117.59 / 4,199,512 | 15.08 / 8.45 / 59 | 9.64 / 8.45 / 59 |
| `ultras_diffmat` | 17.73 / 63.94 / 170 | 1.65 / 3.15 / 9 | 0.634 / 3.15 / 9 |

Two alternating pairs of 33-call repeats on CPU 7 checked cases with
larger changes in the full replay. The Step 4 and end medians for
`jacpts` were 79.63 → 78.61 ms and 51.51 → 52.21 ms. The corresponding
`ode45` pairs were 13.41 → 13.57 ms and 6.93 → 7.32 ms, and
`chebfun2_integral2` took 0.857 → 0.402 ms and 0.387 → 0.382 ms.
In the start-to-end repeats on that CPU, DCT-I dropped from
31.71–37.06 to 24.40–24.47 ms. Its end samples also allocated 2.10 MB
per call in place of 56.63 MB at the start.

In the default launcher, direct Julia-to-Julia warmed ratios put the
end at 1.05× the start and 1.19× Step 4. The end matched all 86 Step 4
fingerprints, shapes and coefficient counts exactly. The start matched
MATLAB on all 86 cases. Step 4 and the end each agreed on 82, with four
shape mismatches whose sampled values met the benchmark tolerances.
The geometric means of the MATLAB/Julia ratios were 1.55×, 1.46× and
1.31×. Restricting the start to the common 82 cases gave 1.53×.
Selected default measurements use the same units as the single-thread
table.

| Case | Phase 2 start | Step 4 merge | Phase 2 end |
| --- | ---: | ---: | ---: |
| `trig_periodic` | 4.49 / 6.60 / 4,885 | 3.70 / 3.12 / 2,007 | 2.51 / 3.12 / 2,007 |
| `jacpts` | 301.35 / 436.81 / 9,352 | 45.83 / 11.28 / 3,675 | 29.58 / 11.28 / 3,675 |
| DCT-I | 21.07 / 56.63 / 340 | 120.52 / 109.06 / 502 | 126.35 / 109.06 / 502 |
| DCT-II | 25.40 / 67.51 / 272 | 38.37 / 71.57 / 295 | 40.07 / 71.57 / 295 |
| `chebfun2_roots` | 15.13 / 20.88 / 105,882 | 50.57 / 35.82 / 125,916 | 48.46 / 35.82 / 125,916 |
| `ballfun_cartesian` | 182.46 / 322.59 / 2,648,435 | 602.66 / 582.28 / 2,857,288 | 594.18 / 582.28 / 2,857,288 |
| `ultras_diffmat` | 21.66 / 63.94 / 170 | 0.693 / 3.15 / 9 | 1.63 / 3.15 / 9 |

At the end of Phase 2, the launcher’s eight-thread FFTW configuration
used the serial fallback on a cold miss. In a separate 15-call replay with
eight Julia threads and one BLAS thread, DCT-I took 161.94 → 157.44 ms
from Step 4 to the end with eight FFTW threads. With one FFTW thread it
took 8.22 → 7.03 ms and allocated 2.11 MB per call at both revisions.
The DCT-II pairs were 30.81 → 34.04 ms and 1.24 → 1.05 ms,
respectively. Both probes preserved the configured backend thread counts.
In 33-call repeats with eight Julia and BLAS threads, the ball
construction took 556 → 539 ms with eight FFTW threads and
161 → 182 ms with one. The surface roots case took 40.23 → 40.79 ms
with eight FFTW threads and 14.29 → 15.22 ms with one. The large
ultraspherical differentiation medians were 1.62 → 1.69 ms with
eight FFTW threads and 1.67 → 1.69 ms with one.

Before the follow-up, with FFTW set to eight, Julia used Gaussian and
second-derivative lengths of 127 and 1,698, a ball Helmholtz size of `(3, 3, 3)` and a
Runge gallery length of 189. Setting FFTW to one in a fresh end
process with the same eight Julia and BLAS threads restored MATLAB's
sizes of 123, 1,699, `(2, 3, 3)` and 187. The independent
Gaussian and Runge value checks against 192-bit formulas had maximum
absolute errors of `2.22e-16` and `5.55e-16` with eight FFTW threads.
The ball solution agreed with the analytic solution `u(x,y,z) = x`
within `3.33e-16`. In the second derivative probe the maximum error
against a 192-bit formula, divided pointwise by `max(1, abs(reference))`,
was `4.96e-10` at the start and `5.01e-10` at both later revisions.

The full run of the 46 numerical umbrella components passed 13,456 checks
with zero failures or errors before the follow-up regressions. The periodic
ChebFun3 composition assertion and the opt-in FFTW 3.3.8 fixture account
for the two inherited broken entries. The follow-up TrigTech suite passed
432 checks. The focused Float64 umbrella probes passed 38 checks across
both Chebyshev families, callback forms and turbo settings. The package
and extension runs in the table had zero failures or errors.

| Suite | Pass | Broken |
| --- | ---: | ---: |
| ChebfunCore | 6,044 | 0 |
| ChebfunCore native, eight threads | 2,226 | 0 |
| Chebfun1D | 3,147 | 0 |
| ChebfunOperators | 2,405 | 0 |
| ChebfunMultivariate | 2,292 | 2 |
| ChebfunGeometries | 1,457 | 0 |
| ChebfunSpin | 77 | 0 |
| Makie extension | 999 | 0 |

### Follow-up fixes

All FFT, DCT and DST kernels use FFTW.jl plans. Native Float32 and
ComplexF32 transforms use libfftw3f. The MATLAB-compatible transform
embeddings and FFTW 3.3.8 double-precision column grouping retain their
original arithmetic and layout.

Transforms below 2^17 points, explicit serial calls and plans prepared
for Julia workers use one FFTW thread. Eligible automatic transforms
outside Julia workers use the caller's count for the transform precision,
even with one Julia thread. The operation's threading policy carries through
both directions of the mirrored Chebyshev FFT, double-precision
multiplication, Chebyshev quadrature weights and legacy quotient refinement.
Legacy second-kind fits and quotient grid evaluations keep their full-column
REDFT00 batches and select the FFTW count by batch size.

Plan cache keys distinguish precision and thread count. Julia 1.11
creates fresh plans and process-local plan reuse starts with Julia 1.12.
A cache miss releases the workspace lock before waiting on FFTW.jl's
planner lock, then checks the cache again. Planning errors propagate.
Operations prepare all worker plans on the calling task. Workers execute
their plans concurrently without taking the planner lock. Root subdivision
builds its matrices before taking the subdivision cache lock to publish them.
Native single-precision Chebyshev transforms scale large inputs by a power
of two before either FFT direction and undo the scale at the output.
The backward transform also divides by the FFT length.

Core checks each loaded precision library for its planner-count query.
It scopes changes to the precision being planned and restores the count
before releasing the planner lock. A library without a query keeps its
configured count, which is one at startup for the FFTW 3.3.8 comparison.
Core also preserves the available counts when initializing FastTransforms
and while preparing its type III NUFFT.

On this host with FFTW 3.3.11 configured for eight threads, the Gaussian,
second derivative, ball Helmholtz and Runge cases again matched the R2025a
lengths 123, 1,699, `(2, 3, 3)` and 187. The 192-bit
Gaussian and Runge checks had maximum absolute errors of
`1.98e-16` and `6.26e-16`. The second derivative's scaled
error was `2.87e-10` and the ball solution's absolute error was
`4.44e-16`.

The first legacy Fourier call on the baseline spent 4.13 s of 4.63 s
recompiling. The trace attributed 3.77 s to `populate`. The workload
now runs after FastTransforms adds its methods. The large Jacobi
workload also runs at that stage. Native Chebyshev arithmetic and
queries retain the real Float64 workload with smaller workloads for
complex transforms and the Float32 fit.

Fresh-process medians compare `800a849` with the follow-up on the same
Xeon host. Each row uses three processes per revision. Other builds and
tests were running on the workstation. The `cold.jl` harness times
`Base.invokelatest(() -> jacpts(32768, 0.25, 0.75; nargout=2))`
after import for the Jacobi row.

| Cached umbrella probe | Before | Follow-up |
| --- | ---: | ---: |
| `using Chebfun` | 7.42 s | 7.13 s |
| `chebfun(identity)` | 889 ms | 732 ms |
| `jacpts(32768, 0.25, 0.75; nargout=2)` | 6,481 ms | 2,080 ms |
| DCT-II | 13.05 ms | 8.62 ms |
| `trigtech(cospi)` | 6,147 ms | 602 ms |
| `approximate(Chebyshev2, cos)` | 30.03 ms | 30.17 ms |
| `approximate(FourierSeries, cospi)` | 1.35 ms | 0.62 ms |

Strict precompile in separate depots took 516 → 466 s with two
workers and the same dependency versions. The clean local builds used
CPUs 0 and 5 before the fix and CPUs 2 and 4 afterward. Core and its
extension together used 125.49 → 112.08 MB of package images. The
umbrella and local dependencies together used 224.49 → 221.35 MB.

| Compiler subprocess | Before (s) | Follow-up (s) |
| --- | ---: | ---: |
| Core | 102.1 | 46.1 |
| Core FastTransforms extension | 92.0 | 118.5 |
| 1D and its FastTransforms extension | 139.4 | 107.3 |
| Operators | 52.8 | 52.8 |
| Multivariate | 48.5 | 52.8 |
| Geometries | 30.5 | 37.5 |
| Spin | 4.0 | 3.8 |
| Umbrella | 3.7 | 3.7 |

The earlier isolated rebuilds attributed 33.4 s to the Step 3b
Chebyshev workload and 6.1 s to the Step 4 native Fourier workload.
The follow-up moves the legacy Fourier and Jacobi work out of Core
and trims the duplicated transform and native-precision exercises
in the extension. The combined Core compiler time fell by 29.5 s.

Matched strict builds from `main` at `82a429b` used one worker on CPUs
8–11 and cached third-party dependencies. Local precompile took 271 → 258 s
and package images used 229.8 → 225.7 MB. Core took 75.7 → 34.9 s and its
FastTransforms extension took 63.1 → 82.1 s. With these images, cached
import took 3.86 → 4.06 s and the first `trigtech(cospi)` call took
2.99 → 0.40 s. The separate replay of the multiplication, quadrature and
legacy fit fixes against `16b6554` kept all six first-call median increases
within 4.9%. The wrapped Jacobi call took 2.43 → 2.41 s.

The planner precision follow-up kept the earlier latency gains. Three
paired fresh processes per revision on CPU 2 measured 10.03 → 9.87 ms
for DCT-II and 463 → 444 ms for `trigtech(cospi)` against `6035b32`.
The isolated Jacobi call took 1.48 → 1.47 s. Median cached import across
the six probes took 3.99 → 4.17 s. A fresh strict pair against `82a429b`
with two workers and concurrent suites took 399 → 419 s for the umbrella
and 184 → 160 s for the Core and extension compiler subprocesses combined.

The full launcher replay compares `main` at `82a429b` with the final
fixes. Each mode uses the same R2025a timings for both revisions. The
MATLAB/Julia geometric mean was 2.69 → 3.07× in `single` and
1.65 → 2.48× in `default`. Agreements were 86 → 86 and 82 → 86 out of
86 cases, respectively. Default mode used eight Julia, BLAS and FFTW
threads. Both revisions used CPUs 4–11, with test suites running
concurrently.

| Case | Single before → after (ms) | Default before → after (ms) |
| --- | ---: | ---: |
| DCT-I | 24.18 → 23.60 | 173.43 → 6.27 |
| DCT-II | 3.52 → 3.40 | 48.94 → 1.48 |
| `chebfun2_roots` | 17.99 → 16.27 | 59.19 → 19.11 |
| `ballfun_cartesian` | 178.90 → 181.85 | 713.79 → 215.31 |

The reports are in
`/tmp/codex-p2fix/fix-round3/{paired-main,paired-head}`.

The 46 numerical umbrella components passed 13,496 checks, with two
inherited broken entries. Standalone Core passed 6,143 checks with
bundled FFTW and 5,886 with system FFTW 3.3.8. Both eight-Julia-thread native
runs passed 2,301 checks with FFTW set to one and eight, respectively.
The process that loaded FastTransforms before Core passed all 17 planner
checks. The FFTW 3.3.8 bit-parity fixture passed 107 checks with
`--depwarn=error`. The other five standalone packages passed their suites,
with two inherited broken entries in Multivariate. These runs had zero
failures or errors.

## First-call results

The legacy constructors and adaptive loops reuse compiled code across user
callbacks. Dense samplers specialize the point-evaluation loop on the
callback. If a batch mixes return types, the sampler keeps the values
already evaluated. Callback bounds checks run under Julia's default
bounds-checking mode. Native approximation keeps the typed initial sampling
that infers the sample layout and retains concrete `VecOp` captures.
Subsequent adaptive passes specialize on the sample layout.

The explicit Runge–Kutta stage loop dispatches on the normalized state and
RHS wrapper. The ordinary Float64 path passes the time through a typed field.
If a mass solve promotes the initial derivative, the step controller and RHS
preserve the promoted stage times. The Verner methods also retain the
precision of the trial state and its norm through error control and event
location.

Against `e82087b`, the ChebFun2 callback regression raises the same
`BoundsError` with default Julia flags. In the `ode45` regression for
`2y′ = -y`, the initial RHS evaluation uses a Float64 time and the
adaptive stages use BigFloat times. All 12 mesh points and the final
value agree bit for bit. With a BigFloat mass matrix and a terminal event
at `1e-5`, `ode78` and `ode89` reproduce the baseline endpoint
`0.9995001249791693`.

The Laguerre dispatcher infers the long asymptotic expansions only when it
selects them. The Hermite Airy expansion evaluates the same terms in a scalar
kernel to avoid compiling nested broadcast expressions. The legacy quotient
keeps the refinement callback out of the fit's type parameters. The native
quotient retains its typed refinement to preserve return-type inference.

ChebOp rewrites lowered statements in the existing `Vector{Any}` layout.
This removes compilation of widening collectors when a callback introduces
new statement types. The one-dimensional gallery defers inference of the
Blasius solve, Daubechies construction, and motto until the selected branch
runs.

The package workloads exercise small problems through the same constructor,
quadrature, rootfinding, discretization, and solver paths as the benchmarks.
They include both collocation and coefficient-space solves and both adaptive
and classic ChebFun3 construction. The geometry workloads sample low-rank
functions and solve low-order problems.

Coefficient construction takes one snapshot of the process defaults after
parsing overrides. The abstract constructor layers pass concrete
preferences through to the bounded or unbounded constructor, which
takes its own copy before construction. The odd and even AAAtrig pole
pencils compile independently and retain the original matrix construction
and eigensolves. The even pencil compares its support points against the
double-precision value of π, as MATLAB does.

Chebyshev differentiation matrices defer inference of the Fourier formulas
until a periodic grid is requested. The first two Fourier derivative orders
also avoid inferring the higher-order formulas. The first-kind Chebyshev
transforms defer the mirrored FFT fallback until the DCT path declines an
input. ChebFun3 defers the scalar sampling loops used by the explicit
`"vectorize"` option. These calls preserve the numerical branches and share
the existing precompile workloads.

Core compiles shared quadrature, transforms and native series operations
before the dependent packages build their images. The FastTransforms
extension caches the basis plans and the Jacobi, trigonometric and QR
paths that depend on its method registrations. The umbrella extension
covers continuous QR, adaptive SphereFun, a spherical Poisson solve and
the classic ChebFun3 and Cartesian BallFun constructors after the full
method graph is available.

The clean strict builds used the same CPU set on a Xeon Gold 6234, two
precompile workers, and installed sources and artifacts. Image sizes sum
the native package images for Chebfun and its local packages, including
extensions.

| Workload | Strict build (s) | Package images (MB) |
| --- | ---: | ---: |
| Baseline `e82087b` | 430.87 | 234.79 |
| Tracked QR and AAAtrig | 524.15 | 312.76 |
| Shared Core workloads | 533.15 | 300.35 |
| Wider solver workloads | 556.73 | 317.72 |
| With the umbrella extension | 616.03 | 327.93 |

A fresh pair on CPUs 4 and 5 used identical installed dependencies and
empty Chebfun caches. The strict build took 374.43 s for `e82087b` and
553.54 s for the final changes (+47.8%). The native package images grew
from 234.67 to 322.84 MB (+37.6%).

In the quick single-thread controls on CPU 3, first calls took 194.96 s
on the baseline, 85.01 s with tracked QR and AAAtrig, and 79.67 s with
shared Core workloads. The wider solver workload took 71.74 s in the
full replay, against 233.20 s for its paired baseline on CPU 3. On CPU 9,
the quick umbrella workload replay took 57.56 s against 205.65 s for
its paired baseline. Two alternating quick pairs on CPU 3 reduced the
total from 65.33 s with the wider solver workloads to 58.54 s with the
umbrella extension. The individual totals ranged from 63.68 to 66.98 s
and 55.05 to 62.03 s, respectively.

The Julia runner in `benchmark/run_julia.jl` ran single-threaded on CPU 9
in alternating order. The full replay took
251.88 → 60.04 s (4.20×), and the reverse-order quick replay took
179.98 → 48.75 s (3.69×). The sum of per-case medians fell from 215.93 s
to 54.40 s (3.97×). All 86 case shapes and sampled fingerprints matched
the baseline bit for bit in both pairs. The full runs used the recorded
MATLAB R2025a reference, and all 86 cases agreed at their original
benchmark tolerances.
[Per-case timings](firstcall-single.csv).

The interleaved warm measurements and BenchmarkTools follow-ups gave a
geometric mean of 0.945× the baseline, with a largest per-case median
increase of 10.8% for `aaatrig`. The warm pass used interleaved thread
CPU times on CPU 8 and repeated the larger increases and targeted cases
with BenchmarkTools. Three isolated rechecks of `chebop2_poisson` put it
7.6–10.0% faster than the baseline after a noisier pair crossed the
15% threshold.

Five alternating fresh-process imports from the clean caches on CPU 9
took a median of 5.86 → 5.73 s, with ranges of 4.53–7.70 s and
5.01–6.16 s while the numerical suites ran. Five more pairs on CPU 10
had a narrower spread. The median was 4.53 → 4.94 s (+8.9%), with ranges
of 4.48–4.67 s and 4.87–5.02 s.

Three alternating callback probes on the same CPU used the baseline
and the final changes. Times are in milliseconds.

| Callback | Baseline median (range) | Final median (range) |
| --- | ---: | ---: |
| New ChebFun | 429.3 (415.1–618.2) | 28.9 (28.2–29.6) |
| New ChebFun2 | 428.3 (412.7–631.5) | 17.5 (17.5–17.8) |
| ChebOp, previously exercised coefficient shape | 325.7 (318.0–351.2) | 15.6 (14.5–15.6) |
| Second SphereFun | 102.5 (100.4–104.9) | 45.3 (44.9–46.3) |
| ChebOp, first constant-to-variable transition | 913.6 (912.5–919.4) | 470.9 (467.0–473.0) |

SnoopCompile found 111 → 100 Chebfun-caused Base invalidation pairs.
The 124 method ambiguity pairs were identical. The AAAtrig trace spent
0.56 s inferring the sample iteration after the pole pencil was cached.
The SphereFun trace still compiled second-phase sampling and real and
complex Fourier transforms. The quasimatrix QR trace still specialized
restriction and scalar division on ChebTech coefficients.

The four-case experiment that added a workload after loading the umbrella
and FastTransforms reduced the median first-call total for seven related
benchmark cases from 22.19 to 13.35 s. It added 6.38 MB of native code and
took 46.3 s to precompile. The final extension also includes a small
spherical Poisson solve. Its workload took 0.23 s to execute after
compilation. Each of the other measured workloads took at most 0.05 s.

Three alternating fresh-process pairs on CPU 10 isolated the paths changed
by the final review. The comparison here starts from `b46cfb9`, the version
with the same precompile workloads before the branches were deferred.
Times are in seconds. All five benchmark fingerprints matched bit for bit.

| Case | Before median (range) | After median (range) |
| --- | ---: | ---: |
| `diffmat_cheb` | 2.51 (2.44–2.52) | 1.18 (1.15–1.20) |
| `diffmat_periodic` | 2.17 (2.15–2.60) | 1.41 (1.36–1.43) |
| `chebfun3_classic` | 4.46 (3.70–4.85) | 3.27 (3.18–3.50) |
| `linear_bvp_values` | 5.14 (5.05–5.39) | 4.92 (4.74–5.30) |
| `chebop2_poisson` | 2.53 (2.46–2.55) | 2.50 (2.45–2.53) |

The SnoopCompile trace for `diffmat_cheb` dropped from 1.92 to 1.11 s of
inference. The trace for `linear_bvp_values` no longer contains inference
of the mirrored FFT fallback (about 0.75 s before the deferral). Its
remaining work includes linearization, boundary fitting and extrema.
The classic ChebFun3 trace still compiles the adaptive slice constructor and
its tolerance calculation. Adaptive DiskFun needs phase-two sampling and
the real and complex Fourier transforms. Other large calls compile the
edge detection and merge in `split_breakpoints`, the quotient refinement
in `divide`, and the real and complex root computations in `roots_trig`.
The quotient's median first call improved from 6.82 to 1.96 s. Across the
86-case replays, the median for `diffmat_cheb` fell from 3.63 to 0.97 s,
and `diffmat_periodic` went from 0.25 to 0.66 s when it took on the
deferred Fourier compilation.

Reaching 5× would require a further 11.21 s of savings from the sum of
case medians. The clean build leaves about 8 s of headroom at +50%.
The earlier workload experiment saved 8.84 s across its seven test cases
and took 46.3 s to precompile. The remaining traces point to numerical
paths the benchmarks exercise directly.

## Risks and open decisions

- **Accuracy near cutoffs and endpoints.** FMA, batching and new sums can
  move a cutoff or perturb nodes, coefficients or a differentiation
  diagonal. Keep the old kernel as a fallback until original tests and
  targeted accuracy probes pass. Moment checks can miss quadrature
  tail nodes with underflowed weights.
- **Compatibility aliasing.** Mutable fields, mixed Fourier columns and
  custom callbacks are visible in higher packages. Retain the legacy
  objects and audit downstream field and `typeof` uses before moving them.
- **Resource use.** Runtime plan caches, per-task scratch and extra
  specializations cost memory. Bound cache size and thread budgets and
  track precompile size and runtime peak memory.
- **Dependency behavior.** Pin qualified backend versions and retest
  defaults, mapped rules, parity and platform loading on upgrades. A new
  backend needs verified plan and scratch ownership, predictable import
  latency and restoration of the caller's FFTW and BLAS settings.
  Track package-image size and precompile time alongside the first-call
  gains from adapter workloads.
- **Precision coverage.** Qualify single-precision quadrature and basis
  conversion per backend and parameter range before expanding the native
  API guarantee.
