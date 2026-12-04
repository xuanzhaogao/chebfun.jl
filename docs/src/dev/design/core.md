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
| Output component shape | Vector coefficients mean scalar output. Matrix coefficients mean flat components, with column count at runtime. Keep MATLAB matrix-valued callback flattening at the adapter. |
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

Keep the per-plan FFT thread fix from `c4aeabe` and its follow-ups while
introducing the typed path. The existing FFT helper chooses one thread for
lengths below `2^17` and permits the configured count from that length
up on supported backends. This is an empirical starting point for the
legacy FFT path. Batched DCTs, real transforms and conversions need their
own thresholds. The old baseline alone cannot attribute every slowdown
to FFT scheduling.

| Path | Candidate change and numerical check |
| --- | --- |
| Chebyshev transforms and DCT/DST | Use typed real or complex plans, working in the first (contiguous) dimension. For common DCT-I/II/III kinds, compare FFTW real-to-real plans with the current FFT construction. Fuse reversal, extension, phase, scaling and truncation where possible. Check DCT normalization, empty/singleton, odd/even lengths, symmetry zeros, complex linearity and inverse round trips. Keep existing fallbacks for other kinds until individually checked. |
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
reused. Serialize planning through FFTW.jl and retain a strong plan
reference throughout execution. The operation's owning task prepares
plans and buffers before spawning library workers. Worker execution
uses only those prepared plans. When a caller uses
`FFTW.set_num_threads(f, n)`, the scope owns the planner lock. The task
holding that lock may plan directly. If it spawns and waits for child
tasks, pass explicit plans and workspaces prepared before the fork.
A cache miss on a child would need that lock even for a one-thread
plan. Verify ordinary concurrent misses, planning on the lock-owning
task, and prepared child execution under the scope. Keep FFTW 3.3.8 on
the existing backend path with its current plan/grouping rules.
[FFTW thread safety](https://www.fftw.org/doc/Thread-safety.html).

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

Serial execution is the native default. Explicit execution options
request task parallelism or FFT-owned parallelism, with a cap at the
available default-pool threads and a low-work serial path. Inner workers
run serially. In task mode use one-thread FFT plans and keep threaded BLAS
out of chunk workers. In FFT mode execute a single eligible transform at a
time per operation. Use one nonblocking process-wide lease for Core's
multithreaded FFT execution, with serial fallback if another call owns
it. Prepare the fallback plan before spawning. Propagate the budget
explicitly and let callers with outer user parallelism choose serial
execution. Global FFTW and BLAS thread settings stay under caller control.
Keep callbacks serial by default since user callbacks may mutate state or
start their own tasks.

| Work | Initial policy to validate on Genoa |
| --- | --- |
| Clenshaw and barycentric batches | Sweep 4,096–65,536 points. Start with a serial cutoff of about 16,384 points and two million updates for four Clenshaw chunks. Use the same sweep to derive a separate barycentric threshold. Require enough output points per chunk in addition to the operation count. Tune against the speedup and task-allocation curves for real and complex data. |
| Multicolumn arithmetic, fits and transforms | Compare column chunks with point chunks and batching. Only create tasks when each chunk has enough work, starting near the same operation budget as evaluation. Use FFTW batches before adding tasks around independent small transforms. |
| Large `legpts` / `jacpts` | Start asymptotic sweeps at 16,384 nodes and compare overhead at 1,024 and 4,096. Partition independent interior node batches after fusing serial work. Keep recurrence, Golub–Welsch, special-case selection, angular corrections and reflection. For Jacobi retain each half's stopping and final sign checks with barriers and deterministic max/first-tie reductions across chunks. Legendre is already near MATLAB in warmed runtime, so require a repeatable improvement over serial Julia. |
| Large FFT / DCT | Measure across `2^14…2^20`, widths 1/4/16 and 1/2/4/8 threads. Keep one thread below the measured crossover for each plan kind and layout. Benchmark plan setup and application separately. |

For Jacobi, start with typed `n::Int`, floating parameters, fixed
tuple returns and a function barrier after method/special-case selection.
Hoist `PHI` and other iteration-invariant terms. Replace slices,
`repeat` matrices and per-term small matrix products in
`_jacpts_feval_asy1` with typed loops over reusable buffers or per-node
blocks. Retain the hi/lo correction and convergence tests. Establish
serial gains first. Target `jacpts(32768, 0.25, 0.75)` first-call latency
below 1 s in a precompiled fresh process, and warmed runtime at or below
the one-thread baseline on the same hardware. An external quadrature
implementation can serve as an independent nodes/weights comparison. The Chebfun
barycentric weights, method selectors and original regressions remain
covered by the port. [FastGaussQuadrature API](https://juliaapproximation.github.io/FastGaussQuadrature.jl/stable/gaussquadrature/).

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
layout, and the Jacobi recurrence and asymptotic branches on small inputs
that actually enter those branches. Include small compatibility calls
that reach the typed paths. Precompile code while leaving FFT plans and
workspaces process-local. Retain the current inference limit while
auditing each transition. With the workload disabled in a scratch
snapshot, compare traces to expose dynamism that cached machine code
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
transform and coefficient/value tests. Add tasks only where they beat
serial SIMD or serial batching repeatably. The initial target is at
least 1.2× over the corresponding serial kernel above its chosen
threshold. The Jacobi, Fejér, basis-conversion and NUFFT improvements
require end-to-end measurement before assigning speedup targets.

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
| 1. Typed workers for point rules and matrices | Keep `toplevel/{chebpts,legpts,jacpts,diffmat,colloc}.jl` entry points. Introduce typed parsing barriers, fixed-output workers and native grid operations. Land any direct sparse changes separately in Operators' `linop/coeffsdiscretization.jl`. | Core `misc`, collocation and Operators tests, including BVP/eigenvalue tests when sparse assembly changes. Re-run the corresponding benchmark cases. |
| 2. Typed transform plans | Add native plans and workspaces alongside `compat/fft.jl` and use them in `toplevel/{transforms,nufft,leg2cheb,cheb2leg}.jl`, then in the Chebyshev and Fourier technology transforms. Keep the compatibility fallback for any failing kind. | Transform, parity, round-trip, shape, mixed-real and concurrent workspace checks. Run the existing `Warm FFT while another task holds the planner lock` and `Warm FFT after changing the configured thread count` regressions in `lib/ChebfunMultivariate/test/chebfun3t/test_fftw_backend.jl`. They cover lock contention and reuse of a lower-thread plan when the requested count is unavailable. Exercise fixed/adaptive constructions in dependent packages. Compare cold planning and warm execution. |
| 3. Native Chebyshev series | Add native types and options alongside `types_core.jl`, `compat/ops.jl` and `pref/chebfunpref.jl`. Start with numeric construction and evaluation. Adopt typed workers in `chebtech/{core,chebtech1,chebtech2}.jl` and `toplevel/{bary,standardChop}.jl`, then extend arithmetic, calculus and adaptive construction. | `chebtech`, `chebtech1`, `chebtech2`, preference, 1D/mixed operation suites. Check `@inferred` on concrete native calls and measure allocation for ordinary legacy and native entry points. |
| 4. Native Fourier series and parallel kernels | Apply the verified design in `trigtech/{core,feval,arith,calculus,misc}.jl`. Add threading per kernel only after its serial version is accepted. Keep compatibility `values`, `coeffs`, `isReal` and copy-before-modify semantics. | TrigTech, geometry and SPIN suites. Check Nyquist, exact-node behavior, real/complex mixtures, concurrent calls, serial/parallel agreement and bounded scratch. |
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
including `single`, launcher `default` and a bounded native task/FFT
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

## Risks and open decisions

- **Accuracy near cutoffs and endpoints.** FMA, batching and new sums can
  move a cutoff or perturb nodes, coefficients or a differentiation
  diagonal. Keep the old kernel as a fallback until original tests and
  targeted accuracy probes pass.
- **Compatibility aliasing.** Mutable fields, mixed Fourier columns and
  custom callbacks are visible in higher packages. Retain the legacy
  objects and audit downstream field and `typeof` uses before moving them.
- **Resource use.** Runtime plan caches, per-task scratch and extra
  specializations cost memory. Bound cache size and thread budgets and
  track precompile size and runtime peak memory.
- **For confirmation before API freeze.** Is flat component output
  sufficient in Core, or should native series round-trip an original
  tensor shape? Should single-precision support extend to quadrature and
  basis conversion in this phase? Is explicit opt-in threading suitable
  as the long-term native default?
