# Chebfun.jl architecture simplification

The implementation base is `e82087b`. Keep the seven-package layout and the
Makie extension. Preserve MATLAB-style constructors, option spellings, output
counts, numerical algorithms, tolerances and the 86 benchmark comparisons.
Replace the MATLAB object hierarchy with typed coefficients, interval records
and solver state. Keep FastTransforms as a hard dependency and preserve the
FFT/BLAS thread settings of the caller and automatic work partitioning.
The current [porting conventions](../architecture.md) apply to numerical
kernel work. This proposal changes their object-model conventions at cutover.

## Baseline inventory

Counts include physical lines in tracked Julia source files under each
package's `src` and exclude its tests, extension files and generated output.
Run `git ls-tree -r --name-only e82087b` and count lines from those blobs
with `git show e82087b:path | wc -l`. The Makie extension accounts for
another 10,510 lines. Gross removals and additions below are estimates of
cumulative implementation diff size, including moved algorithms where
they change ownership. The after column is a planning estimate.

| Package | Base | Remove | Add | After |
| --- | ---: | ---: | ---: | ---: |
| Core | 21,620 | 3,350 | 1,550 | 19,820 |
| 1D | 28,052 | 8,200 | 4,000 | 23,852 |
| Operators | 21,900 | 4,200 | 2,200 | 19,900 |
| Multivariate | 17,544 | 2,300 | 1,650 | 16,894 |
| Geometries | 13,462 | 1,050 | 700 | 13,112 |
| Spin | 3,299 | 720 | 540 | 3,119 |
| Umbrella | 1,986 | 240 | 100 | 1,846 |
| **Total** | **107,863** | **20,060** | **10,740** | **98,543** |

| Package | Tracked subdirectories and lines |
| --- | --- |
| Core | `chebtech` 5,536, `trigtech` 3,879, `toplevel` 9,522, `compat` 1,762, `pref` 643 |
| 1D | `chebfun` 20,280, `classicfun` 2,548, `singfun` 1,878, `deltafun` 1,958, `compat` 854, `toplevel` 296 |
| Operators | `chebop` 9,047, `linop` 8,886, `odesolvers` 3,833 |
| Multivariate | `chebfun2` 8,535, `chebfun3` 6,169, `chebop2` 2,393, `compat` 46, `toplevel` 290 |
| Geometries | `spherefun` 4,938, `diskfun` 4,650, `ballfun` 3,772 |
| Spin | `spin` 3,229 |
| Umbrella | `src/cheb`, `toplevel/cheblogo.jl`, imports, exports and extension interface |

At the base, a singular interval follows
`ChebFun → BndFun/UnbndFun → SingFun → ChebTech1/ChebTech2/TrigTech → coefficients`.
The second edge crosses `ClassicFun → OneFun` and the third crosses
`SmoothFun`. A smooth piece omits the singular wrapper. A distribution
adds `DeltaFun` around the classical part. `ChebFun.funs::Vector{Fun}`,
`BndFun.onefun::Union{Nothing,OneFun}`,
`SingFun.smoothPart::Union{Nothing,SmoothFun}`,
`Mapping.{For,Der,Inv}::Any` and `ChebTech2.coeffs::NumMat` are confirmed
in the two `types*.jl` files. `NumMat` selects a real or complex double
matrix. `LinOp.blocks` and `ChebMatrix.blocks` are `Matrix{Any}`, and
`ChebOp.{op,lbc,rbc,bc}` are `Any`. These legacy data holders are mutable.
The Phase 2 series themselves are immutable. Phase 2 added a native
numeric API and shared workers, including the adaptive Chebyshev loop.
Searching for the six Phase 2 names in the task finds zero numerical
caller files outside Core. The umbrella has two references, in its
import and export lists.

The lexical command `git grep -owE 'isa|typeof' e82087b -- 'lib/*/src/*.jl'
'src/*.jl'` yields 2,622 occurrences on 2,149 matching lines, including
comments, type queries and branches that inference eliminates. The
reported 2,543 runtime branches cannot be derived from that search.
A declaration-site search for `Base.getproperty(` and
`Base.setproperty!(` yields 32 source lines when restricted to
definitions. Expanding the four type loops yields 37 declaration instances,
before counting inheritance or alias dispatch. Use JET and traces to
measure dynamic work.

A tracked-test search for
`\.(funs|onefun|smoothPart|pointValues|mapping)\b` counts 356 occurrences on
292 lines in 62 files, including plotting tests. There are 194 `.funs`,
37 `.onefun`, 19 `.smoothPart`, 106 `.pointValues` and zero `.mapping`
matches. The 62 files are 49 in 1D, eight in Operators, three in
Multivariate and two at the root. Generate the list again at cutover.
Also search separate class-level tests for direct constructors and reads
of coefficients, exponents, maps and delta data.

### Core

| Current type or layer | MATLAB origin | Disposition and behavior owner |
| --- | --- | --- |
| `OneFun`, `SmoothFun`, `ChebTech` | `@onefun`, `@smoothfun`, `@chebtech` | Delete the hierarchy. Use typed series kernels and interval operations. |
| `ChebTech1`, `ChebTech2`, `TrigTech` | Corresponding technology classes | Merge their kernels into the Phase 2 series. Grid selection, nested/resampled refinement, extrapolation, happiness, transforms, trig Nyquist handling, arithmetic and queries remain. Move static grid and transform entry points to basis selectors. Remove legacy objects and their property normalization. |
| `_ChebyshevSeries{T,C,R,S}`, `Chebyshev1`, `Chebyshev2`, `_ChebyshevOwned` | Julia native versions of Chebyshev technologies | Merge into `ChebyshevSeries{T,R,N}` with first/second-kind metadata and the original array rank. Keep `Chebyshev1` and `Chebyshev2` as native basis selectors. Owned-array transfer becomes an internal trusted constructor. |
| `FourierSeries{R,C,Q}`, `_TrigTechOwned` | Julia native version of `@trigtech` | Keep simplified `FourierSeries{T,R,N}` with owned node samples, the original array rank and real-column symmetry. Move ownership to the constructor. |
| `NumMat`, `ValsCoeffs`, generated `shallowcopy`, setter/narrowing layer | MATLAB double/complex matrices, input cell pairs and value semantics | Delete the storage union and setters as consumers migrate. Merge the values/coefficients choice into parsing at the constructor. Preserve copy-before-write through typed rebuilding and explicit buffer copies. Retain generic `shallowcopy` only for current users outside the cutover until their steps. |
| `VecOp{F,S}`, `evalop` and callback composition helpers | MATLAB vectorized function handles | Keep `VecOp` and pointwise/array semantics. Merge sample packing in a batch kernel. Evaluate the Julia 1.11 closure repair against the typed kernel before deleting it. |
| `ConstructionContext{R,S}`, `ApproximationOptions{R,E,F,H}`, `_ApproximationMode` | Technology data, prefs and refinement controls | Merge scales into fit arguments, options into `ApproximationOptions{R}`, strategies into enum values and optional typed callbacks. Retain public constructor spellings as normalization functions where used. |
| `_ChebtechInitialSampler`, `_ChebtechNativeSampler`, `_ChebtechLegacySampler`, `_ChebQuotientRefinement` | Julia bridges to `populate` / quotient refinement | Merge initial sampling and one batch ABI. Replace legacy fallback and transform switches with typed fit workers. Quotient sampling remains a typed numerator/denominator kernel. |
| `_ChebtechRootOptions{All}`, `ClenshawWorkspace`, `FourierWorkspace`, `_TrigTechExecution` | Root preferences, Julia loop/FFT workspace | Keep numerical workspaces. Merge `All` into the selection between real and all-roots entry points. Merge execution into a thread budget and keep Nyquist work buffers. |
| `ChebPref`, `ChebfunPref`, `TechPrefsProxy` | `@chebpref`, `@chebfunpref`, technology option forwarding | Delete shared inheritance and dynamic hot lookups. Keep application defaults, property edits and MATLAB spellings in the cold `chebfunpref` facade. Flatten tech prefs after precedence resolution. |
| `QuadratureOptions`, `_QuadratureMethod`, `ChebyshevGrid`, `LegendreGrid`, `JacobiGrid`, `ExecutionOptions` | Julia typed point-grid and execution APIs | Keep. Use basis selection for grids and enum values for quadrature/execution policy. |
| `_JacptsExtended`, `_JacobiInterior`, `_JacobiInteriorWorkspace`, `_BasisWorkspace` | Jacobi quadrature work arrays and Julia basis-transform planning | Keep. Isolate endpoint precision and selected asymptotic regions. Bind the hard backend via typed methods and retain plan lifetime management. |
| `MStruct`, `ChebfunError`, `ChebStyle` | MATLAB struct, diagnostics and dotted operators | Keep cold `MStruct` for MATLAB-facing structs, defaults and solver outputs. Keep error IDs and eager MATLAB-like broadcast behavior. Remove field coercion and dynamic struct access from numerical loops. |
| `_FFTWorkspace`, `_FFTWorkspaceCache`, `_R2RWorkspace`, `_R2RAdapter`, FFT/R2R keys and caches | MATLAB FFT semantics with Julia plans | Keep numeric compatibility, bounded caches, plan locks and scratch ownership. Use concrete cache values or establish a typed plan barrier on lookup. The FastTransforms binding and `mfft`/`mifft` still own numerical backend policy. |
| `compat/{matlab,ops,errors,fft,r2r,broadcast,mstruct}.jl`, `toplevel/*` | MATLAB built-ins, root utilities and Julia adaptation | Keep rounding, shapes, error behavior, algorithms and threading. Replace container normalization where it reintroduces representation unions. Core's `operator_hooks.jl` registration for `returnValsDisc` is replaced by an owning-package method. |

### 1D

| Current type or layer | MATLAB origin | Disposition and behavior owner |
| --- | --- | --- |
| `ChebFun`, `Quasimatrix`, `AbstractChebfun` | `@chebfun`, including MATLAB object arrays | Merge all function data into `ChebFun` with shared or independent column partitions. Retain MATLAB indexing, orientation, array-valued versus quasimatrix semantics, and arithmetic. |
| `Fun`, `ClassicFun`, `BndFun`, `UnbndFun` | Corresponding classes | Delete the hierarchy. Move constructors, break handling, restriction, composition, rescaling, infinite limits and quadrature to piece functions. |
| `Mapping` | `@mapping` | Delete callback maps. Move affine and three infinite-domain formulas into numerical map functions on interval records. Preserve evaluation grouping, endpoint special cases, inverse and derivative. |
| `SingFun` | `@singfun` | Delete the wrapper. Put endpoint exponents on a piece. Keep extraction of factors, endpoint limits, the product rule, weighted integrals and splitting on restriction or primitives. |
| `DeltaFun` | `@deltafun` | Delete the wrapper. Store distribution data on the piece and preserve its ownership at shared endpoints, derivative orders, impulse scaling and classical part. |
| `Domain`, `_ChebfunFlags` | `@domain`, constructor flags | Keep `Domain` as a vector API and normalize into exact bounds at entry. Merge flags into typed options or a local parser result. |
| `compat/extra_chebfun_{approx,arith,calculus,linalg}.jl`, `extra_singfun.jl` | Remaining `@chebfun` and `@singfun` methods | Merge numerical methods into owning approximation, arithmetic, calculus, linear algebra or piece code. Preserve the BSD algorithms and their public names. |
| `operator_hooks.jl`, `broadcast.jl`, import facade | Julia dependency bridge and MATLAB elementwise operators | Keep the generic bindings and broadcasting. Move methods with higher types in their signatures into the owning package. Where the identical 1D signature can return a higher object, keep a cold factory until ownership is settled. |

### Multivariate and Geometries

| Current type or layer | MATLAB origin | Disposition and behavior owner |
| --- | --- | --- |
| `SeparableApprox`, `NumVec` | `@separableApprox`, numeric MATLAB vectors | Keep only an empty dispatch interface for shared definitions and Makie. Move numerical loops to concrete typed factors. Delete `NumVec` and mutating normalizers. |
| `ChebFun2`, `ChebFun2v` | `@chebfun2`, `@chebfun2v` | Keep typed low-rank factors, pivot values/locations and typed vector components. Preserve continuous ACA, rank and sample order. |
| `ChebFun3`, `ChebFun3v`, `ChebFun3t`, `NumTensor`, `_C3MT19937` | Corresponding MATLAB classes, numeric arrays, Julia MATLAB RNG emulator | Keep Tucker and full tensor representations, typed components, and local seeded RNG for fiber selection. Delete the tensor storage union and setter coercions. |
| `AdChebFun2`, `ChebOp2` | `@adchebfun2`, `@chebop2` | Keep transient typed coefficient tracer, cold editable operator spec and typed solver plan with boundary rows and Kronecker factors. |
| `compat/extra_chebop2.jl`, separable helper layer, `chebfun2/contourc.jl` | MATLAB small matrix routines, inherited methods and numerical contours | Keep the clean-room matrix and contour algorithms. Merge factor access and evaluation with the 1D interface. Numerical contours used by roots belong to Multivariate. |
| `SphereFun/v`, `DiskFun/v`, `BallFun/v`, `NumArr3` | Corresponding geometric classes and numeric arrays | Keep typed coefficient factorization, symmetry/pole data and typed component collections. Delete `NumArr3` and normalize in constructors or typed reconstruction. |
| Geometry mixed-type bridges, coefficient/value and projection adapters | MATLAB mixed dispatch and geometric transforms | Keep necessary dispatch extensions and BMC projection, rearrangement, padding, transforms and solvers. Merge duplicate storage-shape coercion into construction. |

### Operators

| Current type or layer | MATLAB origin | Disposition and behavior owner |
| --- | --- | --- |
| `LinBlock`, `OperatorBlock`, `FunctionalBlock` | Corresponding block classes | Merge into a typed program plus block kind, derivative order and flags. Keep constructor and operation names. |
| `BlockFunction`, `BlockCoeff` | Corresponding MATLAB wrappers | Delete. Interpret the same program for continuous application, coefficient expansion and discretization. Keep `toFunction` and `toCoeff` behavior as views or returned callables/matrices. |
| `AbstractChebMatrix`, `ChebMatrix`, `LinOp`, `LinopConstraint` | `@chebmatrix`, `@linop`, `@linopConstraint` | Delete shared inheritance. Keep a cold editable block builder, typed block tables, operator algebra and constraint rows. |
| `OpDiscretization`, `ValsDiscretization`, `ChebColloc`, `CoeffsDiscretization` | MATLAB abstract discretization classes | Delete the hierarchy and forward to selected assembly kernels. |
| `ChebColloc1`, `ChebColloc2`, `TrigColloc`, `UltraS`, `TrigSpec` | Corresponding MATLAB discretizations | Merge into a concrete grid and projection spec. Keep scheme choice, boundary ordering, grids, rectangular resampling and sparse ultraspherical assembly. |
| `ChebDouble`, `TrigDouble`, PDE matrix caches | `@chebdouble`, MATLAB `trigdouble` | Merge into typed grid values and scheme-aware numeric caches. Keep PDE steps and conversions. |
| `ChebopPref`, `ChebOp`, `_ChebopCallback`, `_ChebopVectorizedBody`, `_ChebopVectorized` | MATLAB preferences and editable `@chebop`, Julia callback vectorization | Keep a cold editable spec and typed prepared solve. Fold old callback wrappers into the typed callback boundary. Preserve assignment, callback introspection and vectorization semantics. |
| `ADChebfun`, `TreeVar`, `_ADX`, `_StringParserState` | `@adchebfun`, `@treeVar`, MATLAB parser and Julia seed marker | Merge AD into typed primal/Jacobian graphs and syntax into an indexed tree. Seed mode is a value. Keep parser compatibility at the input boundary. |
| `_BVPProblem`, `_ODEEvents`, `_ODEOutput`, `_RKMethod`, `_RKWorkspace`, `_ODEJac` | ODE/BVP problem, options, tableaux and solver state | Keep typed equivalents and the solvers' algorithms. Use typed statistics, dense output and callback output buffers. Convert MATLAB struct outputs at return. |

### Spin and umbrella

| Current type or layer | MATLAB origin | Disposition and behavior owner |
| --- | --- | --- |
| `SpinOperator`, `SpinOp`, `SpinOp2`, `SpinOp3`, `SpinOpSphere`, `_SpinOpHarmonicProbe` | MATLAB operator family and Julia harmonic analysis | Merge identical fields into one editable operator with a geometry value. Keep a typed harmonic probe for Laplacian-power extraction. |
| `SpinPreference`, `SpinPref`, `SpinPref2`, `SpinPref3`, `SpinPrefSphere` | Corresponding preference classes | Merge into a cold facade. Pass a concrete numerical scheme, dealias policy and grid parameters into setup. |
| `SpinScheme`, `ExpInteg`, `Imex` | Corresponding time-stepping scheme classes | Merge scheme metadata and keep typed exponential and IMEX weights and the coefficient-space nonlinear factor. Preserve all formulas and history rules. |
| Umbrella imports/exports, `cheb` utilities, Makie interface (`ChebAxes`, `TreeVarPlot`) | MATLAB top-level API, `+cheb`, Julia plotting dispatch | Keep umbrella and shared bindings. Remove retired numerical-class reexports at their cutover and keep gallery behavior. Plotting is a separate workstream. |

Names such as `_NumOrArr`, `_CFNum`, `_ADArg` and `_ChebopRHS` are
signature aliases. Remove those referring to deleted classes, with
accepted shapes handled at the entry point. The `FastTransforms`
extension module names can move to ordinary include files with the hard
dependency already in place. This is a cleanup only if it preserves
initialization, plan caching and API.

## Core and 1D representation

`R` is the real coordinate and scale type. `T` is `R` or
`Complex{R}`. Check this relation at construction because Julia cannot
express the dependent field type `real(T)` for a bare type variable.
The public MATLAB-compatible 1D entry defaults to double precision. The
existing native Float32 entry points stay in Core and use the same series.
Basis and mapping choices are values. The rank parameter `N` is 1 for
a scalar series and 2 for a matrix series. The constructors enforce
these two ranks and retain the input dimensions. Fourier coefficients
and node samples have the same rank and dimensions.

```julia
@enum ChebGridKind::UInt8 FirstKind SecondKind
@enum IntervalMap::UInt8 Affine LeftInfinite RightInfinite BothInfinite

struct ChebyshevSeries{T,R,N}
    coeffs::Array{T,N}
    grid::ChebGridKind
    happy::Bool
    scale::Vector{R}
    epslevel::Union{Nothing,Vector{R}}
end

struct FourierSeries{T,R,N}
    coeffs::Array{Complex{R},N}
    samples::Array{T,N}   # equispaced node values
    real_columns::BitVector
    happy::Bool
    scale::Vector{R}
    epslevel::Union{Nothing,Vector{R}}
end

struct DeltaData{T,R}
    locations::Vector{R}
    weights::Array{T,3}  # derivative order + 1 × location × component
end

struct Piece{T,R,N}
    firstbreak::Int    # interval [breaks[firstbreak], breaks[firstbreak+1]]
    series::Union{ChebyshevSeries{T,R,N},FourierSeries{T,R,N}}
    map::IntervalMap
    exponents::NTuple{2,R}
    deltas::Union{Nothing,DeltaData{T,R}}
end

struct ColumnPartition
    breaks::UnitRange{Int}
    pieces::UnitRange{Int}
    columns::UnitRange{Int}
end

mutable struct ChebFun{T,R,N}
    breaks::Vector{R}
    pieces::Vector{Piece{T,R,N}}
    pointvalues::Array{T,N}
    partitions::Vector{ColumnPartition}
    transposed::Bool
    quasimatrix::Bool
end
```

The ordered break and piece ranges belong to one partition. One partition
can hold all components of an array-valued function. A quasimatrix has
independent scalar-column partitions and retains each column's breakpoint
list, degree and singular behavior. Avoid a global union mesh at storage
time because it would resample independent columns and alter coefficient
length and rank. Physical point-value rows correspond to the concatenated
breaks. Shared-mesh components use several matrix columns. In independent
partitions, each row belongs to one column and the point-value matrix has
one physical column. Empty ranges represent empty values. Carry `N`
through `Piece` to keep its basis union at two concrete alternatives,
and through `ChebFun` so evaluation and point-value access can infer
their result shape. Scalar series evaluated at one coordinate return a
number. Matrix series return a vector even when they have exactly one
column. Use `size(coeffs, 1)` for length and `size(coeffs, 2)` for width.
This preserves the row count in an `n × 0` array through accessors and
resizing. When a native entry currently rejects a zero-width input,
keep that validation. Use rank-specific accessors for scales and
tolerances, retaining the scalar/matrix-series return conventions and
`nothing` for missing tolerance metadata. Quasimatrix partitions use
one-column matrix pieces and column extraction can return a scalar
series. Width and orientation remain values, so a factor can change
its number of columns without changing its type.

One pair of exponents is shared by the components of a legacy singular
piece. If a column operation yields different exponents or partitions,
keep independent columns and rejoin only when the cuts and metadata
agree. The singular weight uses canonical coordinates and the existing
endpoint-limit algorithms. Infinite maps select one of the three
formulas in `classicfun/mapping.jl`. The default scale and center are
fixed by the existing formulas. Carry any numeric map parameters onto
the piece if a supported construction overrides them. Implement
forward, inverse and derivative with explicit branches, including
`±Inf` limits and the original operation grouping. Store true
breakpoint point values separately from polynomial limits. Delta
weights are physical-coordinate data. Merge coincident locations with
the upstream comparison and preserve single ownership at shared
boundaries. For poles, derivatives and primitives retain the upstream
exact treatment and errors. A pure delta is a piece with zero regular
coefficients.

The two-case series union stores concrete alternatives for each `T,R,N`.
Each local kernel handles one basis, and real versus complex storage is
selected by `T` at the constructor or promotion boundary. Fourier
spectra need complex work even when physical values are real.
`real_columns` preserves per-column symmetry for mixed-component
operations. It never selects a numeric storage type.

Fourier pieces retain the node values that the legacy operation produces.
Importing values stores the supplied column after the existing reality
projection. Adaptive construction stores the accepted grid values after
the existing endpoint averaging, prolongation/chop and projection rules.
Coefficient-only imports compute their node values with the existing
inverse transform. Operations that change the grid or coefficients construct
both buffers together, using the operation's existing sample update.
Copy or slice both buffers when preserving or projecting columns. Use the
stored samples for `get(f, "values")`, `samplevalues`, and kernels that read
node values, including `vscale`, `iszero`, reality checks and nested refinement. Keep
`pointvalues` for physical breakpoints. For the supplied sample column
`[Inf, 1, 0]`, Julia and MATLAB R2025a return that column from
`get(f, "values")`. An inverse transform of its coefficients returns
`[Inf, NaN, NaN]`. Finite samples can also lose a bit on round-trip.

For example,
assuming the two callees return `T`, the compiler sees these same
concrete `T` values on both sides.

```julia
function value_at(p::Piece{T,R,N}, breaks::Vector{R}, x::R, j::Int) where {T,R,N}
    y = inverse_map(p.map, breaks, p.firstbreak, x)
    s = p.series
    v = if s isa ChebyshevSeries{T,R,N}
        clenshaw_column(s.coeffs, y, j)
    else
        fourier_column(s, y, j)
    end
    return endpoint_weight(p.exponents, y, v)
end
```

Add a Julia 1.11 and 1.13 inference regression for this method on a
`Vector{Piece{Float64,Float64,N}}` containing both alternatives, for
each rank. Repeat for `ComplexF64`. Check the optimized IR for a branch
and direct calls. If boxing or mixed paths measurably regress a smooth loop,
classify once per piece and move the entire batch to its selected
basis. Use function-wide dispatch on a basis parameter only if that
measurement outweighs its mixed-basis and compile cost. Empty optional
delta storage has two cases and is branched on once per piece.

`breakpoints(f[,j])`, `pieceinterval(f,k[,j])`,
`coefficients(f,k[,j])`, `ncoefficients(f,k[,j])`,
`pointvalues(f[,j])`, `endpoint_exponents(f,k[,j])`,
`mapping_kind(f,k[,j])`, and `delta_data(f,k[,j])` expose numeric
facts. Add internal `_piece_coeffview` and `_column_partition` for
borrowed read-only data. Public queries that previously provided values
return defensive copies. `definePoint` returns a rebuilt function.
For `setindex!`, build and validate a complete replacement with the same
`T,R,N` before writing any field of the original `ChebFun`. Run the same
restriction and point-value update logic for scalar points, point
vectors, row/scalar expansion and endpoints, including singular and
unbounded pieces. Convert assigned values to `T` during validation.
Then assign the replacement's breaks, pieces, point values and
partitions to the original, along with any changed flags, and return
the original object. Aliases see the update and earlier copies retain
their data because the edit builds fresh buffers for changed data.
Reuse this commit for same-type column assignments. If an edit
requires changing `T` or `N`, the returning operation can produce a
promoted object. The in-place entry reports the incompatible edit
before replacing any fields.

Evaluation searches breaks for real coordinates, selects side limits
when requested, uses the original extrapolation and periodic wrapping,
and applies point values or the distribution convention when appropriate.
Vector and grid evaluation use `evaluate!` with an output type
chosen from the coefficient and coordinate types. Arithmetic promotes
operands and allocates the result once, aligns partitions only when
needed and calls coefficient-level arithmetic. Preserve scalar broadcast,
matrix and dotted products, unequal widths, and MATLAB output ordering.
Positive-definite products, near cancellations and singular exponents
use the existing kernels. `sum`, `cumsum` and `diff` keep the
coefficient recurrences, endpoint weights, Jacobian and delta orders.
For `roots`, select a real-axis `Vector{R}` kernel before recursion and
an all-roots `Vector{Complex{R}}` kernel when requested. Retain boundary
root extraction, local tolerances, unbounded coordinate checks, root
ownership and column-padding behavior. Check explicit point values at
the left endpoint and subsequent breakpoints against `eps(R) * vscale`.
Also check sign changes across adjacent one-sided limits for real-valued
functions by default. Filter each new piece's roots and the following
breakpoint against the largest root already accepted, with horizontal
tolerance `100 * eps(R) * hscale`. Two close roots within the same
piece must survive this cross-piece check. A real-input colleague solve
can require complex intermediate eigenpairs.

### In-place edits in the ported tests

| Test sites | Migration treatment |
| --- | --- |
| 1D `chebfun/test_definePoint.jl` and `chebfun/test_restrict.jl` | Keep indexed assignment on the original object and all subsequent reads. Use `breakpoints` and `pointvalues` for the deleted fields. Preserve assertions and tolerances, including the scalar, array-valued, singular, unbounded and endpoint cases. |
| 1D `chebfun/test_{abs,any,conv,isfinite,isinf,isnan,max,min,minandmax,sign}.jl` and `misc/test_quasimatrix.jl` | Set explicit values through the typed rebuild-and-commit path. Construct the NaN piece fixture directly with its intended coefficients and commit a consistent piece buffer. |
| 1D `chebfun/test_feval.jl` and Geometries `chebfun/test_subsref.jl` | Update the typed orientation flag in place and retain the subsequent evaluation assertions. |
| Core `chebtech/test_{alias,iszero}.jl`, `trigtech/test_iszero.jl`, `native/test_series.jl`, 1D `deltafun/test_isequal.jl`, and umbrella `test/misc/test_core_facade.jl` | These edits prepare fixtures on retired layers. Build replacement series or piece data with the asserted coefficients, samples, happiness or delta data. Retain numerical and ownership assertions. |
| Operators `chebmatrix/test_subsassgn.jl` and `linop/test_feval_lr.jl` | Commit rebuilt block data to the same builder. Domain edits to standalone block fixtures rebuild the typed block for the new partition before evaluation. |
| Operators `chebop/test_*.jl` (e.g. `test_autoVectorize.jl`, `test_bcsyntax.jl`, `test_vectorizeOp.jl`), Multivariate `chebop2/test_*.jl` (e.g. `test_bc.jl`, `test_construction.jl`, `test_withoutAD.jl`) and the preference suites | Keep in-place user-facing operator and preference edits. Prepare fresh typed solve state or immutable options from the edited object at the API boundary. |
| Spin `spinop/test_spin.jl`, `spinop2/test_discretize.jl`, `spinop3/test_discretize.jl`, `spinopsphere/test_{discretize,spinsphere}.jl` and umbrella `test/spinop/test_spin_qualified_diff.jl` | Keep the in-place operator, nonlinear callback and initial-data assignments on the editable operator. Prepare typed stage state from the edited object. |

### Options and callbacks

Use one immutable normalized approximation options record. Enums are
stored as values. The facade resolves factory, current defaults, tech
defaults, explicit prefs and per-call overrides in the existing order;
it materializes tolerance width and constructor data once at the typed
boundary. Keep the cold preference update API, string expressions and
aliases such as `"splitting", "on"`. Core grid/solver APIs retain their
own algorithm data such as quadrature rules or time-step controls.

```julia
@enum RefineKind::UInt8 Nested Resample CustomRefine
@enum ConvergeKind::UInt8 Standard Classic Strict Loose Plateau CustomCheck
@enum SingularityKind::UInt8 NoSingularity GeneralSingularity PoleSingularity RootSingularity
@enum TensorConstruction::UInt8 FiberConstruction ClassicConstruction

struct ApproximationOptions{R}
    rtol::Vector{R}         # length 1 or selected component count
    grid::ChebGridKind
    periodic::Bool
    refine::RefineKind
    converge::ConvergeKind
    min_samples::Int
    max_length::Int
    fixed_length::Union{Nothing,Int}
    truncate_length::Union{Nothing,Int}
    split_length::Int
    split_max_length::Int
    splitting::Bool
    detect_singularity::Bool
    allow_blowup::Bool
    exponent_tol::R
    max_pole_order::Int
    default_singularity::SingularityKind
    enable_deltas::Bool
    delta_tol::R
    delta_proximity_tol::R
    rank_limit::Int
    tensor_construction::TensorConstruction
    extrapolate::Bool
    sample_test::Bool
    turbo::Bool
    thread_budget::Int
end

const TypedCallback{Y,A} = Core.OpaqueClosure{A,Y}

const SampleCallback{T,R} = TypedCallback{Nothing,Tuple{Matrix{T},Vector{R},R,R}}

struct EditableInput
    raw::Any  # original specs for public assignment, reflection and normalization only
end

struct FitHooks{T,R}
    refine::Union{Nothing,TypedCallback{Tuple{Matrix{T},Bool},
                                       Tuple{Matrix{T},Int}}}
    converge::Union{Nothing,TypedCallback{Tuple{Bool,Int,Vector{R}},
                                         Tuple{Matrix{T},Matrix{T},Vector{R},R}}}
end
```

Fixed-length, coefficient import, equispaced input, vectorization,
double-length, command inputs and explicit piece data are entry
operations. Explicit exponents, an endpoint mode pair
`NTuple{2,SingularityKind}`, and initial `hscale::R` and
`vscale::Vector{R}` are fit arguments. Normalize `"singType"` into
one pair per original interval at entry. Expand a scalar mode across
all endpoints and validate the existing two-entries-per-interval form.
`"none"` disables detection at that endpoint. With no explicit mode,
use the configured default, including the existing unbounded-map
defaults. On a split of a parent with explicit modes `(left,right)`,
the left child gets `(left,left)` and the right child gets
`(right,right)`, following `chebfun_constructor`. Insert zero
exponent seeds at the new edge and keep the original outer seeds.
Test the `["root","pole"]` mixed pair and the independent
`"none"` cases in `chebfun/test_constructor_singfun.jl`. Use built-in
kernels for standard modes and typed callbacks for custom hooks. A thunk
captures context and resizes/copies caller data as necessary, including
the legacy `nothing` first-grid convention. The hot loop receives typed
buffers. Map `splitLength` to the per-fit sample cap and `splitMaxLength`
to the total coefficient budget. Choose `rtol`, `rank_limit` and
`sample_test` from the active 1D, ChebFun2 or ChebFun3 scope.
Validate the complete current preference key set against
`pref/chebfunpref.jl` and `chebfun_parseInputs` before deleting the parser
branches. Custom hook behaviors and unsupported-option errors remain
covered by the existing tests.

Core owns `TypedCallback` and the cold `EditableInput` adapter.
A 1D sampling callback fills a typed destination for the current mesh
and width. Construct it once per fit attempt. Specialize only the
pointwise batch fill and the initial type/shape classifier on the user's
callable. A `VecOp` is called once per requested batch and its output
shape and element type are checked before copying. Multivariate ACA
uses typed callbacks for grids, fibers and pivots. ChebOp uses them for
primal and AD inputs. ODEs and SPIN use in-place RHS or nonlinear-stage
callbacks. Refinement, splitting, Newton and time stepping depend on
numeric types and the rank of their data.

Qualify the production callback ABI in Core preparation. Compare the
prototype's opaque closure with a typed callable wrapper. Measure
inference, latency and dispatch on supported Julia versions. Use
`Base.@nospecializeinfer` with `@nospecialize` at cold generic wrappers.
Test exceptions, recursion, tasks, vectorization and method redefinition.
Build the callback in the original call's method world and keep that
world across retries. Keep user exceptions distinct from internal retry
signals.

Choose storage type from the callback's inferred concrete sample element
type using the entry's numeric precision rules. Infer scalar, tuple or
array output from the return type where possible. For a nonconcrete
sample element type, promote the types of the initial-grid samples.
Read unknown width from the initial-grid shape. Native and explicitly
typed entries enforce their declared numeric type and shape.

On a compatible fit, a later wider sample type aborts the current
attempt. A cold caller starts construction from the original input in
the promoted type, covering the initial grid, refinement, independent
sample tests and breakpoint values. Keep the new numeric type through
acceptance, even if the result's coefficients and point values are all
real. `isreal` tests values. The callback may be replayed. Use one
adaptive worker. Its sampling callback signals a mismatch through an
internal exception carrying the observed element kind or width.

For a width change on a full resampled grid, restart the affected
interval fit at the full grid size that exposed the new width. Request
that grid again. Carry only the grid size, new width and the fit's
running scale into the fresh attempt. Rebuild the buffers and
normalize tolerances for the new width as the current fit does.
Apply the existing scale broadcast to the prior scale seed
(in particular, broadcast a preceding singleton scale) and update it
from the new grid. Keep the original initial grid for ordinary
construction. This matters for a callback that yields one column at
17 points and two on the next full grid, since requesting 17 points
again would repeat the same mismatch. A nested fit can restart from a
full grid only when the callback supplies a consistent complete batch
at the new width. Preserve the existing shape errors for incompatible
interleaving, final breakpoint values or interval assembly. The legacy
sample check retains its existing singleton row/column broadcast, which
compares samples against the fit without changing the fitted width.
If the callback disagrees with the very same full-grid request on
retry, report a shape error. The native path keeps its strict checks.

Use `chebfun(Float64, f, domain)` and
`chebfun(ComplexF64, f, domain)` as the proposed public spelling of a
fixed numeric type. Apply `@inferred` to these variants and defaults
with inferable type and shape. The dynamic fallback can return a
closed union of supported storage forms when input types alone cannot
determine the return type. Exercise both fallback numeric types and
check concrete workers separately. A callback inferred as
`ComplexF64` stays complex with both zero and nonzero imaginary
captures. Test values and `isreal` on default entries and the numeric
type on the explicitly complex entry. Normalize dynamic `nargout`
and orientation at their API boundaries when they select the output
shape.

The cutover removes construction-phase checkpoints, replacement
sample batches, promoted pending intervals and value-based storage
narrowing. The real-coordinate operator map and existing ODE stage
workspace cover their current numerical paths. A mutable public block
builder needs only a single replaceable table and the existing
constructor's normalization.

### Storage and callback assertions in the test inventory

| Tests | Treatment at migration |
| --- | --- |
| Core `chebtech/test_times.jl` | Two Julia-added assertions check the stored coefficients of products of real inputs. Keep `isreal` and numerical checks, and verify the inferred real path. |
| Core `native/test_adaptive.jl`, `native/test_series.jl`, `native/test_arithmetic.jl`, `native/test_calculus.jl`, `native/test_fourier.jl`, `native/test_fourier_adaptive.jl`, `misc/test_fftw_preloaded.jl` | These Julia-only tests check coefficient/storage rank, precision, promotion, or conversion to a legacy type. Assert precision and explicit numeric type through typed APIs, and retain vector/matrix shapes at exported accessors. Verify legacy conversion fixtures through coefficient and sample values on the canonical series. |
| Core `native/test_fourier_adaptive.jl` and umbrella `misc/test_core_facade.jl` | Julia-added tests check exact sample/refine sequences and custom hook counts. Keep their grid and hook contract checks on the fixed-shape, non-restart paths. On compatibility retries assert final values, shape, lengths and reality. |
| 1D `deltafun/test_constructor.jl` | Check the vector shape of delta locations through the accessor and retain the location and weight-size assertions. |
| Core `misc/test_quad2d.jl` | Keep the callback counts and grid shapes for quadrature. They record cubature behavior outside approximation retries. |
| Multivariate `chebfun3t/test_fftw_backend.jl`, Core `misc/test_transform_plans.jl` | Keep the public transform result checks, including the existing real/complex projection at MATLAB-compatible transform boundaries. Typed internal transforms use fixed result types. |
| Operators `chebop/test_vectorizeOp.jl` and `odesolvers/test_{nonstiff,stiff,verner}.jl` | Preserve vectorized numeric promotion, complex ODE output precision, direct RHS and output-stage counts, and the solver statistics checked by those tests. |

### Compile isolation

On ordinary typed entry points all numerical arrays, accumulators and
outputs are concrete. `Any`, abstract fields, reflection, arbitrary
options, expression evaluation and heterogeneous cell import belong to
documented cold API boundaries. A heterogeneous cache key can be cold
only if the hot lookup and numerical call return a concrete plan type.
Separate plan initialization/eviction from plan application, keep
precision/transform kinds in typed cache families, and measure dispatch
on repeated use. A small closed union can be branched once at a
boundary. An abstract method signature can still specialize on a
concrete argument when entering a generic kernel. Abstract storage and
generic dispatch in inner loops are what the gate checks.

| Compilation-heavy area | Split by |
| --- | --- |
| `lagpts.jl` `_lagpts_rule`, `_lagpts_newton`, `_lagpts_polyAsyRH`, `_lagpts_laguerreExp`, `_lagpts_asyBulk`, `_lagpts_asyBessel`, `_lagpts_asyAiry` | Parse method once, choose GW/recurrence/GLR/Newton. Select bulk, Bessel, Airy and exceptional parameters before their large bodies. Keep asymptotic orders and the chosen backend. |
| `hermpts.jl` `_hermpts_rule`, `_hermpts_asy`, `_hermpts_asy0`, `_hermpts_hermpoly_asy_airy`, `_hermpts_HermiteInitialGuesses` | Select recurrence, GLR, asymptotic and Laguerre reduction once. Replace the `Val{:lag}` mode shim with a selected worker. |
| `jacpts.jl` `_jacpts_rule`, `_jacpts_asy`, `_jacpts_feval_asy1!`, `_jacpts_feval_asy2`, `_jacpts_endpoint_rule` | Isolate recurrence, GW, interior, boundary and extended-precision cases. Keep Jacobi grid and endpoint accuracy. |
| `chebtech/adaptive.jl` `_chebtech_adaptive_fit`, `_chebtech_refine_grid`, `_chebtech_convergence_check`; `chebfun/core/constructor.jl` `chebfun_constructor` | One numeric fit, typed callbacks, selected grid and fit modes, uncommon NaN/Inf and singularity logic behind narrow barriers. |
| `chebfun2/constructor.jl` `_chebfun2_constructor`; `chebfun2/chebfun2v_roots.jl` `_c2v_roots_resultant`, `_c2v_subrootsreptwo`, `_c2v_roots_marchingSquares` | ACA setup vs sampling; split resultant, subdivision and marching squares and type root arrays across recursion. |
| ChebFun3 fiber/classic constructors, `chebop2_discretize`, `solvepde(::ChebOp2)`; `_spherefun_PhaseOne`, `_spherefun_PhaseTwo`, `_diskfun_PhaseOne`, `_diskfun_PhaseTwo`, `_ballfun_constructor` | Workspace setup, selected sampling grid and distinct fixed-rank/ACA/DEIM/tensor or constant/variable PDE kernels. |
| `mldivide(::ChebOp,…)`, `solvebvpNonlinear`, `_ode_explicit_rk`, `ode113`, `ode15s`, `ode23t`, BVP collocation | Prepare callbacks, pick solver once, separate assembly, Newton damping, step controller, events and output. |
| `computeCoeffs(::ExpInteg,…)`, SPIN `solvepde`, `oneStep`, `startMultistep` | Select a scheme-family worker for weights, then enter typed time loop using those weights. |

Use a non-inlined call with a known return type at every heavy
branch boundary. Where optimized caller inference still descends
into a heavy unselected branch, add a narrow inference barrier
and an exact typed result there, then inspect traces. `@noinline`
alone controls inlining. For a cold quadrature selector that still
infers all alternatives, use a barrier such as the following. The
request and returned rule are concrete in the caller. Only the chosen
worker enters the numerical call.

```julia
Base.@nospecializeinfer @noinline function run_rule(
    @nospecialize(rule::Function), request::QuadratureRequest{R}
) where {R}
    return rule(request)::QuadratureResult{R}
end
```

Numeric dispatch on `T` keeps BigFloat and Float32
algorithms out of the Float64 call graph. Real callers reach a
complex algorithm only for a stated mathematical need or after
input normalization actually promotes. Use trace evidence to
distinguish a required FFT spectrum or eigensolve from an unused
complex approximation path.

The unmerged firstcall work at `e30ede2` separates numeric and
callback kernels in ChebFun2, hoists parser specialization, uses
non-inlined RHS evaluation and samples representative solver
workloads. Carry over those techniques after checking their
measured impact. The hard FastTransforms dependency and this
design's typed callback ABI take precedence over its proposed
soft dependency and erased hot fields.

## Higher-package representations

The following sketches use `T,R` as above and assume parameter consistency
is checked by constructors. A multicolumn factor uses matrix point-value
layout even at rank one, so rank changes do not change the factor type.

```julia
const ScalarFun{T,R} = ChebFun{T,R,1}
const FactorFun{T,R} = ChebFun{T,R,2}

abstract type SeparableApprox end

struct ChebFun2{T,R} <: SeparableApprox
    cols::FactorFun{T,R}
    rows::FactorFun{T,R}
    pivots::Vector{T}
    pivot_locations::Matrix{R}
    domain::NTuple{4,R}
end

struct ChebFun2v{T,R}
    components::Vector{ChebFun2{T,R}}
    transposed::Bool
end

struct ChebFun3{T,R}
    cols::FactorFun{T,R}
    rows::FactorFun{T,R}
    tubes::FactorFun{T,R}
    core::Array{T,3}
    domain::Union{Nothing,NTuple{6,R}}
end

struct ChebFun3v{T,R}
    components::Vector{ChebFun3{T,R}}
    transposed::Bool
end

@enum AxisBasis::UInt8 AxisChebyshev1 AxisChebyshev2 AxisFourier

struct ChebFun3t{T,R,C}
    coeffs::Array{C,3}
    vscale::R
    domain::Union{Nothing,NTuple{6,R}}
    bases::NTuple{3,AxisBasis}
end

struct AdChebFun2{T,R}
    value::ChebFun2{T,R}
    jacobian::Matrix{Union{T,ChebFun2{T,R}}}
end
```

A full tensor with Fourier axes selects coefficient type `C` at
construction. A real physical tensor can have complex coefficients,
as in BallFun. Use `T` for the physical result and preserve the
symmetry test at the conversion boundary. This storage decision is
local to the full tensor. Tucker and ACA keep physical factor types. Keep evaluation and rank updates in terms of typed
columns, ACA pivot weights and Tucker factor programs. Preserve DEIM
selection, local MATLAB-compatible RNG and the documented QR-sensitive
test. If the two-arm AD coefficient union widens in the assembler,
branch on scalar versus function once per coefficient or lower to
scalar and function banks. Its storage never widens to an open set.

```julia
@enum BoundaryKind::UInt8 NoBC Dirichlet Neumann Periodic FunctionalBC

mutable struct ChebOp2
    domain::Union{Nothing,NTuple{4,Float64}}
    op::EditableInput
    edges::NTuple{4,EditableInput}
    overrides::EditableInput
end

struct PDE2Edge{T,R}
    kind::BoundaryKind
    derivative_rows::Matrix{T}
    coefficient_funs::Matrix{Union{T,ScalarFun{T,R}}}
    data::FactorFun{T,R}
end

struct PDE2Plan{T,R}
    domain::NTuple{4,R}
    orders::NTuple{2,Int}
    coefficients::Matrix{Union{T,ChebFun2{T,R}}}
    rhs::Union{Nothing,ChebFun2{T,R}}
    edges::NTuple{4,PDE2Edge{T,R}}
end
```

The cold ChebOp2 editor retains side/periodic assignments and explicit
coefficient and separable overrides. Its typed normalizer records
constant coefficients and variable blocks with one internal axis order
while preserving the MATLAB-facing distinction at import/export.
Linearize general edge closures once into typed boundary rows where
possible. Keep separate selected workers for constant-coefficient SVD
and variable coefficients. A dense Kronecker term is
`Tuple{Matrix{T},Matrix{T}}`, with sparse workers receiving
`Tuple{SparseMatrixCSC{T,Int},SparseMatrixCSC{T,Int}}`.
Dispatch on the selected worker before adaptive refinement. Keep the
ChebOp1D adapter in Multivariate for edges that require 1D linearization.

Sphere and disk approximations already depend on the rank structure of
their factors. Keep the two typed coefficient banks per geometry. A
dense duplicate would cost memory and can change rank and grid behavior.
Ball continues to use a coefficient tensor.

```julia
struct SphereFun{T,R} <: SeparableApprox
    cols::FactorFun{T,R}
    rows::FactorFun{T,R}
    pivots::Vector{T}
    pivot_locations::Matrix{R}
    domain::NTuple{4,R}
    idx_plus::Vector{Int}
    idx_minus::Vector{Int}
    nonzero_poles::Bool
end

struct DiskFun{T,R} <: SeparableApprox
    cols::FactorFun{T,R}
    rows::FactorFun{T,R}
    pivots::Vector{T}
    pivot_locations::Matrix{R}
    domain::NTuple{4,R}
    idx_plus::Vector{Int}
    idx_minus::Vector{Int}
    nonzero_centers::Bool
end

struct BallFun{T,R,C}
    coeffs::Array{C,3}
    domain::Union{Nothing,NTuple{6,R}}
end

struct SphereFunv{T,R}
    components::Vector{SphereFun{T,R}}
    transposed::Bool
end

struct DiskFunv{T,R}
    components::Vector{DiskFun{T,R}}
    transposed::Bool
end

struct BallFunv{T,R,C}
    components::Vector{BallFun{T,R,C}}
    transposed::Bool
end
```

Disk uses a radial Chebyshev and angular Fourier factor. Sphere uses
Fourier factors. A real physical BallFun can have complex spectra.
`C` is the stored coefficient type and can differ from `T`; select
it once on construction and promote vector components together as
needed. The same coefficient considerations apply to Fourier
axes in ChebFun3t. Retain pole/center parity, BMC symmetry, projection
metadata and the order of spherical and radial transforms.

### Operators and solvers

A typed arena holds reusable block algebra. Nodes reference children
and payloads by index. `OpCode` covers zero, identity, constant and
function scaling, sum, operator composition, coordinate pullback,
derivative, primitive, Fredholm,
Volterra, outer product, endpoint/jump evaluation, inner product,
integral and user kernel. `BlockKind` covers scalar, function,
operator and functional. Scalar and function Jacobian results retain
their kinds for indexing and output. Declare both as `UInt8` enums.

```julia
struct OpNode{R}
    code::OpCode
    left::Int
    right::Int
    payload::Int
    order::Int
    location::R
    side::Int8
end

struct IntegralKernel{T,R}
    sample::TypedCallback{Nothing,Tuple{Matrix{T},Vector{R},Vector{R}}}
    onevar::Bool
end

struct CoordinateMap{R}
    evaluate::Union{ScalarFun{R,R},TypedCallback{Nothing,Tuple{Vector{R},Vector{R}}}}
end

struct OpProgram{T,R}
    nodes::Vector{OpNode{R}}
    scalars::Vector{T}
    functions::Vector{ScalarFun{T,R}}
    points::Vector{Vector{R}}
    coordinate_maps::Vector{CoordinateMap{R}}
    kernels::Vector{IntegralKernel{T,R}}
    user_apply::Vector{TypedCallback{ScalarFun{T,R},Tuple{ScalarFun{T,R}}}}
    user_measure::Vector{TypedCallback{T,Tuple{ScalarFun{T,R}}}}
end

struct BlockRef
    root::Int
    kind::BlockKind
    order::Int
    iszero::Bool
    nondifferential::Bool
end

struct BlockSlot
    kind::BlockKind
    bank::Int
    index::Int
end

struct LinopConstraint{T}
    rows::Matrix{BlockRef}
    values::Vector{T}
end

struct LinOp{T,R}
    domain::Vector{R}
    program::OpProgram{T,R}
    blocks::Matrix{BlockRef}
    constraints::LinopConstraint{T}
    continuity::LinopConstraint{T}
    jumps::Vector{R}
end

struct ChebMatrixData{T,R,F}
    domain::Vector{R}
    blocks::Matrix{BlockSlot}
    scalars::Vector{T}
    functions::F
    program::OpProgram{T,R}
    operators::Vector{BlockRef}
end

mutable struct ChebMatrix
    storage::EditableInput  # contains one concrete ChebMatrixData
end

@enum DiscKind::UInt8 Colloc1 Colloc2 PeriodicColloc Ultraspherical PeriodicSpec

struct Discretization{R}
    kind::DiscKind
    domain::Vector{R}
    dimensions::Vector{Int}
    dim_adjust::Matrix{Int}
    projection_order::Matrix{Int}
    output_space::Vector{Int}
end

struct Discretized{S,R}
    source::S
    spec::Discretization{R}
end

struct GridValues{T,R}
    kind::DiscKind
    values::Matrix{T}
    breaks::Vector{R}
    diff_order::Int
end
```

Emit coefficients in descending derivative order and implement the
existing Leibniz, Volterra, jump and interface terms. Operator composition
first evaluates its right child, then applies the left child to
that result. An interpreter that caches solely by node index would
give incorrect values when inputs differ. A coordinate pullback node
uses its payload index to look up `g`. Continuous application forms
`u(g(x))` through the 1D composition worker, preserving the preimages
of input breakpoints and explicit point values. Keep a supplied
`ChebFun` as the map. A supported callback map is normalized to a
real-coordinate batch packet and evaluated with the original sampling
convention. Keep the existing errors for unsupported call forms.
When assembling a Chebyshev collocation matrix, evaluate
`g` at the discretization's output nodes. Use the original interval
selector, including its side convention and end-interval clamping, on
those images. For each selected source interval, put its barycentric
interpolation rows in the columns belonging to that interval's nodes
and weights. Leave all other columns zero. The supported coordinate
type stays `R` for real- or complex-valued operands. Preserve this
pullback when lowering the Jacobian of `compose` in AD. Complex
coordinate images in collocation are a possible later addition. MATLAB
interpolates at the complex image, while the current Julia path throws
`InexactError`. A later implementation can select an interval from the
real coordinate and keep the full image for interpolation.

Keep value and coefficient discretization entry points as workers. Pass sources to
`assemble(L::LinOp{T,R}, d::Discretization{R})`. Public adapters
such as `matrix(chebcolloc2(L))` and `extractBlock` hold their
concrete source in `Discretized` and unpack it once. `GridValues`
retains derivative order for the PDE driver. Preserve the
Schur/projection, pivoted QR and sparse paths. A user block that
provides coefficient or discrete form gets matching typed packets
at construction, with the existing unsupported-operation errors
for applications it did not define.

A 1D `ChebMatrixData` uses `F = Vector{ScalarFun{T,R}}`. Higher
packages supply homogeneous banks in a concrete vector or tuple.
The Operators package accepts those through existing generic bindings.
Public `ChebMatrix` is an editable builder. When `setindex!` changes
the block kind or numeric type, use the existing constructor
normalization and replace the builder's typed data in one assignment.
For example, assigning `1 + 2im` into a real scalar slot rebuilds the
table with a complex scalar bank. The same constructor handles
`subsasgn`, with the existing shape and unsupported-combination errors.
Keep ordinary assignment within the current bank layout when the slot
fits. Discretization and solve unwrap the builder at entry and lower
its data to a concrete typed operator program before any numerical
loop. A `Discretized` result holds the prepared source.

```julia
mutable struct ChebOp
    domain::Vector{Float64}
    op::EditableInput
    lbc::EditableInput
    rbc::EditableInput
    bc::EditableInput
    init::EditableInput
    vectorize::Bool
    maxnorm::Float64
end

const BlockValue{T,R} = Union{T,ScalarFun{T,R}}

struct DualFun{T,R}
    value::BlockValue{T,R}
    jacobian::Vector{BlockRef}
    linearity::BitVector
    program::OpProgram{T,R}
    domain::Vector{R}
    jumps::Vector{R}
end

@enum BoundarySite::UInt8 LeftBoundary RightBoundary OtherBoundary

const BoundaryThunk{T,R} =
    TypedCallback{Nothing,Tuple{Vector{DualFun{T,R}},Vector{DualFun{T,R}}}}

struct PreparedBoundary{T,R}
    site::BoundarySite
    kind::BoundaryKind
    locations::Vector{R}
    sides::Vector{Int8}
    evaluate::Union{Nothing,BoundaryThunk{T,R}}
end

struct PreparedChebOp{T,R}
    domain::Vector{R}
    primal::TypedCallback{Nothing,Tuple{Vector{BlockValue{T,R}},Vector{BlockValue{T,R}}}}
    derivative::TypedCallback{Nothing,Tuple{Vector{DualFun{T,R}},Vector{DualFun{T,R}}}}
    boundary::Vector{PreparedBoundary{T,R}}
    initial::Vector{BlockValue{T,R}}
    periodic::Bool
    maxnorm::R
end

struct SyntaxNode
    op::SyntaxCode   # UInt8 enum of existing tree operations
    left::Int
    right::Int
    payload::Int
    order::Int
    height::Int
    has_terms::Bool
end

struct TreeVar{T,R}
    nodes::Vector{SyntaxNode}
    constants::Vector{BlockValue{T,R}}
    root::Int
    domain::Vector{R}
end
```

`EditableInput` retains Julia callable identity, strings, scalar data,
editable conditions and compatibility metadata. Its erased content
never enters a prepared solver. Keep public ChebOp callback
assignment and `vectorize=false` behavior. Resolve arity, boundary
forms, guesses and MATLAB vectorization at solve entry. Produce
typed primal, AD and BC outputs through callbacks. The thunk unpacks
arbitrary-arity inputs and packs multi-column and block outputs
without replaying the callback. The ordered boundary records
preserve left, right, interior and periodic conditions. Lower AD
Jacobian blocks to the same linear program as explicit LinOp algebra.
TreeVar keeps operation, differential order and syntax used by
first-order reduction. Generate the first-order evaluator from that
tree once and preserve display, parser and error behavior.
Separate BVP, IVP and Newton solve selection from numerical matrix
assembly and residual updates. Preserve the existing linear and
nonlinear convergence and damping criteria.

```julia
struct WidenedOutput{R,N}
    values::Array{Complex{R},N}
end

const ODEVectorResult{R} = Union{Nothing,WidenedOutput{R,1}}
const ODEMatrixResult{R} = Union{Nothing,WidenedOutput{R,2}}

struct ODEProblem{T,R}
    rhs::TypedCallback{ODEVectorResult{R},Tuple{Vector{T},R,Vector{T}}}
    mass::Union{Nothing,TypedCallback{ODEMatrixResult{R},Tuple{Matrix{T},R,Vector{T}}}}
    jacobian::Union{Nothing,TypedCallback{ODEMatrixResult{R},Tuple{Matrix{T},R,Vector{T}}}}
    event::Union{Nothing,TypedCallback{Nothing,Tuple{Vector{R},BitVector,Vector{Int},R,Vector{T}}}}
    output::Union{Nothing,TypedCallback{Bool,Tuple{Vector{R},Matrix{T},OutputStage}}}
    tspan::Vector{R}
    initial::Vector{T}
    abstol::Vector{R}
    reltol::R
    initial_step::R
    max_step::R
end

struct ODEWorkspace{T,R}
    stages::Matrix{T}
    increment::Vector{T}
    trial::Vector{T}
    residual::Vector{T}
    event_values::Vector{R}
    counters::Vector{Int}
end

struct ODESolution{T,R}
    times::Vector{R}
    values::Matrix{T}
    dense_coeffs::Array{T,3}
    event_times::Vector{R}
    event_values::Matrix{T}
    event_indices::Vector{Int}
end

struct BVPProblem{T,R}
    rhs::TypedCallback{Nothing,Tuple{Vector{T},R,Vector{T},Vector{T}}}
    bc::TypedCallback{Nothing,Tuple{Vector{T},Vector{T},Vector{T},Vector{T}}}
    fjac::Union{Nothing,TypedCallback{Bool,
                       Tuple{Matrix{T},Matrix{T},R,Vector{T},Vector{T}}}}
    bcjac::Union{Nothing,TypedCallback{Bool,
                        Tuple{Matrix{T},Matrix{T},Matrix{T},Vector{T},Vector{T},Vector{T}}}}
    mesh::Vector{R}
    initial_values::Matrix{T}
    parameters::Vector{T}
    singular_term::Union{Nothing,Matrix{T}}
    abstol::Vector{R}
    reltol::R
    max_nodes::Int
end

struct BVPWorkspace{T,R}
    values::Matrix{T}
    derivatives::Matrix{T}
    residuals::Matrix{T}
    interval_errors::Vector{R}
    dense_coeffs::Array{T,3}
    rhs_calls::Int
    bc_calls::Int
end
```

`OutputStage` is an enum for init, iteration and finish. Stiff
variants choose typed factors or sparse workspaces at setup and
retain mass, Jacobian, events, dense output and controller options.
Use typed tableaux and scheme-specific numerical interpolation
buffers. The BVP Jacobian thunks write state and parameter matrices
and report whether the parameter derivative was supplied. Retain
finite-difference fallback, analytic constant matrices and evaluation
counters. Dense output retains each solver's interpolation order and
query shape. Package `odeset`, `odeget`, `bvpinit`, structures and
`nargout` outputs at cold boundaries.

When an explicit RK stage widens, pass its derivative, the stage
index and the current workspace to the cold promotion path. Use the
normal typed stage routine on the promoted workspace beginning with
that derivative. The existing numerical state includes earlier
stages, accepted steps, dense output, event values and indices,
controller and rejection history, requested time cursor and counters.
Preserve it and continue the tableau with one evaluation per stage.
This retains observable solver statistics and event/output ordering.
Apply the same type check before assigning mass or Jacobian buffers on
solver paths that support promotion. Keep existing errors on fixed-type
paths.

### SPIN

The geometry value selects dimensions and transforms before time
stepping. It does not parameterize the solver. `D` is the
dimension of actual coefficient arrays. `R` is real precision and
`T` is the physical or stage value type. Normalized Fourier
operators use spectral coefficients even for real data.

```julia
@enum SpinGeometry::UInt8 Interval Rectangle Box Sphere
@enum SpinSchemeKind::UInt8 Exponential ImplicitExplicit

mutable struct SpinOperator
    geometry::SpinGeometry
    domain::Vector{Float64}
    tspan::Vector{Float64}
    initial::EditableInput
    linear::EditableInput
    nonlinear::EditableInput
end

struct SpinScheme
    kind::SpinSchemeKind
    id::SpinSchemeID  # UInt8 enum of upstream scheme names
    stages::Int
    order::Int
    steps::Int
end

struct SpinOptions
    scheme::SpinScheme
    dealias::Bool
    contour_points::Int
end

struct SpinProblem{T,R,D}
    shape::NTuple{D,Int}
    domain::Vector{R}
    times::Vector{R}
    initial::Vector{Array{Complex{R},D}}
    linear_symbol::Vector{Array{Complex{R},D}}
    nonlinear::TypedCallback{Nothing,Tuple{Vector{Array{T,D}},Vector{Array{T,D}}}}
end

struct ExpWeights{S,R,D}
    a::Matrix{Union{Nothing,Array{S,D}}}
    u::Matrix{Union{Nothing,Array{S,D}}}
    b::Vector{Union{Nothing,Array{S,D}}}
    v::Vector{Union{Nothing,Array{S,D}}}
    c::Vector{R}
    e::Vector{Array{S,D}}
end

struct ExpSpinPlan{T,R,D,S,N}
    problem::SpinProblem{T,R,D}
    weights::ExpWeights{S,R,D}
    nonlinear_factor::Union{N,Vector{Array{N,D}}}
end

struct ImexWeights{S,R,F,G}
    preconditioner::SparseMatrixCSC{R,Int}
    linear::SparseMatrixCSC{S,Int}
    implicit_lu::F
    explicit_lu::G
end
```

Select `S` from the actual scheme coefficient type, and `F,G` from
its concrete sparse factors or `Nothing`. `N` is the numeric element
type returned for `Nc` by discretization, independent of the scheme
weight type. The exponential plan stores a scalar factor or one
diagonal array per variable in the same Fourier order as the stage.
Preserve the native scalar factor for undifferentiated 1D, 2D and 3D
nonlinearities. The sphere IMEX worker retains its scalar `1`.
Choose the factor application once when entering the stage worker.

To evaluate a nonlinear stage, transform its coefficients to physical
values, call the physical-space nonlinear packet, transform the
result back to Fourier coefficients, then apply `Nc` in coefficient
space. Initialization uses the original initial physical grid values
for the callback before the same forward transform and factor. Use
the resulting nonlinear coefficients in all stage evaluations,
multistep startup and history updates. Preserve the original
dealiasing placement. The 1D regression `diff(u.^2, 2)` exercises a
nonidentity factor.

Stage and history buffers
are vectors of typed arrays. A missing weight has a two-arm
branch at stage selection. Preserve contour quadrature, exponential
and IMEX coefficients, multistep startup, the harmonic probe and
aliasing treatment. Preserve public setter and preference behavior,
including cold plotting preference keys. Keep the existing
Multivariate and Geometries dependencies for reconstructing and
packing outputs. Retain the inverse dependency rule for 1D operator
factories and the empty `SeparableApprox` interface where it supports
coherent cross-package dispatch. This design needs no package merge.

## Migration gates

Each gate is an independently mergeable numerical change. Update all
consumers of a replaced representation in the same gate. Higher
packages can keep their outer layouts temporarily while using the new
1D accessors, so they have one implementation of 1D throughout.
Delete an old storage/algorithm adapter in the gate that removes its
last numerical user. A lowercase entry shim may delegate to the
canonical model after the old type is gone. It cannot create
a second representation or expose the deleted properties.
Paths in the checklist use each named package's `src/` and `test/`
roots unless specified.

1. **Core preparation and smooth bounded slice, about 900 deletions and
   850 additions.** Extract concrete grid-only and transform kernels,
   normalize numerical workspace lease results, and isolate the heavy
   quadrature selectors. Introduce `breakpoints`, `pointvalues` and
   coefficient accessors on the sole existing 1D representation.
   Prove the inferred callback ABI on bounded smooth construction,
   including `VecOp`, fixed grids and real/complex closure changes.
   If the preparation lands separately, it must call the same adaptive
   kernel from native and legacy entries and delete superseded smooth
   sampling/refinement switch bodies as each is replaced. Do not export
   a new 1D type during preparation. Touch Core
   `chebtech/{adaptive,series,core,chebtech2,roots}.jl`,
   `compat/{fft,r2r}.jl`, `toplevel/{lagpts,hermpts,jacpts}.jl`,
   1D `chebfun/core/{chebfun,constructor,breaks,feval}.jl`,
   and their precompile workloads. No whole-file deletions. Run native
   series, ChebTech1/2, grid and transform, 1D constructor, breakpoints,
   custom-hook and splitting tests. Include later-grid type promotion
   and a resampled `VecOp` that changes width after the initial grid.
   Compare the accepted samples and values with the current constructor,
   and check that the native path rejects inconsistent shape. Risks are FFT rounding, accidental
   retries that repeat the same shape mismatch, and code size hiding in cold inference.

2. **Atomic Core series and 1D cutover, about 10,650 deletions and
   4,700 additions across Core and 1D, plus higher caller edits.**
   Select canonical series in one constructor and complete periodic,
   singular, infinite-domain and delta cases before flipping
   `chebfun`. Preserve the inferred or promoted storage type in the
   default entry when `ChebFun{T,R,N}` lands. Remove the Gate 1
   narrowing at ChebTech object assembly and update real-only operations
   such as `measure` to consume exactly real data from typed storage.
   Revisit legacy resampling when a `VecOp` returns 32 rows for a
   33-point request. Both the base and Gate 1 repeat that grid when
   the fit remains unhappy.
   Rewrite Core `types_core.jl`, `pref/*`,
   `chebtech/{series*,adaptive,core,arith,calculus,evaluation,roots,include}.jl`,
   `trigtech/{series*,adaptive,arith,calculus,core,feval,include}.jl`,
   1D `types.jl`, `chebfun/{core,arith,calculus,linalg,struct,approx}/*`
   and `compat/*`, and import/export and workload files. Move
   interval, singular and delta kernels into 1D
   `chebfun/pieces/{maps,singular,delta,calculus,arithmetic}.jl`.
   Remove `classicfun/{bndfun,unbndfun,classicfun,fun,onefun,mapping}.jl`
   and the component include list, `singfun/*.jl`, `deltafun/*.jl`
   and `compat/extra_singfun.jl` after their implementations move.
   Remove Core tech class definitions/coercions, wrapping methods
   and `_chebtech_*legacy*` / trig equivalents in that same change.
   Add the Operators-side `returnValsDisc` mapping and remove Core
   `operator_hooks.jl` once its registered factories have no callers.
   Preserve or forward public tech-independent spellings.

   Update direct accesses in higher callers at this gate, notably
   Multivariate `chebfun2/{chebfun2,chebfun2v_methods}.jl`,
   `chebfun3/feval.jl`, Geometries
   `{diskfun,spherefun}/{calculus,linalg}.jl` where present, and
   Operators' `linop/{ode,chebmatrix,valsdiscretization}*`
   and `chebop` code. Update umbrella imports and benchmark/comparison
   fingerprints that inspect object fields. Locate users of all removed
   constructors and fields with `git grep`. Replace
   `f.funs[k].onefun.smoothPart.coeffs` and similar queries with the
   numeric accessors. Retain length, per-piece interval, singularity,
   point and delta assertions verbatim in meaning and retain the
   exact tolerance expressions. Keep indexed point updates on the original
   `ChebFun` in `test_definePoint.jl` and `test_restrict.jl`. Keep the
   native shape and `@inferred` assertions in `native/test_series.jl`
   and `native/test_fourier.jl`. Replace legacy conversion fixtures
   with equivalent canonical inputs, including the `3 × 0` Chebyshev
   buffer and its resize assertions. Rewrite the Multivariate
   `chebfun2/test_constructor2.jl`, `chebfun3/test_constructor2.jl` and
   `chebfun3/test_techs.jl` basis queries in this gate, using the canonical
   series' basis value for their existing technology assertions.
   Validate mixed endpoint modes and
   `none`, including mode inheritance when splitting. Preserve numeric
   values and reality queries when replacing legacy storage assertions.
   Keep periodic node-value and sample-based
   assertions on `samplevalues` or `get(f, "values")`, including directly
   supplied nonfinite and finite round-trip-sensitive samples. For tests
   constructing class instances directly, construct a canonical series or 1D piece with equivalent
   data and assert the same numerical behavior. Cover all Core and 1D
   components plus the higher 1D access sites. Main risks are breakpoint
   ownership, distinct quasimatrix partitions, periodic-to-polynomial
   conversion, exceptional samples, endpoint limits and fixed FFT
   parity. Gate 1 and gate 2 can be one integration if the preparation
   would otherwise leave two loops.

3. **Multivariate and Geometries, about 3,350 deletions and 2,350
   additions.** Rewrite Multivariate
   `chebfun2/{types,separableApprox,constructor,adchebfun2,chebfun2v,chebfun2v_methods,chebfun2v_roots,roots}.jl`,
   `chebfun3/{types,constructor,feval,chebfun3t,chebfun3v}.jl`,
   `chebop2/{types,chebop2,bc,discretize,solve}.jl` and
   Geometries `{spherefun,diskfun,ballfun}/*` factor accesses,
   projections, evaluation and solvers. Keep the types files as
   homes for typed definitions and the isolated compatibility helpers
   listed in the inventory. No required whole-file deletion. Delete
   `NumVec`, `NumTensor`, `NumArr3`, numeric setter coercions and
   repeated low-rank adapters. Adjust imports and workloads. A
   Multivariate commit can land first with concrete shared accessors,
   then the Geometries one consumes them. Check ChebFun2/2v rank,
   CLA, LU, pivots and roots, ChebFun3/3v/3t HOSVD, fibers and FFT
   fixtures, ChebOp2 AD/boundaries/solvers and geometry BMC,
   coefficient, projection and PDE suites. Rerun the three
   Multivariate basis tests migrated in gate 2. Retain numeric formats
   of public `get` and `subsref`. Risks are ACA pivot order, rank truncation, MKL/OpenBLAS
   QR differences, axis order and pole/center parity.

4. **Operators, about 4,200 deletions and 2,200 additions.** First
   prepare typed assembly from the existing public entry
   points. Then switch block tables together with LinOp, ChebMatrix,
   AD and ChebOp so every producer emits the same program.
   Touch `linop/{linblock,linop,linopconstraint,chebmatrix,opdiscretization,valsdiscretization,coeffsdiscretization,
   chebdouble,trigdouble,cheboppref}.jl`, `linop/ode/*`,
   `chebop/{ad,chebop}/*`, `odesolvers/*` and exports/precompile.
   Remove `linop/{blockfunction,blockcoeff,types,valsdiscretization_uplus}.jl`
   and `chebop/{types_ad,types_chebop}.jl` after moving their behavior to
   `linop/{program,assembly,blocks}.jl` and typed ChebOp/AD files.
   Move higher-signature methods out of 1D factory code when no
   reverse dependency is needed. Keep any remaining cold
   constructors until their identical-signature use is replaced.
   Update the higher ChebOp2 adapter and Spin table construction in
   the same change. Cover all block, ChebMatrix, LinOp, ChebOp,
   discretization, AD, TreeVar, ODE and BVP suites. Convert block
   class tests such as `chebop/test_linearizationDimensions.jl`
   to block kind/size queries and test the same mixed block
   assertions. Retain AD Jacobian/linearity, TreeVar printed text,
   event output, late complex promotion and sparse solver checks. Check a
   type-changing `ChebMatrix` assignment through numeric preparation,
   and a real coordinate pullback in continuous application, multi-interval assembly,
   and the AD composition Jacobian. Use a nonidentity `u` and `g(x)=x^2`
   to distinguish the two composition orders. Check a widening RHS within
   an RK step and compare its stage count, order, event and dense output.
   Risks include block composition order, unsupported operations,
   QR/pivot choices, Newton tolerances and callbacks with side effects.

5. **Spin, about 720 deletions and 540 additions.** Rewrite
   `spin/{types,preferences,spinoperator,operators,discretize,schemes,
   expinteg_coeffs,solvepde,entrypoints}.jl` and module imports. Remove
   the duplicated layout, scheme preference and dynamic stage
   storage definitions in those files. Keep scheme formula bodies.
   No required whole-file deletion. Check all `spinop*`, `spinpref*`
   and `spinscheme` suites, periodic and spherical startup,
   variable count, setter behavior, dealiasing, real/complex spectra
   and solver histories. Keep the `spinop/test_spin.jl` qualified
   `diff(u.^2, 2)` regression for the nonlinear coefficient factor.
   Risks are periodic interval scaling, coefficient
   order and numerical formulation of optional history weights.

6. **Umbrella and cleanup, about 240 deletions and 100 additions in
   umbrella numerical source, plus docs and workload revisions.**
   Remove retired numerical reexports and qualified-only adapters
   where their owning gate did not already do so. Update
   `src/{Chebfun,imports,exports}.jl`, package precompile workloads,
   `test/facade_imports.jl`, `test/misc/test_umbrella_compatibility.jl`,
   architecture/API docs and comparison instructions. Keep FFT
   initialization, native workflow benchmarks and gallery parity.
   No required whole numerical source-file deletion. Shrink workloads
   after tracing representative cold entry points. Run docs,
   numerical suite and benchmarks. Risks are dependency initialization,
   missing exports and a workload that hides branch compilation.

Makie currently imports the retired types and some plot data methods
walk their internal fields. Gate 2 lands the extension's accessor patch
in the same change as the 1D cutover. Keep plotting functional after
every gate. The plotting task owns the extension patch. The Operators cutover has the same coordination requirement
for `ADChebfun`, `AbstractChebMatrix`, `TreeVar` and direct block
queries in the extension. Keep the package and extension declarations.
There is no numerical need for a second legacy 1D model. See the
extension's `ChebfunMakieExt.jl` imports and `plotdata/{classicfun,deltafun,
singfun,tech}.jl` for the ownership seam.

## Acceptance and repeatable measurements

1. Run `make test JOBS=2` or the full numerical component dispatcher,
   plus the package-specific tests and root facade tests for touched
   packages. Use original tolerances, retained MATLAB draws, and
   the [validation guide](../validation.md). Record pass, fail,
   error and broken counts per suite. Existing explicitly documented
   skips and broken cases remain the baseline. Run `make docs`.
2. Run all 86 benchmark cases against R2025a using
   `benchmark/{run_julia,prepare_matlab,compare}.jl` and
   `benchmark/matlab/run_matlab.m`. Compare paired case-list hash,
   configuration, probe shapes and tolerance-level results. Require
   86/86 in each supported configuration. Retain reference artifacts
   and use the same executable, manifest, backend, CPU/thread budget
   and case order at both revisions. Measure one single-thread
   configuration on shared workstations. Use the normal provisioned
   default configuration for release evidence.
3. Install JET in a separate environment and stack it after the
   active project. Pin compatible JET versions for supported Julia
   versions, for example `JET 0.13.5` with Julia 1.13.4 for the probe
   below. Never add JET to a package project. Save full
   `@report_opt` output and optimized IR for the named entry points.
   Require zero dynamic Julia dispatch in migrated numerical
   loops and built-in numeric kernels. A sampled user callback is
   an explicit boundary with a concrete input/output ABI. If JET
   reports it as runtime dispatch, annotate its exact call location
   and retain the unfiltered report. Separately count Base/library
   diagnostics and Julia recursion warnings. Scope exceptions to
   exact non-numerical boundary frames so FFT cache or assembly
   dispatch remains visible. Include typed invocation in the
   zero-dispatch gate. If the thunk is reported as runtime dispatch, qualify a replacement
   or demonstrate the exact diagnostic is a tooling false positive
   before cutover. Verify `@inferred`
   independently on typed public variants and default variants
   whose numeric type and shape are inferable. Exercise both branches
   of dynamic type selection and a widening retry. Compare values and
   `isreal` for default fits, and check numeric type for explicit entries.
   Verify concrete types inside the numerical workers.
4. Capture `--trace-compile` in fresh processes with package images
   built. Count total, package-owned, and closure-specific method
   instances in each measured phase. Tag by numeric type, method
   owner and selected algorithm. A Float64 case should compile
   zero unrelated ComplexF64/BigFloat/Float32 workers. List required
   complex spectra or LAPACK methods explicitly. Trace real
   `chebfun`, `chebfun2`, ChebOp linear and nonlinear solves, and
   `lagpts`/`hermpts`/`jacpts` across representative regime
   thresholds. Compare a first callback to three different
   type-distinct callbacks with the same input/output shape and
   work size in each process. New-closure latency is at most
   50 ms per `chebfun`, `chebfun2` and ChebOp after its owning
   gate. Run unmigrated probes too, with no regression relative
   to base. Verify that no callback type appears in the long
   loop's method signature.
5. Against the base and previous gate, record fresh benchmark
   first-call sums with package import excluded and the same case
   order and setup. Require a reduction from the base, warmed
   geometric-mean ratio `exp(mean(log.(after ./ before))) <= 1.0`
   and each ratio `<= 1.15`. Include all 86 agreeing, sufficiently
   sampled cases and rerun noisy outliers with the same inputs.
   Record cold precompile wall time in matched fresh compiled
   caches with staged dependencies and equal permitted
   `JULIA_NUM_PRECOMPILE_TASKS`. Require `after/before <= 1.50`.
   Publish raw per-case timings, thread settings and instructions
   to regenerate the report. Report tracked `src` lines per package
   before and after every gate.

| Gate | JET and inference probes in both Float64 and ComplexF64 |
| --- | --- |
| Core/1D | `chebfun`, typed sampling/fit, split and typed restart attempts, scalar `feval` and batched `evaluate!`, aligned and multi-piece `+`/`*`, `sum`, `diff`, `cumsum` and real-axis `roots`; periodic samples and evaluation, singular, distribution and mapped evaluations; typed transform/workspace lease and selected quadrature kernels. |
| Multivariate/Geometries | `chebfun2` and ACA pivot update, `roots(f,g)` for its supported real inputs, typed paired residual/complex arithmetic, ChebFun3 fiber/refinement, ChebFun3t transform, `spherefun`/`diskfun`/`ballfun` and their evaluation/transform workers, ChebOp2 normalized assembly and solve. |
| Operators | `chebop`, typed linearization, boundary and block evaluation, coordinate pullback and interval collocation assembly, ultraspherical assembly, typed linear/nonlinear/IVP solves, `ode45` including its widening continuation, one high-order RK, one stiff step, normalized BVP residual, RHS/events/output packet call sites. |
| Spin | `spin`, `spin2`, `spin3`, `spinsphere` inference for fixed output forms, typed nonlinear steps including scalar and diagonal `Nc`, Fourier reconstruction, one exponential and one IMEX update. |
| Cleanup | Repeat the previous rows through umbrella bindings and confirm workload-driven cache changes leave the cold closure and precision checks intact. |

Use exact result signatures for APIs with domain restrictions.
For example, the 2D real zero intersection expects real-valued functions,
while its complex factor arithmetic still gets its own inference probe.
Vararg parsers accepting dynamically typed input and truly polymorphic
outputs are covered by numerical compatibility tests as well as their
normalized typed entry paths.

## Prototype and measured baseline

The scratch implementation is
`/tmp/codex-simplify/prototype/Prototype.jl`. It uses an immutable scalar
`ChebFun{T,R}` with `Vector{Piece{T,R}}` and `Vector{T}` coefficients
and point values. It exercises bounded second-kind Chebyshev
construction, nested refinement, an independent sample test,
explicit breaks, midpoint splitting with a pending interval stack, evaluation, aligned
`+` and `*`, `sum`, `diff` and real-axis `roots`. It shares the
base Core's grid, transform, chop, Clenshaw, arithmetic and colleague
kernels. It preserves the identity-map fast path on `[-1,1]`. The opaque thunk
uses a shared factory and calls the specialized pointwise fill once
per batch. The scalar entry uses `Base.promote_op` to select the
strict worker for an inferred concrete real or complex sample.
Otherwise a cold classifier examines the initial grid. The prototype
samples that grid again in the selected worker. A late complex sample
in a real attempt triggers a cold restart from the original breaks
and options with complex storage. It discards the rejected fit and
uses the same adaptive worker definition. No callback packet carries
samples or construction state.
The split probe uses a small
imposed local grid limit. Production
splitting must retain Chebfun's edge detection, retry and merging
rules.

Commands are run from the repository root with the base project
instantiated. For cold traces run a new process for each repetition,
first with `base`, then with `proto`. Count `precompile(` trace lines
between the flushed first/second markers. Lines before the first
marker belong to loading and instrumentation. Use `check.jl` for
inference, numerical parity and warmed timings, and use the separate
JET environment for `jet.jl`.

```sh
scratch=/tmp/codex-simplify
export OPENBLAS_NUM_THREADS=1
mkdir -p "$scratch/fix-round-2"
for kind in base proto; do
    for rep in 1 2 3; do
        julia --startup-file=no --color=no --threads=1 --project=. \
            --trace-compile=stderr "$scratch/prototype/cold.jl" "$kind" \
            > "$scratch/fix-round-2/cold-$kind-$rep.log" 2>&1
    done
done
julia --startup-file=no --threads=1 --project=. "$scratch/prototype/check.jl"
julia --startup-file=no --threads=1 --project=. "$scratch/prototype/widening.jl"
julia --startup-file=no --threads=1 --project=. "$scratch/prototype/breakpoint_roots.jl"
julia --startup-file=no --threads=1 --project=. "$scratch/prototype/union.jl"
julia --startup-file=no --threads=1 --project=. "$scratch/prototype/point_and_rank.jl"
JULIA_LOAD_PATH="@:$scratch/jet:@stdlib" \
    julia --startup-file=no --threads=1 --project=. "$scratch/prototype/jet.jl"
bash "$scratch/prototype/extra_baseline.sh"
```

Julia 1.13.4, bundled FFTW 3.3.11 reported by the runner, OpenBLAS
0.3.30, one Julia/BLAS/FFTW thread, Intel Xeon Gold 6234.
The cold measurements use package images for base packages. The
prototype loads by `include` and has no workload or package image.
The new-closure probe uses `cos(3x)` after `sin(5x)`, with each
call timed through `invokelatest` after import.

| Entry | First call median (ms) | Second closure median (ms) | First trace lines (owned) | Second trace lines (owned) |
| --- | ---: | ---: | ---: | ---: |
| e82087b `chebfun` | 954.5 | 371.8 | 34 (16) | 15 (11) |
| Prototype `chebfun` with cold restart | 389.3 | 26.9 | 9 (2) | 3 (2) |

The three prototype second calls were 28.0, 26.9 and 24.0 ms.
The Float64 trace has no unrelated ComplexF64, BigFloat or Float32
application workers. The ComplexF64 entry on the second call is a
cache-size helper for the required FFT workspace. The second closure
recompiles the public classifier and reuses the adaptive and splitting loop. Owned
lines name a Chebfun package or the prototype as the method owner,
including callable structs. Trace lines are an
observable proxy for runtime compilation. They exclude package-image
code and need not list every compiled thunk body.

| Base call | Integrator time / total trace lines | Fresh reproduction time / total trace lines |
| --- | ---: | ---: |
| `roots(chebfun2, chebfun2)` | 10.2 s / 181 | 16.97 s / 189 |
| Linear ChebOp BVP | 11.0 s / 222 | 10.90 s / 222 |
| `lagpts(100)` | about 14 s / 78 | 13.93 s / 78 |

The initial design run used the integrator's input scripts and counted
the full process traces, including imports and setup. The legacy
1D trace contains the repeated `_chebtech_legacy_fit`,
`_chebtech_adaptive_fit`, two transforms, convergence, refine and
sample-test chain, consistent with the original timing. The
integrator's `trace-chebfun.jl` has 76 total lines, 36 with Chebfun
mentions. Phase-counted fresh traces exclude package import and
formatting and are reported separately above. A separate Laguerre
probe recorded a 13.13 s first call, 13.13 s of compilation and
a 0.453 ms median over 15 warmed calls.

| Warm operation | Float64 base / proto (µs) | ComplexF64 base / proto (µs) |
| --- | ---: | ---: |
| Construct | 116.456 / 30.391 | 123.952 / 37.295 |
| Evaluate one point | 4.097 / 0.109 | 3.986 / 0.108 |
| Add | 15.472 / 0.266 | 16.830 / 0.313 |
| Multiply | 44.593 / 30.511 | 61.471 / 47.058 |
| Integrate | 1.072 / 0.054 | 1.219 / 0.078 |
| Differentiate | 8.090 / 0.303 | 7.921 / 0.403 |
| Real-axis roots | 144.060 / 123.301 | 353.963 / 329.064 |

Each row uses 101 warmed single-call samples and takes the median.
The warm inputs are the cold functions and their complex-scaled
versions. Prototype construct timings use the explicit typed entry.
The smaller API and checks limit these timings to the bounded slice.

All 58 scratch implementation checks passed. The two scalar constructions
retained 26 and 31 coefficients for both element types in the
comparison. Lengths for real `+`, `*`, `diff` were 31, 32, 25
in both implementations, with the same sequence for complex inputs.
With breaks `[-1,0.2,1]`, the lengths for the first construction
were `[32,18]`, then `[32,18]` for addition, `[24,21]` for
multiplication and `[31,17]` for differentiation. Maximum
coefficient difference was zero over all the compared fits and
operations. Maximum sampled value difference was `3.18e-15`,
and both integrals and roots agreed exactly on the parity fixtures.
The artificial split case used 32 intervals and
had a `1.75e-14` maximum sampled error for `sin(100x)`.
The proposed data declarations passed 108 type and field concreteness
checks for typed real and complex instantiations. The rank and update
probe passed 120 checks on the design declarations and small fixture
kernels. These exercise vector and one-column matrix return types,
`3 × 0` buffers, direct calls through the basis union, and successful
and rejected commits to the same object. The scalar prototype's
timings still use its original vector-only model. Its union-splitting probe
passed six checks. Optimized IR shows an
`isa` branch, then a direct `invoke` of each concrete series method
returning the same numeric type, in both real and complex cases.
The inferred checks exercise the explicit typed constructors,
point evaluation, arithmetic, integration, differentiation and
roots for both element types, plus the default Float64 constructor.
Callback exceptions propagate.

The 21 type selection and restart checks cover widening during nested
refinement, on a later interval and on the independent sample check.
The refinement fixture matches the explicitly complex fit's
coefficients. The independent-check fixtures compare the accepted
values and `isreal` with the current Julia constructor, and verify
the storage type for the explicitly complex entry. The eight
breakpoint checks compare `x -> x^3` on `[-1,0,1]` and
`x -> sin(x - 0.2)` on `[-1,0.2,1]` with current Julia. MATLAB
R2025a returns the same single root in each case.

The scratch prototype covers scalar pointwise callbacks. A separate
baseline probe confirms that legacy Julia and MATLAB R2025a accept
one column at 17 points and two on full resampling, and Julia's native
entry rejects that shape change. It also covers endpoint modes,
`ChebMatrix` assignment and the current Julia complex-coordinate
error. Scripts and logs are under `/tmp/codex-simplify/fix-round-2`.

| JET 0.13.5 `@report_opt` probe | Full reports F64 / C64 | Reports originating in prototype F64 / C64 |
| --- | ---: | ---: |
| Explicitly typed `chebfun` | 30 / 57 | 1 / 1 |
| Adaptive driver | 29 / 56 | 1 / 1 |
| Scalar evaluation, addition, sum, diff, each | 0 / 0 | 0 / 0 |
| Product | 41 / 41 | 0 / 0 |
| Roots | 84 / 91 | 0 / 0 |

Counts are all JET reports, including recursion diagnostics. The
one prototype construction report is the indirect call to the
`OpaqueClosure{Tuple{Vector{T},Vector{R},R,R},Nothing}`
in `sample`. The driver returns a single concrete function type per
attempt and keeps the same signature across callbacks of that numeric
type. Inherited reports include FFT
workspace type erasure, transform conversions, lock/error paths
and the recursive root solver. The prototype demonstrates
numerical typing and avoids closure-specialized long loops.
Unfiltered JET still reports dynamic paths.
Gate 1 owns callback ABI qualification and the numeric kernel repairs.
A small alternate FunctionWrappers 1.1.3 probe propagated a callback
exception and inferred the result. JET reported three dispatches in
its precompile reinitialization branch. Neither tested ABI has yet
produced a zero-report trace out of the box.

The single-thread quick replay of `benchmark/cases.toml` at the base
matched 86/86 against MATLAB R2025a (Chebfun `7574c77680d7`).
Each engine completed 86 cases with zero errors and the comparison
found zero mismatches. Julia's sum of first calls was 211.72 s in
this shared-machine quick run. The scratch CSV, TSV and metadata are
under `/tmp/codex-simplify/benchmark/single`. The release gate uses
full sampling and both thread configurations.

## Decisions before implementation

- Use `chebfun(::Type{T}, f, domain)` for fixed numeric type and the
  default entry for inferred type and shape. Confirm this public spelling
  with the user.
- Select the production callback ABI in gate 1 using the latency,
  inference, dispatch and world-age probes.

## Gate 1 results

Gate 1 uses the merged first-call revision `0f349f35` as its base. The
existing `ChebFun` stores the result. Native and legacy Chebyshev fills share
one adaptive fit with concrete numeric arrays. Its sampling packet takes the
nodes, expected width and sampling mode, and returns an owned vector or
matrix of the selected element type. An owned batch also accommodates the
legacy singleton-row sample check. The packet is created once per fit attempt.
The legacy entry restarts a full-grid width change at the grid that exposed
it, using the previous running scale. A numeric promotion replays the
bounded construction from its original input. The native entry checks the
shape against the initial sample layout.

### Callback ABI

The independent probe used a 65-point batch, four type-distinct scalar
callbacks per fresh process and an eight-step driver. The first call and
each new callback were timed separately after import, using Julia 1.13.4,
one Julia and BLAS thread and CPU 7. The numbers below are medians over
three processes per candidate, in milliseconds.

| Candidate | First | Second | Third | Fourth | ABI checks per process |
| --- | ---: | ---: | ---: | ---: | ---: |
| `Core.OpaqueClosure` | 370.61 | 18.50 | 18.17 | 19.17 | 9 passed |
| FunctionWrappers 1.1.3 | 326.56 | 12.21 | 12.01 | 12.24 | 6 passed, 3 failed |

On Julia 1.11.9 the corresponding opaque times were 405.07, 58.49,
16.00 and 16.40 ms. The wrapper took 353.82, 68.31, 26.65 and
25.81 ms. The ABI checks gave the same counts as Julia 1.13.4.
Both candidates inferred the driver result for `Float64` and
`ComplexF64` and propagated callback exceptions. The wrapper failed the
three checks that require the original method world after redefinition,
during a retry and from a task. The opaque closure retained that world.
Julia 1.11 constructs the same opaque signature through a typed callable
because its opaque-closure macro accepts only the argument signature.
The candidate JET probe reports the two opaque call sites for each type.
It reports three dispatches in FunctionWrappers' reinitialization branch.

JET identifies the indirect call in `_chebtech_sample` as dynamic. The
optimized LLVM calls the opaque closure's saved function pointer with the
typed node array, unboxed width and unboxed sampling mode. LLVM invokes
the saved specialization directly and returns the selected concrete array.
The custom refinement and convergence packets use that same calling
convention at their respective invocation sites. The built-in fit omits
those hook packets from its specialization.

Artifacts are under `/tmp/codex-simplify1`. `callback-abi.jl` and
`callback-abi-111.jl` exercise the two candidates. The stacked environments
are `jet` and `jet111`. The production probes save full JET output and
optimized IR. `runs/simplify1/base` is an archive of the base revision.

### Numerical and inference checks

The paired prototype fixtures exercised bounded real and complex
construction, arithmetic, calculus, roots, and callback restarts. All 81
coefficient matrices retained their shapes and numeric bits. Nine acquired
complex storage with zero imaginary coefficients. The sampled values,
point values, integrals and roots had zero maximum difference. The
width-change case replayed the 33-point grid and kept its samples and
coefficients. The native call raised a shape error.

The 86 paired benchmark fingerprints matched bitwise. The supplemental
replay also compared 930 stored coefficient arrays from the 53 cases that
return coefficient-bearing results. Their shapes and bits agreed across
the two revisions. Artifacts are in `accessors/benchmark-base` and
`accessors/benchmark-gate-postfix`.

With JET 0.13.5, each first- and second-kind typed forward or inverse
transform reported seven inherited diagnostics for both numeric types.
These were Base task recursion, exception display and wait paths, and
FFTW deferred plan destruction. The adaptive fit reported those same
seven plus the opaque sampling invocation. The sampled array type
was concrete in optimized IR in every case. The public entry delegates
preference parsing and interval assembly to the legacy 1D boundary.

The workspace probes checked eight concrete lease signatures on Julia
1.13.4 and 1.11.9. The 1,200 FFT fingerprints matched bitwise on each of
bundled FFTW 3.3.11 and the system 3.3.8 backend. The unfiltered lease
and transform reports are in the `workspace` directory. A further 324
first- and second-kind transform fixtures matched bitwise with FFTW
3.3.8, including real and complex buffers and both transform directions.

Two original test sites use revised internal expectations.
`test/native/test_adaptive.jl` expects the exposed full grid to be sampled
again on a width restart. `test/misc/test_point_grids.jl` points the Hermite
inference assertion at the selected Laguerre-reduction worker.

### Tracked Julia source lines

| Package | Base | Gate 1 | Change |
| --- | ---: | ---: | ---: |
| Chebfun1D | 28,091 | 28,259 | +168 |
| ChebfunCore | 21,778 | 22,236 | +458 |
| ChebfunGeometries | 13,487 | 13,487 | +0 |
| ChebfunMultivariate | 17,606 | 17,606 | +0 |
| ChebfunOperators | 22,024 | 22,024 | +0 |
| ChebfunSpin | 3,311 | 3,311 | +0 |
| Chebfun | 1,988 | 1,988 | +0 |

### Quadrature first calls

Each value is a median in milliseconds from three alternating fresh pairs,
with built package images and one Julia and BLAS thread on the same pinned
CPU. Output hashes agreed across the regime probes. The raw cases, settings
and traces are in `quadrature/release`.

| Rule | Base | Gate 1 |
| --- | ---: | ---: |
| Laguerre, 299 points | 8.85 | 8.64 |
| Laguerre, 300 points | 48.68 | 34.53 |
| Laguerre, 1,000 points | 33.71 | 33.75 |
| Laguerre, 3,000 points | 8.13 | 8.08 |
| Hermite Golub–Welsch, 20 points | 549.67 | 320.25 |
| Hermite recurrence, 21 points | 618.92 | 4.58 |
| Hermite asymptotic, 200 points | 520.70 | 5.17 |
| Jacobi recurrence, 99 points | 5.97 | 5.94 |
| Jacobi asymptotic, 100 points | 331.55 | 11.58 |
| Jacobi boundary rule, 20 points | 345.74 | 54.85 |
| Jacobi FastGaussQuadrature recurrence, 100 points | 5.74 | 5.70 |

The selected FastGaussQuadrature recurrence also matched the public
selector bitwise for 144 qualified inputs. The integrated eight-thread
quadrature suite passed 745 assertions. JET found no runtime dispatch
in the migrated recurrence, asymptotic expansion or interior loops.
The typed Jacobi boundary evaluator has inherited Base task and
library diagnostics. The broader boundary driver also reports
dispatch in the legacy collocation setup.

### Construction and solver traces

The fresh umbrella probes used CPU 7 and package images on Julia 1.13.4.
Each process timed the first callback and three different callbacks in
the same numeric call shape. Times are medians in milliseconds over
three alternating fresh pairs using the matched release images.

| Entry | Base first | Gate 1 first | Base subsequent | Gate 1 subsequent |
| --- | ---: | ---: | --- | --- |
| `chebfun` | 449.78 | 906.57 | 27.01, 26.28, 26.72 | 28.59, 27.70, 35.29 |
| `chebfun2` | 1,169.91 | 1,234.71 | 17.35, 17.00, 16.99 | 17.25, 24.33, 17.02 |
| Linear ChebOp | 5,248.99 | 4,763.38 | 18.84, 14.19, 14.27 | 17.45, 13.84, 13.83 |
| Nonlinear ChebOp | 2,194.08 | 2,171.39 | | |

The first `chebfun` segment emitted 18 trace lines in each revision,
with three package-owned instances in the base and five in Gate 1.
Each subsequent segment emitted two lines, including one package-owned
instance for the new callback. The Float64 segments had no unrelated
ComplexF64, BigFloat or Float32 workers. The adaptive specialization is
keyed by numeric buffers, the basis and hook signatures. It is reused
across callback identities. The first `chebfun2`, linear ChebOp and
nonlinear ChebOp segments emitted 28, 97 and 57 trace lines in the base
and 27, 107 and 58 in Gate 1.

The cached import medians were 4.490 seconds for both revisions.
The scripts and final traces are `closure-probe.jl`,
`measure-closure-final.sh` and `closure-final-*.log`.

### Cold package builds

Both builds used fresh image directories, the same frozen third-party
cache, CPU set 4,5, one Julia and BLAS thread and two precompile tasks.
Each compiled 10 local packages or extensions and reused 89 dependency
images.

| Measurement | Base | Gate 1 |
| --- | ---: | ---: |
| Cold precompile wall time | 565.59 s | 537.57 s |
| Local package images | 307.486 MiB | 293.156 MiB |

The builds can be repeated with `precompile-clean.sh` and
`SIMPLIFY1_STAGED` pointing to the frozen dependency depot. The two logs
are `precompile-base-release.log` and `precompile-gate-release.log`.

### Native and standalone tests

| Run | Pass | Fail | Error | Broken or skipped |
| --- | ---: | ---: | ---: | ---: |
| Native, Julia 1.13.4, eight threads | 3,114 | 0 | 0 | 0 |
| Native, Julia 1.11.9, eight threads | 3,039 | 0 | 0 | 0 |
| Standalone ChebfunCore | 6,905 | 0 | 0 | 0 |
| Standalone Chebfun1D | 3,195 | 0 | 0 | 0 |
| Standalone ChebfunOperators | 2,412 | 0 | 0 | 0 |
| Standalone ChebfunMultivariate | 2,296 | 0 | 0 | 2 |
| Standalone ChebfunGeometries | 1,457 | 0 | 0 | 0 |
| Standalone ChebfunSpin | 77 | 0 | 0 | 0 |

The Multivariate outcomes are the documented periodic composition
comparison and the FFTW 3.3.8 check skipped with the bundled backend.
The 1D rerun includes the fix for the return-type classifier's
bottom-type case. The original invalid `VecOp` test exercises the
expected callback exception.

The full numerical dispatcher covered 46 components. With the corrected
`chebfun` component rerun it reported 13,506 pass, zero fail or error,
and two expected broken or skipped checks. The original dispatcher log,
component rerun and consolidated counts are `full-final.log`,
`chebfun-postfix.log` and `component-results.md`.

### Full benchmarks

The timed pair alternated revisions case by case in separate fresh
processes. Both followed the original 86-case order and used the same
benchmark manifest, FFTW 3.3.11 and OpenBLAS 0.3.30. The single-thread
pair used CPU 7. The default pair used CPU set `0-3,6-7,28-29` and
eight Julia, FFTW and BLAS threads. Package import and case setup were
outside the first-call timers.

| Configuration | MATLAB R2025a agreement | Base first-call sum | Gate 1 first-call sum | Warm geometric mean from full pair |
| --- | ---: | ---: | ---: | ---: |
| Single thread | 86/86 | 51.34 s | 48.35 s | 0.970 |
| Default threads | 86/86 | 55.46 s | 49.72 s | 0.946 |

The full pair retained the original sampling budget and used at least
five timing samples for every case in both revisions. The raw Julia
and MATLAB results, metadata and comparison tables are under
`runs/simplify1/{base,gate}-interleaved`. Run
`interleaved-pair.py single interleaved` and repeat with `default`
to regenerate the Julia timing and fingerprint data.

Cases above the 1.15 warm limit in the full pair were replayed in
three further paired processes per configuration, with alternating
revision order. The retest ratio uses the median of the three
trial medians for each revision. Each timed trial used the original
benchmark inputs, sample limits and thread policy.

| Configuration | Case | Full-pair ratio | Retest ratio |
| --- | --- | ---: | ---: |
| Single | `quasimatrix_svd` | 1.555 | 0.985 |
| Single | `idct` | 1.232 | 1.011 |
| Single | `diffmat_periodic` | 1.283 | 1.009 |
| Single | `ultras_diffmat` | 2.016 | 0.940 |
| Default | `nufft2` | 1.280 | 0.734 |
| Default | `nonlinear_bvp` | 5.654 | 1.105 |
| Default | `chebfun3_adaptive` | 2.668 | 0.985 |

With those targeted retests the single-thread geometric mean is
0.952 and the maximum is 1.095. In the default configuration the
geometric mean is 0.911 and the maximum is 1.138. The raw retest
files are under `runs/simplify1/{base,gate}-outlier{1,2,3}`. See
`measure-outliers.sh` and `warm-targets.py` for the replay and
aggregation.

### Review follow-up

Width restarts record both the requested grid and the returned batch
shape. Replay checks the same request against the observed shape. A
singleton width can continue with a longer legacy scale row through the
compatibility checks. The two-to-one replay retains 90 coefficients in
Julia and MATLAB R2025a. A stable 32-row, two-column reply on a 33-point
request also fits in the legacy entry. The native entry requires a
matching number of rows and a consistent layout and width.

Compatibility fits apply the selected type on initial and subsequent
batches and on the independent sample check. The explicit entry also
checks the selected width. Tests cover fallback from an irregular
vertical scale and from a custom happiness check, including complex
interior samples with real endpoints. Construction carries the
selected type through merging and truncation.

The callback still uses `Core.OpaqueClosure`. The factory erases the
callable from its specialization key and captures a concretely typed
batch adapter at runtime. The adaptive loop specializes on the
shared argument and result types. The initial grid, refinement and breakpoint
sampling share the scalar evaluation worker, including the legacy
retry on a complex coordinate for a `DomainError`. Compatibility
callbacks with polymorphic return types normalize at the sample
boundary to a union of two concrete matrix types.

The unfiltered Julia 1.13.4 JET reports for the saved native and
legacy scalar and `VecOp` thunks and the captured adapters contain
zero diagnostics for `Float64` and `ComplexF64`. The optimized LLVM
for those same thunks contains no generic Julia dispatch.
`_chebtech_sample` still has the annotated indirect invocation and
the fit retains its Base and library diagnostics. Julia 1.11.9
infers the packet return type from the concrete adapter without
putting a type assertion in the opaque closure body. That assertion
triggered a compiler error in the initial review fix. Julia 1.11.9
also reports zero JET diagnostics in the scalar thunks and adapters.
Its saved thunks call the adapters directly. The adapters' LLVM
contains generic calls on the branches that construct shape
exceptions.

The prototype replay passed 724 comparisons and matched all 81
coefficient matrices numerically bit for bit. Nine of the matrices
use the expected complex storage with zero imaginary parts. The
review regression tests are additions to
`lib/Chebfun1D/test/chebfun/test_smooth_callbacks.jl`. Original
numerical assertions and tolerances were retained. The review
scripts and raw outputs are under `/tmp/codex-simplify1/fix1`.

The cold review build used the same pinned CPUs, two precompile tasks
and staged dependencies as the base release build. Its wall time was
612.10 seconds versus 565.59 seconds for the base. The local package
images were 294.626 MiB versus 307.486 MiB.

Three alternating fresh umbrella pairs on CPU 7 measured the
following construction times in milliseconds. In each process
three type-distinct callbacks followed the first one. The table
uses the median for each position.

| Entry | Base first | Review first | Base subsequent | Review subsequent |
| --- | ---: | ---: | --- | --- |
| `chebfun` | 482.43 | 961.72 | 26.91, 27.34, 27.66 | 42.54, 42.39, 41.33 |
| `chebfun2` | 1,244.05 | 1,097.36 | 17.38, 17.12, 17.04 | 16.83, 16.99, 16.60 |
| Linear ChebOp | 5,540.87 | 4,864.17 | 20.21, 17.00, 14.04 | 17.96, 14.01, 13.95 |
| Nonlinear ChebOp | 2,295.88 | 2,504.09 | | |

The cached umbrella import medians were 5.445 seconds for the base
and 5.446 seconds for the review build. The first `chebfun` trace
contained 18 entries on both revisions. Each subsequent trace
contained three entries on the review build, including two tied to
the new callback. The Float64 construction trace contained no
unrelated ComplexF64, BigFloat or Float32 workers.

In the full benchmark replay, each pair alternated the two revisions
case by case. The single-thread pair used CPU 7. The eight-thread
pair used CPUs `0-3,6-7,28-29` and eight threads each for Julia, FFTW
and BLAS. Both used FFTW 3.3.11 and OpenBLAS 0.3.30.

| Configuration | MATLAB R2025a agreement | Base first-call sum | Review first-call sum | Warm geometric mean after retests | Maximum warm ratio after retests |
| --- | ---: | ---: | ---: | ---: | ---: |
| Single thread | 86/86 | 53.37 s | 51.49 s | 0.942 | 1.112 |
| Eight threads | 86/86 | 50.97 s | 47.76 s | 0.857 | 1.135 |

The raw warm geometric means were 0.968 and 0.889. Five single-thread
cases and one eight-thread case exceeded 1.15 initially. The first
three retests brought five under the limit. Five more alternating
pairs on CPU 7 at a load average of nine or less resolved the
`ode113` timing variation. The ratio of the revision medians over
all eight `ode113` retests was 0.995. All 86 benchmark fingerprints
matched the base bitwise in both configurations. The single-thread
coefficient replay matched all 930 stored arrays bitwise.

The timing pairs are in `runs/simplify1/{base,gate}-fix1` under
`/tmp/codex-simplify1`. The warm retests use the
`fix1-outlier{1,2,3,4,5,6,7,8}` labels. Scripts to replay
the timing, outliers and coefficient comparisons are in the review
scratch directory.

The full numerical dispatcher passed 13,530 assertions across
46 components, with the two existing broken or skipped checks.
The eight-thread native suites passed 3,114 assertions on Julia
1.13.4 and 3,039 on Julia 1.11.9. Each Julia version also passed
nine production callback checks for inference, exceptions,
recursion, vectorization and world age.

### Second review

The shared and compatibility strict checks use real ordering when the
thresholded coefficients are all real. The first-kind FFT fallback uses
the real transform input for all-real samples and converts the result to
the selected coefficient type. The tiny-interval midpoint uses the
checked sampler before numeric construction. Explicitly typed fits
check that every piece has the same component width.

The legacy tuple sampler packs each point into the selected matrix type.
This avoids widening a temporary collection when the complex-coordinate
retry changes the return type. Native custom refinement captures both
callables concretely. The opaque packet still has one type per numeric
signature and keeps the method world from its construction.

The precompile workloads exercise a scalar callback on the default and
mapped domains and the three-argument technology call with explicit
storage metadata. Ordinary construction defers inference of the
splitting worker. The legacy fit receives the chosen technology and an
explicit storage selector at the preference boundary, so inference can
work on a single numeric variant.

The nine prototype coefficient matrices that widened storage belong to
five callbacks. The default and explicit fits each widen one matrix
for `complex_zero`, `independent_known`, `independent_dynamic` and
`later_interval`. The first two callbacks return complex values by
construction, `independent_dynamic` returns a complex value at the
independent test points, and `later_interval` returns complex values
on the right interval. The ninth matrix belongs to `breakpoint_only`,
which returns a complex value at the left endpoint.
The replay passed 724 comparisons and preserved the lengths and numeric
bits of all 81 coefficient matrices.
The single-thread benchmark replay matched all 86 base fingerprints
and all 86 MATLAB R2025a results. It also matched 930 coefficient
arrays bitwise across the 53 cases that return coefficients.

A targeted FFTW 3.3.8 replay passed 1,621 assertions over 324 first- and
second-kind transform fixtures. The 21 first-kind fixtures with all-real
complex input changed in the forward transform and the subsequent
inverse transform. The forward transform removed roundoff in the
imaginary coefficients. Across the changed arrays, the largest
difference divided by `max(1, maximum(abs, base))` was `3.65e-16`.
All other transform arrays matched bitwise after promotion to a common
type.

On the initial pinned diagnostic pair, timed compilation put the first
`chebfun` call at 461 ms on the base and 1,002 ms before these fixes.
The latter trace included 361 ms in the piece constructor, 215 ms in
the technology constructor, 135 ms in the legacy fit and 161 ms
across two compiler methods for return-type and opaque-closure
inference. SnoopCompileCore showed 146 ms of inference in the unused
splitting branch on the base. After deferring splitting, the remaining
legacy-fit trace still included both real and complex attempts, which
led to separating them at the storage selector.

Unfiltered JET probes on Julia 1.13.4 and 1.11.9 report zero diagnostics
in the typed tuple samplers and custom refiners for both element types.
On Julia 1.13.4, the optimized adapter bodies and refiner thunks contain
no generic Julia calls. The adaptive-loop report still identifies
the saved opaque-pointer invocation at `_chebtech_sample`. The
unfiltered transform and loop reports also retain the inherited Base
task, exception and FFTW plan-destruction diagnostics.

On the second-review build, cold precompile took 560.53 s versus
610.83 s for a fresh build of the base. Both builds used CPUs 4 and 5,
two precompile tasks, one Julia and BLAS thread, and the same 89
staged dependency images. The local package images use 294.299 MiB
versus 307.518 MiB on the base.

The isolated umbrella probes excluded package import and alternated
the two revisions in five fresh processes per entry. The default fit
used CPU 0. The mapped fit used CPU 7 and three fresh lambda types
that each evaluated the same exponential. Times below are medians
in milliseconds.

| Entry | Base first | Gate 1 first | Base subsequent | Gate 1 subsequent |
| --- | ---: | ---: | --- | --- |
| `chebfun(x -> sin(5x))` | 459.27 | 332.91 | 26.95, 26.88, 26.97 | 42.68, 41.48, 42.86 |
| `chebfun(x -> exp(x), [0, 1])` | 478.69 | 350.93 | 37.85, 38.00, 39.01 | 46.12, 44.55, 43.90 |

The default probe emitted 19 first-call trace entries on the base and
18 on Gate 1, with four and six package-owned entries respectively.
The mapped probe emitted 23 and 22 entries, with six and eight
package-owned entries. Neither Float64 probe compiled unrelated
precision workers. The adaptive fit signature contains the numeric
buffer and packet types, with callback specialization confined to
the short adapters.

The probes and raw traces are in `/tmp/codex-simplify1/fix2`. The
`firstcall.sh` script accepts `SIMPLIFY1_FIRST_CPU` and
`SIMPLIFY1_FIRST_MODES` to repeat each pairing. The cached umbrella
import on CPU 0 was 4.981 s for the base and 5.339 s for Gate 1.

Three additional pinned pairs measured new-closure medians of
16.76, 17.30 and 16.80 ms for `chebfun2`, and 23.78, 14.65 and
14.44 ms for same-shape linear ChebOp solves. The first calls for
these workloads took 1.000 s and 4.503 s on Gate 1, compared with
1.289 s and 5.840 s on the base. The nonlinear ChebOp first call
took 2.351 s versus 2.416 s on the base.

The paired 86-case single-thread benchmark used CPU 7. Its first-call
sum was 50.881 s versus 55.418 s on the base. The warm geometric mean
was 0.926 and the largest ratio was 1.110. Every case had enough
samples and agreed with MATLAB. The benchmark workers loaded Chebfun
before BenchmarkTools on both revisions to reuse the matching
numerical package images.

The eight-thread pair used CPUs `0,2-3,5-7,28-29` and eight
threads each for Julia, FFTW and BLAS. Its first-call sum was
50.501 s versus 54.778 s on the base. All 86 results agreed with
MATLAB, and the Julia fingerprints matched the base bitwise.
The raw warm geometric mean was 0.923. Three additional pairs
retested eight outliers. Seven came under the limit in those
pairs. The remaining case, `legpts`, uses the same qualified
FastGaussQuadrature worker and allocates 2,425,488 bytes per call
on both revisions. Five isolated pairs of the same case brought
its median ratio to 0.997. With these retests, the eight-thread
warm geometric mean was 0.882 and the largest ratio was 1.122.
The paired case results are in `runs/simplify1/{base,gate}-fix2`
and the retests use the `fix2-outlier` and `fix2-leg` labels.

The pinned quadrature probes matched all 11 fingerprints. Hermite
recurrence and asymptotics fell from 608.98 and 521.15 ms to 4.42
and 4.63 ms. Jacobi asymptotics fell from 347.97 ms to 10.97 ms, and
the boundary rule fell from 335.32 ms to 56.05 ms. Laguerre
Golub–Welsch fell from 57.53 ms to 33.42 ms. Five fresh paired
retests put the Laguerre GLR rule at 34.84 ms versus 34.96 ms,
and the recurrence at 8.90 ms versus 8.77 ms. The logs are
`quadrature-cpu1-summary.log` and `quadrature-lag-retests.log`.

The dispatcher covered all 46 numerical components with 13,543
passes and two existing broken or skipped checks. The scratch volume
filled during the run, so the completed component logs were retained
and the outstanding components were rerun with output streamed
directly. The final counts are in `fix2/component-counts.md`.

Standalone passes were 6,907 in Core, 3,230 in 1D, 2,412 in Operators,
2,296 in Multivariate, 1,457 in Geometries and 77 in Spin. The native
suites passed 3,114 and 3,039 checks on Julia 1.13.4 and 1.11.9. The
umbrella passed 263 checks, and the FFTW 3.3.8 regressions passed 77.

### Third review

Legacy 1D composition passes real arrays to callbacks when all sampled
imaginary parts are zero. The conversion applies to breakpoint values
and to samples evaluated during splitting. The smooth interior path
uses the existing real projection in the coefficient-to-values transform.
The input fit retains its selected coefficient and breakpoint storage.
The new `test_log.jl` and `test_compose_unary.jl` regressions cover a
real-valued ComplexF64 fit with `reallog` and a Float64-only callback.
Both reproduced a `MethodError` before the change. MATLAB R2025a
returned `-0.26706278524904514` for the logarithm at `0.25` and
`[1.375, 1.53125, 1.625]` for the doubling callback at
`[-1, 0.25, 1]`.

The stacked JET run reproduced the same diagnostics for both numeric
types, with the annotated opaque-pointer call and the inherited Base
and FFTW diagnostics. The production world-age probe passed all nine
checks on each of Julia 1.13.4 and 1.11.9.

Five alternating fresh pairs per entry used CPU 7, Julia 1.13.4,
one Julia and BLAS thread, and cached package images. First calls
exclude import. Each subsequent column lists three medians for
type-distinct callbacks. Times are in milliseconds.

| Entry | Base first | Gate 1 first | Base subsequent | Gate 1 subsequent |
| --- | ---: | ---: | --- | --- |
| `chebfun(x -> sin(5x))` | 446.79 | 322.11 | 27.22, 26.34, 26.40 | 41.71, 41.51, 42.14 |
| `chebfun(x -> exp(x), [0, 1])` | 468.97 | 334.03 | 40.06, 40.95, 37.20 | 43.72, 43.46, 44.01 |

The Float64 construction traces contained no unrelated precision
workers. One default and three mapped subsequent-call samples exceeded
50 ms. The three mapped samples came from the same process and all
six subsequent-call medians were under 50 ms.

Cached umbrella import times for the five alternating pairs per entry
were as follows, in seconds. The default median increased by 0.99%
and the mapped median by 1.26%.

The import medians in seconds were 4.893 and 4.941 on the default domain,
and 4.920 and 4.982 on the mapped domain.

The base timing cache contains 307.486 MiB of local package images.
The review cache contains 294.305 MiB, including the two reused Core
images. Rebuilding the eight affected images took 372 s with the
other 91 dependencies cached. The paired cold builds are recorded in
the second review. The scripts, test logs and timing traces for this
round are under `/tmp/codex-simplify1/fix3`.

Three fresh pairs on CPU 1 measured first calls of 1,265.62 to
971.55 ms for `chebfun2`, 5,344.65 to 4,307.90 ms for the linear
ChebOp solve, and 2,226.54 to 2,210.03 ms for the nonlinear solve.
The `chebfun2` subsequent-closure medians were 17.86, 17.18 and
17.39 ms. The same-shape linear ChebOp medians were 17.84, 14.62
and 14.31 ms.

Both full benchmark configurations matched 86/86 retained MATLAB
R2025a results and all 86 base fingerprints bitwise. The coefficient
replay matched all 930 arrays from the 53 coefficient-bearing cases
bitwise. The prototype replay passed all 724 comparisons and matched
the shapes and numeric bits of all 81 coefficient matrices, with the
nine storage widenings documented in the second review.

| Benchmark configuration | Base first-call sum | Gate 1 first-call sum | Warm geometric mean | Largest warm ratio |
| --- | ---: | ---: | ---: | ---: |
| Single thread | 58.232 s | 53.216 s | 0.938 | 1.146 |
| Eight threads | 51.435 s | 46.114 s | 0.931 | 1.134 |

The paired replay used CPU 7 for one thread and CPUs
`0,2-3,5-7,28-29` for eight threads. The raw warm geometric means
were 0.967 and 0.933. The table substitutes three fresh retest
pairs for each case that initially exceeded 1.15. The eight-thread
`dct` ratio was 1.158 after three pairs. Five isolated pairs on
the same CPU set gave a ratio of 0.828 and brought the ratio of
the medians over all eight retest pairs to 1.108. The full case data
and retests are in `runs/simplify1/{base,gate}-fix3*`.

The full dispatcher passed 13,548 checks, with two existing broken or
skipped checks. Standalone 1D passed 3,235, the native suites passed 3,114
and 3,039, and the umbrella passed 263.

The two regression files also passed 22 assertions per Julia version.
The split-resampling and mixed real/complex composition probe passed
eight assertions. The two documented broken or skipped checks are in
the integrated `chebfun` and `chebfun3t` components.

### Fourth review

The first-kind FFT fallback passes its real precision as a static
parameter in both directions. Julia 1.11.9 previously inferred `Any`
because the rotation comprehensions captured a `DataType`. The eight
new inference assertions exercise the FFT fallback directly for
`Float32`, `Float64`, `ComplexF32`, and `ComplexF64`. The shared fit
and both transform directions infer their coefficient or sample buffers
on both supported Julia versions.

The strict check selects real or complex ordering before entering the
row reduction. The reduction uses the index from MATLAB's maximum
comparison to read a scalar of known type. Both branches infer
`Int`, and JET reports zero diagnostics at the reduction. The
existing signed-cutoff regression still returns `(true, 2)`, as did
the R2025a replay with a small imaginary entry removed by thresholding.

The inference sweep also exposed mixed-storage broadcasts during
complex quotient refinement and a widening custom convergence result
on Julia 1.11.9. Quotient division now specializes on the selected
operand buffers. The custom convergence packet returns one concrete
record with an optional tolerance vector. The rotation, resampling,
and convergence fixes retain the original FFT grouping, real power and
logarithm routines, and tolerance comparisons. The breakpoint sampler
and complex-storage conversion pass concrete numeric buffers across
the legacy object boundary.

The following sweep used JET 0.13.5 on Julia 1.13.4 and JET 0.9.20 on
Julia 1.11.9. The JET projects were stacked after the active package
project in `JULIA_LOAD_PATH`. The scripts save unfiltered JET reports and
optimized typed IR under `/tmp/codex-simplify1/fix4`.
`sweep.jl`, `sweep-facade.jl` and `sweep-quadrature.jl` contain the
probe inputs. `sweep-summary.tsv` lists the logs and assertion counts.

| Sweep | Signatures covered |
| --- | --- |
| Sampling | Native and legacy scalar, tuple and `VecOp` factories, packets, captured adapters, initial and full-grid samplers, custom refinement and convergence, and an always-throwing callback |
| Fitting | Both bases, native and legacy shared fits, both refinement regimes, fixed-length and contour construction, independent sample checks, convergence rules, legacy typed restart attempts, irregular fallback and quotient refinement |
| Grids and transforms | Both grid families, both transform directions and embedding fallbacks, vector and matrix native series, FFT and inverse FFT matrices and vectors, FFT and R2R workspace leases, interpolation, parity and root subdivision buffers |
| 1D | Default and fixed-type `chebfun`, mapped and split intervals, fixed grids, widening and width restarts, breakpoint assembly and sampling, coefficient and point-value accessors, quasimatrices and composition |
| Quadrature | Public selectors and selected Laguerre, Hermite and Jacobi rules, Laguerre RH table variants, and Jacobi interior and endpoint kernels |

The sweep covered 417 signatures on each Julia version with
`Float64` and `ComplexF64` for the supported buffer layouts. All 271
explicit return-type checks passed on each compiler. All eight
shared-fit probes per Julia version reported only the annotated
opaque invocation and inherited Base and FFTW diagnostics. The
scalar, tuple, `VecOp`, custom refinement and custom convergence
adapters had zero runtime dispatch. The quotient adapter also
reported the FFT library paths. Callback factories, mutable
preferences, breakpoint assembly and fallback construction retain
their legacy dispatch boundaries. The real-root probes still
report the inherited recursive and Clenshaw paths.

The typed Laguerre expansion fills the Bessel weights in a real
buffer. All 18 tested node and weight pairs, including compact rules,
matched the base bitwise. The Laguerre RH region workers and Hermite
recurrence and asymptotic workers had concrete numeric results.
The Jacobi interior and boundary probes retained the inherited
collocation, barycentric interpolation and task diagnostics. The
quadrature selector dispatch occurs at the typed `_quadrature_run`
boundary.

The R2025a kernel tests passed 187 checks. The FFTW 3.3.8 transform
replay passed 1,621 assertions over 324 fixtures. The 42 changed
arrays relative to the base are the same all-real complex first-kind
fixtures recorded in the second review, with a maximum scaled error
of `3.65e-16`. The round-four changes preserved all their bits
relative to the pre-review candidate.

The cold build used CPUs 4 and 5, two precompile tasks, one Julia
and BLAS thread, and the same 89 staged dependencies for both
revisions. The base built 10 local package and extension images in
603.24 s, totaling 307.945 MiB. Gate 1 built them in 533.85 s,
totaling 296.698 MiB.

Five alternating fresh umbrella pairs per entry used Julia 1.13.4
and CPU 7. The fit times exclude import. Each subsequent-call
column gives medians for three distinct callback types in the same
process, in milliseconds.

| Entry | Base first | Gate 1 first | Base subsequent | Gate 1 subsequent |
| --- | ---: | ---: | --- | --- |
| `chebfun(x -> sin(5x))` | 467.20 | 331.04 | 28.04, 26.61, 26.52 | 42.36, 43.31, 42.88 |
| `chebfun(x -> exp(x), [0, 1])` | 475.29 | 323.81 | 37.21, 37.14, 37.71 | 44.39, 44.20, 44.09 |

Two subsequent calls in the third default-domain Gate 1 process
measured 50.48 and 51.54 ms. All six subsequent-call medians were
below 50 ms. The Float64 traces had zero unrelated precision
workers and the adaptive loop signature used the numeric packet
type. The first call's trace count went from 19 to 17 for the
default domain and from 23 to 21 for the mapped domain.
`fix4/timing-summary.log` records the total, package-owned and
callback-specific counts by phase for all five pairs.

The import medians in seconds were 5.851 and 5.178 on the default domain,
and 4.926 and 5.168 on the mapped domain.

The 11 pinned quadrature probes matched their base fingerprints.
Laguerre Golub–Welsch moved from 48.06 to 32.66 ms. Hermite
recurrence and asymptotics moved from 616.73 and 521.57 ms to
5.27 and 5.18 ms. Jacobi asymptotics and the boundary rule moved
from 318.73 and 349.68 ms to 11.41 and 53.79 ms. The selective
trace for each case is in `fix4/quad`.

Five additional pinned solver pairs gave first-call medians of
4.243 s on the base and 5.525 s on Gate 1 for the linear solve
following the fit probes. The timed trace showed additional
compilation of the workload closure, `diff(::ChebFun, ::Int)`,
and the linearization product. The nonlinear solve took 2.204
and 2.325 s respectively. The linear solve alone took 4.955 and
5.771 s over five pinned pairs after importing the umbrella.
Three pinned pairs after importing ChebfunOperators and Chebfun1D
gave 7.303 and 6.127 s. All of these runs returned the same
sampled solution value. Adding the exact variable-coefficient
solve to the ChebfunOperators workload in a scratch build gave a
median of 8.935 s after umbrella import.
The same-shape linear solve's subsequent callback medians were
19.37, 14.73 and 14.68 ms on Gate 1. The `chebfun2` subsequent
callback medians were all below 22 ms.

The paired full benchmark runs matched all 86 base fingerprints
and all 86 retained MATLAB R2025a reference results in each thread
configuration. All 930 arrays from the benchmark coefficient dump
matched the base bitwise. The prototype comparison passed 724
assertions. It matched the numeric
bits and lengths of all 81 coefficient matrices. The nine storage
widenings came from the same complex-returning callbacks recorded in
the second review.

| Benchmark configuration | Base first-call sum | Gate 1 first-call sum | Warm geometric mean | Largest warm ratio |
| --- | ---: | ---: | ---: | ---: |
| Single thread, CPU 7 | 52.126 s | 48.628 s | 0.959 | 1.131 |
| Eight threads, CPUs `0,2-3,5-7,28-29` | 58.021 s | 55.866 s | 0.899 | 1.221 |
| Eight threads, CPUs `8-15` | 51.264 s | 47.717 s | 0.913 | 1.132 |

The raw warm geometric means were 0.981, 0.927 and 0.923. Each case
whose initial ratio exceeded 1.15 ran again in three alternating
fresh pairs. `ballfun_poisson` remained above 1.15 on the original
eight-thread split-socket CPU set. The ratio of median times across
all eight retests on those CPUs was 1.221. Allocations fell from
92,912 to 44,843 and the best sample was faster in every pair.
Four fresh, non-overlapping pairs confined to CPUs `8-15` on a
single socket gave a ratio of 0.897 for `ballfun_poisson`. The full
replay on that socket matched all 86 MATLAB results and base
fingerprints. Its two warm outliers, `ratinterp` and
`linear_bvp_values`, measured 0.858 and 0.991 in the retests.
The timing rows are in `runs/simplify1/{base,gate}-fix4*`.

The dispatcher passed 13,548 checks with two existing broken or skipped
checks. Standalone passes were 6,915 in Core, 3,235 in 1D, 2,412 in
Operators, 2,296 in Multivariate, 1,457 in Geometries and 77 in Spin. The
native suites passed 3,122 and 3,047, and the umbrella passed 263.

On each Julia version, the world-age probe passed nine assertions,
the composition boundary probe passed eight, and the cutoff probe
passed 12. The cutoff probe checked optimized LLVM for generic
Julia calls in both storage paths. `make docs` passed with a
Documenter search-index size warning.

### Fifth review

The first-kind inverse FFT sends exactly real coefficients through the
real kernel and converts the samples back to the selected type for native
fits. In the FFTW 3.3.8 reproduction, the largest imaginary residual fell
from `2.79e-16` to zero. The same fit now works with `reallog` and a
Float64-only `compose` callback. Its coefficients retain ComplexF64
storage. R2025a gave 1.1890699311119191 and 6.5680508333754828 at 0.25.

The legacy construction audit covered custom refinement's previous grid,
the happiness hook's samples and temporary technology object, both inverse
Chebyshev transforms, and the grid and between-grid paths for unary and
binary composition. The 1D audit also covered breakpoint and split
samples, composition of two Chebfuns, mixed singular composition,
the real comparisons in root jumps and `atan2`, and the samples used by
the monotone inverse. Core projects exactly real coefficient storage for
legacy root filters, the real colleague algorithm, extrema and the
constant endpoint-decay test. Each projection occurs at the consuming
boundary. The original coefficient and point-value buffers retain their
types and dimensions.

Ordinary legacy fits with custom happiness or refinement hooks enter
the shared adaptive kernel. The callback packets use the legacy first
refinement call with an empty matrix and pass real arrays when the
samples are exactly real. The convergence packet receives the current
scale through its typed arguments and supplies the MATLAB-style row in
the hook data. A custom refiner owns its grid and supplies the batch to
the compatibility path if the width changes. The built-in resampling
path still replays the exposed grid and verifies the observed shape.

The shared loop, native scalar entry and legacy restart carry the basis
as a static type parameter. The vector transform method always uses the
native path. A legacy matrix transform keeps its original batching
policy. A typed sampler carries the legacy grid settings through the
restart, so the grid and buffer types remain visible together.

The stacked JET and optimized IR sweep ran 417 signatures and passed
271 explicit return-type checks on each of Julia 1.13.4 and 1.11.9.
It covered the sampling adapters, shared fitting and compatibility
entries, grids and transforms, 1D facade, and quadrature selectors and
kernels listed in the fourth review. Each compiler also passed the 32
supplemental scalar-loop and hook checks, 24 typed legacy width-replay
checks, and nine production callback ABI checks. The full reports are
under `/tmp/codex-simplify1/fix5/sweep`.

The vector and matrix fit loops have no numeric dispatch in JET. The
reports retain Base and FFTW diagnostics and the annotated opaque
sampling, refinement and convergence calls. The width replay returns
`Matrix{Float64}` or `Matrix{ComplexF64}` for either Chebyshev basis. Its reports
only reach the cold callback classifier and the erased user callback in
`_chebtech_legacy_samples` before the typed batch transfer.

SnoopCompile traced the linearization product's invalidation through
`times` and `overlap`. Capturing the reassigned operands in the piece
comprehension boxed them. Inference then reached quasimatrix domain
merging and sorting a `Vector{Any}`, with backedges into ArrayLayouts,
LazyArrays, FillArrays and geometric code. The product now captures the
piece arrays, binds the periodic conversion result at the cold
constructor call and uses Float64 breakpoint vectors in overlap. The
umbrella's numerical workload also rehearses a variable-coefficient
linear solve after the full method table loads.

The isolated linear solve took 5.176 s on the base and 4.450 s on
Gate 1. These are medians from five alternating fresh pairs on CPU 5,
with umbrella import excluded. In every Gate 1 trace both the
two-argument derivative and the linearization product reused their
specializations. The solution fingerprints matched.

The same five-pair protocol measured the two constructor probes. Times
are in milliseconds and exclude import. The three subsequent calls
use distinct callback types in each process.

| Entry | Base first | Gate 1 first | Base subsequent | Gate 1 subsequent |
| --- | ---: | ---: | --- | --- |
| `chebfun(x -> sin(5x))` | 473.89 | 331.70 | 27.01, 26.50, 26.54 | 42.65, 42.06, 42.13 |
| `chebfun(x -> exp(x), [0, 1])` | 495.23 | 345.65 | 40.50, 39.80, 40.43 | 46.12, 46.02, 46.82 |

Five additional alternating pairs on CPU 5 ran `chebfun2` and the
linear and nonlinear ChebOp solves after the 1D constructor probes.
Times are medians in milliseconds, with import excluded.

| Entry | Base first | Gate 1 first | Gate 1 subsequent |
| --- | ---: | ---: | --- |
| `chebfun2` | 1239.12 | 1042.55 | 16.95, 17.41, 16.95 |
| Linear ChebOp solve | 4317.33 | 3836.97 | 17.96, 13.79, 13.80 |
| Nonlinear ChebOp solve | 2271.20 | 2149.36 | |

The first-call trace had 19 and 17 entries on the default domain and
23 and 21 on the mapped domain. Neither Float64 probe compiled an
unrelated precision worker. The adaptive loop signature carries the
basis, numeric buffers and callback packet types. The largest individual
new-closure times were 44.38 ms for the isolated default-domain probe
and 48.30 ms for the isolated mapped-domain probe.

The import medians in seconds were 4.951 and 5.079 on the default domain,
and 4.941 and 5.035 on the mapped domain.

Cold precompile on CPUs `2,3` took 653.35 s on the base and 613.16 s
on Gate 1. Each build used two precompile tasks, one Julia and BLAS
thread, and the same 89 staged dependency images. The 10 local images
totaled 308.089 MiB and 294.528 MiB respectively.

All 11 paired quadrature fingerprints matched. First calls in
milliseconds fell from 48.65 to 34.03 for Laguerre Golub–Welsch,
634.28 to 4.80 for Hermite recurrence, 537.79 to 5.25 for Hermite
asymptotics, and 335.32 to 10.99 for Jacobi asymptotics. The Jacobi
boundary rule moved from 545.39 to 83.49 ms. The other traces and
per-case timings are in `fix5/quad`.

The FFTW 3.3.8 regressions passed 89 checks on each Julia version,
and the MATLAB R2025a kernel run passed 187 checks. The 324-fixture
FFTW 3.3.8 transform replay passed 1,621 checks. The 42 all-real
complex first-kind coefficient and sample arrays still differ from
the base within a scaled error of `3.65e-16`. The legacy inverse
projects three length-one outputs to real samples. The replay promotes
both sides for bitwise comparison, where only the imaginary zero's
sign differs. All 930 benchmark
coefficient arrays matched the base bitwise. The prototype replay
passed 724 checks. All 81 coefficient matrices retained their lengths
and numeric bits. The nine ComplexF64 storage changes came from
complex-returning callbacks. The remaining 72 matched the base type.

The dispatcher passed 13,580 checks with two existing broken or skipped
checks. Standalone passes were 6,931 in Core, 3,267 in 1D, 2,412 in
Operators, 2,296 in Multivariate, 1,457 in Geometries and 77 in Spin. The
native suites passed 3,138 and 3,063, and the umbrella passed 263.

The full benchmark interleaved base and Gate 1 case by case in fresh
Julia 1.13.4 processes, on CPU 5 for one thread and CPUs 8–15 for eight
threads. It used the original timing budgets. The comparisons use the
saved MATLAB R2025a results for each configuration.

| Configuration | MATLAB agreement | Base first-call sum | Gate 1 first-call sum | Warm geometric mean | Largest warm ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| One thread | 86/86 | 49.085 s | 46.532 s | 0.933× | 1.111× |
| Eight threads | 86/86 | 48.584 s | 45.289 s | 0.914× | 1.148× |

All 86 fingerprints matched the base bitwise in both pairs. Each warm
case met the limit in the full run. The raw timing and comparison logs
are under `/tmp/codex-simplify1/fix5/bench`.

Tracked `src` lines exclude tests and extensions, as in the baseline
inventory.

| Package | Base | Gate 1 |
| --- | ---: | ---: |
| ChebfunCore | 21,778 | 22,337 |
| Chebfun1D | 28,091 | 28,264 |
| ChebfunOperators | 22,024 | 22,024 |
| ChebfunMultivariate | 17,606 | 17,606 |
| ChebfunGeometries | 13,487 | 13,487 |
| ChebfunSpin | 3,311 | 3,311 |
| Chebfun | 1,988 | 1,988 |

### Sixth review

The first complete batch selects storage when inference leaves the type
open. The stateful callback sees grids of 17 and 2 points and evaluates
to `0.0625`. Later type widening still replays construction. Legacy
happiness hooks can reject a batch with an unused cutoff, and ChebTech2
finalizes with the terminal refinement batch. Both values match R2025a
(`1.0625` and `10.0625`). Mixed periodic composition projects exactly
real callback inputs. Fixed-type `VecOp` fits validate raw layout.

A shrinking replay carries a concrete scale vector, preserving singleton
broadcasting. Standard and Classic matched all 90 base coefficients
bitwise on an asymmetric scale fixture. Legacy extrapolation uses concrete grids,
and compressed Laguerre slices use `UnitRange{Int}`. The full stacked
JET and optimized IR sweep ran 417 signatures and passed all 271 explicit
return-type checks on each Julia version. That includes sampling, fits,
restarts, transforms and leases, the 1D facade, and quadrature. The
migrated loops retained concrete buffers. Diagnostics at the opaque
callback and cold compatibility boundaries remain annotated.

The numerical dispatcher passed 13,603 checks with two existing skips.
The 930 benchmark arrays matched bitwise. The 724-check prototype replay
preserved lengths and numeric bits in all 81 coefficient matrices. Nine
widened because their callbacks returned complex values. The FFTW 3.3.8
transform replay passed 1,621 checks with the existing rounding and
signed-zero differences (`3.65e-16` maximum scaled error).

The repeated full benchmark pairs used CPU 0 and CPUs 8–15. Both agreed
with R2025a on 86/86 cases and matched all base fingerprints. Warm
outliers were retested in three pairs using the median of their ratios.

| Configuration | Base → Gate 1 first-call sum (s) | Warm geometric mean | Largest warm ratio |
| --- | ---: | ---: | ---: |
| One thread | 49.712 → 48.664 | 0.926× | 1.074× |
| Eight threads | 54.066 → 52.079 | 0.889× | 1.122× |

Five quiet pairs on CPU 31 gave default and mapped constructor medians
of 452.05 → 362.42 ms and 468.70 → 371.48 ms. Subsequent closures stayed
below 44.4 ms. Imports rose from 4.879 to 4.993 s and 4.914 to 5.036 s.
Float64 traces retained precision isolation. CPU 5 pairs measured the
isolated linear solve at 5.062 → 4.789 s and ChebFun2 at 1.198 → 0.999 s.
The linearization product and derivative reused their specializations.
Periodic roots retained additional first-kind fit compilation. All 11
quadrature fingerprints and three compressed Laguerre fixtures matched.

Matched cold builds took 559.62 → 636.75 s and image sizes were
307.832 → 297.205 MiB. Tracked Core and 1D source grew from 21,778 to
22,388 and 28,091 to 28,289 lines. Other package counts match the fifth
review table. Raw results are under `/tmp/codex-simplify1/fix6`.

### Final review

The inferred `chebfun` entry restores the legacy storage convention at
object assembly. Each piece whose coefficients are exactly real uses
Float64 storage. The existing `ChebFun` constructor applies the same
rule to the breakpoint matrix. The typed fit still keeps its inferred or
promoted buffers through sampling, refinement and convergence. Explicit
`chebfun(ComplexF64, ...)` and native `approximate` retain their selected
storage. Gate 2 moves the inferred entry to that convention when the
typed representation and generic consumers land.

The `measure` regression returns `2.0` on the default entry, as in R2025a.
Gate 2 covers `measure` on explicitly complex storage containing real
values. Default-only projections were removed from the 1D real comparisons,
monotone inverse, composition of two Chebfuns, mixed singular and
periodic composition, and Core's legacy root and endpoint-decay paths.
The smooth `compose` and `reallog` regressions still exercise the explicit
ComplexF64 path. Custom refinement and happiness hooks still see real
data where appropriate because they run before legacy object assembly.
The shared transform kernels retain their real-data handling.

Fixed-type pointwise fits check raw callback layout, including the
dimensions of returned arrays or tuples, before sample packing. The
same check covers breakpoint evaluations. Both element types reject
the reported scalar-to-tuple change and the added vector-to-matrix and
tuple-width changes. The tests in `test_smooth_callbacks.jl` now expect
the base's storage in default fits. The added `test_log.jl` and
`test_compose_unary.jl` regressions use the explicit typed entry to keep
exercising complex storage. Numerical assertions and tolerances stay.

The prototype replay passed 766 comparisons. All 81 coefficient
matrices matched the base in length and numeric bits. All default fits
also matched the base in coefficient and breakpoint storage type. Four
explicitly typed matrices retained complex storage for real values,
in `complex_zero`, `independent_known`, `independent_dynamic`, and the
first piece of `later_interval`. Those fixtures request `ComplexF64`.
The maximum numeric difference in the replay was zero.

The original isolated `ode45` trace spent about 1.20 s compiling the
legacy adaptive fit with the dense output convergence hook. The Operators
workload now calls the public entry with default settings and with
`odeset` options. After loading the umbrella, the trace still showed
recompilation of the wrapper and a missing compiled specialization for the
hook fit. The FastTransforms extension requests that specialization and
executes both public construction paths after all package methods load.
The diagnostic trace no longer recompiles the solution wrapper and spends
about 0.67 s compiling the remaining part of the fit specialization.
Both workloads run the existing solver and convergence checks.

The stacked JET and optimized IR sweep covered 417 signatures and
271 explicit return-type checks on each of Julia 1.13.4 and 1.11.9.
It covered scalar, tuple and `VecOp` sampling, native and legacy fits,
grids, transforms and workspace leases, 1D construction and accessors,
and selected quadrature workers. All explicit return-type checks
passed. The shared numerical loops retained concrete buffers with the
previously annotated opaque calls and inherited library diagnostics.
The added pointwise adapter probes passed 24 checks per version for
scalar, tuple, vector and matrix returns, with zero JET diagnostics.

R2025a passed 187 source checks. The FFTW 3.3.8 replay passed 1,621
comparisons over 324 transform fixtures. The 42 changed first-kind
arrays and three length-one signed-zero differences match the earlier
replay, with a largest scaled error of `3.65e-16`.

| Package | Base tracked `src` lines | Gate 1 |
| --- | ---: | ---: |
| ChebfunCore | 21,778 | 22,382 |
| Chebfun1D | 28,091 | 28,315 |
| ChebfunOperators | 22,024 | 22,023 |
| ChebfunMultivariate | 17,606 | 17,606 |
| ChebfunGeometries | 13,487 | 13,487 |
| ChebfunSpin | 3,311 | 3,311 |
| Chebfun | 1,988 | 1,988 |

The isolated timings are medians from five alternating fresh process
pairs on CPU 0 with Julia 1.13.4 and one Julia and BLAS thread. The
first-call timers exclude package import.

| Entry | Base first (ms) | Gate 1 first (ms) | Gate 1 subsequent callbacks (ms) |
| --- | ---: | ---: | --- |
| `chebfun(x -> sin(5x))` | 472.15 | 383.28 | 42.91, 42.84, 43.44 |
| `chebfun(x -> exp(x), [0, 1])` | 491.18 | 389.64 | 45.40, 45.18, 45.75 |
| `chebfun2` | 1,644.90 | 1,050.80 | |
| Linear ChebOp solve | 5,251.70 | 4,897.50 | |
| `ode45` with options | 2,073.70 | 1,462.50 | |
| `ode45` with defaults | 1,654.80 | 1,429.20 | |

Each subsequent time is the median for a distinct closure type. The
largest individual subsequent times were 45.20 ms on the default domain
and 48.46 ms on the mapped domain. The first Float64 traces contain
17 entries on the default domain and 21 on the mapped domain, versus
19 and 23 on the base. They contain zero unrelated precision workers.
The adaptive loop specializes on the basis, buffers and typed callback
packet, with the user's callable type confined to the short adapters.

| Pair | Default base import (s) | Default Gate 1 (s) | Mapped base import (s) | Mapped Gate 1 (s) |
| --- | ---: | ---: | ---: | ---: |
| 1 | 4.924 | 4.958 | 4.935 | 4.974 |
| 2 | 4.843 | 5.100 | 4.910 | 5.011 |
| 3 | 4.962 | 5.342 | 5.051 | 4.953 |
| 4 | 4.834 | 5.120 | 4.862 | 4.963 |
| 5 | 4.884 | 5.045 | 4.880 | 5.215 |
| Median | 4.884 | 5.100 | 4.910 | 4.974 |

The three-pair CPU 3 quadrature probes matched all 11 fingerprints.
Laguerre Golub–Welsch moved from 50.35 to 34.94 ms. Hermite recurrence
and asymptotics moved from 635.94 and 545.76 ms to 4.87 and 5.32 ms.
Jacobi asymptotics and the boundary rule moved from 323.85 and 349.16 ms
to 10.96 and 54.90 ms. The Laguerre GLR and RH medians changed by
0.35 and 0.18 ms respectively. The remaining regimes and full traces are
in `/tmp/codex-simplify1/fix7/quad`.

In the four-callback sequence, the first ChebFun2 call took 1.227 s
on the base and 1.026 s on Gate 1. Its subsequent medians were
17.58, 16.97 and 16.95 ms. The same-shape linear ChebOp medians were
18.53, 14.53 and 14.33 ms. The first nonlinear ChebOp solve took
2.255 s on the base and 2.157 s on Gate 1.

The cold builds on CPUs 4 and 5 used two precompile tasks and the
same 89 cached dependency images. The base built in 651.93 s and
Gate 1 in 605.53 s. The 10 local package and extension images
totaled 307.92 and 299.67 MiB, respectively.

The full single-thread benchmark pair used CPU 7. Both revisions
agreed with 86 R2025a reference results and each case had enough
timing samples. The first-call sum fell from 51.610 to 49.560 s.
The warm geometric mean was 0.919× and the largest case ratio was
1.102×. All 86 fingerprints and 930 coefficient arrays matched
the base bitwise.

The eight-thread pair used CPUs 8–15 and eight Julia, BLAS and FFTW
threads. All 86 cases agreed with R2025a and matched the base
fingerprints bitwise. The first-call sum fell from 48.759 to 46.765 s.
The full pair's warm geometric mean was 0.910×. The two cases above
1.15× were `dct` and `dct_type1`. Three fresh alternating pairs on the
same CPUs gave median ratios of 0.982× and 1.006×. Applying those
retests gives a warm geometric mean of 0.903× and a largest ratio
of 1.112×.

The raw benchmark results, isolated traces, return-type sweep and
build logs are under `/tmp/codex-simplify1/fix7`.

Files beyond the Gate 1 source checklist serve these parts of the gate.

| Files | Reason |
| --- | --- |
| `lib/Chebfun1D/src/{Chebfun1D,imports}.jl`, `src/{imports,exports}.jl` | Extend the shared numeric accessors and expose them through the package facades. Remove the umbrella imports for the deleted refinement helpers. |
| `lib/ChebfunCore/src/chebtech/chebtech1.jl` | Extract concrete first-kind transforms and preserve real-input FFTW parity. |
| `lib/ChebfunCore/src/chebtech/series_arithmetic.jl` | Route quotient refinement through the typed adaptive loop. |
| `lib/ChebfunCore/src/chebtech/compose.jl`, `lib/Chebfun1D/src/chebfun/arith/compose.jl` | Pass real arguments to smooth composition callbacks on the explicit complex storage path. |
| `lib/Chebfun1D/src/chebfun/arith/times.jl`, `lib/Chebfun1D/src/chebfun/core/domain.jl` | Restore cached linearization arithmetic after the first-call trace exposed boxed operands. |
| `lib/ChebfunOperators/src/precompile.jl`, `ext/ChebfunFastTransformsExt.jl` | Exercise the linearization and dense ODE construction workloads used by the first-call probes. |

### Closing review

Legacy Chebyshev fits apply the coefficient storage rule at ChebTech
assembly. The same rule covers smooth, fixed-length, cell, local type
retry, split, and compatibility-resume fits for both technologies.
The audit also covered standalone ChebTech constructors and `populate`,
mapped and singular pieces, the short-interval midpoint path, numeric
and coefficient imports, and post-fit merging and truncation. Sample
and coefficient buffers in the shared fit keep their inferred or
promoted type. The explicit typed entry still preserves complex
coefficients and breakpoint values, and the native entry retains its
typed coefficients. The standalone technology adapter also honors a
fixed element type supplied through its construction data. The width
restart and shrinking-grid probes exercise this case.

Direct calls to `refine` and `happinessCheck` pass the supplied sample
matrix to custom hooks. The adaptive hook packets and the compatibility
fit adapter project their own exactly real buffers on the way to legacy
hooks. The regression checks exercise both Chebyshev technologies,
including the local retry from the cell form of `chebfun`.

The first-kind public inverse transform uses the base precision
conversion for empty and singleton inputs. A complex singleton retains
the sign of its imaginary zero. The matching forward transform and the
second-kind public transforms retain their respective base conventions.
The native series early returns preserve element type and shape.

`domain(::Quasimatrix)` passes its vector of partitions to the same
merge implementation as the public variadic `domain_merge` entry.
The merge uses concrete domain vectors and checks the endpoint
differences without a column-count-dependent concatenation. The umbrella
workload exercises mixed-partition SVD with the full method table.
The 1D workload covers split and unbounded fits, unary and binary
piecewise composition, periodic roots and Chebyshev–Padé approximation.
The umbrella workload also covers fixed grids, explicit endpoint
exponents, unbounded maps and the fits used by composition and periodic
roots. The cold-fit trace showed inference entering the fixed-grid path
and both possible sample types from the adaptive entry. A function
barrier at the fixed-grid branch dispatches to the fixed operation.
When the initial batch selects the numeric type, a second barrier
passes that batch to the fit with the selected concrete buffer type.

The stacked JET sweep and optimized IR cover 417 signatures on each of
Julia 1.13.4 and 1.11.9, with all 271 explicit return-type checks
passing. The sweep covers scalar, tuple and vectorized sampling,
legacy and native fits, transform and workspace kernels, 1D entries,
and quadrature. The supplemental probes exercise grid replay, shrinking
scale, extrapolation, callback layout and method-world preservation.
The supplemental assembly and domain-merge probes infer concrete
results, and JET reports no dispatch in the merge worker on either
version. The shared fit retains the documented opaque callback and
inherited library diagnostics.

The prototype replay passed 766 comparisons. All 81 coefficient
matrices match the base in length and numeric bits, with the same four
explicitly typed storage differences. Both Julia configurations match
all 86 R2025a benchmark cases and all 930 base coefficient arrays.
On FFTW 3.3.8, each Julia version passed 118 construction checks and
1,621 transform comparisons. Restoring the trivial inverse return
removes the three singleton signed-zero differences. The remaining 42
first-kind array differences have a maximum scaled error of
`3.65e-16`.

The historical method-world probe now checks real storage on the
inferred entry and complex storage on the explicit entry. Its
callback redefinition and value tests use the same inputs and
tolerance. The width and shrinking-grid probes retain their original
assertions. The tracked tests add regressions without changing the
existing assertions or tolerances.

| Package | Base tracked `src` lines | Closing review |
| --- | ---: | ---: |
| ChebfunCore | 21,778 | 22,412 |
| Chebfun1D | 28,091 | 28,314 |
| ChebfunOperators | 22,024 | 22,023 |
| ChebfunMultivariate | 17,606 | 17,606 |
| ChebfunGeometries | 13,487 | 13,487 |
| ChebfunSpin | 3,311 | 3,311 |
| Chebfun | 1,988 | 1,988 |

The numerical dispatcher recorded 13,649 passes across 46 components
with two existing broken or skipped checks. The umbrella suite passed
263 checks. Fresh local package images built in 554.80 s for the base
and 583.66 s for Gate 1, using CPUs 4 and 5, two precompile tasks and
89 staged dependency images. The host load at the start of each build
was 2.17 and 2.70, respectively. The ten local package and extension
images total 307.95 MiB and 302.20 MiB.

Five alternating process pairs used one Julia and BLAS thread on CPU 1
for the constructors and CPU 3 for the separate solver probes. The SVD
pairs used CPUs 8–15 and eight Julia, BLAS and FFTW threads. Timers
exclude import and fixture setup.

| Entry | Base first (ms) | Gate 1 first (ms) | Gate 1 subsequent callbacks (ms) |
| --- | ---: | ---: | --- |
| `chebfun(x -> sin(5x))` | 470.64 | 369.02 | 43.02, 42.67, 42.32 |
| `chebfun(x -> exp(x), [0, 1])` | 496.37 | 377.25 | 45.60, 48.22, 46.00 |
| `chebfun2` | 1,595.4 | 1,024.0 | |
| Linear ChebOp solve | 4,960.0 | 2,291.2 | |
| `ode45` with options | 2,029.4 | 1,220.9 | |
| `ode45` with defaults | 1,619.2 | 1,166.4 | |
| Mixed-partition quasimatrix SVD | 1,252.9 | 780.8 | |

The SVD traces show no timed recompilation on Gate 1. The single-thread
isolated Gaussian fit medians are 549.39 and 550.30 ms. The default and
mapped Float64 constructor traces contain 17 and 21 first-call entries,
with no unrelated precision workers. The largest subsequent callback
times were 46.38 ms on the default domain and 49.44 ms on the mapped
domain. In the four-callback probes, the ChebFun2 subsequent medians
were 17.93, 16.80 and 16.97 ms, and the linear ChebOp medians were
17.18, 13.72 and 13.43 ms. The nonlinear ChebOp first call went from
2.218 to 2.069 s.

| Pair | Default base import (s) | Default Gate 1 (s) | Mapped base import (s) | Mapped Gate 1 (s) |
| --- | ---: | ---: | ---: | ---: |
| 1 | 5.020 | 5.045 | 4.985 | 5.651 |
| 2 | 5.507 | 5.197 | 4.917 | 4.919 |
| 3 | 4.905 | 5.182 | 5.154 | 5.051 |
| 4 | 4.960 | 5.205 | 5.009 | 5.038 |
| 5 | 4.808 | 5.041 | 4.986 | 5.397 |
| Median | 4.960 | 5.182 | 4.986 | 5.051 |

The quadrature measurements use medians of three alternating fresh
process pairs on CPU 7, with one Julia and BLAS thread. All three
returned arrays match the base bitwise in each regime.

| First call | Base (ms) | Gate 1 (ms) |
| --- | ---: | ---: |
| `lagpts(299)` | 8.756 | 8.632 |
| `lagpts(300)` | 51.095 | 34.895 |
| `lagpts(1000)` | 34.907 | 34.838 |
| `lagpts(3000)` | 8.150 | 7.985 |
| `hermpts(20)` | 556.701 | 348.149 |
| `hermpts(21)` | 630.638 | 4.598 |
| `hermpts(200)` | 532.119 | 5.027 |
| `jacpts(99, 0.1, 2.0)` | 6.426 | 6.045 |
| `jacpts(100, 0.1, 2.0)` | 326.845 | 11.095 |
| `jacpts(100, 0.1, 0.2)` | 5.692 | 5.661 |
| `jacpts(20, 0.1, 0.2, "ASY")` | 350.011 | 52.638 |

#### Per-case first calls

The stock pairs alternated base revision `0f349f3` and Gate 1 after one
import in each process. The one-thread pair used CPU 7, and the
eight-thread pair used CPUs 8–15.
The first-call sums were 50.544 → 39.793 s on one thread
and 49.471 → 39.121 s on eight. Both configurations agreed with all
86 R2025a cases and matched all base fingerprints.

Warm cases above 1.15 in the stock pair were measured in three
alternating fresh pairs with the same pinning. The one-thread median
ratios were 1.056 for `diffmat_periodic`, 0.990 for `ultras_diffmat`
and 1.004 for `ode113`. The eight-thread `ode113` ratio was 0.986.
After replacing those ratios with the paired medians, the warm
geometric means were 0.917 and 0.899. The worst cases were
`ode15s` at 1.119 on one thread and `nufft1` at 1.104 on eight.

The isolated columns use a new base and Gate 1 process for every case.
The first pass rotated CPUs 0, 2 and 6 and kept the same pinning within
each pair. The four cases retested in isolation use five-pair
medians. This includes the unbounded Gaussian retest on CPU 1.
Its initial pair crossed both first-call regression thresholds.
No five-pair median exceeded both 15% and 50 ms.
The sum across the isolated cases fell from 118.969 to 86.148 s.
All entries below are in milliseconds and exclude import and fixture setup.

| Case | Stock 1T base | Stock 1T Gate 1 | Stock 8T base | Stock 8T Gate 1 | Isolated 1T base | Isolated 1T Gate 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `smooth_runge` | 447.2 | 367.4 | 435.3 | 360.0 | 1405.9 | 958.0 |
| `smooth_piecewise` | 141.5 | 148.4 | 125.6 | 142.3 | 1240.0 | 738.7 |
| `oscillatory_long` | 32.7 | 42.9 | 33.1 | 44.9 | 446.8 | 360.3 |
| `fixed_vector` | 95.3 | 54.2 | 95.3 | 56.5 | 1003.3 | 757.8 |
| `split_breakpoints` | 1581.3 | 1158.4 | 1520.9 | 1168.1 | 2019.3 | 1530.9 |
| `endpoint_exponents` | 326.9 | 186.0 | 315.5 | 190.8 | 823.5 | 563.1 |
| `unbounded_gaussian` | 95.9 | 66.2 | 88.1 | 64.7 | 549.4 | 550.3 |
| `unbounded_rational` | 81.1 | 104.7 | 84.4 | 106.5 | 554.0 | 554.6 |
| `trig_periodic` | 195.1 | 190.5 | 198.1 | 192.7 | 595.0 | 229.7 |
| `add` | 244.2 | 185.1 | 244.2 | 189.2 | 598.9 | 585.3 |
| `multiply` | 457.4 | 158.0 | 474.1 | 157.0 | 656.7 | 331.1 |
| `divide` | 1380.8 | 1039.3 | 1409.5 | 1060.6 | 1599.6 | 1292.8 |
| `compose_exp` | 205.8 | 247.2 | 209.9 | 242.2 | 549.6 | 337.3 |
| `compose_binary` | 257.2 | 267.2 | 264.1 | 257.2 | 802.0 | 591.8 |
| `sum` | 14.0 | 14.2 | 16.1 | 15.7 | 24.5 | 23.3 |
| `cumsum` | 831.1 | 332.5 | 864.4 | 320.0 | 1010.6 | 461.5 |
| `diff_second` | 279.4 | 106.4 | 292.5 | 107.6 | 468.3 | 165.0 |
| `norm_l2` | 382.9 | 53.5 | 383.8 | 52.2 | 567.3 | 160.8 |
| `max` | 1043.0 | 384.1 | 1003.2 | 368.9 | 1574.1 | 441.9 |
| `min` | 13.9 | 13.0 | 13.8 | 12.9 | 1509.7 | 445.7 |
| `roots_many` | 373.4 | 56.6 | 365.3 | 44.3 | 908.5 | 402.6 |
| `roots_trig` | 1313.8 | 512.7 | 1306.5 | 496.9 | 2177.0 | 845.4 |
| `roots_piecewise` | 293.5 | 298.4 | 295.3 | 296.0 | 792.2 | 624.0 |
| `quasimatrix_qr` | 838.1 | 510.0 | 885.8 | 505.2 | 1221.9 | 786.6 |
| `quasimatrix_svd` | 116.4 | 32.6 | 125.4 | 31.2 | 1273.8 | 775.1 |
| `quasimatrix_gram` | 518.1 | 454.6 | 496.4 | 406.9 | 1261.3 | 677.7 |
| `aaa` | 933.3 | 999.2 | 926.3 | 970.3 | 1160.0 | 1170.1 |
| `aaatrig` | 596.3 | 653.3 | 593.9 | 622.2 | 830.7 | 860.3 |
| `ratinterp` | 1054.8 | 561.4 | 1041.7 | 537.8 | 1167.8 | 635.9 |
| `chebpade` | 409.5 | 80.8 | 409.5 | 78.9 | 554.8 | 136.4 |
| `minimax` | 1204.0 | 1254.7 | 1130.5 | 1166.8 | 2070.1 | 1693.3 |
| `remez` | 16.3 | 16.9 | 17.1 | 16.8 | 2097.1 | 1684.2 |
| `cf` | 300.8 | 343.9 | 294.5 | 326.0 | 547.1 | 463.4 |
| `chebpts` | 31.7 | 30.4 | 30.5 | 29.7 | 46.7 | 45.9 |
| `chebpts_first` | 44.6 | 46.1 | 44.4 | 41.1 | 83.6 | 55.7 |
| `legpts` | 10.1 | 9.9 | 10.2 | 10.6 | 9.1 | 9.1 |
| `jacpts` | 921.1 | 64.9 | 868.6 | 78.6 | 1019.4 | 68.4 |
| `hermpts` | 702.1 | 21.7 | 688.2 | 21.6 | 765.8 | 19.8 |
| `lagpts` | 11.6 | 11.7 | 12.7 | 12.4 | 16.1 | 15.7 |
| `dct` | 7.7 | 7.8 | 10.3 | 7.0 | 8.4 | 8.3 |
| `idct` | 6.8 | 7.0 | 6.2 | 6.1 | 8.3 | 8.5 |
| `dct_type1` | 32.9 | 32.3 | 13.1 | 14.1 | 33.7 | 32.9 |
| `cheb2leg` | 169.2 | 179.4 | 162.4 | 164.0 | 189.2 | 190.7 |
| `leg2cheb` | 306.0 | 304.9 | 293.0 | 299.4 | 329.8 | 320.8 |
| `nufft1` | 24.7 | 44.9 | 23.6 | 42.7 | 51.8 | 48.6 |
| `nufft2` | 26.0 | 34.4 | 24.8 | 20.6 | 45.0 | 43.6 |
| `diffmat_cheb` | 1029.0 | 1014.9 | 982.6 | 1005.4 | 1112.6 | 1150.3 |
| `diffmat_periodic` | 689.3 | 683.7 | 683.5 | 679.8 | 1396.4 | 1357.3 |
| `ultras_diffmat` | 54.0 | 55.5 | 56.1 | 55.4 | 54.9 | 56.0 |
| `ultras_convert` | 19.8 | 21.5 | 21.6 | 21.1 | 21.8 | 20.6 |
| `linear_bvp_values` | 2278.0 | 937.3 | 2259.0 | 933.0 | 4244.4 | 1871.0 |
| `linear_bvp_coeffs` | 568.1 | 379.0 | 565.3 | 389.8 | 4435.9 | 2032.0 |
| `nonlinear_bvp` | 1645.9 | 1422.2 | 1617.0 | 1409.9 | 5967.0 | 3449.9 |
| `linop_eigs` | 1683.5 | 1567.7 | 1589.5 | 1531.7 | 3306.8 | 2425.3 |
| `chebop_eigs` | 305.1 | 316.5 | 290.3 | 325.8 | 5101.7 | 3474.9 |
| `chebop_expm` | 1411.5 | 1371.2 | 1351.5 | 1412.6 | 3313.6 | 2335.1 |
| `ode45` | 869.6 | 632.6 | 830.6 | 613.2 | 1825.0 | 1213.3 |
| `ode113` | 1196.3 | 1131.6 | 1118.6 | 1097.6 | 2805.8 | 2303.6 |
| `ode15s` | 1207.1 | 1145.7 | 1165.0 | 1118.2 | 2900.6 | 2492.9 |
| `chebfun2_adaptive` | 714.6 | 678.1 | 698.3 | 646.0 | 1566.4 | 988.6 |
| `chebfun2_product` | 1204.7 | 1176.3 | 1191.9 | 1184.8 | 1214.3 | 1293.0 |
| `chebfun2_sum2` | 44.3 | 42.8 | 42.1 | 43.8 | 49.8 | 50.0 |
| `chebfun2_integral2` | 526.5 | 504.0 | 514.5 | 539.5 | 739.4 | 649.1 |
| `chebfun2_roots` | 1319.9 | 855.9 | 1314.7 | 884.2 | 2628.9 | 2005.0 |
| `chebop2_poisson` | 1814.3 | 1731.0 | 1804.1 | 1766.2 | 2331.5 | 2311.7 |
| `chebop2_adaptive` | 1741.2 | 1640.0 | 1689.3 | 1609.4 | 3915.4 | 3669.4 |
| `chebfun3_adaptive` | 1237.1 | 1213.5 | 1261.1 | 1179.7 | 2206.3 | 1712.3 |
| `chebfun3_sum3` | 58.4 | 55.3 | 55.3 | 57.2 | 67.2 | 66.9 |
| `chebfun3_classic` | 1806.8 | 1710.7 | 1713.6 | 1752.6 | 2938.1 | 2511.8 |
| `spherefun_adaptive` | 686.5 | 376.8 | 639.2 | 361.4 | 1576.4 | 910.1 |
| `spherefun_poisson` | 776.1 | 485.2 | 736.9 | 479.8 | 1026.6 | 774.0 |
| `spherefun_helmholtz` | 302.3 | 292.3 | 299.7 | 288.9 | 656.9 | 653.1 |
| `diskfun_adaptive` | 1766.2 | 1747.7 | 1695.4 | 1692.8 | 3250.9 | 2745.4 |
| `diskfun_poisson` | 1016.5 | 927.7 | 1036.6 | 908.6 | 2514.2 | 2032.3 |
| `diskfun_helmholtz` | 102.1 | 101.0 | 103.2 | 101.8 | 2862.8 | 2379.9 |
| `ballfun_cartesian` | 749.3 | 648.3 | 718.2 | 609.1 | 1206.0 | 981.9 |
| `ballfun_poisson` | 1471.5 | 1495.0 | 1483.9 | 1417.7 | 1748.4 | 1841.8 |
| `ballfun_helmholtz` | 553.9 | 545.1 | 538.3 | 508.5 | 1611.6 | 1672.9 |
| `spin_kdv` | 531.3 | 400.3 | 493.3 | 377.6 | 2354.5 | 1811.6 |
| `spin_ac` | 80.8 | 77.5 | 77.5 | 74.0 | 2364.9 | 1810.1 |
| `spin_ch` | 36.1 | 34.3 | 36.9 | 33.2 | 2340.0 | 1780.2 |
| `gallery_runge` | 417.3 | 307.6 | 404.3 | 297.9 | 903.6 | 867.9 |
| `gallery_chirp` | 64.8 | 86.3 | 60.5 | 78.8 | 935.5 | 900.1 |
| `gallery_wiggly` | 60.9 | 77.9 | 56.6 | 71.9 | 904.8 | 879.7 |
| `gallery_gaussian` | 79.6 | 124.6 | 74.9 | 119.1 | 995.4 | 1062.0 |
| `gallery_seismograph` | 54.4 | 88.4 | 52.1 | 85.8 | 905.6 | 902.0 |

#### Happiness hook compatibility

When a legacy happiness hook accepts a different length, the compatibility
fit copies the temporary ChebTech and resizes the copy in its current
coefficient type. For both grid kinds, a hook that accepts two coefficients
for `1 + x^2` retains the original unhappy, three-coefficient fit with
value `2.0` at `x = 1`.

The compatibility path passes the extrapolator's output directly to the
happiness check. In the shared fit, the legacy hook receives the extrapolated
samples in the type selected before replacing nonfinite entries. A grid
that includes `complex(NaN, 1.0)` can therefore give the hook a complex
matrix even when its extrapolated values are exactly real. The native hook
keeps its typed samples. The default fit applies the coefficient narrowing
rule at final assembly. R2025a agrees on the retained fit and extrapolated
values and reports the extrapolated array as real on this fixture. The Julia
hook keeps the matrix element type observed on the Julia base.

The 26 new regression checks cover both Chebyshev kinds, including the
compatibility and shared fitting paths for exceptional complex samples.
The targeted JET and typed IR probe covers the legacy convergence
adapter, its opaque call, and the shared fit for both kinds and both
numeric types on Julia 1.13.4 and 1.11.9. The adapter had no JET findings.
The fit retains the annotated opaque calls and inherited library
diagnostics. The round adds ten tracked Core source lines, bringing Core
to 22,422. The other package totals are as shown above.

The 417-signature sweep passed all 271 return-type checks per Julia
version. The prototype replay passed 766 checks. All 81 coefficient
matrices kept their numeric bits, with the four existing storage
differences confined to explicitly typed fits. Fresh Julia benchmark
outputs matched the retained 86 R2025a results and 930 base coefficient
arrays in both thread configurations.

Five alternating first-call pairs on CPU 3 gave default and mapped
constructor medians of 461.69 → 362.88 ms and 478.76 → 372.45 ms.
The largest subsequent callback time on Gate 1 was 47.60 ms. The median
cached imports were 4.924 → 5.043 s and 4.983 → 5.053 s, respectively.
The paired cold builds used CPUs 4 and 5 with two precompile tasks and
89 staged dependency images. Wall time was 616.23 → 648.01 s and the ten
local package and extension images totaled 308.06 → 302.21 MiB. The
46-component dispatcher passed 13,675 assertions with two existing skips.

The 86-case first-call sums fell from 65.99 to 51.17 s on one thread and
from 49.90 to 40.21 s on eight. With fresh warm retests, the geometric
means were 0.901 and 0.870 and the largest case ratios were 1.098 and
1.131, respectively. The paired benchmark outputs and isolated first-call
table are under `/tmp/codex-simplify1/fix9/bench`.
