# Package roadmap

## Phase 1: Monorepo split

`ChebfunCore` supplies the MATLAB-semantics helpers and local numerical
representations. `Chebfun1D` builds piecewise functions and approximation
algorithms on top of them. `ChebfunOperators` provides discretizations,
operators, and ODE and PDE solvers. `ChebfunMultivariate` adds functions on
rectangles and boxes and ChebOp2. `ChebfunGeometries` supplies sphere, disk,
and ball representations. `ChebfunSpin` provides time integration for stiff
PDEs. The root `Chebfun` package re-exports the compatibility API and hosts
the `cheb` module and Makie extension.

Phase 1 keeps the algorithms, calling conventions, and test tolerances
unchanged. Each package has an independent test entry point. See the
[package layout](architecture.md#Package-layout) for the dependency graph.

## Phase 2: Julia-native Core

Start with typed, parametric representations and an idiomatic Julia API in
`ChebfunCore`. Optimize numerical kernels with SIMD and threading where
measurements justify them. The umbrella will retain the MATLAB-style calling
conventions as a compatibility layer.

## Later phases

Work upward through 1D functions, operators, multivariate functions,
geometries, and SPIN. Keep MATLAB-style calls available from `using Chebfun`
while developing Julia-native APIs in the sub-packages.

## Numerical parity

Ported MATLAB tests retain their original tolerances. SIMD and threading
may change results by a few ulps through a different evaluation order.
The original accuracy tolerances remain the acceptance criteria.
