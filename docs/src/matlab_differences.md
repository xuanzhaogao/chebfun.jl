# MATLAB differences

## Constructors, methods, and callbacks

- Types use CamelCase (`ChebFun`, `ChebOp`, and `SphereFun`). MATLAB-style
  constructors use lowercase (`chebfun`, `chebop`, and `spherefun`).
- Call instance methods as `roots(f)` and evaluate with `f(x)` or
  `feval(f, x)`. MATLAB's one-off static methods use names such as
  `chebfun_getValuesAtBreakpoints`. Shared static methods dispatch on the
  type, as in `chebpts(ChebTech2, 17)`.
- Scalar callbacks are evaluated pointwise. Wrap a callback that expects an
  array in `VecOp`.
- Use positional string options such as `roots(f, "all")` and
  `chebfun(abs, [-1, 1], "splitting", "on")`. Many option names also accept
  symbols. Use `nothing` for a MATLAB empty placeholder where supported.

## Outputs, indexing, and shapes

Specify `nargout` where the implementation branches on the requested output
count. For example, `x, w = chebpts(17; nargout=2)`. Functions with fixed
multiple outputs can return tuples directly. `cheb.x()` returns one ChebFun,
`cheb.xy()` a pair, and `cheb.xyz()` a triple.

Julia indices start at 1. Use `u[k]` for CHEBMATRIX block indexing.
Julia vectors have one dimension and ported numerical code uses a
`1 × m` matrix when MATLAB row shape matters for broadcasting.
Explicitly use `transpose` for a nonconjugating transpose and `'` for
the adjoint.

MATLAB option structs and some solver results use `MStruct` with
`s.field` access. Julia assignment aliases mutable objects, so use
`copy` when you need a separate object before field assignment. Copy
a nested array or struct before modifying it through a shallow copy.

## Graphics and GUI

Load a Makie backend such as `CairoMakie` to activate the
[plotting extension](usage.md#Plotting-with-Makie). Chebfun plotting calls create
a Makie figure and axis. Pass a `ChebAxes` first to collect MATLAB-style
graphics handles and reproduce `hold` behavior. Contour methods that
support `nargout=2` return the contour matrix and recorded handle.

Makie chooses automatic ticks and limits. Lighting, fonts, interpolation,
and marker appearance can differ from MATLAB. Filled bands on mapped
grids and isosurfaces are triangulated for display. Makie uses transformed
heights for logarithmic 3D coefficient plots. A 2D logarithmic axis keeps
negative samples when the axis has no positive values and omits zero.
`scan` and `movie` return
individual frames, and `comet` and `comet3` render their final states.
The interactive MATLAB sliders, `chebgui`, and its demos are omitted.

## Floating-point parity

MATLAB's `sin`, `cos`, `log2`, `log10`, and `gamma` can differ
from the libraries used by Julia by an ulp or more. Tiny sampling
differences can change adaptive truncation lengths.

MKL and OpenBLAS can give different last bits in QR factorizations. The
periodic ChebFun3 composition check remains broken at its original tolerance
because fiber QR changes the DEIM pivot choices. The in-package optimizer
used by `cheb.choreo` follows public algorithm descriptions and can choose
a different orbit from MATLAB's `fminunc` on this nonconvex problem.
See [porting notes](dev/porting_notes.md) for details.

## Bit-for-bit FFT parity with MATLAB

MATLAB R2025a on Linux x86-64 uses FFTW 3.3.8 with SSE2/AVX kernels.
Julia's bundled `FFTW_jll` ships a newer FFTW. Differences in FFT
rounding can change the adaptive chop length by a few coefficients
while preserving approximation accuracy.

To reproduce single-threaded MATLAB FFT results, use an FFTW 3.3.8
SSE2/AVX build with threading support. Select the `*_threads` shared
library (for example, a Linux distribution's `libfftw3_threads.so.3`).
FFTW.jl calls `fftw_init_threads` even with one Julia thread.

From a Chebfun.jl checkout, create an environment for the parity check.
Adding `FFTW_jll` directly lets the environment configure its preferences,
and `SHA` is used by the test fixtures.

```sh
parity_env=$(mktemp -d)
julia --project="$parity_env" -e 'using Pkg; paths = [".", "lib/ChebfunCore", "lib/Chebfun1D", "lib/ChebfunOperators", "lib/ChebfunMultivariate"]; Pkg.develop([PackageSpec(path=p) for p in paths]); Pkg.add(["FFTW_jll", "SHA"])'
```

Set the following in that environment's `LocalPreferences.toml`,
substituting the path to your library.

```toml
[FFTW_jll]
libfftw3_path = "/usr/lib64/libfftw3_threads.so.3"
```

Start a fresh Julia process with one Julia thread after changing the
preference. FFTW 3.3.8 lacks the callback that FFTW.jl uses with multiple
Julia threads. From the checkout, verify the active version and library
path and run the parity test.

```sh
OPENBLAS_NUM_THREADS=1 julia --project="$parity_env" --startup-file=no --threads=1 -e '
    using Chebfun, FFTW_jll
    @show Chebfun.FFTW.version FFTW_jll.get_libfftw3_path()
    @assert Chebfun.FFTW.version == v"3.3.8"
    include("lib/ChebfunMultivariate/test/chebfun3t/test_fftw_backend.jl")
'
```

To restore the bundled library, remove `libfftw3_path` from the
environment's `LocalPreferences.toml` and restart Julia.

For a matrix with `k` columns, single-threaded MATLAB transforms the
first `4 * (k ÷ 4)` columns in one batch and the remaining columns
individually. Chebfun.jl follows that grouping with FFTW 3.3.8 because
batched and individual plans can round differently.
