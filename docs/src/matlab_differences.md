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

Load `Plots` to activate the [plotting extension](guide/plotting.md).
The MATLAB `chebgui` and its demos are intentionally omitted.

## Floating-point parity

MATLAB's `sin`, `cos`, `log2`, `log10`, and `gamma` can differ
from the libraries used by Julia by an ulp or more. Tiny sampling
differences can change adaptive truncation lengths. Bundled FFTW versions
also differ (3.3.11 in the Julia comparison and 3.3.8 in MATLAB R2025a),
which can change the length by a few coefficients.

MKL and OpenBLAS can give different last bits in QR factorizations. The
periodic ChebFun3 composition check remains broken at its original tolerance
because fiber QR changes the DEIM pivot choices. The in-package optimizer
used by `cheb.choreo` follows public algorithm descriptions and can choose
a different orbit from MATLAB's `fminunc` on this nonconvex problem.
See [porting notes](dev/porting_notes.md) for details.

## Bit-for-bit FFT parity with MATLAB

Setup instructions: see below (to be completed)
