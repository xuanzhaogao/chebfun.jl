# Porting notes

## Interval approximation and linear algebra

Some constructors and rational approximation routines accept supported
MATLAB-style expression strings through a shared parser. Use Julia callbacks
for general expressions. In `minimax`, the rational evaluator uses the
barycentric representation to avoid an ill-conditioned numerator and
denominator evaluation.

For the large Hankel matrices where MATLAB's `cf` calls `eigs`, the
port uses a full symmetric eigendecomposition and retains the required
largest-magnitude eigenvalues. In `trigratinterp`, degree reduction stops
at a fixed point that would otherwise leave the denominator degree
negative.

The array-valued `cumsum(f, m, 2)` applies the cumulative sum `m` times
across the columns. The upstream call to the underlying Fun method with
three arguments raises an arity error in R2025a.

In the linear operator code, `fitBCs` uses the MATLAB basic QR solution
for an underdetermined fit. The helper uses column pivoting to preserve
this choice. `linopAdjoint` builds the linear boundary functionals
directly, with the same endpoint evaluations, derivatives, and ordering
as the ChebOp linearization. The experimental sparse `eigs` branch for
discretizations larger than 2,000 remains unsupported.

Anonymous ChebOp callbacks use an operator rewrite for MATLAB-style
elementwise `*`, `/`, and `^`. Named helpers retain their Julia
operators. Setting `N.vectorize = false` before assigning the callback
preserves its original operators. Callback tests check evaluation and
identity in place of MATLAB `func2str`.

## ODEs and quadrature

`ode78` uses Verner's efficient 8(7) pair with its order-7 continuous
extension. `ode89` uses his robust 9(8) pair with the order-8 extension.
The decimal coefficients round once to Float64 and the embedded error
weights are formed by subtracting at source precision before rounding.
The solver tests cover tableau order conditions and dense values and
derivatives. [Archived 8(7) coefficients](https://web.archive.org/web/20090227011829id_/http://www.math.sfu.ca:80/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb),
[archived 9(8) coefficients](https://web.archive.org/web/20250307195514id_/https://www.sfu.ca/~jverner/RKV98.IIa.Robust.000000351.081209.FLOAT6040OnWeb).

The archived coefficient files have the following SHA-256 checksums.

| Pair | SHA-256 |
| --- | --- |
| 8(7) | `953a81dd1fca8975f6977942bfb565bd3897e4ec9f82619f1ee55ef96360cb01` |
| 9(8) | `035028122aea1e21215215405b131f6d0d44cb3bbadc19364709727c6316350a` |

The explicit Runge–Kutta controller follows Shampine and Reichelt's
*The MATLAB ODE Suite*. Comparing accepted and rejected steps, callback
counts, and dense samples in R2025a verified the controller and extensions.
Function-handle `quad2d` uses Shampine's TwoD adaptive cubature. The
ChebFun2 overload integrates its separable representation.

## Functions on boxes and curved domains

For multidimensional extrema, the port follows Chebfun's `fminsearch`
fallback using a clean-room Nelder–Mead optimizer, then applies the
upstream polishing steps. Chebfun3's fiber constructor uses a local
MT19937 generator based on the published algorithm to reproduce MATLAB's
initial index selection without modifying Julia's global RNG.

The ChebFun3 periodic composition regression uses the original
`10eps()` tolerance. The R2025a input fibers agree element for element,
but the OpenBLAS and MKL thin QR factorizations round a tied pivot
differently. This changes the DEIM interpolation points and leaves a
composition error of approximately `3.4e-15`. Replaying the MKL QR
factors with the same input fibers brings the error below `1e-15`.

ChebFun2 numerical zero contours use a clean-room marching-squares
implementation. DiskFun uses tridiagonal LU for its radial derivative
and Julia's sparse solver for Helmholtz systems. SphereFun's default
rotation selects the documented NUFFT path. BallFun's BMC-III projection
uses a basic solution for its underdetermined systems to follow MATLAB's
backslash convention.

The SphereFunv cross-product comparison (`sphv cross lens` in the
comparison harness) is sensitive to rounding in the samples fed into
the constructor. In the middle component `p - q`, `p = F[3] .* G[1]`
and `q = F[1] .* G[3]`. The triples below give rank, longitude length,
and colatitude length.

| Term | MATLAB R2025a | Julia with bundled FFTW | Julia with MATLAB FFTW |
| --- | --- | --- | --- |
| `p` | (15, 45, 71) | (15, 45, 71) | (15, 45, 75) |
| `q` | (18, 45, 71) | (18, 45, 73) | (18, 45, 71) |
| `p - q` | (18, 45, 71) | (18, 45, 73) | (18, 45, 75) |

Pass the exact MATLAB product samples to reproduce its rank and length
in both FFT modes. The end-to-end cross-product values and norms agreed
to a relative error of `5.14e-16`.

## SPIN

The time steppers retain the upstream Fourier or double Fourier sphere
discretization and scheme coefficients. In periodic multidimensional
problems the Laplacian symbol uses the first interval length for each
direction, as in MATLAB Chebfun. The comparison probes covered all 31
exponential schemes on real and complex spectra, with coefficient
differences of at most `4.04e-15` in the tested configurations.

## Galleries and choreography

The seven galleries provide the construction callback or callable object as
a second output. Julia's global RNG supplies random entries and samples.
Several gallery length differences were isolated by replaying R2025a
callback samples. For example, the gamma sample differences account for
the changed cutoff even with matching FFT transforms.

`cheb.choreo` and `cheb.choreosphere` use clean-room inverse BFGS and
cubic line search. MATLAB's Optimization Toolbox can follow different
iterates on this nonconvex problem. The planar port preserves the phase
of the optimized coefficients when reconstructing the orbit, and the
spherical action and gradient use the same shifted imaginary coordinate
`-d*u + c*v`. [Choreography algorithm](https://arxiv.org/abs/1505.04848),
[MATLAB quasi-Newton algorithm](https://www.mathworks.com/help/optim/ug/fminunc.html).

## Graphics

The plotting extension records MATLAB-style graphics properties and passes
the data to Makie drawing primitives. Tick-aligned limits, automatic contour levels,
3D annotation, and interactive animation can differ from MATLAB.
`movie` returns frames and `comet` records the final state. The
numerical contours needed by rootfinding stay in the core package.
