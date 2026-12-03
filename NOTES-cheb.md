# MATLAB +cheb package port

`using Chebfun` exports the lowercase `cheb` submodule. Use
`cheb.gallery("sinefun1")` or `f, fa = cheb.gallery("sinefun1"; nargout=2)`.
All seven MATLAB galleries return the construction callback or callable
object as their second output. Names are case insensitive, and omitting the
name selects a random entry using the corresponding MATLAB name list.

The coordinate helpers return their values directly. Use `x = cheb.x()`,
`x, y = cheb.xy()` or `cheb.xydisk()`, and `x, y, z = cheb.xyz()` or
`cheb.xyzsphere()`. The helpers leave assignment to the caller.

The numerical ports also cover `bernoulli`, `bspline`, `normal2`,
`revolution`, `choreo`, and `choreosphere`. The choreography functions
take equispaced complex samples as the initial guess and return the orbit
as a trigonometric ChebFun. The optional second result from `choreosphere`
evaluates the inverse stereographic projection. Both optimizations use a
clean-room inverse BFGS implementation with a cubic line search. MATLAB
uses its Optimization Toolbox for the BFGS step. The Julia solver can
follow different iterates. [Choreography algorithm](https://arxiv.org/abs/1505.04848), [MATLAB quasi-Newton algorithm](https://www.mathworks.com/help/optim/ug/fminunc.html)

The action and gradient follow the Chebfun sources with one correction
to the spherical gradient. Its shifted radius now uses `-d*u+c*v` as
the imaginary coordinate, consistently with the action and the radius
derivatives. The planar solver passes the interpolant's coefficients to
BFGS in MATLAB's original phase. A shift by π on an odd collocation grid
changes the action samples. The planar solver converts the optimized
coefficients to the constructor's centered basis, so the returned orbit
preserves the optimizer's phase. The spherical solver applies the
half-period shift at initialization to align the optimizer with its
reconstruction.

The numerical `motto` entry calls the existing `scribble` constructor.
The port omits the galleries' no-output plotting branches and the
choreography scripts' GUI input and animation.

## MATLAB R2025a comparison

The batch covered all 105 named gallery entries, including aliases and
entries omitted from the random selection lists. The Julia run examined
lengths for 1D ChebFuns, per-column lengths for quasimatrices, ranks for
2D, 3D, and disk galleries, and coefficient tensor sizes for BallFuns.
It evaluated each result at three points. Both runs used the fractions
`t = 0.29, 0.43, 0.71` on each 1D domain, replacing infinite endpoints
with ±3. For boxes the coordinate fractions were `(t, 1-t)` in 2D and
`(t, 1-t, 0.2+t/2)` in 3D. Corresponding coordinates were `(t, 1-t)`
on the disk, `(t/2, (1-t)/2, 0.2+t/4)` in the ball, and `(t, 1+t)`
in spherical angles. For the two interpolants named `random` and the
`noisyfun` signal, the comparison replayed the MATLAB `rng(7)` draws
dumped as IEEE 754 hex. The public entry points still sample Julia's RNG.

The round 2 default-FFTW comparison in the scratch integration matched
95 of 105 lengths, ranks, or sizes. Round 3 used the merged worktree,
MATLAB R2025a, and Julia 1.13.0 with
`CHEBFUN_FFTW_LIBRARY=/lib64/libfftw3.so.3` (FFTW 3.3.8). The value error
is the maximum absolute difference over the sample points divided by
the larger of 1 and the maximum absolute MATLAB sample.

| Gallery | Entries | Default FFTW size matches | FFTW 3.3.8 size matches | Maximum scaled error with FFTW 3.3.8 |
|---|---:|---:|---:|---:|
| `gallery` | 27 | 21 | 22 | 3.44e-15 |
| `gallerytrig` | 12 | 11 | 11 | 1.83e-14 |
| `gallery2` | 11 | 11 | 11 | 2.02e-9 |
| `gallery3` | 22 | 22 | 22 | 4.89e-15 |
| `gallerydisk` | 10 | 10 | 10 | 5.79e-14 |
| `galleryball` | 9 | 6 | 8 | 7.11e-12 |
| `gallerysphere` | 14 | 14 | 14 | 5.79e-14 |
| Total | 105 | 95 | 98 | |

FFTW 3.3.8 recovered the MATLAB lengths of `gallery/bump` (2053),
`erf` (118), and `kahaner` (14059), and the tensor sizes of
`galleryball/peaks` (33, 59, 63), `roundpeg` (1961, 1, 1), and
`wave` (53, 101, 101). The literal fourth power in the `wild` recurrence
matched MATLAB's length of 3393 in both FFTW modes. Using `mpower` for
that step gave 3841 in the original investigation.

| Remaining size difference | Julia with FFTW 3.3.8 | MATLAB |
|---|---:|---:|
| `gallery/gamma` | 122 | 124 |
| `gallery/motto` | 889 | 883 |
| `gallery/runge` | 189 | 187 |
| `gallery/sinefun2` | 807 | 854 |
| `gallery/stegosaurus` | 188 | 187 |
| `gallerytrig/starburst` | 389 | 391 |
| `galleryball/gaussian` | (61, 77, 75) | (61, 77, 77) |

With FFTW 3.3.8, replaying MATLAB's callback samples matched the lengths
of `gamma` and `starburst`. The differences originate in the library
evaluations of gamma and the trigonometric terms of the complex
`starburst` callback. The same replay on `stegosaurus` hit every requested
point and reproduced all 21 MATLAB breakpoints. The first interval used
27 coefficients versus 26 in MATLAB. Replaying MATLAB's extrapolated
endpoints at the 65-point refinement recovered its cutoff of 26. The
three gallery samples agreed exactly. For `motto`, both `scribble` results had
103 pieces and length 206 before the complex exponential composition.
The replay measured rounding differences in the exponential samples
and differences in the sampled inputs to the composition.

The alternate FFTW backend exposed extra adaptive chop differences in
`runge`, `sinefun2`, and `galleryball/gaussian`. At MATLAB's recorded sample
points the direct `runge` callbacks agreed bit for bit. The `sinefun2`
callbacks differed at three of 1,029 points. The review replay paired the
nearby points where the constructor grids differed by rounding. With
those samples, the two constructors recovered bit-identical MATLAB
coefficients. Replaying MATLAB's Gaussian samples on the last ball grid
matched its coefficient tensor bit for bit and recovered the cutoff
`(61, 77, 77)`. The Julia samples on that grid differ by up to `3.89e-16`.

The rank-20 `airycomplex` approximation differed from MATLAB by at most
3.01e-8 absolute. Its global `vscale` is 1.33e6, so the difference is
2.26e-14 on the constructor's scale. At the same points the Julia and
MATLAB approximations differed from their direct Airy callbacks by up
to 1.58e-8 and 1.96e-8, respectively. The direct callbacks agreed there
to 3.76e-14 absolute. Replaying all 16,741 distinct MATLAB Airy samples
in the Julia constructor matched MATLAB's row and column lengths but
left the approximation error at 3.01e-8. The pivot order still differed.
After two Gaussian elimination steps, the residual magnitudes of the
two candidates for the third pivot agreed within 3.2e-15 relative.
The rounding in complex elimination can select either conjugate point.
The Helmholtz solutions differed by 7.11e-12 at most, while MATLAB's
residual against the exact `sin(10*x)` reached 4.41e-10 at those points.

The MATLAB and Julia Bernoulli polynomials agreed at zero through degree 4.
Both gave 0.6666666666666665 for the fourth B-spline at zero. The original
comparison of planar and spherical actions with 45 and 60 Fourier modes
found a maximum absolute difference of `3.6e-15`. Before the spherical
gradient correction, the maximum gradient difference was `2.5e-12`.

The choreography solver uses Fletcher's cubic interpolation
with the sufficient-decrease constant `0.01` and the curvature constant
`0.9`. It scales the first inverse Hessian update by the first secant
pair. The initial gradient tolerance is absolute. After a step the
gradient scale is `1 + norm(G0, Inf)`. Both public solvers continue past
small steps while the gradient exceeds this tolerance. If the search
cannot move, Julia warns and returns the latest iterate.
[Fletcher, §2.6](https://doi.org/10.1002/9781118723203.ch2),
[MathWorks line search](https://www.mathworks.com/help/optim/ug/unconstrained-nonlinear-optimization-algorithms.html),
[MathWorks tolerance details](https://www.mathworks.com/help/optim/ug/tolerance-details.html)

From identical Fourier coefficients for the three-body circle with zero
angular velocity and initial radius `0.001`, both solvers followed the
same 19 trial evaluations, including the initial evaluation and 13
accepted steps. Julia reached action `19.789660956576515` and MATLAB
reached `19.789660956576512`. The radius-`1e-9` case still took one step
and returned action `20.307574154141449` in both solvers. A separate
MATLAB probe initialized the circle at radius `1.03` and returned
`abs(q(0.42)) = 0.83267866309406957` after stopping on step size. The
Julia regression checks the analytic circular radius `cbrt(1/sqrt(3))`
with the existing `1e-6` tolerance and checks action and gradient.

The round 2 sweep with identical Fourier coefficients compared 15
planar and 15 spherical starts. All planar final actions agreed within
`5.4e-11` absolute. Eleven spherical final actions agreed within
`1.1e-8`. The other four spherical searches stalled in MATLAB and
returned different iterates in Julia. For the rotating five-body
figure-eight, the traces first differed by more than `1e-6` relative
at evaluation 68, and both later encountered complex trial gradients.

For the spherical three-body circle initialized at radius 1.4 on a
sphere of radius 2, MATLAB stopped on step size. Its action was
`16.77530474172513` and its gradient infinity norm was `0.1674492364`,
above the scaled optimality tolerance of `1.0065e-5`. The previous
Julia solve also stopped on step size. On MATLAB's first three accepted
steps and gradients, the port's factored inverse BFGS update reproduced
MATLAB's fourth search direction to `2.1e-17` in infinity norm. The
direction difference in the end-to-end trace comes from the input
iterates and gradients. The spherical Julia solve now lets the same
BFGS update and line search continue past small steps to meet the
gradient tolerance. This uses the published BFGS method and allows
different iterates from the proprietary MATLAB optimizer.

The round 4 batch compared the public Julia solves with MATLAB R2025a
from the same initial sample formulas. Julia's action and gradient were
evaluated from the returned orbit with the default FFTW backend. Before
phase alignment, the corrected spherical figure-eight gradient norm rose
from `5.57e-5` on the optimizer's grid to `6.74e-3` on the returned grid.

| Starting orbit, `w = 0` | MATLAB action | Julia action | Julia gradient infinity norm | Scaled gradient tolerance |
|---|---:|---:|---:|---:|
| Planar three-body circle, radius 1.03 | 19.604328173642948 | 19.60432817205259 | 1.0053e-5 | 1.0157e-5 |
| Planar five-body figure-eight | 71.331244434666644 | 71.331244413225534 | 1.10e-5 | 2.29e-5 |
| Spherical three-body circle, initial planar radius 0.1 | 16.775301090449787 | 16.775301090449773 | 3.92e-4 | 5.42e-4 |
| Spherical three-body circle, initial planar radius 1.4 | 16.77530474172513 | 16.7753010898669 | 6.58e-6 | 1.01e-5 |
| Spherical five-body figure-eight | 61.803543923114418 | 61.803543629166107 | 3.31e-5 | 6.35e-5 |

All spherical rows use a sphere of radius 2. Both figure-eights start
from `cos(t) + 0.5im*sin(2t)` on the 75-point grid. The relative action
differences for the planar circle and spherical figure-eight are
`8.11e-11` and `4.76e-9`. For a rotated initial spherical figure-eight,
the corrected gradient agrees with central differences to `2.98e-8`
in infinity norm using a coefficient perturbation of `1e-6`.

Round 5 compared the rotating planar five-body figure-eight (`w = 1.2`)
on the same 75-point grid. MATLAB R2025a stopped on step size at action
`77.8873211474094`. With step tolerance `1e-13`, it met its optimality
tolerance at action `77.8873211438784`. Starting MATLAB with the
half-period shift gave `77.8867675387002` at the tighter step tolerance.
With the original phase, the returned Julia orbit reached action
`77.8873211438785` with both FFTW backends, a relative difference of
`4.53e-11` from the default MATLAB run. Its gradient infinity norm was
`3.28e-5` with bundled FFTW and `2.74e-5` with FFTW 3.3.8, both below
the scaled optimality tolerance of `4.13e-5`.

The rotating spherical five-body figure-eight (`w = 1.2`) still stalls
in both solvers. Julia's line search returns an iterate with a pair
within `3.86e-13` of antipodal chord length, where the action is singular.
The terminal actions for this start depend on how close the solver gets
to the singularity.

The MATLAB array batch covered all seven galleries with 14 probes. All
sample values and shapes matched in the scratch integration. The probes
included complex input to `gallery2("airycomplex")`, polar input to
`gallerydisk("roundpeg")`, and Cartesian input to the ball and sphere
callbacks. `gibbs` and `weierstrass` sum over harmonics, returning an
`N×1` matrix from matrix rows or columns and a vector from a Julia
vector. `vandermonde` returns a `1×6` row for a scalar and an `N×6` matrix
for `N` column points. Round 3 also checks MATLAB values and shapes for
complex matrices passed to `stegosaurus`, `gibbsinterp`, and
`gallery2("bump")`. The first uses magnitude and then phase ordering
if an input is complex. The other two predicates use the real part.

## Julia tests

The eight upstream `test/cheb` files retain their numerical tolerances.
ChebOp and SphereFun from the merged worktree enable all four formerly
broken checks. The coordinate tests assert each Cartesian value of
`cheb.xyzsphere()`. The choreography regressions compare the final
action and check the scaled gradient norm on the orbits returned by
the public planar and spherical solvers.

| Suite | Pass | Fail | Error | Broken |
|---|---:|---:|---:|---:|
| `test/cheb`, bundled FFTW | 161 | 0 | 0 | 0 |
| `test/cheb`, FFTW 3.3.8 | 161 | 0 | 0 | 0 |
| `test/misc`, bundled FFTW | 662 | 0 | 0 | 1 |

The existing broken check in `test/misc` is in the minimax test. Its guard looks for
`chebfun_constructorSplit`, while this checkout defines
`_constructor_constructorSplit`.
