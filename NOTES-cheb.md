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
uses its Optimization Toolbox for the BFGS step. The action and gradient
are ported from the Chebfun sources. [Choreography algorithm](https://arxiv.org/abs/1505.04848), [MATLAB quasi-Newton algorithm](https://www.mathworks.com/help/optim/ug/fminunc.html)

The original spherical gradient forms one shifted radius with `-d*u+d*v`
and differentiates it as `-d*u+c*v`. The Julia port preserves that formula.
For example, multiplying the equatorial three-body circle by `im` can
make the gradient complex even though the action is real. The real BFGS
solver rejects such an initial gradient.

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
point and reproduced all 21 MATLAB breakpoints. Its length still differed
in the first interval (27 coefficients versus 26), while the three
gallery samples agreed exactly. For `motto`, both `scribble` results had
103 pieces and length 206 before the complex exponential composition.
The replay measured rounding differences in the exponential samples
and differences in the sampled inputs to the composition.

The alternate FFTW backend exposed extra adaptive chop differences in
`runge`, `sinefun2`, and `galleryball/gaussian`. At MATLAB's recorded sample
points the direct `runge` callbacks agreed bit for bit. The `sinefun2`
callbacks differed at three of 1,029 points. Replaying the recorded values
where the constructor grids agreed left both length differences intact.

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
Both gave 0.6666666666666665 for the fourth B-spline at zero. For planar
and spherical action comparisons with 45 and 60 Fourier modes, the
maximum absolute action difference was 3.6e-15. The maximum absolute
gradient difference was 2.5e-12. The spherical reconstruction agrees
with the MATLAB script's use of centered coefficient input, which
shifts the first Fourier mode by π on the domain `[0, 2π]`.

The round 2 choreography solver uses Fletcher's cubic interpolation
with the sufficient-decrease constant `0.01` and the curvature constant
`0.9`. It scales the first inverse Hessian update by the first secant
pair. The initial gradient tolerance is absolute. After a step the
gradient scale is `1 + norm(G0, Inf)`, and each component of the step is
scaled by `1 + abs(cnew[i])`. If the search cannot move, Julia warns and
returns the latest iterate.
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
`abs(q(0.42)) = 0.83267866309406957`. The regression uses that reference
with its existing `1e-6` tolerance.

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

The round 3 Julia probe used the same initial Fourier coefficients as
MATLAB and ran the current solver with both FFTW backends. The converged
actions agree to rounding across backends. The table reports the default
FFTW run.

| Spherical start, sphere radius 2 | MATLAB action | Julia action | Julia gradient infinity norm | Scaled gradient tolerance |
|---|---:|---:|---:|---:|
| Three-body circle, radius 0.1, `w = 0` | 16.775301090449787 | 16.775301090449783 | 3.92e-4 | 5.42e-4 |
| Three-body circle, radius 1.4, `w = 0` | 16.77530474172513 | 16.775301089866836 | 5.19e-7 | 1.01e-5 |
| Five-body figure-eight, `w = 0` | 61.80354375451874 | 61.803543629178456 | 1.41e-4 | 1.43e-4 |

The relative action difference for the radius-1.4 case is `2.18e-7`.
The rotating five-body figure-eight (`w = 1.2`) still stalls in both
solvers. The iterates approach a singular pair separation and the
upstream gradient can become complex. The returned actions for this
start are `-19.1993687353` in MATLAB and `-18.7680470661` in Julia.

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
`cheb.xyzsphere()`. The spherical circle regressions compare the final
action and check the scaled gradient norm.

| Suite | Pass | Fail | Error | Broken |
|---|---:|---:|---:|---:|
| `test/cheb` | 153 | 0 | 0 | 0 |
| `test/misc` | 662 | 0 | 0 | 1 |

The existing broken check in `test/misc` is in the minimax test. Its guard looks for
`chebfun_constructorSplit`, while this checkout defines
`_constructor_constructorSplit`.
