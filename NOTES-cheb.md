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

The Julia 1.13.0 run used the default FFTW library. The reported value
error is the maximum absolute difference over the sample points divided
by the larger of 1 and the maximum absolute MATLAB sample.

| Gallery | MATLAB entries | Julia entries compared | Length, rank or size matches | Maximum scaled value error |
|---|---:|---:|---:|---:|
| `gallery` | 27 | 26 | 20 | 1.24e-15 |
| `gallerytrig` | 12 | 11 | 10 | 1.85e-14 |
| `gallery2` | 11 | 11 | 11 | 2.03e-9 |
| `gallery3` | 22 | 22 | 22 | 4.67e-15 |
| `gallerydisk` | 10 | 10 | 10 | 5.87e-14 |
| `galleryball` | 9 | 9 | 6 | 7.16e-12 |
| `gallerysphere` | 14 | 0 | 0 | — |
| Total | 105 | 89 | 79 | |

MATLAB produced ranks and sample values for all 14 sphere entries. Julia
attempted every entry and requires the pending SphereFun constructor,
`spherefun_sphharm`, and `randnfunsphere` to complete them. `blasius` and
`tsunami` require the pending `chebop` constructor.

The independent review and the round 2 recheck used ChebOp and SphereFun
in a scratch integration. The comparison covered all 105 entries and
found 95 length, rank, or size matches. All 16 dependency-enabled entries
matched, including all 14 sphere ranks. The largest scaled error among
those 16 entries was `2.00e-14` for `gallerysphere/reprodkern`. Across all
105 entries, the largest scaled error was `2.02e-9` for `gallery2/airycomplex`.

The size differences in the default Julia run were:

| Entry | Julia | MATLAB |
|---|---:|---:|
| `gallery/bump` | 2061 | 2053 |
| `gallery/erf` | 120 | 118 |
| `gallery/gamma` | 122 | 124 |
| `gallery/kahaner` | 14089 | 14059 |
| `gallery/motto` | 888 | 883 |
| `gallery/stegosaurus` | 188 | 187 |
| `gallerytrig/starburst` | 389 | 391 |
| `galleryball/peaks` | (33, 59, 65) | (33, 59, 63) |
| `galleryball/roundpeg` | (1913, 1, 1) | (1961, 1, 1) |
| `galleryball/wave` | (53, 101, 97) | (53, 101, 101) |

The rank-20 `airycomplex` comparison had a maximum absolute difference
of 3.01e-8. The MATLAB approximation has `vscale` 1.33e6 and differs
from its own Airy callback by as much as 1.96e-8 at the sampled points.
The Helmholtz solutions differed by 7.15e-12 at most, while the MATLAB
solution's residual against the exact `sin(10*x)` was as large as
4.41e-10 at those points. The largest DiskFun differences were 1.17e-13
absolute for `challenge` and 5.11e-14 for `poisson`.

Using the FFTW library shipped with MATLAB R2025a matched the lengths
of `bump` (2053), `erf` (118), and `kahaner` (14059), and matched
the sizes of `galleryball/peaks`, `roundpeg`, and `wave`. The recheck
still found lengths 122 for `gamma`, 889 for `motto`, 188 for
`stegosaurus`, and 389 for `starburst`. Julia's literal fourth power in the `wild` recurrence
matched the MATLAB length of 3393 with both FFTW libraries. The
openlibm `mpower` version selected length 3841. The reconstructed `airycomplex`
samples in the recheck differed from Julia's direct Airy callback by
at most 1.58e-8, compared with MATLAB's maximum residual of 1.96e-8.
The two direct Airy callbacks agreed to 3.76e-14 absolute.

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

The paired sweep with identical Fourier coefficients also compared 15
planar and 15 spherical starts. All planar final actions agreed within
`5.4e-11` absolute. Eleven spherical final actions agreed within
`1.1e-8`. The other four spherical searches stalled in MATLAB and
returned different iterates in Julia. For the rotating five-body
figure-eight, the traces first differed by more than `1e-6` relative
at evaluation 68, and both later encountered complex trial gradients.

The MATLAB array batch covered all seven galleries with 14 probes. All
sample values and shapes matched in the scratch integration. The probes
included complex input to `gallery2("airycomplex")`, polar input to
`gallerydisk("roundpeg")`, and Cartesian input to the ball and sphere
callbacks. `gibbs` and `weierstrass` sum over harmonics, returning an
`N×1` matrix from matrix rows or columns and a vector from a Julia
vector. `vandermonde` returns a `1×6` row for a scalar and an `N×6` matrix
for `N` column points.

## Julia tests

The eight upstream `test/cheb` files retain their numerical tolerances.
The additional checks cover coordinates, gallery outputs, and
choreography optimization and projection. The review regressions check
the small-radius solve, the stalled-search warning, and the scalar and
array gallery callback results. `blasius` and `tsunami` are
marked broken when `chebop` is unavailable. The two sphere checks are
marked `needs spherefun`.

| Suite | Pass | Fail | Error | Broken |
|---|---:|---:|---:|---:|
| `test/cheb` | 132 | 0 | 0 | 4 |
| `test/misc` | 627 | 0 | 0 | 1 |

The existing broken check in `test/misc` is in the minimax test. Its guard looks for
`chebfun_constructorSplit`, while this checkout defines
`_constructor_constructorSplit`.
