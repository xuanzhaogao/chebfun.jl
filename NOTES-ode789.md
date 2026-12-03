# ode78 and ode89

## Coefficient provenance

The live SFU pages returned HTTP 404. The [archived SFU index, 2025-01-08
15:29:39 UTC](https://web.archive.org/web/20250108152939id_/https://www.sfu.ca/~jverner/)
lists the two requested efficient pairs. Each full coefficient file also
contains its continuous extensions. The raw files were treated as numeric data.

| Archive capture (UTC) | Verner file | SHA-256 |
| --- | --- | --- |
| 2009-02-27 01:18:29 | [RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb](https://web.archive.org/web/20090227011829id_/http://www.math.sfu.ca:80/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb) | `953a81dd1fca8975f6977942bfb565bd3897e4ec9f82619f1ee55ef96360cb01` |
| 2026-06-16 09:32:51 | [RKV98.IIa.Efficient.000000349.081209.FLOAT6040OnWeb](https://web.archive.org/web/20260616093251id_/https://www.sfu.ca/~jverner/RKV98.IIa.Efficient.000000349.081209.FLOAT6040OnWeb) | `b14441346716e86f916a1d58bdb3142abf0877a114a55663c8a50b0c3710638b` |

The [8(7) link under the 2025 index host](https://web.archive.org/web/20250108152939id_/https://www.sfu.ca/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb)
redirected to a [2025-12-09 03:08:58 UTC capture with HTTP 404](https://web.archive.org/web/20251209030858id_/https://www.sfu.ca/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb).
The 9(8) file [requested at the index timestamp](https://web.archive.org/web/20250108152939id_/https://www.sfu.ca/~jverner/RKV98.IIa.Efficient.000000349.081209.FLOAT6040OnWeb)
redirected to the successful 2026 capture above.

## Tableau verification

The Float64 literals round-trip from the archived decimal coefficients. The
error weights are the difference of the published weights, rounded after
subtraction. The 9(8) file gives the interpolation-stage nodes in the headings
of the corresponding rows. The port uses the published order-7 and order-8
extensions.

At 256-bit precision, the maximum absolute residuals of the published
coefficients were as follows. Each pair was checked against all rooted-tree
order conditions, including 200 and 486 conditions for the propagated formulas,
and 85 and 200 for the embedded formulas.

| Pair | Stage row sums | Propagated weights | Embedded weights | Extension polynomial |
| --- | ---: | ---: | ---: | ---: |
| 8(7) | 5.60e-38 | 4.43e-37 | 1.54e-37 | 1.54e-33 |
| 9(8) | 2.00e-39 | 3.21e-40 | 7.80e-40 | 7.58e-36 |

The local interpolation test integrated `y' = y²`, `y(0) = 1`, at 0.37 of
one step. Halving the step from 1/32 to 1/64 gave observed exponents of
8.096 and 9.076 in the absolute local error, consistent with orders 7 and
8. The Julia tests repeat the order-condition checks on the rounded source
constants and exercise `deval` values and derivatives.

## MATLAB R2025a comparison

The solvers reuse the explicit Runge–Kutta controller documented by Shampine
and Reichelt in *The MATLAB ODE Suite*. R2025a callback traces matched the
Verner state update when the step size multiplied the completed weighted sum.
Using that order of operations and the MATLAB-compatible power routine
reproduced the first six mesh points of the tight `ode78` Van der Pol run to
rounding. The traces also confirmed 13 or 16 propagation evaluations per
accepted step, 4 or 5 more for the continuous extension, and retention of the
first derivative on rejected trials. The solver skips the extension when
array output and events need no interior evaluation.

The following are Julia / MATLAB results. Value and derivative differences
are maximum absolute errors on 201 common, equally spaced points.

| Solver | Problem | Accepted | Rejected | Evaluations | Endpoint difference | Dense value difference | Dense derivative difference |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ode78 | Van der Pol, RelTol 1e-6 | 58 / 58 | 18 / 18 | 1202 / 1202 | 6.54e-11 | 7.52e-10 | 1.57e-8 |
| ode78 | Van der Pol, defaults | 35 / 35 | 6 / 6 | 667 / 667 | 2.02e-10 | 2.00e-8 | 7.25e-7 |
| ode78 | Van der Pol, NormControl on, RelTol 1e-6 | 55 / 55 | 13 / 13 | 1091 / 1091 | 6.23e-11 | 2.81e-10 | 1.02e-8 |
| ode78 | Exponential, RelTol 1e-9 | 10 / 10 | 0 / 0 | 170 / 170 | 3.98e-13 | 8.25e-10 | 8.67e-9 |
| ode78 | Quadratic, RelTol 1e-9 | 11 / 11 | 1 / 1 | 199 / 199 | 3.55e-15 | 3.02e-11 | 2.44e-9 |
| ode78 | Complex RHS, real initial value, defaults | 10 / 10 | 0 / 0 | 170 / 170 | 2.22e-16 | 2.60e-12 | 1.17e-10 |
| ode78 | Complex RHS and initial value, RelTol 1e-9 | 10 / 10 | 0 / 0 | 170 / 170 | 4.09e-15 | 5.80e-12 | 2.62e-10 |
| ode89 | Van der Pol, RelTol 1e-6 | 59 / 59 | 8 / 10 | 1359 / 1389 | 6.21e-7 | 2.52e-6 | 3.58e-5 |
| ode89 | Van der Pol, defaults | 38 / 39 | 10 / 9 | 948 / 954 | 7.97e-5 | 3.10e-4 | 8.42e-3 |
| ode89 | Van der Pol, NormControl on, RelTol 1e-6 | 57 / 58 | 13 / 14 | 1392 / 1428 | 3.78e-7 | 9.69e-7 | 2.69e-5 |
| ode89 | Exponential, RelTol 1e-9 | 10 / 10 | 0 / 0 | 210 / 210 | 2.07e-9 | 5.64e-9 | 1.07e-7 |
| ode89 | Quadratic, RelTol 1e-9 | 10 / 10 | 0 / 0 | 210 / 210 | 1.00e-8 | 1.03e-7 | 1.51e-5 |
| ode89 | Complex RHS, real initial value, defaults | 10 / 10 | 0 / 0 | 210 / 210 | 6.28e-16 | 6.81e-13 | 1.41e-11 |
| ode89 | Complex RHS and initial value, RelTol 1e-9 | 10 / 10 | 0 / 0 | 210 / 210 | 5.52e-15 | 1.52e-12 | 3.15e-11 |

Van der Pol ran over `[0,20]` from `[2,0]`, the exponential over `[0,5]`
from 1, and the quadratic over `[0,0.85]` from 1. The complex equation was
`y' = im*y` on `[0,1]` from 1 or `1+2im`. At MATLAB's default refined
output times on the tight Van der Pol case, the maximum value differences
were 7.56e-10 for `ode78` and 3.08e-6 for `ode89`.

The Chebfun wrappers produced lengths 254 and 237 in both implementations.
Against the MATLAB solver at its refined output times, the Julia Chebfun
errors were 7.55e-6 and 3.06e-6. The original Chebfun IVP test passed all
ten checks in R2025a, and the Julia port passed all ten with the same
tolerances.

MathWorks documents a different pair for `ode89`, Verner's robust 9(8)
formula. The R2025a trace had a second-stage node of 0.04, while the requested
efficient tableau has 0.03462. The port uses the requested coefficients,
which accounts for the remaining difference in the adaptive meshes and
values. [MathWorks ode78 documentation](https://www.mathworks.com/help/matlab/ref/ode78.html),
[MathWorks ode89 documentation](https://www.mathworks.com/help/matlab/ref/ode89.html).

## Review regression comparisons

Both Julia solvers and MATLAB R2025a returned `[0, 1, 1]` to rounding for a
unit-integral pulse supported on the first interval of `tspan = [0, 1e-5, 1]`.
An explicit `InitialStep = 0.1` produced a first accepted step of length 0.1
in all four runs. The initial-step cap applies when the solver chooses the
initial step automatically.

For the real-start equation `y' = 1 + im*max(t-0.5,0)^3`, `y(0) = 0`, both
solvers and wrappers reached `1 + im/64` at `t = 1` to within `2e-10`.
With `RelTol = 1e-11` and `AbsTol = 1e-13`, the two-point solution structures
gave the following Julia / MATLAB results.

| Solver | Accepted | Rejected | Absolute endpoint difference |
| --- | ---: | ---: | ---: |
| ode78 | 16 / 18 | 1 / 2 | 1.63e-10 |
| ode89 | 16 / 17 | 2 / 3 | 3.30e-13 |

The regressions also check interpolation, an RHS that first becomes complex
at an interpolation stage, and event and output callbacks across the
transition to complex values.

### Review round 2

For `y' = 1`, both Julia and R2025a took one step on `[1, nextfloat(1.0)]`
with default options and four steps over 64 ulps with `MaxStep = eps(1.0)/4`.
The accepted time points advanced strictly and reached the requested endpoint
in both cases. The relative endpoint solution error was at most `2.22e-16`.

Both implementations took 11 steps for `im*y' = y` on `[0, 1]` with
`y(0) = 1`, `RelTol = 1e-10`, and `AbsTol = 1e-12`, using a constant scalar
mass, a time-dependent callback, or a state-dependent callback. The absolute
endpoint errors from `exp(-im)` were `1.21e-14` for `ode78` and `3.14e-16` for
`ode89` in both implementations. The 14 calibration runs above reproduced
the recorded step counts and solution differences.
