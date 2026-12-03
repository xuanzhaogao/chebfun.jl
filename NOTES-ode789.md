# ode78 and ode89

## Coefficient provenance

The live SFU pages returned HTTP 404. The [archived SFU index, 2025-01-08
15:29:39 UTC](https://web.archive.org/web/20250108152939id_/https://www.sfu.ca/~jverner/)
lists the efficient 8(7) and robust 9(8) pairs used here. Each full
coefficient file also contains its continuous extensions. The raw files
were treated as numeric data.

| Archive capture (UTC) | Verner file | SHA-256 |
| --- | --- | --- |
| 2009-02-27 01:18:29 | [RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb](https://web.archive.org/web/20090227011829id_/http://www.math.sfu.ca:80/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb) | `953a81dd1fca8975f6977942bfb565bd3897e4ec9f82619f1ee55ef96360cb01` |
| 2025-03-07 19:55:14 | [RKV98.IIa.Robust.000000351.081209.FLOAT6040OnWeb](https://web.archive.org/web/20250307195514id_/https://www.sfu.ca/~jverner/RKV98.IIa.Robust.000000351.081209.FLOAT6040OnWeb) | `035028122aea1e21215215405b131f6d0d44cb3bbadc19364709727c6316350a` |

The [8(7) link under the 2025 index host](https://web.archive.org/web/20250108152939id_/https://www.sfu.ca/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb)
redirected to a [2025-12-09 03:08:58 UTC capture with HTTP 404](https://web.archive.org/web/20251209030858id_/https://www.sfu.ca/~jverner/RKV87.IIa.Efficient.000000282866.081208.FLOAT40OnWeb).
The robust 9(8) file [requested at the index timestamp](https://web.archive.org/web/20250108152939id_/https://www.sfu.ca/~jverner/RKV98.IIa.Robust.000000351.081209.FLOAT6040OnWeb)
redirected to the March 2025 capture above. The previous calibration used
[RKV98.IIa.Efficient.000000349.081209.FLOAT6040OnWeb, captured 2026-06-16 09:32:51 UTC](https://web.archive.org/web/20260616093251id_/https://www.sfu.ca/~jverner/RKV98.IIa.Efficient.000000349.081209.FLOAT6040OnWeb).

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
| 9(8) | 6.10e-39 | 1.90e-39 | 2.49e-39 | 6.45e-35 |

The local interpolation test integrated `y' = y²`, `y(0) = 1`, at 0.37 of
one step in 256-bit arithmetic using the archived coefficients. Halving
the step from 1/32 to 1/64 gave observed exponents of 8.096 and 9.087 in
the absolute local error, consistent with orders 7 and 8. The Julia tests
repeat the order-condition checks on the rounded source constants and
exercise `deval` values and derivatives.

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
| ode89 | Van der Pol, RelTol 1e-6 | 59 / 59 | 10 / 10 | 1389 / 1389 | 3.11e-15 | 2.32e-12 | 3.21e-11 |
| ode89 | Van der Pol, defaults | 39 / 39 | 9 / 9 | 954 / 954 | 3.11e-15 | 2.68e-12 | 3.39e-11 |
| ode89 | Van der Pol, NormControl on, RelTol 1e-6 | 58 / 58 | 14 / 14 | 1428 / 1428 | 4.88e-15 | 1.86e-12 | 2.84e-11 |
| ode89 | Exponential, RelTol 1e-9 | 10 / 10 | 0 / 0 | 210 / 210 | 2.84e-13 | 1.21e-10 | 7.26e-10 |
| ode89 | Quadratic, RelTol 1e-9 | 10 / 10 | 0 / 0 | 210 / 210 | 2.66e-15 | 4.11e-12 | 1.29e-10 |
| ode89 | Complex RHS, real initial value, defaults | 10 / 10 | 0 / 0 | 210 / 210 | 6.28e-16 | 1.30e-13 | 9.32e-12 |
| ode89 | Complex RHS and initial value, RelTol 1e-9 | 10 / 10 | 0 / 0 | 210 / 210 | 5.52e-15 | 2.98e-13 | 2.08e-11 |

Van der Pol ran over `[0,20]` from `[2,0]`, the exponential over `[0,5]`
from 1, and the quadratic over `[0,0.85]` from 1. The complex equation was
`y' = im*y` on `[0,1]` from 1 or `1+2im`. At MATLAB's default refined
output times on the tight Van der Pol case, the maximum value differences
were 7.56e-10 for `ode78` and 2.18e-12 for `ode89`.

With the robust pair, the `ode89` accepted-step times agree to within
4.80e-14 across the seven cases. For default Van der Pol, the efficient
pair gave 38 accepted steps and 10 rejections, with a maximum dense value
difference of 3.10e-4. The robust pair matches R2025a's 39 accepted steps
and 9 rejections and reduces that difference to 2.68e-12.

The Chebfun wrappers produced lengths 254 and 237 in both implementations.
Against the MATLAB solver at its refined output times, the Julia Chebfun
errors were 7.55e-6 and 9.92e-7. The original Chebfun IVP test passed all
ten checks in R2025a, and the Julia port passed all ten with the same
tolerances.

The R2025a `ode89` trace has a second-stage node of 0.04, which matches
Verner's robust tableau. [MathWorks ode78 documentation](https://www.mathworks.com/help/matlab/ref/ode78.html),
[MathWorks ode89 documentation](https://www.mathworks.com/help/matlab/ref/ode89.html).

## Review regression comparisons

### Review round 1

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
`ode89` in both implementations. The calibration at that time used the
efficient 9(8) tableau.

### Review round 3

On a retry, both Verner solvers scale the error using the starting state
and the absolute tolerance floor. The first trial still uses both the
starting and trial states. The rejection regression solves `y' = -exp(y)`
from zero on `[0,10]` with both values of `NormControl`. R2025a accepts an
initial step of 4 for `ode89`, so the `ode89` regression sets
`InitialStep = MaxStep = 10`.

Julia and R2025a agree in both norm modes. For `ode78` with
`InitialStep = MaxStep = 4`, each takes 5 steps, rejects 3, and reaches an
absolute endpoint error of 1.096e-5 against `-log(11)`. For `ode89` at
step 10, each takes 4 steps, rejects 3, and reaches an error of 6.136e-8.
With the previous retry weights and the same robust tableau, `ode89`
accepted the first retry and took 3 steps with 1 rejection.

### Review round 4

For `y' = -exp(y)` from zero on `[0, 10000]` with
`InitialStep = MaxStep = 10000`, both Julia solvers and R2025a accepted
12 steps and rejected 11 trials with either value of `NormControl`.
The RHS evaluation counts matched at 336 for `ode78` and 417 for
`ode89`. The endpoint values differed by 2.65e-12 and 0, respectively.

For `y' = -1` from 1 on `[0, 2]` with `NonNegative = 1` and
`NormControl = "on"`, both implementations returned zero at the endpoint.
`ode78` accepted 24 steps and rejected 17, and `ode89` accepted 29 and
rejected 15. R2025a made one additional RHS call at the initial point for
each constrained solve.

For `y' = -1` from 0.2 on `[0, 1]` with `NonNegative = 1`,
`AbsTol = 2`, and `InitialStep = MaxStep = 1`, two-output `deval`
returned exactly zero for both the value and derivative at 0.75 and 1
in Julia and R2025a. With an unconstrained component added and selected
alongside the constrained component, its derivative remained approximately
−1 at 0.75.
