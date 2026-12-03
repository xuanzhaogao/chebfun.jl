# Functions on intervals

`chebfun` constructs an adaptive approximation on `[-1, 1]` by default.
Supply a domain vector to choose endpoints and interior breakpoints. Use
`"splitting", "on"` to locate breaks adaptively, or `"trig"` for a periodic
function.

```julia
using Chebfun, LinearAlgebra

x = chebfun(identity, [-1, 1])
f = exp(x) .* (x.^2 - 0.25)
g = chebfun(t -> abs(t), [-1, 0, 1])
p = chebfun(t -> cos(t) + sin(2t), [0, 2pi], "trig")

roots(f)
sum(f)
diff(f, 2)
cumsum(f)
```

Use dotted operators for pointwise multiplication, division, and powers.
Elementary functions such as `exp(f)` compose with the chebfun. `sum(f)`
integrates on its domain, `cumsum(f)` gives an antiderivative anchored at
the left endpoint, and `restrict(f, [a, b])` selects a smaller interval.
`roots(f)` finds real roots on the domain and `roots(f, "all")` requests
complex roots where supported.

Each callback can return several values per point to construct an
array-valued chebfun. A quasimatrix can also hold separate ChebFun columns.
Use standard LinearAlgebra functions to work with these continuous columns.

```julia
A = hcat(chebfun(1), x, x.^2)
Q, R = qr(A; nargout=2)
svdvals(A)
c = A \ f
```

## Polynomial and rational approximation

- `minimax` computes best uniform polynomial or rational approximants.
  `remez` is the deprecated interface to the same routine.
- `cf` computes a Carathéodory–Fejér approximant to a chebfun.
- `aaa` computes an adaptive barycentric rational approximant from a
  function or samples. `aaatrig` is the periodic counterpart.
- `ratinterp` computes a rational interpolant or a least-squares rational
  fit at supplied nodes. `trigratinterp` handles periodic data.

```julia
f = chebfun(exp)
p = minimax(f, 4)
p_cf, q_cf, r_cf, err_cf = cf(f, 3, 2; nargout=4)
r_aaa = aaa(f)
r_interp = ratinterp(f, 3, 2)
(r_aaa(0.25), r_interp(0.25))
```
