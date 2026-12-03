# Functions on rectangles and boxes

`chebfun2` approximates a function on a rectangle as a low-rank sum of
separable functions. Its domain is `[xmin, xmax, ymin, ymax]`, defaulting
to the square `[-1, 1]^2`. Use `chebfun2v` for a vector field.
`sum2` integrates over the rectangle, `gradient` gives a vector field, and
`diff(f, k, dim)` differentiates along a selected coordinate.

```julia
using Chebfun

f2 = chebfun2((x, y) -> exp(x * y), [-1, 1, 0, 2])
v2 = chebfun2v((x, y) -> -y, (x, y) -> x)
f2(0.5, 1.0)
sum2(f2)
gradient(f2)
```

`chebop2` constructs a linear PDE operator on a rectangle. Supply a
callback such as `u -> lap(u)`, set the boundary conditions on the required
edges, and solve with `N \ rhs`.

`chebfun3` approximates functions on boxes using a low-rank Tucker
representation. `chebfun3t` stores a full tensor of coefficients and
`chebfun3v` combines components into a vector field. A box domain has six
entries `[xmin, xmax, ymin, ymax, zmin, zmax]`.

```julia
f3 = chebfun3((x, y, z) -> x^2 + y^2 + z^2)
t3 = chebfun3t((x, y, z) -> x * y * z)
v3 = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
f3(0.2, 0.3, 0.4)
sum3(f3)
```

Use `chebfun3(op, domain, "classic")` to select the slice-Tucker
constructor. Its `"fiberDim"` option controls the initial fiber direction.
