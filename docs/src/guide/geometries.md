# Sphere, disk, and ball

`spherefun`, `diskfun`, and `ballfun` represent scalar functions on the
unit sphere, disk, and ball. Their vector-valued counterparts are
`spherefunv`, `diskfunv`, and `ballfunv`. The objects support calculus
in their respective geometries, including gradients, Laplacians, and
geometric integrals.

```julia
using Chebfun

s = spherefun((x, y, z) -> z)
d = diskfun((x, y) -> x^2 + y^2)
b = ballfun((x, y, z) -> x^2 + y^2 + z^2)

s(0.0, 0.0, 1.0)
d(0.25, 0.5)
b(0.25, 0.5, 0.0)
sum2(s)
sum2(d)
sum3(b)
```

A sphere callback can also take longitude and colatitude as its two
arguments. Evaluation can use either `s(longitude, colatitude)` or Cartesian
coordinates on the sphere. Disk and ball constructors accept the
`"polar"` or `"spherical"` option, respectively, for callbacks written
in intrinsic coordinates. Inspect the constructor signatures for argument
order before reusing a coordinate callback.

The sphere and disk have dedicated Poisson and Helmholtz solvers. The ball
has a Helmholtz solver. See the [API reference](../api.md) for their
boundary data and parameters.
