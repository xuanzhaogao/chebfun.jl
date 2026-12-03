# The cheb module

The exported submodule `cheb` corresponds to MATLAB's `+cheb` package.
Use qualified names such as `cheb.gallery("sinefun1")`. Related galleries
include `cheb.gallerytrig`, `cheb.gallery2`, `cheb.gallery3`,
`cheb.gallerysphere`, `cheb.gallerydisk`, and `cheb.galleryball`.

Coordinate helpers construct Chebfun objects directly. Destructure the tuple
from `cheb.xy` or `cheb.xyz` into separate Julia variables.

```julia
using Chebfun

t = cheb.x()
x, y = cheb.xy()
f = x.^2 + y.^2
sample = cheb.gallery("sinefun1")
f(0.3, 0.4)
```

The submodule also includes `cheb.bernoulli`, `cheb.bspline`, and
`cheb.revolution`. Use Julia help mode on a qualified name to inspect
the options.
