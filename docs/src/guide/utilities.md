# Points, quadrature, and transforms

`chebpts` returns Chebyshev points. Request `nargout=2` to obtain
quadrature weights, or `nargout=4` for barycentric weights and angles too.
`legpts`, `jacpts`, `lobpts`, `radaupts`, `hermpts`, `lagpts`, and
`ultrapts` provide grids for other quadrature rules. Use `trigpts` for a
periodic grid and `chebpts2` or `chebpts3` for tensor grids.

```julia
using Chebfun, LinearAlgebra

x, w = chebpts(32, [0, 1]; nargout=2)
dot(w, exp.(x))   # Clenshaw–Curtis quadrature on [0, 1]
diffmat(32)
```

Use `bary` or `barymat` for barycentric interpolation.
`chebcoeffs2chebvals` and `chebvals2chebcoeffs` convert between
Chebyshev coefficients and values. `cheb2leg`, `leg2cheb`, and
`jac2jac` convert coefficient bases. The static MATLAB transforms have
qualified names such as `chebfun_dct`, `chebfun_idct`, `chebfun_dst`,
and `chebfun_nufft`.

```julia
nodes = chebpts(17)
coeffs = chebvals2chebcoeffs(cos.(nodes))
chebcoeffs2chebvals(coeffs)
```
