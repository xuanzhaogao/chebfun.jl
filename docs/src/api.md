# API reference

See the [MATLAB differences](matlab_differences.md) for output and calling
conventions shared across components.

## Native API

### Series and construction

```@docs
Chebyshev1
Chebyshev2
FourierSeries
ApproximationOptions
ConstructionContext
approximate
from_values
from_coefficients
coefficients
samplevalues
ncoefficients
ncomponents
chop_index
resize_series
```

### Evaluation and execution

```@docs
evaluate!
barycentric!
ClenshawWorkspace
FourierWorkspace
ExecutionOptions
set_threading!
```

### Grids and quadrature

```@docs
ChebyshevGrid
LegendreGrid
JacobiGrid
QuadratureOptions
nodes
quadrature
barycentric_weights
angles
differentiation_matrix
```

## Functions on intervals

```@docs
chebfun
chebfunpref
quasimatrix
```

```@autodocs
Modules = [Chebfun.Chebfun1D]
Private = false
Pages = ["calculus/roots.jl", "calculus/sum.jl", "calculus/diff.jl", "calculus/cumsum.jl", "calculus/stats.jl", "linalg/qr.jl", "linalg/svd.jl"]
```

```@autodocs
Modules = [Chebfun.Chebfun1D]
Private = false
Pages = ["approx/aaa.jl", "approx/aaatrig.jl", "approx/cf.jl", "approx/minimax.jl", "approx/ratinterp.jl", "approx/remez.jl", "approx/trigratinterp.jl", "approx/chebpade.jl", "approx/trigpade.jl", "approx/trigremez.jl"]
```

## Operators and differential equations

```@docs
chebop
linop
linearize
solvebvp
solveivp
mldivide
chebop2
```

```@autodocs
Modules = [Chebfun.ChebfunOperators]
Private = false
Pages = ["odesolvers/odeset.jl", "odesolvers/deval.jl", "odesolvers/explicit_rk.jl", "odesolvers/ode78.jl", "odesolvers/ode89.jl", "odesolvers/ode113.jl", "odesolvers/ode15s.jl", "odesolvers/ode23t.jl", "odesolvers/bvp.jl", "linop/ode/odesolvers.jl"]
```

## Functions on rectangles and boxes

```@docs
chebfun2
chebfun2v
chebfun3
chebfun3v
chebfun3t
```

## Sphere, disk, and ball

```@docs
spherefun
spherefunv
diskfun
diskfunv
ballfun
ballfunv
spherefun_poisson
spherefun_helmholtz
diskfun_poisson
diskfun_helmholtz
```

```@autodocs
Modules = [Chebfun.ChebfunGeometries]
Private = false
Pages = ["ballfun/helmholtz.jl"]
```

## Time-dependent PDEs

```@autodocs
Modules = [Chebfun.ChebfunSpin]
Private = false
Pages = ["spin/entrypoints.jl", "spin/operators.jl", "spin/preferences.jl"]
```

## Examples and coordinate constructors

```@autodocs
Modules = [Chebfun.cheb]
Pages = ["coordinates.jl", "gallery.jl", "gallerytrig.jl", "gallery2.jl", "gallery3.jl", "gallerysphere.jl", "gallerydisk.jl", "galleryball.jl"]
```

## Points and transforms

```@autodocs
Modules = [Chebfun.ChebfunCore]
Private = false
Pages = ["toplevel/legpts.jl", "toplevel/jacpts.jl", "toplevel/quadmisc.jl", "toplevel/quad2d.jl", "toplevel/coeffconv.jl", "toplevel/diffmat.jl", "toplevel/transforms.jl", "toplevel/nufft.jl", "toplevel/cheb2leg.jl", "toplevel/leg2cheb.jl", "toplevel/jac2jac.jl"]
```

```@docs
chebpts
chebpts3
trigpts
paduapts
chebkind
chebfuneps
intmat
```

## Plotting

See the [plotting guide](guide/plotting.md) for the extension's entry points.
