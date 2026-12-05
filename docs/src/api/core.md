# ChebfunCore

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
chebfunpref
```
