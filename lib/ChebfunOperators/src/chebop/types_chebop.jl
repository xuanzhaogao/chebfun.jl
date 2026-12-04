# Type of the chebop group (port of the @chebop class).

"""
    ChebOp

Port of the MATLAB @chebop class: an operator acting on functions (CHEBFUN
or CHEBMATRIX objects) on `domain`, with boundary conditions.  Construct with
[`chebop`](@ref).  Fields (MATLAB properties; MATLAB `[]` is `nothing`):

* `domain` (row vector of the domain with breakpoints, `Vector{Float64}`),
* `op` (the operator, a function `(x, u) -> ...` / `u -> ...` /
  `(x, u, v, ...) -> ...`), `opShow` (description used for display),
* `lbc`, `rbc` (left/right boundary conditions), `bc` (other conditions,
  or `"periodic"`), with `lbcShow`, `rbcShow`, `bcShow` (what was assigned),
* `init` (initial guess), `numVars` (number of unknown variables),
* `vectorize` (Bool, see `chebop_vectorizeOp`), `maxnorm` (max norm for
  IVP solvers).

Assigning `N.lbc`, `N.rbc`, `N.bc`, `N.op`, `N.init` or `N.domain` runs the
MATLAB property set methods (parsing of numeric / keyword boundary
conditions etc.).  As MATLAB objects are values, ported methods copy a
CHEBOP before assigning its fields.
"""
mutable struct ChebOp
    domain::Vector{Float64}
    op::Any
    opShow::Any
    lbc::Any
    lbcShow::Any
    rbc::Any
    rbcShow::Any
    bc::Any
    bcShow::Any
    init::Any
    numVars::Any
    vectorize::Bool
    maxnorm::Any
end
