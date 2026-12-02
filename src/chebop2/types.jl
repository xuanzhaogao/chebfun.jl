# Type definitions of the chebop2 component (@chebop2).  Included before all
# component code.

"""
    ChebOp2

Port of the MATLAB @chebop2 class: a linear partial differential operator on
a rectangle, used to solve linear PDEs with the ultraspherical spectral
method (Townsend & Olver, J. Comput. Phys. 299 (2015) 106-123).  The
MATLAB-style constructor is `chebop2(...)`; `ChebOp2()` is the empty CHEBOP2.

Fields (all MATLAB properties; `nothing` is the MATLAB `[]`):

* `domain`: [a, b, c, d] (rectangle [a, b] x [c, d]),
* `op`: the operator (a function of `u` or of `(x, y, u)`),
* `ubc`, `lbc`, `rbc`, `dbc`: up, left, right and down boundary conditions
  (CHEBFUNs, functions `(x, u) -> ...` or "periodic"),
* `dim`, `scale`: size of the system, relative solution scale (unused),
* `coeffs`: matrix of constant coefficients (rows: x-derivatives, columns:
  y-derivatives) or a `Matrix{Any}` (MATLAB cell array) of variable
  coefficients (rows: y-derivatives, columns: x-derivatives),
* `rhs`: righthand side found in the operator, if any,
* `xorder`, `yorder`: differential orders in x and y,
* `U`, `S`, `V`: low rank (separable) form of the operator.

Assigning `N.lbc = val` (and `rbc`, `ubc`, `dbc`, `bc`, `domain`, `op`,
`xorder`, `yorder`, `coeffs`, `U`, `S`, `V`, `rhs`) goes through `set` (MATLAB
subsasgn), which converts boundary data to CHEBFUNs.  Note that `M = N`
aliases in Julia; use `M = copy(N)` for MATLAB value semantics.
"""
mutable struct ChebOp2
    domain::Any
    op::Any
    ubc::Any
    lbc::Any
    rbc::Any
    dbc::Any
    dim::Any
    scale::Any
    coeffs::Any
    rhs::Any
    xorder::Any
    yorder::Any
    U::Any
    S::Any
    V::Any
    ChebOp2() = new(nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing,
                    nothing, nothing, 0, 0, nothing, nothing, nothing)
end

Base.copy(N::ChebOp2) = shallowcopy(N)
