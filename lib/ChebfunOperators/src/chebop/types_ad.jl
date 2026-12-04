# Types of the chebop/ad group: @adchebfun, @treeVar (@stringParser has no
# instances: its static methods are the functions `stringParser_*`).

"""
    ADChebfun

Port of the MATLAB class @adchebfun (automatic differentiation of chebfuns).
Fields as in MATLAB:

* `func`          -- a ChebFun (or a number) the ADChebfun represents;
* `jacobian`      -- the Frechet derivative of `func` with respect to the
                     seeding variable(s): an OperatorBlock / FunctionalBlock, a
                     ChebMatrix (after `seed` with several blocks), a ChebFun
                     (derivative w.r.t. a scalar parameter) or a number;
* `linearity`     -- linearity information: a scalar (Bool/Int) or a 1 x m
                     matrix (one entry per block of the jacobian);
* `domain`        -- the domain (breakpoints);
* `jumpLocations` -- points where explicit jump conditions were given.

Construct with `adchebfun(u)` (u a ChebFun), `adchebfun(c, dom)` (c a number)
or `adchebfun(op, dom...)` (arguments of the chebfun constructor).  MATLAB
ADCHEBFUN *arrays* (e.g. `[diff(u) + v; u]`) are Julia `Vector{ADChebfun}`s.
"""
mutable struct ADChebfun
    func::Any
    jacobian::Any
    linearity::Any
    domain::Vector{Float64}
    jumpLocations::Vector{Float64}
end
ADChebfun() = ADChebfun(nothing, nothing, 1, Float64[], Float64[])

"""
    TreeVar

Port of the MATLAB class @treeVar: syntax trees of ODEs, used to detect the
differential order and to convert higher-order ODEs to first-order systems
(`treeVar_toFirstOrder`).  Fields: `tree` (an MStruct with fields `method`,
`numArgs`, `diffOrder`, `height`, `ID`, `hasTerms` and `center` or
`left`/`right`) and `domain`.  Construct with `treeVar(IDvec, domain)` or
`treeVar()`.
"""
mutable struct TreeVar
    tree::Any
    domain::Vector{Float64}
end
