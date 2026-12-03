# Port of @chebfun/quantumstates.m and deflationFun.m.

"""
    d = quantumstates([ax,] V[, n][, h][, "noplot"])
    U, D = quantumstates(...; nargout = 2)
    ax = quantumstates(V[, n][, h]; nargout = 0)

Port of CHEBFUN/QUANTUMSTATES: eigenvalues `d` (sorted) and eigenfunctions
`U` (a 1 x n CHEBMATRIX; `D` the diagonal matrix of eigenvalues) of the
Schroedinger operator `L u = -h^2 u'' + V(x) u` on the domain of the
potential `V` (a CHEBFUN), with `u = 0` at both ends (periodic boundary
conditions if `V` is periodic).  Defaults: `n = 10` states, `h = 0.1`
(`quantumstates(V, n)` with integer `n`, `quantumstates(V, h)` with
non-integer `h`).

Load CairoMakie.jl to display the potential and eigenstates by default. With the
plotting extension active, supply a `ChebAxes` as the first argument to draw
on it while returning the eigenvalues or eigenpairs. With `nargout = 0`,
returns the axes for inspection or rendering. Pass `"noplot"` to skip plotting.
"""
quantumstates(varargin...; nargout::Int = 1) = _quantumstates(nothing, varargin, nargout)

# The extension supplies the optional plot for the computed eigenstates.
function _quantumstates_plot end

function _quantumstates(ax, varargin, nargout)
    nargin = length(varargin)
    last = varargin[nargin]
    noplot = (last isa AbstractString || last isa Symbol) && lowercase(String(last)) == "noplot"
    nargin1 = nargin                                   # no of input args
    if noplot
        nargin1 -= 1
    end
    V = varargin[1]                                    # potential function
    n = 10                                             # default no of states
    h = 0.1                                            # default constant
    if nargin1 == 3
        n = Int(varargin[2])
        h = varargin[3]
    end
    if nargin1 == 2
        v2 = varargin[2]
        if v2 == mround(v2)
            n = Int(v2)
        else
            h = v2
        end
    end

    xmin, xmax = domain(V; nargout = 2)                # domain of problem
    L = chebop([xmin, xmax])
    istrig = isPeriodicTech(V)                         # is the potential periodic?
    if istrig
        L.bc = "periodic"
    else
        L.lbc = 0
        L.rbc = 0
    end
    L.op = (x, u) -> -h^2 * diff(u, 2) + V .* u        # Schroedinger operator
    U, D = eigs(L, n, "sr"; nargout = 2)               # compute evals/efuns
    d = diag(D)                                        # vector of evals
    ii = msortperm(d)                                  # sort them
    d = d[ii]
    U = U isa AbstractChebMatrix ? chebmatrix(U.blocks[:, ii]) : extractColumns(U, ii)

    if !noplot
        if applicable(_quantumstates_plot, ax, V, n, h, xmin, xmax, istrig, U, d, nargout)
            axes = _quantumstates_plot(ax, V, n, h, xmin, xmax, istrig, U, d, nargout)
            nargout == 0 && return axes
        elseif nargout == 0
            throw(ArgumentError("Load CairoMakie.jl to enable quantumstates plotting."))
        end
    end

    if nargout == 2
        return U, Diagonal(d) |> Matrix
    else
        return d
    end
end

"""
    out = deflationFun(Nu, u, r, p, alp, type)

Port of CHEBFUN/DEFLATIONFUN: wrapper for CHEBMATRIX/DEFLATIONFUN (the
deflated operator value `Nu * (1/prod ||u - r_k||^p + alp)`), converting
the CHEBFUN `r` of known solutions to a CHEBMATRIX.
"""
deflationFun(Nu::Union{ChebFun,Quasimatrix}, u, r::Union{ChebFun,Quasimatrix}, p, alp,
             type = "L2") = deflationFun(Nu, u, chebmatrix(r), p, alp, type)
