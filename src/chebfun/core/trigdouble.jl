# Port of trigdouble.m (a worker class for PDESOLVE: values of a periodic
# function on an equispaced grid, with Fourier differentiation).
#
# MATLAB's trigdouble is a subclass of @chebdouble (ported with the chebop
# component); only the methods trigdouble overrides are defined here: diff,
# sum, integral, cumsum, fred, volt and feval.  The arithmetic operators of
# @chebdouble are to be added for TrigDouble together with @chebdouble.

"""
    TrigDouble

Port of the class `trigdouble` (a `chebdouble` on a periodic grid): fields
`values` (values at `trigpts(N, domain)`), `domain`, `diffOrder`.  Construct
with `trigdouble(vals, dom)`.
"""
mutable struct TrigDouble
    values::Any
    domain::Vector{Float64}
    diffOrder::Int
end

"""
    u = trigdouble(vals, dom = [-1, 1])

Port of the trigdouble constructor (via the chebdouble constructor).
"""
trigdouble(vals, dom = [-1.0, 1.0]) = TrigDouble(vals, Float64.(collect(dom)), 0)

Base.copy(u::TrigDouble) = TrigDouble(u.values, copy(u.domain), u.diffOrder)

# Persistent storage of differentiation matrices (MATLAB `persistent D`).
const _TRIGDOUBLE_D = Ref{Vector{Any}}(Any[])

"""
    diff(u::TrigDouble, k = 1)

Port of trigdouble/diff: the k-th derivative of `u` by Fourier
differentiation matrices (`trigcolloc.diffmat`).
"""
function diff(u::TrigDouble, k::Integer = 1)
    D = _TRIGDOUBLE_D[]
    N = size(u.values, 1)

    # Construct D if we don't match a previous discretization:
    if isempty(D) || length(D) < k || !isassigned(D, k) || size(D[k], 1) != N
        if length(D) < k
            resize!(D, k)
        end
        D[k] = trigcolloc_diffmat(N, k)   # Diffmat
    end

    # Interval scaling. (Note: trigtech.diffmat is defined on [0, 2*pi))
    c = 2 / (u.domain[end] - u.domain[1])

    # Multiplying by the kth-order differentiation matrix:
    u = copy(u)
    u.values = c^k * (D[k] * u.values)

    # Update the difforder:
    u.diffOrder = u.diffOrder + k
    return u
end

# Persistent storage of quadrature weights (MATLAB `persistent W`).
const _TRIGDOUBLE_W = Dict{Int,Any}()

"""
    sum(u::TrigDouble)

Port of trigdouble/sum: the integral of `u` (partial integrals are not
implemented, as in MATLAB).
"""
function sum(u::TrigDouble, a = nothing, b = nothing)
    if a !== nothing
        cheb_error("CHEBFUN:FOURDOUBLE:sum:notImplemented",
                   "Partial integrals not implemented yet.")
    end

    N = size(u.values, 1)

    # Retrieve or compute weights:
    if N > 5 && haskey(_TRIGDOUBLE_W, N)
        # Weights are already in storage!
    else
        c = (u.domain[end] - u.domain[1]) / 2   # Interval scaling.
        _TRIGDOUBLE_W[N] = c .* permutedims(quadwts(TrigTech, N))
    end

    # Find the sum by multiplying by the weights vector:
    I = _TRIGDOUBLE_W[N] * u.values
    return length(I) == 1 ? I[1] : I
end

"""Port of trigdouble/integral (same as `sum`)."""
integral(u::TrigDouble, varargin...) = sum(u, varargin...)

"""Port of trigdouble/cumsum: not implemented (throws, as in MATLAB)."""
cumsum(u::TrigDouble) =
    cheb_error("CHEBFUN:FOURDOUBLE:cumsum:notImplemented", "CUMSUM not implemented yet.")

"""Port of trigdouble/fred: not implemented (throws, as in MATLAB)."""
fred(K, u::TrigDouble) =
    cheb_error("CHEBFUN:FOURDOUBLE:fred:notImplemented", "FRED not implemented yet.")

"""Port of trigdouble/volt: not implemented (throws, as in MATLAB)."""
volt(K, u::TrigDouble) =
    cheb_error("CHEBFUN:FOURDOUBLE:volt:notImplemented", "VOLT not implemented yet.")

"""
    feval(u::TrigDouble, y)

Port of trigdouble/feval: evaluate the trigonometric interpolant of the data
`u.values` at `y` by barycentric interpolation (`trigBary`).
"""
function feval(u::TrigDouble, y)
    n = size(u.values, 1)
    x = trigpts(n, u.domain)
    return trigBary(y, u.values, x, u.domain)
end
