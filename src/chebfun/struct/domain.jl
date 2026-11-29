# Port of the @domain class (chebfun/@domain/*.m).
#
# MATLAB's DOMAIN inherits from DOUBLE and is "mostly intended for backward
# compatibility".  In Julia, `Domain <: AbstractVector{Float64}` wraps the
# vector of breakpoints, so it can be passed anywhere a domain vector is
# accepted (indexing and arithmetic return plain Float64 values / Vectors, as
# MATLAB's DOMAIN/SUBSREF returns doubles).  The deprecated operator methods
# (cumsum, diag, diff, eye, feval, fred, sum, volt, zeros) return LINOPs and
# need the chebop component.

"""
    Domain(data)

Port of the MATLAB @domain class: a row vector of breakpoints.  Construct with
`domain(a, b, ...)` / `domain([a, b, ...])`.  A `Domain` is an
`AbstractVector{Float64}`; `Vector(d)` (MATLAB `double(d)`) gives the data.
"""
struct Domain <: AbstractVector{Float64}
    data::Vector{Float64}
end

Base.size(d::Domain) = size(d.data)
Base.IndexStyle(::Type{Domain}) = IndexLinear()
Base.getindex(d::Domain, i::Int) = d.data[i]
Base.setindex!(d::Domain, v, i::Int) = (d.data[i] = v)
Base.copy(d::Domain) = Domain(copy(d.data))

# Hooks of the CHEBFUN constructor (core/chebfun.jl) for @domain arguments
# (MATLAB: chebfun(op, domain(a, b)) uses double(dom)).
_chebfun_isdomainobj(::Domain) = true
_chebfun_domaindouble(d::Domain) = copy(d.data)

"""
    domain(varargin...)

Port of the @domain constructor `domain(varargin)`: the horizontal
concatenation of the inputs as a `Domain`, e.g. `domain(-1, 1)`,
`domain([-1, 0, 1])`.  `domain()` is an empty domain.  (For a ChebFun `f`,
`domain(f)` is the @chebfun method returning its breakpoints.)
"""
domain() = Domain(Float64[])
function domain(varargin::Union{Real,AbstractArray{<:Real}}...)
    data = Float64[]
    for v in varargin
        append!(data, Float64.(vec(collect(v))))
    end
    return Domain(data)
end

"""
    validate(dom; nargout=1)

Port of DOMAIN/VALIDATE: true if `dom` is a valid domain (a 1xM vector of
ordered, non-NaN doubles, M >= 2, or empty).  With `nargout = 0` an invalid
domain throws `CHEBFUN:DOMAIN:domain:invalid`.
"""
function validate(dom::Union{Domain,AbstractVecOrMat{<:Real}}; nargout::Int = 1)
    out = true
    d = dom isa Domain ? dom.data : dom
    if any(isnan, d)
        out = false
    elseif isempty(d)
        return out
    elseif (d isa AbstractMatrix && size(d, 1) > 1) || length(d) < 2
        out = false
    elseif any(Base.diff(vec(d)) .<= 0)
        out = false
    end
    if out == false && nargout == 0
        cheb_error("CHEBFUN:DOMAIN:domain:invalid",
                   "Ends must be a 1xM vector of ordered doubles.")
    end
    return out
end

"""
    domain_toDouble(varargin...)

Port of the static DOMAIN.TODOUBLE: returns the arguments (as a tuple) with
`Domain` objects converted to `Vector{Float64}`.
"""
domain_toDouble(varargin...) = map(v -> v isa Domain ? Vector(v) : v, varargin)

"""
    domain_merge(dom1, dom2, ..., domN, [tol])

Port of the static DOMAIN.MERGE: merge the breakpoints of the domains (sorted
vectors) to the tolerance `tol` (default `100*eps*max(hscales)`).  Throws
`CHEBFUN:DOMAIN:merge:incompat` if the end points differ by more than `tol`.
Always returns a `Vector{Float64}`.
"""
function domain_merge(varargin...)
    # Make sure we have doubles, not domains:
    doms = Any[v isa Number ? v : Float64.(vec(collect(v))) for v in varargin]
    # Ignore empties:
    doms = Any[d for d in doms if !isempty(d)]
    # Initialise newDom:
    newDom = Float64[]
    # Choose a tolerance:
    if varargin[end] isa Number
        # One is given:
        tol = Float64(varargin[end])
        pop!(doms)
    else
        # 100*eps*hscale:
        hscales = [norm(d, Inf) for d in doms]
        hscales[isinf.(hscales)] .= 1
        tol = 100 * eps() * maximum(hscales)
    end
    # Check to see if the domains are compatible:
    ends = [d[[1, end]] for d in doms]
    diffEnds = vcat([permutedims(e) for e in ends]...) .- permutedims(ends[1])
    if any(diffEnds .> tol)
        cheb_error("CHEBFUN:DOMAIN:merge:incompat", "Incompatible domains.")
    end
    while !isempty(doms)
        # Find the minimum remaining domain entry:
        push!(newDom, minimum(minimum.(doms)))
        j = length(newDom)
        for k in length(doms):-1:1
            dk = doms[k]
            # Remove -inf
            dk = dk[.!(isinf.(dk) .& (dk .< 0))]
            # Remove subsequent domains less than tol away:
            dk = dk[.!(dk .< newDom[j] + tol)]
            doms[k] = dk
            if isempty(dk)
                deleteat!(doms, k)  # Discard if this domain is now empty.
            end
            if isinf(newDom[j]) && newDom[j] > 0
                # Stop if we get to +inf
                empty!(doms)
                break
            end
        end
    end
    return newDom
end

"""
    interp1(x, y, [method], d::Domain)

Port of DOMAIN/INTERP1: the CHEBFUN interpolant through the data `(x, y)` on
the domain `d[[1, end]]` (see `chebfun_interp1`).  If `y` is not numeric it is
evaluated at `x` first.
"""
function interp1(x, y, method, dom::Domain)
    if !(y isa Union{Number,AbstractArray{<:Number}})
        y = feval(y, x)
    end
    return chebfun_interp1(x, y, method, Vector(dom))
end
interp1(x, y, dom::Domain) = interp1(x, y, nothing, dom)

"""
    polyfit(x, y, n, d::Domain)

Port of DOMAIN/POLYFIT: the CHEBFUN on `d[[1, end]]` of the degree-`n`
polynomial least-squares fit to the data `(x, y)`.  `y` may be a matrix with
`size(y, 1) == length(x)` (array-valued result).
"""
function polyfit(x::AbstractVecOrMat{<:Number}, y::AbstractVecOrMat{<:Number}, n::Integer, d::Domain)
    # Convert domain to a double:
    d = Vector(d)
    d = d[[1, end]]
    # Align dimensions:
    if x isa AbstractMatrix && size(x, 2) > 1
        if size(x, 1) > 1
            cheb_error("CHEBFUN:DOMAIN:polyfit:xIn", "X should be a real-valued column vector")
        end
    end
    x = vec(x)
    if size(y, 1) != length(x)
        if size(y, 2) != length(x)
            cheb_error("CHEBFUN:DOMAIN:polyfit:xIn", "X and Y vectors must be the same size.")
        end
        y = permutedims(y)
    end
    # Make Chebyshev-Vandermonde matrix:
    m = length(x) - 1
    Tx = zeros(m + 1, n + 1)
    Tx[:, 1] = ones(m + 1)
    x_map = 2 .* (x .- d[1]) ./ (d[2] - d[1]) .- 1
    Tx[:, 2] = x_map
    for k in 2:n
        Tx[:, k+1] = 2 .* x_map .* Tx[:, k] .- Tx[:, k-1]
    end
    # Solve for coefficients (least squares)
    c = Tx \ y
    # Construct Chebfun:
    return chebfun(c, d, "coeffs")
end

"""
    poly(v, d::Domain)

Port of DOMAIN/POLY: the CHEBFUN of degree `length(v)` on `d` whose roots are
the entries of the vector `v`.  For a matrix `v`, one column per column of
`v` (array-valued result).
"""
function poly(v::Union{Number,AbstractVecOrMat{<:Number}}, d::Domain)
    # Deal with array input:
    if v isa AbstractMatrix && minimum(size(v)) > 1
        f = [poly(v[:, k], d) for k in 1:size(v, 2)]
        return hcat(f...)
    end
    d = Vector(d)
    v = float.(collect(vec([v;])))
    N = length(v)
    # Remove infs, and return NaN if NaN present:
    v = v[.!isinf.(v)]
    if any(isnan, v)
        return chebfun(NaN, d)
    end
    # Return empty CHEBFUN if v is empty:
    if N == 0
        return chebfun()
    end
    # Leja ordering:
    j = mfindmax(abs.(v))[2]
    z = [v[j]]
    deleteat!(v, j)
    for k in 1:(N-1)
        P = zeros(eltype(v), N - k)
        for l in 1:(N-k)
            P[l] = prod(z .- v[l])
        end
        j = mfindmax(abs.(P))[2]
        push!(z, v[j])
        deleteat!(v, j)
    end
    v = z
    # Evaluate at Chebyshev points:
    x = chebpts(N + 1, d)
    p = ones(N + 1)
    for k in 1:N
        p = p .* (x .- v[k])
    end
    # Construct the CHEBFUN:
    return chebfun(p, d, "tech", ChebTech2)
end

# ----------------------------------------------------------------------------
# Deprecated operator methods (return LINOPs).  They need the chebop
# component (linop, operatorBlock, functionalBlock), which is ported later.

"""Port of DOMAIN/CUMSUM (deprecated): indefinite integration operator.
Use `operatorBlock_cumsum`."""
cumsum(d::Domain, varargin...) = linop(operatorBlock_cumsum(Vector(d), varargin...))

"""Port of DOMAIN/DIAG (deprecated): pointwise multiplication operator.
Use `operatorBlock_mult`."""
diag(f, d::Domain) = linop(operatorBlock_mult(f, Vector(d)))
diag(f::AbstractChebfun, d::Domain) = linop(operatorBlock_mult(f, Vector(d)))

"""Port of DOMAIN/DIFF (deprecated): differentiation operator.  Use
`operatorBlock_diff`."""
diff(d::Domain, varargin...) = linop(operatorBlock_diff(Vector(d), varargin...))

"""Port of DOMAIN/EYE (deprecated): identity operator.  Use
`operatorBlock_eye`."""
eye(d::Domain) = linop(operatorBlock_eye(Vector(d)))

"""Port of DOMAIN/FEVAL (deprecated): evaluation functional.  Use
`functionalBlock_feval`."""
feval(d::Domain, loc, varargin...) = linop(functionalBlock_feval(loc, Vector(d), varargin...))

"""Port of DOMAIN/FRED (deprecated): Fredholm integral operator.  Use
`operatorBlock_fred`."""
fred(k, d::Domain, varargin...) = linop(operatorBlock_fred(k, Vector(d), varargin...))

"""Port of DOMAIN/SUM (deprecated): integration functional.  Use
`functionalBlock_sum`."""
sum(d::Domain) = linop(functionalBlock_sum(Vector(d)))

"""Port of DOMAIN/VOLT (deprecated): Volterra integral operator.  Use
`operatorBlock_volt`."""
volt(k, d::Domain, varargin...) = linop(operatorBlock_volt(k, Vector(d), varargin...))

"""Port of DOMAIN/ZEROS (deprecated): zero operator.  Use
`operatorBlock_zeros`."""
Base.zeros(d::Domain) = linop(operatorBlock_zeros(Vector(d)))

# ODE solvers via a DOMAIN (deprecated syntax): forward to chebfun.odeXXX
# (ported by the ode group as `chebfun_ode113`, `chebfun_ode15s`,
# `chebfun_ode45`).

"""Port of DOMAIN/ODE113 (deprecated): use `chebfun_ode113`."""
function ode113(odefun, dom::Domain, y0, varargin...; kw...)
    cheb_warn("CHEBFUN:DOMAIN:ode113:deprecated",
              "Usage of ODE113 via the @DOMAIN class is deprecated and may be " *
              "removed from future releases. Please use chebfun.ode113(...) instead.")
    return chebfun_ode113(domain_toDouble(odefun, dom, y0, varargin...)...; kw...)
end

"""Port of DOMAIN/ODE15S (deprecated): use `chebfun_ode15s`."""
function ode15s(odefun, dom::Domain, y0, varargin...; kw...)
    cheb_warn("CHEBFUN:DOMAIN:ode15s:deprecated",
              "Usage of ODE15S via the @DOMAIN class is deprecated and may be " *
              "removed from future releases. Please use chebfun.ode15s(...) instead.")
    return chebfun_ode15s(domain_toDouble(odefun, dom, y0, varargin...)...; kw...)
end

"""Port of DOMAIN/ODE45 (deprecated): use `chebfun_ode45`."""
function ode45(odefun, dom::Domain, y0, varargin...; kw...)
    cheb_warn("CHEBFUN:DOMAIN:ode45:deprecated",
              "Usage of ODE45 via the @DOMAIN class is deprecated and may be " *
              "removed from future releases. Please use chebfun.ode45(...) instead.")
    return chebfun_ode45(domain_toDouble(odefun, dom, y0, varargin...)...; kw...)
end
