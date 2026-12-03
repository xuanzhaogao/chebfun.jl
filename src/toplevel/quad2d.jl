# Tensor Gauss–Kronrod (3, 7) rules on [-1, 1], with the embedded Gauss
# weights padded by zeros at the extra Kronrod nodes.
const _quad2d_nodes = (-0.9604912687080203, -0.7745966692414834,
                      -0.4342437493468026, 0.0, 0.4342437493468026,
                      0.7745966692414834, 0.9604912687080203)
const _quad2d_kronrod = (0.1046562260264673, 0.2684880898683334,
                        0.4013974147759622, 0.4509165386584741,
                        0.4013974147759622, 0.2684880898683334, 0.1046562260264673)
const _quad2d_gauss = (0.0, 5/9, 0.0, 8/9, 0.0, 5/9, 0.0)

"""
    q = quad2d(fun, a, b, c, d, name, value, ...)
    q, errbnd = quad2d(fun, a, b, c, d, name, value, ...; nargout=2)

Approximate the double integral of `fun(x, y)` over `a ≤ x ≤ b` and
`c(x) ≤ y ≤ d(x)` by adaptive tiled quadrature. The bounds `a` and `b`
are finite scalars. Each of `c` and `d` can be a finite scalar or a
function of `x`. Use `VecOp` to pass callbacks that evaluate a batch of
points at once.

`errbnd` is an estimate of the absolute error. The global error test is
`errbnd ≤ max(AbsTol, RelTol * abs(q))`. Options are case-insensitive
string or symbol name/value pairs.

- `AbsTol` (default `1e-10`) and `RelTol` (default `1e-6`) set the
  tolerances. With only `AbsTol` supplied, relative tolerance is set to
  `100 * eps` of the working precision as in MATLAB's absolute error mode.
  An explicit `RelTol` is also subject to this minimum.
- `MaxFunEvals` (default `2000`) limits the number of batches of
  integrand evaluations. Each batch samples four tiles.
- `Singular` (default `true`) enables the change of variables that
  weakens boundary singularities.
- `FailurePlot` is accepted for compatibility and ignored.

Implements the TwoD algorithm of L. F. Shampine, *MATLAB program for
quadrature in 2D*, Applied Mathematics and Computation 202 (2008), 266–274.
"""
function quad2d(fun::Function, a, b, c, d, varargin...; nargout::Int=1)
    a isa Number && isfinite(a) || throw(ArgumentError("a must be a finite scalar"))
    b isa Number && isfinite(b) || throw(ArgumentError("b must be a finite scalar"))
    for bound in (c, d)
        (bound isa Function || (bound isa Number && isfinite(bound))) ||
            throw(ArgumentError("c and d must be finite scalars or functions"))
    end

    iseven(length(varargin)) || throw(ArgumentError("quad2d options must be name/value pairs"))
    abstol, reltol, maxevals, singular = nothing, nothing, 2000, true
    for i in 1:2:length(varargin)
        name, value = varargin[i], varargin[i+1]
        name isa Union{AbstractString,Symbol} ||
            throw(ArgumentError("quad2d option names must be strings or symbols"))
        name = lowercase(String(name))
        if name == "abstol" || name == "reltol"
            value isa Real && value >= 0 ||
                throw(ArgumentError("$name must be a nonnegative scalar"))
            if name == "abstol"
                abstol = value
            else
                reltol = value
            end
        elseif name == "maxfunevals"
            value isa Real && isinteger(value) && 1 <= value <= typemax(Int) ||
                throw(ArgumentError("MaxFunEvals must be a positive integer"))
            maxevals = Int(value)
        elseif name == "singular" || name == "failureplot"
            value isa Real && (value == 0 || value == 1) ||
                throw(ArgumentError("$name must be true or false"))
            if name == "singular"
                singular = Bool(value)
            end
        else
            throw(ArgumentError("unrecognized quad2d option: $name"))
        end
    end

    # Use floating-point limits and retain single precision for single inputs.
    a, b = float(a), float(b)
    c = c isa Number ? float(c) : c
    d = d isa Number ? float(d) : d
    T = promote_type(typeof(real(a)), typeof(real(b)),
                     _quad2d_bound_type(c), _quad2d_bound_type(d))
    rect = (zero(T), one(T), zero(T), one(T))
    if a == b || (c isa Number && d isa Number && c == d)
        q, errbnd = zero(T), zero(T)
    else
        tiles = _quad2d_tiles(fun, a, b, c, d, rect, singular)
        q = msum(map(tile -> tile.q, tiles))
        minreltol = 100 * eps(typeof(real(q)))
        if reltol !== nothing && reltol < minreltol
            cheb_warn("MATLAB:quad2d:increasedRelTol", "RelTol was increased to $minreltol.")
        end
        defaultrel = abstol === nothing ? 1e-6 : minreltol
        reltol = max(something(reltol, defaultrel), minreltol)
        q, errbnd = _quad2d_refine(fun, a, b, c, d, tiles, q, singular,
                                   something(abstol, 1e-10), reltol, maxevals)
    end
    return nargout > 1 ? (q, errbnd) : q
end

_quad2d_bound_type(b::Number) = typeof(real(b))
_quad2d_bound_type(::Function) = Union{}

_quad2d_bound(b::Number, x) = fill(b, length(x))
function _quad2d_bound(b::Function, x)
    values = applyelem(b, x)
    values isa AbstractArray && length(values) == length(x) && eltype(values) <: Number ||
        throw(ArgumentError("quad2d bound functions must give one numeric value per x"))
    return vec(values)
end

# Map [0, 1] to itself with vanishing derivatives at the endpoints. Keep
# distances to both ends so a small distance is never formed by subtraction
# of two near-equal mapped coordinates.
function _quad2d_unitmap(t, singular)
    if singular
        return (sinpi(t/2)^2, sinpi((1-t)/2)^2, (oftype(t, pi)/2)*sinpi(t))
    end
    return (t, 1-t, one(t))
end

function _quad2d_map(a, b, t)
    left, right, _ = t
    width = b - a
    return left <= right ? a + width*left : b - width*right
end

# One vectorized evaluation covers the four children formed by bisecting
# both axes. Array columns run over x and rows over y.
function _quad2d_tiles(fun, a, b, c, d, rect, singular)
    u0, u1, v0, v1 = rect
    um, vm = (u0 + u1)/2, (v0 + v1)/2
    hu, hv = (u1 - u0)/4, (v1 - v0)/4
    T = typeof(u0)
    nodes = T[_quad2d_nodes...]
    wk, wg = T[_quad2d_kronrod...], T[_quad2d_gauss...]
    u = vcat((u0 + hu) .+ hu .* nodes, (um + hu) .+ hu .* nodes)
    v = vcat((v0 + hv) .+ hv .* nodes, (vm + hv) .+ hv .* nodes)
    ut = _quad2d_unitmap.(u, singular)
    vt = _quad2d_unitmap.(v, singular)

    # The region map has a triangular Jacobian, so it only needs the
    # interval widths, even when c and d depend on x.
    x = [_quad2d_map(a, b, t) for t in ut]
    lower, upper = _quad2d_bound(c, x), _quad2d_bound(d, x)
    X = repeat(reshape(x, 1, :), length(v), 1)
    Y = [_quad2d_map(lo, hi, t) for t in vt, (lo, hi) in zip(lower, upper)]
    dx = [(b - a)*t[3] for t in ut]
    dy = [t[3] for t in vt]
    jac = dy * transpose(dx .* (upper .- lower))
    F = applyelem(fun, X, Y)
    F isa AbstractMatrix && size(F) == size(X) && eltype(F) <: Number ||
        throw(ArgumentError("quad2d integrand must give one numeric value per point"))
    F = F .* jac

    children = ((u0, um, v0, vm), (um, u1, v0, vm),
                (u0, um, vm, v1), (um, u1, vm, v1))
    return map(1:4) do i
        cols = isodd(i) ? (1:7) : (8:14)
        rows = i <= 2 ? (1:7) : (8:14)
        block = view(F, rows, cols)
        q = (hu*hv) * (transpose(wk) * block * wk)
        g = (hu*hv) * (transpose(wg) * block * wg)
        err = abs(q - g)
        (; rect=children[i], q, rawerr=err, err)
    end
end

function _quad2d_refine(fun, a, b, c, d, tiles, q, singular, abstol, reltol, maxevals)
    errbnd = msum(map(tile -> tile.err, tiles))
    nevals = 1
    while isfinite(q) && isfinite(errbnd) && nevals < maxevals
        # TwoD reserves a fraction of the error budget for reliability.
        errbnd <= max(abstol, reltol * abs(q))/8 && break
        _, i = findmax(map(tile -> tile.err, tiles))
        parent = tiles[i]
        children = _quad2d_tiles(fun, a, b, c, d, parent.rect, singular)
        childq = msum(map(tile -> tile.q, children))
        # The change under subdivision estimates the parent's Kronrod
        # error. Use the ratio to the parent's embedded estimate to scale
        # the children's embedded estimates of Gauss error.
        scale = min(one(parent.rawerr), abs(parent.q - childq)/parent.rawerr)
        children = map(tile -> merge(tile, (err=scale*tile.rawerr,)), children)
        tiles[i] = children[1]
        append!(tiles, @view children[2:4])
        q = msum(map(tile -> tile.q, tiles))
        errbnd = msum(map(tile -> tile.err, tiles))
        nevals += 1
    end

    if !(isfinite(q) && isfinite(errbnd))
        cheb_warn("MATLAB:quad2d:nonFiniteResult",
                  "Non-finite result. The integration was unsuccessful.")
    elseif errbnd > max(abstol, reltol * abs(q))
        cheb_warn("MATLAB:quad2d:maxFunEvalsFail",
                  "Reached the maximum number of function evaluations ($maxevals). The result fails the global error test.")
    end
    return q, errbnd
end
