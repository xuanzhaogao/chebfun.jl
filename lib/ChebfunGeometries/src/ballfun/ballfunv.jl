# Port of @ballfunv: vector fields on the unit ball (constructor, arithmetic,
# curl, divergence, dot, cross, feval, ...).

"""
    v = ballfunv(Vx, Vy, Vz)
    v = ballfunv(Fx, Fy, Fz)               (functions of (x, y, z))
    v = ballfunv(Fx, Fy, Fz, "spherical")  (functions of (r, lambda, theta))
    v = ballfunv()                         (the empty BALLFUNV)

BALLFUNV class for representing vector-valued functions on the unit ball
(port of @ballfunv/ballfunv.m).  The three components (Vx, Vy, Vz) are
BALLFUN objects (or anything the BALLFUN constructor accepts), representing
the Cartesian components of the vector field.

See also `ballfun`.
"""
function ballfunv(@nospecialize(varargin...))
    # Return an empty BALLFUNV:
    if isempty(varargin)
        return BallFunv()
    end

    # This function calls the ballfun constructor once for each non-zero component
    if varargin[1] isa BallFunv
        return varargin[1]
    end

    # Check that the ballfunv has three components
    if length(varargin) < 2
        cheb_error("BALLFUNV:ballfunv", "Less than three components is not supported.")
    end
    if length(varargin) > 5
        cheb_error("BALLFUNV:ballfunv", "More than four components is not supported.")
    end

    if length(varargin) == 3
        fh = Vector{BallFun}(undef, 3)
        for jj in 1:3
            fh[jj] = varargin[jj] isa BallFun ? varargin[jj] : ballfun(varargin[jj])
        end
    elseif length(varargin) == 4
        if _ballfun_streq(varargin[4], "spherical") || _ballfun_streq(varargin[4], "polar")
            fh = [ballfun(varargin[1], "spherical"), ballfun(varargin[2], "spherical"),
                  ballfun(varargin[3], "spherical")]
        else
            cheb_error("BALLFUNV:ballfunv", "Input arguments not supported")
        end
    else
        cheb_error("BALLFUNV:ballfunv", "Input arguments not supported")
    end
    return BallFunv(fh)
end

BallFunv(a, b, c, args...) = ballfunv(a, b, c, args...)

# ------------------------------------------------------------------ queries ---
"""
    isempty(v::BallFunv)

True for the empty BALLFUNV, or a BALLFUNV with all components empty (port
of @ballfunv/isempty.m).
"""
function Base.isempty(F::BallFunv)
    if isempty(F.comp)
        return true
    end
    return all(isempty, F.comp)
end

"""
    S = size(v::BallFunv)

Size of a BALLFUNV (port of @ballfunv/size.m): the 3 x 3 matrix whose rows
are the sizes of the components (empty for the empty BALLFUNV).
"""
function Base.size(v::BallFunv)
    if isempty(v)
        return zeros(Int, 0, 0)
    end
    V = v.comp
    S = zeros(Int, 3, 3)
    for j in 1:3
        S[j, :] = collect(size(V[j]))
    end
    return S
end

"""
    get(v::BallFunv, prop)

GET method for BALLFUNV (port of @ballfunv/get.m): "comp" or "components".
"""
function get(F::BallFunv, propName)
    p = String(propName)
    if p == "comp" || p == "components"
        return F.comp
    else
        cheb_error("CHEBFUN:BALLFUNV:get:propName",
                   "$(p) is not a valid BALLFUNV property.")
    end
end

"""
    iszero(v::BallFunv)

True if all components are zero (port of @ballfunv/iszero.m).
"""
function iszero(f::BallFunv)
    if isempty(f)
        return true
    end
    F = f.comp
    return iszero(F[1]) && iszero(F[2]) && iszero(F[3])
end

"""    isequal(f::BallFunv, g::BallFunv): `iszero(f - g)` (port of @ballfunv/isequal.m)."""
isequal(f::BallFunv, g::BallFunv) = iszero(f - g)

# ------------------------------------------------------------------- feval ---
"""
    vals = feval(v::BallFunv, X, Y, Z)
    vals = feval(v::BallFunv, R, LAM, TH, "spherical")

Evaluate a BALLFUNV (port of @ballfunv/feval.m): the values of the three
components concatenated horizontally, [Vx, Vy, Vz].
"""
function feval(f::BallFunv, varargin...)
    if isempty(f)
        return Float64[]
    end
    F = f.comp
    V1 = feval(F[1], varargin...)
    V2 = feval(F[2], varargin...)
    V3 = feval(F[3], varargin...)
    return cat(V1, V2, V3; dims = 2)
end

"""
    valsX, valsY, valsZ = fevalm(v::BallFunv, r, lambda, theta)

Evaluate the components of a BALLFUNV on a tensor grid (port of
@ballfunv/fevalm.m).
"""
function fevalm(f::BallFunv, r, lambda, theta)
    if isempty(f)
        return ()
    end
    F = f.comp
    valsX = fevalm(F[1], r, lambda, theta)
    valsY = fevalm(F[2], r, lambda, theta)
    valsZ = fevalm(F[3], r, lambda, theta)
    return valsX, valsY, valsZ
end

"""
    v(k)                 the k-th component (k = 1, 2, 3)
    v(x, y, z), v(r, lam, th, "spherical"), v(r, :, :, "spherical"), ...

Port of @ballfunv/subsref.m: with one numeric index, the component; otherwise
the BALLFUN subsref is applied to each component and the results are
concatenated vertically.
"""
function (F::BallFunv)(args...)
    if isempty(F)
        return Float64[]
    end
    Fc = F.comp
    if length(args) == 1 && args[1] isa Union{Number,AbstractArray{<:Number}}
        idx = args[1]
        if all(idx .== 1)
            return Fc[1]
        elseif all(idx .== 2)
            return Fc[2]
        elseif all(idx .== 3)
            return Fc[3]
        else
            cheb_error("CHEBFUN:BALLFUNV:subsref:index",
                       "BALLFUNV only contains three components")
        end
    else
        v1 = Fc[1](args...)
        v2 = Fc[2](args...)
        v3 = Fc[3](args...)
        return vcat(v1, v2, v3)
    end
end

"""
    subsref(f::BallFunv, type, args...)
    subsref(f::BallFunv, index)

Evaluate the vector field or select a component with `"()"`, or read a
property with `"."`. Pass an `MStruct` with fields `type` and `subs`, or a
vector of such structs, for MATLAB-style chained indexing. Component
subscripts index a 1-by-3 cell array. Parentheses return the selected
cells, and one-output brace indexing returns the first selected component.
Braced indexing directly on the vector field is unsupported.
"""
function subsref(f::BallFunv, type::AbstractString, args...)
    isempty(f) && return Float64[]
    if type == "()"
        return f(args...)
    elseif type == "."
        return get(f, args[1])
    end
    cheb_error("CHEBFUN:BALLFUNV:subsref:unexpectedType",
               "Unexpected index.type of $type")
end

function subsref(f::BallFunv, index::AbstractVector)
    isempty(f) && return Float64[]
    isempty(index) && return f
    ind = first(index)
    rest = index[2:end]
    out = subsref(f, String(ind.type), _ballfun_subsref_args(ind)...)
    if ind.type == "."
        out = _ballfun_subsref_chain(rowmat(out), rest)
        # The dot branch removes the property subscript before the common
        # recursion at the end of @ballfunv/subsref.m.
        isempty(rest) && return out
        rest = rest[2:end]
    end
    return _ballfun_subsref_chain(out, rest)
end

# ---------------------------------------------------------------- arithmetic --
"""
    h = plus(f, g)    (also f + g)

Plus for BALLFUNV objects (port of @ballfunv/plus.m): componentwise sum of
two BALLFUNVs, or of a BALLFUNV and a scalar.
"""
plus(f::BallFunv, g::BallFunv) = _ballfunv_plus(f, g)
plus(f::BallFunv, g::Number) = _ballfunv_plus(f, g)
plus(f::Number, g::BallFunv) = _ballfunv_plus(f, g)
function _ballfunv_plus(f, g)
    fIsBallfunv = f isa BallFunv
    gIsBallfunv = g isa BallFunv

    if isempty(f)
        h = g
        if !gIsBallfunv
            h = ballfunv(h)
        end
        return h
    end

    if isempty(g)
        h = f
        if !fIsBallfunv
            h = ballfunv(h)
        end
        return h
    end

    if fIsBallfunv && gIsBallfunv
        F = f.comp
        G = g.comp
        return ballfunv(F[1] + G[1], F[2] + G[2], F[3] + G[3])
    elseif fIsBallfunv && g isa Number
        F = f.comp
        return ballfunv(F[1] + g, F[2] + g, F[3] + g)
    elseif f isa Number && gIsBallfunv
        G = g.comp
        return ballfunv(G[1] + f, G[2] + f, G[3] + f)
    end
    cheb_error("BALLFUNV:plus:unknown",
               "Undefined function 'plus' for input arguments of type $(typeof(f)) and $(typeof(g)).")
end
Base.:+(f::BallFunv, g::BallFunv) = plus(f, g)
Base.:+(f::BallFunv, g::Number) = plus(f, g)
Base.:+(f::Number, g::BallFunv) = plus(f, g)

"""
    h = minus(f, g)    (also f - g)

Minus for BALLFUNV objects (port of @ballfunv/minus.m): `f + (-g)`.
"""
minus(f::BallFunv, g::BallFunv) = f + (-g)
minus(f::BallFunv, g::Number) = f + (-g)
minus(f::Number, g::BallFunv) = f + (-g)
Base.:-(f::BallFunv, g::BallFunv) = minus(f, g)
Base.:-(f::BallFunv, g::Number) = minus(f, g)
Base.:-(f::Number, g::BallFunv) = minus(f, g)

"""
    g = uminus(f)     (also -f)

Unary minus of a BALLFUNV (port of @ballfunv/uminus.m).
"""
function uminus(f::BallFunv)
    if isempty(f)
        return BallFunv()
    end
    F = f.comp
    return vertcat(-F[1], -F[2], -F[3])
end
Base.:-(f::BallFunv) = uminus(f)

"""    uplus(f::BallFunv): unary plus (port of @ballfunv/uplus.m)."""
uplus(f::BallFunv) = f
Base.:+(f::BallFunv) = uplus(f)

"""
    h = times(f, g)    (also f .* g)

Componentwise product of BALLFUNV objects, or of a BALLFUNV with a BALLFUN
(port of @ballfunv/times.m).
"""
times(f::BallFunv, g::BallFunv) = _ballfunv_times(f, g)
times(f::BallFunv, g::BallFun) = _ballfunv_times(f, g)
times(f::BallFun, g::BallFunv) = _ballfunv_times(g, f)
function _ballfunv_times(f, g)
    if isempty(f) || isempty(g)
        return BallFunv()
    end
    fIsBallfun = f isa BallFun
    gIsBallfun = g isa BallFun
    if fIsBallfun
        G = g.comp
        return vertcat(f .* G[1], f .* G[2], f .* G[3])
    elseif gIsBallfun
        F = f.comp
        return vertcat(F[1] .* g, F[2] .* g, F[3] .* g)
    else
        F = f.comp
        G = g.comp
        return vertcat(F[1] .* G[1], F[2] .* G[2], F[3] .* G[3])
    end
end

"""
    h = mtimes(f, g)   (also f * g)

Multiplication of a BALLFUNV by a scalar or a BALLFUN (port of
@ballfunv/mtimes.m); the product of two BALLFUNVs is componentwise.
"""
mtimes(f::BallFunv, g::Union{Number,BallFun,BallFunv}) = _ballfunv_mtimes(f, g)
mtimes(f::Number, g::BallFunv) = _ballfunv_mtimes(f, g)
function _ballfunv_mtimes(f, g)
    if isempty(f) || isempty(g)
        return BallFunv()
    end
    fIsBallfunv = f isa BallFunv
    gIsBallfunv = g isa BallFunv
    fIsBallfun = f isa BallFun
    gIsBallfun = g isa BallFun
    if (g isa Number || gIsBallfun) && fIsBallfunv
        F = f.comp
        return ballfunv(g * F[1], g * F[2], g * F[3])
    elseif (f isa Number || fIsBallfun) && gIsBallfunv
        G = g.comp
        return ballfunv(f * G[1], f * G[2], f * G[3])
    elseif fIsBallfunv && gIsBallfunv
        return f .* g
    end
    cheb_error("BALLFUNV:mtimes:unknown",
               "Undefined function 'mtimes' for input arguments of type $(typeof(f)) and $(typeof(g)).")
end
Base.:*(f::BallFunv, g::Union{Number,BallFun,BallFunv}) = mtimes(f, g)
Base.:*(f::Union{Number,BallFun}, g::BallFunv) = mtimes(f, g)
# (MATLAB @ballfun/mtimes.m: F*V with a BALLFUNV V calls mtimes(V, F).)
mtimes(f::BallFun, g::BallFunv) = mtimes(g, f)

"""
    W = mrdivide(V, c)   (also V / c)

Right division of a BALLFUNV by a scalar (port of @ballfunv/mrdivide.m).
"""
mrdivide(V::BallFunv, c::Number) = V * (1 / c)
Base.:/(V::BallFunv, c::Number) = mrdivide(V, c)
rdivide(V::BallFunv, c::Number) = mrdivide(V, c)

"""
    w = power(v, n)    (also v .^ n)

Componentwise power of a BALLFUNV (port of @ballfunv/power.m).
"""
function power(v::BallFunv, n)
    if isempty(v)
        return v
    end
    V = v.comp
    return ballfunv(power(V[1], n), power(V[2], n), power(V[3], n))
end
power(v::BallFunv, n::SeparableApprox) = invoke(power, Tuple{BallFunv,Any}, v, n)

"""    conj(v::BallFunv): componentwise complex conjugate (port of @ballfunv/conj.m)."""
function conj(v::BallFunv)
    if isempty(v)
        return v
    end
    return ballfunv(conj(v.comp[1]), conj(v.comp[2]), conj(v.comp[3]))
end

"""    real(v::BallFunv): componentwise real part (port of @ballfunv/real.m)."""
function real(v::BallFunv)
    if isempty(v)
        return BallFunv()
    end
    return ballfunv(real(v.comp[1]), real(v.comp[2]), real(v.comp[3]))
end

"""    imag(v::BallFunv): componentwise imaginary part (port of @ballfunv/imag.m)."""
function imag(v::BallFunv)
    if isempty(v)
        return BallFunv()
    end
    V = v.comp
    return vertcat(imag(V[1]), imag(V[2]), imag(V[3]))
end

# --------------------------------------------------------------- calculus ---
"""
    nm = norm(v::BallFunv)

L2 norm of a BALLFUNV (port of @ballfunv/norm.m).
"""
function norm(F::BallFunv)
    if isempty(F)
        return Float64[]
    end
    n1 = abs(norm(F.comp[1]))^2
    n2 = abs(norm(F.comp[2]))^2
    n3 = abs(norm(F.comp[3]))^2
    return sqrt(msum([n1, n2, n3]))
end

"""
    H = cross(F, G)

Cross product of two BALLFUNV objects (port of @ballfunv/cross.m).
"""
function cross(F::BallFunv, G::BallFunv)
    if isempty(F) || isempty(G)
        return BallFunv()
    end
    Fc = F.comp
    Gc = G.comp
    return vertcat(Fc[2] .* Gc[3] - Fc[3] .* Gc[2],
                   Fc[3] .* Gc[1] - Fc[1] .* Gc[3],
                   Fc[1] .* Gc[2] - Fc[2] .* Gc[1])
end

"""
    h = dot(f, g)

Dot product of two BALLFUNV objects (port of @ballfunv/dot.m).
"""
function dot(f::BallFunv, g::BallFunv)
    if isempty(f) || isempty(g)
        return BallFun()
    end
    F = f.comp
    G = g.comp
    return F[1] .* G[1] + F[2] .* G[2] + F[3] .* G[3]
end

"""
    G = curl(F)

Curl of a BALLFUNV (port of @ballfunv/curl.m).
"""
function curl(F::BallFunv)
    if isempty(F)
        return BallFunv()
    end
    Fc = F.comp
    return vertcat(diff(Fc[3], 2) - diff(Fc[2], 3),
                   diff(Fc[1], 3) - diff(Fc[3], 1),
                   diff(Fc[2], 1) - diff(Fc[1], 2))
end

"""
    f = divergence(v)    (also div(v))

Divergence of a BALLFUNV (port of @ballfunv/divergence.m).
"""
function divergence(v::BallFunv)
    if isempty(v)
        return BallFun()
    end
    Vx, Vy, Vz = v.comp
    return diff(Vx, 1) + diff(Vy, 2) + diff(Vz, 3)
end
"""    div(v::BallFunv): divergence of a BALLFUNV (port of @ballfunv/div.m)."""
Base.div(v::BallFunv) = divergence(v)

"""
    L = laplacian(F::BallFunv)

Vector Laplacian of a BALLFUNV (port of @ballfunv/laplacian.m).
"""
function laplacian(F::BallFunv)
    if isempty(F)
        return BallFunv()
    end
    return vertcat(laplacian(F.comp[1]), laplacian(F.comp[2]), laplacian(F.comp[3]))
end

# ----------------------------------------------------------------- display ---
"""
    show(io, v::BallFunv)

Display a BALLFUNV (port of @ballfunv/disp.m and display.m).
"""
function Base.show(io::IO, f::BallFunv)
    if isempty(f)
        print(io, "empty ballfunv")
        return
    end
    println(io, "   ballfunv object containing")
    println(io)
    F = f.comp
    for j in 1:3
        show(io, F[j])
        j < 3 && println(io)
    end
end
Base.show(io::IO, ::MIME"text/plain", f::BallFunv) = show(io, f)
disp(f::BallFunv) = (show(stdout, f); println(stdout))
