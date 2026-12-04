# Port of the arithmetic and compose methods of @ballfun: plus, minus, times,
# mtimes, mrdivide, uminus, uplus, power, compose, abs, conj, real, imag,
# cos, cosh, exp, log, sin, sinh, sqrt, tan, tanh, isequal, iszero, vertcat.

# Eager broadcasting (f .* g -> times(f, g), sin.(f) -> sin(f), ...).
chebbroadcastable(::Type{BallFun}) = true
chebbroadcastable(::Type{BallFunv}) = true
Base.BroadcastStyle(::Type{<:Union{BallFun,BallFunv}}) = ChebStyle()
Base.broadcastable(f::Union{BallFun,BallFunv}) = f

# ------------------------------------------------------------------- plus ---
"""
    h = plus(f, g)       (also f + g)

Plus for BALLFUN objects (port of @ballfun/plus.m): F + G adds F and G.  F
and G can be scalars or BALLFUN objects.
"""
plus(f::BallFun, g::BallFun) = _ballfun_plus(f, g)
plus(f::BallFun, g::Number) = _ballfun_plus(f, g)
plus(f::Number, g::BallFun) = _ballfun_plus(f, g)
function _ballfun_plus(f, g)
    fIsBallfun = f isa BallFun
    gIsBallfun = g isa BallFun

    if isempty(f)
        h = g
        if !gIsBallfun
            h = ballfun(h)
        end
        return h
    end

    if isempty(g)
        h = f
        if !fIsBallfun
            h = ballfun(h)
        end
        return h
    end

    if fIsBallfun && gIsBallfun
        mf, nf, pf = size(f)
        mg, ng, pg = size(g)
        m = max(mf, mg)
        n = max(nf, ng)
        p = max(pf, pg)
        T = (eltype(f.coeffs) <: Complex || eltype(g.coeffs) <: Complex) ? ComplexF64 : Float64
        X = zeros(T, m, n, p)
        X[1:mf, n÷2+1-nf÷2:n÷2+nf-nf÷2, p÷2+1-pf÷2:p÷2+pf-pf÷2] = f.coeffs
        X[1:mg, n÷2+1-ng÷2:n÷2+ng-ng÷2, p÷2+1-pg÷2:p÷2+pg-pg÷2] =
            X[1:mg, n÷2+1-ng÷2:n÷2+ng-ng÷2, p÷2+1-pg÷2:p÷2+pg-pg÷2] .+ g.coeffs
        return ballfun(X, "coeffs")
    elseif fIsBallfun && g isa Number
        S = size(f)
        X = _ballfun_addscalar(f.coeffs, S, g)
        return ballfun(X, "coeffs")
    elseif f isa Number && gIsBallfun
        S = size(g)
        X = _ballfun_addscalar(g.coeffs, S, f)
        return ballfun(X, "coeffs")
    end
    cheb_error("BALLFUN:plus:unknown",
               "Undefined function 'plus' for input arguments of type $(typeof(f)) and $(typeof(g)).")
end

# X(1,floor(S(2)/2)+1,floor(S(3)/2)+1) = X(1,floor(S(2)/2)+1,floor(S(3)/2)+1) + g
function _ballfun_addscalar(C::AbstractArray, S, g::Number)
    X = (g isa Complex && !(eltype(C) <: Complex)) ? Array{ComplexF64}(C) : copy(C)
    j = S[2] ÷ 2 + 1
    k = S[3] ÷ 2 + 1
    X[1, j, k] = X[1, j, k] + g
    return X
end

Base.:+(f::BallFun, g::BallFun) = plus(f, g)
Base.:+(f::BallFun, g::Number) = plus(f, g)
Base.:+(f::Number, g::BallFun) = plus(f, g)

# ------------------------------------------------------------------ minus ---
"""
    h = minus(f, g)      (also f - g)

Subtraction of two BALLFUN objects (port of @ballfun/minus.m): F - G
subtracts G from F, where F and G are BALLFUN objects or scalars.
"""
minus(f::BallFun, g::BallFun) = f + (-g)
minus(f::BallFun, g::Number) = f + (-g)
minus(f::Number, g::BallFun) = f + (-g)
Base.:-(f::BallFun, g::BallFun) = minus(f, g)
Base.:-(f::BallFun, g::Number) = minus(f, g)
Base.:-(f::Number, g::BallFun) = minus(f, g)

# ----------------------------------------------------------------- uminus ---
"""
    g = uminus(f)        (also -f)

Unary minus for a BALLFUN (port of @ballfun/uminus.m).
"""
function uminus(f::BallFun)
    f = copy(f)
    f.coeffs = -f.coeffs
    return f
end
Base.:-(f::BallFun) = uminus(f)

"""
    g = uplus(f)         (also +f)

Unary plus for a BALLFUN (port of @ballfun/uplus.m).
"""
uplus(f::BallFun) = f
Base.:+(f::BallFun) = uplus(f)

# ------------------------------------------------------------------ times ---
"""
    h = times(f, g)      (also f .* g)

Pointwise multiplication of BALLFUN objects (port of @ballfun/times.m): the
product is computed on a grid of size size(f) + size(g) from the values of f
and g.  If G is a BALLFUNV, the product of F with each component of G.
"""
function times(f::BallFun, g::BallFun)
    Sf = size(f)
    Sg = size(g)
    S = Sf .+ Sg
    F = coeffs3(f, S[1], S[2], S[3])
    G = coeffs3(g, S[1], S[2], S[3])
    Fvals = coeffs2vals(BallFun, F)
    Gvals = coeffs2vals(BallFun, G)
    H = vals2coeffs(BallFun, Fvals .* Gvals)
    return ballfun(H, "coeffs")
end
# (Convenience: products with scalars are scalings, see MTIMES.)
times(f::BallFun, g::Number) = mtimes(f, g)
times(f::Number, g::BallFun) = mtimes(f, g)

# ----------------------------------------------------------------- mtimes ---
"""
    h = mtimes(f, g)     (also f * g)

Multiplication of BALLFUN objects (port of @ballfun/mtimes.m): F*C or C*F
multiplies a BALLFUN F by a scalar C; F*G is the pointwise product of the
BALLFUN objects F and G (see `times`).
"""
function mtimes(f::BallFun, g::Number)
    return ballfun(g .* f.coeffs, "coeffs")
end
function mtimes(f::Number, g::BallFun)
    return ballfun(f .* g.coeffs, "coeffs")
end
mtimes(f::BallFun, g::BallFun) = times(f, g)
Base.:*(f::BallFun, g::Union{BallFun,Number}) = mtimes(f, g)
Base.:*(f::Number, g::BallFun) = mtimes(f, g)

# --------------------------------------------------------------- mrdivide ---
"""
    g = mrdivide(f, c)   (also f / c)

Right divide of a BALLFUN by a scalar (port of @ballfun/mrdivide.m).
"""
mrdivide(f::BallFun, c::Number) = f * (1 / c)
Base.:/(f::BallFun, c::Number) = mrdivide(f, c)
rdivide(f::BallFun, c::Number) = mrdivide(f, c)

# ------------------------------------------------------------------ power ---
"""
    g = power(f, n)      (also f .^ n)

Power of a BALLFUN (port of @ballfun/power.m): `compose(f, .^, ballfun(n))`.
"""
function power(f::BallFun, n)
    n = ballfun(n)
    return compose(f, mpower, n)
end
power(::BallFun, ::SeparableApprox) =
    cheb_error("CHEBFUN:BALLFUN:power:inputs", "The exponent must be representable on the ball.")

# ---------------------------------------------------------------- compose ---
"""
    g = compose(f, op)
    h = compose(f, op, g)

Compose a BALLFUN with an operator (port of @ballfun/compose.m).

`compose(f, op)` returns the BALLFUN that approximates op(f) (op is applied
elementwise to the values of f).  `compose(f, op, g)` returns the BALLFUN
that approximates op(f, g).
"""
function compose(f::BallFun, op, g = missing)
    if op === nothing || (op isa AbstractArray && isempty(op))
        return f
    elseif isempty(f)
        return f
    end
    if g === missing
        op2 = VecOp((r, l, th) -> _ballfun_applyop(op, feval(f, r, l, th, "spherical")))
        return ballfun(op2, "spherical")
    else
        if g === nothing || isempty(g)
            return g === nothing ? BallFun() : g
        else
            op2 = VecOp((r, l, th) -> _ballfun_applyop(op, feval(f, r, l, th, "spherical"),
                                                        feval(g, r, l, th, "spherical")))
            return ballfun(op2, "spherical")
        end
    end
end

# MATLAB feval(op, F) / feval(op, F, G) with an elementwise op.
_ballfun_applyop(op, F) = op isa VecOp ? op.f(F) : (F isa Number ? op(F) : _ballfun_map(op, F))
_ballfun_applyop(op, F, G) = op isa VecOp ? op.f(F, G) :
    ((F isa Number && G isa Number) ? op(F, G) : _ballfun_map2(op, F, G))
_ballfun_map(op, F::AbstractArray) = narrowreal(_tofloatarr(map(op, F)))
function _ballfun_map2(op, F, G)
    F isa Number && (F = fill(F, size(G)))
    G isa Number && (G = fill(G, size(F)))
    return narrowreal(_tofloatarr(map(op, F, G)))
end

# --------------------------------------------------- elementary functions ---
"""
    abs(f::BallFun)

Absolute value of a BALLFUN (port of @ballfun/abs.m).  For a real BALLFUN,
an error is thrown if a sign change is detected (the result would not be
smooth).
"""
function abs(f::BallFun)
    if isempty(f)
        return f
    end
    if f.isReal
        tol = chebfun2eps()
        bool = false                  # Assume false
        X = sample(f)
        X = vec(X)
        vs = vscale(f)
        if all(X .>= -tol * vs)       # If all values are nonnegative
            bool = true
        elseif all(X .<= tol * vs)    # If all values are not positive
            bool = true
        end
        if !bool
            cheb_error("CHEBFUN:BALLFUN:abs:notSmooth",
                       "Sign change detected. Unable to represent the result.")
        end
    end
    return compose(f, abs)
end

"""    conj(f::BallFun): complex conjugate of a BALLFUN (port of @ballfun/conj.m)."""
conj(f::BallFun) = compose(f, conj)
"""    real(f::BallFun): real part of a BALLFUN (port of @ballfun/real.m)."""
real(f::BallFun) = compose(f, real)
"""    imag(f::BallFun): imaginary part of a BALLFUN (port of @ballfun/imag.m)."""
imag(f::BallFun) = compose(f, imag)
"""    cos(f::BallFun): cosine of a BALLFUN (port of @ballfun/cos.m)."""
cos(f::BallFun) = compose(f, cos)
"""    cosh(f::BallFun): hyperbolic cosine of a BALLFUN (port of @ballfun/cosh.m)."""
cosh(f::BallFun) = compose(f, mcosh)
"""    exp(f::BallFun): exponential of a BALLFUN (port of @ballfun/exp.m)."""
exp(f::BallFun) = compose(f, mexp)
"""    log(f::BallFun): natural logarithm of a BALLFUN (port of @ballfun/log.m)."""
log(f::BallFun) = compose(f, mlog)
"""    sin(f::BallFun): sine of a BALLFUN (port of @ballfun/sin.m)."""
sin(f::BallFun) = compose(f, sin)
"""    sinh(f::BallFun): hyperbolic sine of a BALLFUN (port of @ballfun/sinh.m)."""
sinh(f::BallFun) = compose(f, msinh)
"""    sqrt(f::BallFun): square root of a BALLFUN (port of @ballfun/sqrt.m)."""
sqrt(f::BallFun) = compose(f, msqrt)
"""    tan(f::BallFun): tangent of a BALLFUN (port of @ballfun/tan.m)."""
tan(f::BallFun) = compose(f, mtan)
"""    tanh(f::BallFun): hyperbolic tangent of a BALLFUN (port of @ballfun/tanh.m)."""
tanh(f::BallFun) = compose(f, mtanh)

# ---------------------------------------------------------------- isequal ---
"""
    isequal(f::BallFun, g::BallFun)

Equality test for BALLFUN objects (port of @ballfun/isequal.m):
`iszero(f - g)`.
"""
isequal(f::BallFun, g::BallFun) = iszero(f - g)

"""
    iszero(f::BallFun)

True if all the coefficients of the BALLFUN are zero (port of
@ballfun/iszero.m).
"""
iszero(f::BallFun) = count(!iszero, f.coeffs) == 0

# ---------------------------------------------------------------- vertcat ---
"""
    F = vertcat(f1, f2, f3)    (also [f1; f2; f3])

Vertical concatenation of three BALLFUN objects: a BALLFUNV (port of
@ballfun/vertcat.m).
"""
function vertcat(f::BallFun, varargin::BallFun...)
    nargin = 1 + length(varargin)
    if nargin == 1
        return f
    elseif nargin == 3
        return ballfunv(f, varargin...)
    else
        cheb_error("BALLFUN:vertcat:tooManyInputs",
                   "Can only vertically concatenate three BALLFUN objects.")
    end
end
Base.vcat(f::BallFun, g::BallFun...) = vertcat(f, g...)
