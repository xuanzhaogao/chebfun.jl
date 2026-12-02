# Port of @adchebfun/adchebfun.m (class definition and all its methods) and
# @adchebfun/domain.m.
#
# The ADCHEBFUN class is used by the CHEBOP class to supply Frechet
# derivatives for solving nonlinear boundary-value problems of ODEs.  It also
# enables the system to determine whether operators are linear or not.
#
# MATLAB -> Julia notes:
#   * value semantics: every method that changes fields works on `copy(f)`;
#   * MATLAB ADCHEBFUN arrays (from `[u; v]`) are `Vector{ADChebfun}`s;
#   * the derivative formulas are MATLAB elementwise expressions in the
#     FUNC part, which is a CHEBFUN or a number (after SUM, FEVAL, NORM, ...).
#     They are written with the wrapper `_ADX` below, whose operators have
#     MATLAB elementwise semantics for both (chebfun ops, or for numbers the
#     MATLAB-exact scalar functions: complex results outside the real domain,
#     libm pow, ...).

# ------------------------------------------------------------------ helpers --
# MATLAB isnumeric.
_adchebfun_isnumeric(x) = x isa Number || x isa AbstractArray{<:Number}

# Objects that are not ADCHEBFUNs but may be combined with them.
const _ADOther = Union{Number,AbstractArray{<:Number},ChebFun,Quasimatrix}

# MATLAB union() of two sets of points: sorted unique row.
_adchebfun_union(a, b) = munique(Float64[vec(collect(Float64, _adchebfun_vec(a))); vec(collect(Float64, _adchebfun_vec(b)))])
_adchebfun_vec(a::Number) = [a]
_adchebfun_vec(a::Nothing) = Float64[]
_adchebfun_vec(a) = a

# Domain of a CHEBFUN-like input as a Vector{Float64}.
_adchebfun_dom(d::Quasimatrix) = Float64.(d.columns[1].domain)
_adchebfun_dom(d::ChebFun) = Float64.(d.domain)
_adchebfun_dom(d) = Float64.(vec(collect(d)))

# MATLAB elementwise arithmetic on CHEBFUN-or-numeric operands.
_adchebfun_bothnum(a, b) = _adchebfun_isnumeric(a) && _adchebfun_isnumeric(b)
_adchebfun_plus(a, b) = _adchebfun_bothnum(a, b) ? a .+ b : plus(a, b)
_adchebfun_minus(a, b) = _adchebfun_bothnum(a, b) ? a .- b : minus(a, b)
_adchebfun_times(a, b) = _adchebfun_bothnum(a, b) ? a .* b : times(a, b)
_adchebfun_rdivide(a, b) = _adchebfun_bothnum(a, b) ? a ./ b : rdivide(a, b)
_adchebfun_power(a, b) = _adchebfun_bothnum(a, b) ? mpower(a, b) : power(a, b)
_adchebfun_uminus(a) = _adchebfun_isnumeric(a) ? -a : uminus(a)
# MATLAB mtimes (scalar * object, object * scalar, numeric matrix products).
_adchebfun_mtimes(a, b) = _adchebfun_bothnum(a, b) ? a * b : mtimes(a, b)

# MATLAB-semantics scalar versions of the elementary functions (applied when
# the FUNC part is a number); the CHEBFUN methods are used otherwise.
const _ADCHEBFUN_SCALAROPS = IdDict{Any,Any}(
    tan => mtan, cot => _elementary_mcot, sinh => msinh, cosh => mcosh, tanh => mtanh,
    sech => _elementary_msech, csch => _elementary_mcsch, coth => _elementary_mcoth,
    asin => masin, acos => macos, atan => matan, asec => masec, acsc => macsc,
    acot => _elementary_macot, asinh => masinh, acosh => macosh, atanh => matanh,
    asech => masech, acsch => _elementary_macsch, acoth => macoth,
    asind => _elementary_masind, acosd => _elementary_macosd, atand => _elementary_matand,
    asecd => _elementary_masecd, acscd => _elementary_macscd, acotd => _elementary_macotd,
    exp => mexp, expm1 => mexpm1, log => mlog, log2 => mlog2, log10 => mlog10,
    log1p => mlog1p, sqrt => msqrt, erfinv => merfinv, erfcinv => merfcinv,
    sinc => _sinc_mysinc)
_adchebfun_scalarop(op) = get(_ADCHEBFUN_SCALAROPS, op, op)
_adchebfun_fun(op, x::Number) = _adchebfun_scalarop(op)(x)
_adchebfun_fun(op, x::AbstractArray{<:Number}) = map(_adchebfun_scalarop(op), x)
_adchebfun_fun(op, x) = op(x)

# Wrapper giving MATLAB elementwise semantics to Julia operators, used to
# write the derivative formulas of the MATLAB code (e.g. `-1./sqrt(1 -
# f.func.^2)` is `-1 / sqrt(1 - X^2)` with `X = _ADX(f.func)`).
struct _ADX
    v::Any
end
_adx_val(x::_ADX) = x.v
_adx_val(x) = x
for (jop, mop) in ((:+, :_adchebfun_plus), (:-, :_adchebfun_minus),
                   (:*, :_adchebfun_times), (:/, :_adchebfun_rdivide),
                   (:^, :_adchebfun_power))
    @eval Base.$jop(a::_ADX, b::_ADX) = _ADX($mop(a.v, b.v))
    @eval Base.$jop(a::_ADX, b::Number) = _ADX($mop(a.v, b))
    @eval Base.$jop(a::Number, b::_ADX) = _ADX($mop(a, b.v))
end
Base.:-(a::_ADX) = _ADX(_adchebfun_uminus(a.v))
for fn in (:sin, :cos, :tan, :sec, :csc, :cot, :sinh, :cosh, :tanh, :sech, :csch,
           :coth, :sind, :cosd, :tand, :secd, :cscd, :cotd, :exp, :log, :sqrt, :abs)
    @eval Base.$fn(a::_ADX) = _ADX(_adchebfun_fun($fn, a.v))
end

"""
    _adchebfun_mult(u, dom)

`operatorBlock.mult(u, dom)`: the multiplication operator for a CHEBFUN `u`;
for a number MATLAB's `diag(u)`, i.e. `u` itself.
"""
_adchebfun_mult(u::_ADX, dom) = _adchebfun_mult(u.v, dom)
_adchebfun_mult(u::Number, dom) = u
_adchebfun_mult(u::AbstractVector{<:Number}, dom) = length(u) == 1 ? u[1] : diagm(0 => u)
_adchebfun_mult(u, dom) = operatorBlock_mult(u, dom)
_adchebfun_mult(u) = _adchebfun_mult(u, u.domain)

# MATLAB `&` of linearity information (scalars or 1 x m logical rows).
_adchebfun_and(a, b) = (a .!= 0) .& (b .!= 0)
_adchebfun_or(a, b) = (a .!= 0) .| (b .!= 0)
_adchebfun_all(a) = all(x -> x != 0, a)

# ------------------------------------------------------------- constructor --
"""
    v = adchebfun(u)            # u a CHEBFUN
    v = adchebfun(c, dom)       # c a number (e.g. a parameter), on domain dom
    v = adchebfun(op, args...)  # chebfun(op, args...)

Port of the ADCHEBFUN constructor: the function part is the CHEBFUN (or
number) and the derivative part is the identity operator on the domain.  In
case of coupled systems, the blocks of the derivative have to be seeded using
`seed`.

Example:
    u = chebfun(x -> sin(x) + x^2, [0, 5])
    v = adchebfun(u)
"""
function adchebfun(u, varargin...)
    obj = ADChebfun()
    if u isa ChebFun || u isa Quasimatrix
        obj.func = u
        dom = _adchebfun_dom(u)
    elseif _adchebfun_isnumeric(u)
        obj.func = u
        if length(varargin) == 1
            dom = varargin[1]
        else
            cheb_error("MATLAB:UndefinedFunction", "Undefined function or variable 'dom'.")
        end
    else
        obj.func = chebfun(u, varargin...)
        dom = obj.func.domain
    end
    obj.domain = _adchebfun_dom(dom)
    obj.jacobian = operatorBlock_eye(obj.domain)
    return obj
end
adchebfun() = ADChebfun()

Base.copy(f::ADChebfun) = ADChebfun(f.func, f.jacobian, f.linearity, f.domain, f.jumpLocations)
Base.isempty(::ADChebfun) = false
numel(::ADChebfun) = 1

function Base.setproperty!(f::ADChebfun, k::Symbol, v)
    if k === :domain || k === :jumpLocations
        return setfield!(f, k, Float64.(vec(collect(_adchebfun_vec(v)))))
    end
    return setfield!(f, k, v)
end

function Base.show(io::IO, f::ADChebfun)
    print(io, "adchebfun with func ")
    show(io, f.func)
    print(io, " and linearity ", f.linearity)
end
function Base.show(io::IO, ::MIME"text/plain", f::ADChebfun)
    println(io, "adchebfun with properties:")
    println(io, "  func:          ", f.func isa Number ? f.func : summary(f.func))
    println(io, "  jacobian:      ", f.jacobian isa Number ? f.jacobian : summary(f.jacobian))
    println(io, "  linearity:     ", f.linearity)
    println(io, "  domain:        ", f.domain)
    print(io, "  jumpLocations: ", f.jumpLocations)
end

# Broadcasting (MATLAB elementwise operators on ADCHEBFUNs): eager, like
# CHEBFUNs (see src/compat/broadcast.jl).
chebbroadcastable(::Type{ADChebfun}) = true
Base.BroadcastStyle(::Type{ADChebfun}) = ChebStyle()
Base.broadcastable(f::ADChebfun) = f

# Element `pos` of an ADCHEBFUN (array).
_adchebfun_elem(f::ADChebfun, pos) = pos == 1 ? f :
    cheb_error("MATLAB:badsubscript", "Index exceeds the number of array elements.")
_adchebfun_elem(f::AbstractArray, pos) = f[pos]

# --------------------------------------------------------- unary functions --
"""
    abs(f::ADChebfun)

ABS is not Frechet differentiable, so an error is thrown.
"""
Base.abs(f::ADChebfun) =
    cheb_error("CHEBFUN:ADCHEBFUN:abs:notDifferentiable", "ABS() is not Frechet differentiable.")

"""
    heaviside(f::ADChebfun)

HEAVISIDE is not Frechet differentiable, so an error is thrown.
"""
heaviside(f::ADChebfun) =
    cheb_error("CHEBFUN:ADCHEBFUN:heaviside:notDifferentiable",
               "HEAVISIDE() is not Frechet differentiable.")

# The elementary functions of the form (MATLAB)
#     f.linearity = iszero(f.jacobian);
#     f.jacobian = operatorBlock.mult(DERIV(f.func), f.domain)*f.jacobian;
#     f.func = FUN(f.func);
# DERIV is given as a function of X = _ADX(f.func).
const _ADCHEBFUN_UNARY = (
    (:acos, X -> -1 / sqrt(1 - X^2)),
    (:acosd, X -> -(180 / pi) / sqrt(1 - X^2)),
    (:acosh, X -> 1 / sqrt(X^2 - 1)),
    (:acot, X -> -1 / (1 + X^2)),
    (:acotd, X -> -(180 / pi) / (1 + X^2)),
    (:acoth, X -> -1 / (X^2 - 1)),
    (:acsc, X -> -1 / (abs(X) * sqrt(X^2 - 1))),
    (:acscd, X -> -(180 / pi) / (abs(X) * sqrt(X^2 - 1))),
    (:acsch, X -> -1 / (X * sqrt(1 + X^2))),
    (:asec, X -> 1 / (abs(X) * sqrt(X^2 - 1))),
    (:asecd, X -> (180 / pi) / (abs(X) * sqrt(X^2 - 1))),
    (:asech, X -> -1 / (X * sqrt(1 - X^2))),
    (:asin, X -> 1 / sqrt(1 - X^2)),
    (:asind, X -> (180 / pi) / sqrt(1 - X^2)),
    (:asinh, X -> 1 / sqrt(X^2 + 1)),
    (:atan, X -> 1 / (1 + X^2)),
    (:atand, X -> (180 / pi) / (1 + X^2)),
    (:atanh, X -> 1 / (1 - X^2)),
    (:cos, X -> -sin(X)),
    (:cosd, X -> -pi / 180 * sind(X)),
    (:cosh, X -> sinh(X)),
    (:cot, X -> -csc(X)^2),
    (:cotd, X -> -(pi / 180) * cscd(X)^2),
    (:coth, X -> -csch(X)^2),
    (:erf, X -> 2 * exp(-X^2) / sqrt(pi)),
    (:erfc, X -> -2 * exp(-X^2) / sqrt(pi)),
    (:expm1, X -> exp(X)),
    (:sin, X -> cos(X)),
    (:sind, X -> pi / 180 * cosd(X)),
    (:sinh, X -> cosh(X)),
    (:tan, X -> sec(X)^2),
    (:tand, X -> (pi / 180) * secd(X)^2),
    (:tanh, X -> sech(X)^2))

for (fn, deriv) in _ADCHEBFUN_UNARY
    @eval begin
        @doc $("""
            $(fn)(f::ADChebfun)

        Port of adchebfun/$(fn): $(uppercase(String(fn))) of an ADCHEBFUN (value
        and Frechet derivative).
        """)
        function $fn(f::ADChebfun)
            f = copy(f)
            # Linearity information
            f.linearity = iszero(f.jacobian)
            # Update derivative part
            f.jacobian = _adchebfun_mtimes(_adchebfun_mult($deriv(_ADX(f.func)), f.domain),
                                           f.jacobian)
            # Update CHEBFUN part.
            f.func = _adchebfun_fun($fn, f.func)
            return f
        end
    end
end

# Methods that compute the function value first (G = F; G.func = FUN(F.func))
# and use it in the derivative:  (name, DERIV(X, G)) with X = f.func and
# G = the new function value.
const _ADCHEBFUN_UNARY2 = (
    (:csc, (X, G) -> -cot(X) * G),
    (:cscd, (X, G) -> -pi / 180 * cotd(X) * G),
    (:csch, (X, G) -> -coth(X) * G),
    (:erfcx, (X, G) -> -2 / sqrt(pi) + 2 * X * G),
    (:sec, (X, G) -> tan(X) * G),
    (:secd, (X, G) -> pi / 180 * tand(X) * G),
    (:sech, (X, G) -> -tanh(X) * G))

for (fn, deriv) in _ADCHEBFUN_UNARY2
    @eval begin
        @doc $("""
            $(fn)(f::ADChebfun)

        Port of adchebfun/$(fn): $(uppercase(String(fn))) of an ADCHEBFUN.
        """)
        function $fn(f::ADChebfun)
            # Copy F to the output G to enable reuse of computed function value
            g = copy(f)
            # Linearity information
            g.linearity = iszero(f.jacobian)
            # Update CHEBFUN part.
            g.func = _adchebfun_fun($fn, f.func)
            # Update derivative part
            g.jacobian = _adchebfun_mtimes(
                _adchebfun_mult($deriv(_ADX(f.func), _ADX(g.func)), f.domain), f.jacobian)
            return g
        end
    end
end

# Methods that update the function first and use the new value:
#   f.func = FUN(f.func); f.jacobian = mult(DERIV(f.func))*f.jacobian
const _ADCHEBFUN_UNARY3 = (
    (:erfcinv, X -> -exp(X^2) * sqrt(pi) / 2),
    (:erfinv, X -> exp(X^2) * sqrt(pi) / 2),
    (:exp, X -> X))

for (fn, deriv) in _ADCHEBFUN_UNARY3
    @eval begin
        @doc $("""
            $(fn)(f::ADChebfun)

        Port of adchebfun/$(fn): $(uppercase(String(fn))) of an ADCHEBFUN.
        """)
        function $fn(f::ADChebfun)
            f = copy(f)
            # Linearity information
            f.linearity = iszero(f.jacobian)
            # Update CHEBFUN part
            f.func = _adchebfun_fun($fn, f.func)
            # Update derivative part
            f.jacobian = _adchebfun_mtimes(_adchebfun_mult($deriv(_ADX(f.func)), f.domain),
                                           f.jacobian)
            return f
        end
    end
end

# Logarithms: the domain may have new breakpoints.
const _ADCHEBFUN_LOGS = (
    (:log, X -> 1 / X),
    (:log1p, X -> 1 / (X + 1)),
    (:log2, X -> 1 / (log(2) * X)),
    (:log10, X -> 1 / (log(10) * X)))

for (fn, deriv) in _ADCHEBFUN_LOGS
    @eval begin
        @doc $("""
            $(fn)(f::ADChebfun)

        Port of adchebfun/$(fn): $(uppercase(String(fn))) of an ADCHEBFUN.
        """)
        function $fn(f::ADChebfun)
            f = copy(f)
            # Linearity information
            f.linearity = iszero(f.jacobian)
            # Update derivative part
            f.jacobian = _adchebfun_mtimes(_adchebfun_mult($deriv(_ADX(f.func)), f.domain),
                                           f.jacobian)
            # Update CHEBFUN part
            f.func = _adchebfun_fun($fn, f.func)
            # Need to update domain in case breakpoints were introduced
            return _adchebfun_updateDomain(f)
        end
    end
end

"""
    airy(f::ADChebfun)
    airy(k, f::ADChebfun)

Port of adchebfun/airy: Airy function of an ADCHEBFUN (the derivative of
`airy(k, u)` is `airy(k+1, u)`).
"""
airy(f::ADChebfun) = airy(0, f)
function airy(k::Integer, f::ADChebfun)
    f = copy(f)
    # Linearity information
    f.linearity = iszero(f.jacobian)
    # Update derivative part
    f.jacobian = _adchebfun_mtimes(_adchebfun_mult(_adchebfun_airy(k + 1, f.func), f.domain),
                                   f.jacobian)
    # Update CHEBFUN part.
    f.func = _adchebfun_airy(k, f.func)
    return f
end
_adchebfun_airy(k, x::Number) = mairy(k, x)
_adchebfun_airy(k, x::AbstractArray{<:Number}) = map(v -> mairy(k, v), x)
_adchebfun_airy(k, x) = airy(k, x)

"""
    besselj(nu, f::ADChebfun)

Port of adchebfun/besselj: Bessel-J function of an ADCHEBFUN; the
derivative is `-besselj(nu+1, u) + nu*besselj(nu, u)./u`.
"""
function besselj(nu, f::ADChebfun)
    f = copy(f)
    # Linearity information
    f.linearity = iszero(f.jacobian)
    # Function composition
    tmp = _adchebfun_besselj(nu, f.func)
    # Derivative computation
    X = _ADX(f.func)
    D = -_ADX(_adchebfun_besselj(nu + 1, f.func)) + nu * _ADX(tmp) / X
    f.jacobian = _adchebfun_mtimes(_adchebfun_mult(D, f.domain), f.jacobian)
    f.func = tmp
    return f
end
_adchebfun_besselj(nu, x::Number) = mbesselj(nu, x)
_adchebfun_besselj(nu, x::AbstractArray{<:Number}) = map(v -> mbesselj(nu, v), x)
_adchebfun_besselj(nu, x) = besselj(nu, x)

"""
    sinc(f::ADChebfun)

Port of adchebfun/sinc: `sin(u)./u` of an ADCHEBFUN (derivative
`(u.*cos(u) - sin(u))./u.^2`).
"""
function Base.sinc(f::ADChebfun)
    f = copy(f)
    # Linearity information
    f.linearity = iszero(f.jacobian)
    # Update derivative part
    Jop = u -> (u * cos(u) - sin(u)) / (u^2)
    J = f.func isa Number ? Jop(f.func) : compose(f.func, Jop)
    f.jacobian = _adchebfun_mtimes(_adchebfun_mult(J, f.domain), f.jacobian)
    # Update CHEBFUN part
    f.func = _adchebfun_fun(sinc, f.func)
    return f
end

"""
    pow2(f::ADChebfun)

Port of adchebfun/pow2: `power(2, f)`.
"""
pow2(f::ADChebfun) = power(2, f)

"""
    sqrt(f::ADChebfun)

Port of adchebfun/sqrt: `power(f, 0.5)`.
"""
Base.sqrt(f::ADChebfun) = power(f, 0.5)

"""
    cumprod(f::ADChebfun)

Port of adchebfun/cumprod: `exp(cumsum(log(f)))`.
"""
Base.cumprod(f::ADChebfun) = exp(cumsum(log(f)))

"""
    prod(f::ADChebfun)

Port of adchebfun/prod: the product integral `exp(sum(log(f)))` of an
ADCHEBFUN.
"""
function Base.prod(f::ADChebfun)
    # Temporary step to get dimensions correct
    f = sum(log(f))
    # Update FUNC part
    f.func = _adchebfun_fun(exp, f.func)
    # Update JACOBIAN part
    f.jacobian = _adchebfun_mtimes(f.func, f.jacobian)
    return f
end

"""
    sm = ellipj(f::ADChebfun, m)
    sm, cm, dm = ellipj(f, m; nargout=3)

Port of adchebfun/ellipj: Jacobi elliptic functions of an ADCHEBFUN (only
the first argument may be an ADCHEBFUN).
"""
function ellipj(f::ADChebfun, m; nargout::Int = 1)
    # Copy F to the output G to enable reuse of computed function value:
    sm = copy(f)
    # Linearity information:
    sm.linearity = iszero(f.jacobian)
    # Copy the ADCHEBFUN SM to CM and DM also:
    cm = copy(sm)
    dm = copy(sm)
    # Do the function computation.
    smtemp, cmtemp, dmtemp = _adchebfun_ellipj(f.func, m)
    # Assign the functional part to SM:
    sm.func = smtemp
    # We know we always want the derivative info about SM:
    sm.jacobian = _adchebfun_mtimes(
        _adchebfun_mult(_ADX(cmtemp) * _ADX(dmtemp), f.domain), f.jacobian)
    # Compute as much derivative information is required, depending on the
    # number of outputs requested:
    if nargout >= 2
        # Assign the function part to CM:
        cm.func = cmtemp
        # Derivative computation:
        cm.jacobian = _adchebfun_mtimes(
            _adchebfun_mult(-_ADX(smtemp) * _ADX(dmtemp), f.domain), f.jacobian)
        if nargout > 2  # Also want DM!
            # Function part:
            dm.func = dmtemp
            # Derivative:
            dm.jacobian = _adchebfun_mtimes(
                _adchebfun_mult(-_ADX(m) * _ADX(smtemp) * _ADX(cmtemp), f.domain), f.jacobian)
        end
    end
    nargout <= 1 && return sm
    nargout == 2 && return sm, cm
    return sm, cm, dm
end
ellipj(f::_ADOther, m::ADChebfun; nargout::Int = 1) =
    cheb_error("CHEBFUN:ADCHEBFUN:ellipj:badInput",
               "Currently, ADCHEBFUN only supports calls to ELLIPJ() where the first input is a ADCHEBFUN.")
_adchebfun_ellipj(u::Union{Number,AbstractArray{<:Number}}, m) = mellipj(u, m)
_adchebfun_ellipj(u, m) = ellipj(u, m; nargout = 3)

# --------------------------------------------------------- linear operators --
"""
    cumsum(f::ADChebfun, k=1)

Port of adchebfun/cumsum: the `k`th indefinite integral of an ADCHEBFUN.
"""
function Base.cumsum(f::ADChebfun, k::Integer = 1)
    f = copy(f)
    # Update CHEBFUN part
    f.func = cumsum(f.func, k)
    # Update derivative part
    f.jacobian = _adchebfun_mtimes(operatorBlock_cumsum(f.domain, k), f.jacobian)
    # CUMSUM is a linear operation, so no need to update linearity info.
    return f
end

"""
    diff(f::ADChebfun, k=1)

Port of adchebfun/diff: the `k`th derivative of an ADCHEBFUN.
"""
function Base.diff(f::ADChebfun, k::Integer = 1)
    f = copy(f)
    # Update CHEBFUN part:
    f.func = diff(f.func, k)
    # Update derivative part:
    f.jacobian = _adchebfun_mtimes(operatorBlock_diff(f.domain, k), f.jacobian)
    # DIFF is a linear operation, so no need to update linearity info.
    return f
end

"""
    deriv(f::ADChebfun, x[, m])
    deriv(f, x, s[, m])

Port of adchebfun/deriv: evaluate the `m`th derivative (default 1) of the
ADCHEBFUN `f` at the points `x` (`s` one of "left", "right", "+", "-").
"""
function deriv(f::ADChebfun, xx, varargin...)
    # The most trivial case:
    if isempty(f)
        return f
    end
    # By default, compute first derivative:
    m = 1
    args = Any[varargin...]
    # Parse the inputs:
    if length(args) == 1
        if _adchebfun_isnumeric(args[1])   # DERIV(F, X, M)
            m = args[1]
            args = Any[]
        else                               # DERIV(F, X, S)
            m = 1
        end
    elseif length(args) == 2               # DERIV(F, X, S, M)
        m = args[2]
        args = Any[args[1]]
    end
    if m == 0
        # Trivial case
        return feval(f, xx, args...)
    else
        return feval(diff(f, Int(m)), xx, args...)
    end
end

"""
    feval(f::ADChebfun, x[, direction])
    f(x[, direction])

Port of adchebfun/feval: evaluate an ADCHEBFUN at the point(s) `x`; the
derivative is the evaluation functional applied to the derivative of `f`.
With a direction ("left"/"right"), an explicit jump is introduced at `x`.
If `x` is not numeric (e.g. a CHEBFUN or ADCHEBFUN), the result is the
composition `f(x)` (`compose(f, x)`).
"""
function feval(f::ADChebfun, x, varargin...)
    if !(_adchebfun_isnumeric(x) || x isa AbstractString || x isa Symbol)
        # Compose also comes here because of the way SUBSREF works.
        return compose(f, x)
    end
    f = copy(f)
    # Create an feval linear operator at the point X.
    E = functionalBlock_feval(x, f.domain, varargin...)
    # Update derivative part
    f.jacobian = _adchebfun_mtimes(E, f.jacobian)
    # Update CHEBFUN part
    f.func = feval(f.func, x)
    # Evaluation is a linear operation, so no need to update linearity
    # information.
    # If we had nargin > 2, we're introducing a jump (evaluation from one
    # side), so update domain and jump info:
    if length(varargin) > 0
        # Update the domain, introducing a break at the jump location
        f.domain = _adchebfun_union(f.domain, x)
        # Signal that an explicit jump condition has been given, so that
        # automatic continuity won't be applied.
        f.jumpLocations = _adchebfun_union(f.jumpLocations, x)
    end
    return f
end
(f::ADChebfun)(x, varargin...) = feval(f, x, varargin...)

"""
    compose(f::ADChebfun, g)

Port of adchebfun/compose: `f(g)` for an ADCHEBFUN `f` and a CHEBFUN or
ADCHEBFUN `g` (chain rule for the derivative).
"""
function compose(f::ADChebfun, g)
    f = copy(f)
    if g isa ADChebfun
        # Create an feval linear operator at the point X.
        E = operatorBlock_compose(g.func, f.domain)
        # Update derivative part
        f.jacobian = _adchebfun_plus(_adchebfun_mtimes(E, f.jacobian),
            _adchebfun_mtimes(_adchebfun_mult(_adchebfun_mtimes(E, diff(f.func))), g.jacobian))
        # Update CHEBFUN part
        f.func = compose(g.func, f.func)
        f.linearity = iszero(g.jacobian) .* f.linearity
    else
        # Create an feval linear operator at the point X.
        E = operatorBlock_compose(g, f.domain)
        # Update derivative part
        f.jacobian = _adchebfun_mtimes(E, f.jacobian)
        # Update CHEBFUN part
        f.func = compose(g, f.func)
    end
    return f
end

"""
    fred(K, f::ADChebfun[, "onevar"])

Port of adchebfun/fred: the Fredholm integral operator with kernel `K`
applied to an ADCHEBFUN.
"""
function fred(K, f::ADChebfun, varargin...)
    f = copy(f)
    # Update CHEBFUN part
    f.func = fred(K, f.func)
    # Update derivative part
    f.jacobian = _adchebfun_mtimes(operatorBlock_fred(K, f.domain, varargin...), f.jacobian)
    # FRED is a linear operation, so no need to update linearity info.
    return f
end

"""
    volt(K, f::ADChebfun[, "onevar"])

Port of adchebfun/volt: the Volterra integral operator with kernel `K`
applied to an ADCHEBFUN.
"""
function volt(K, f::ADChebfun, varargin...)
    f = copy(f)
    # Update CHEBFUN part
    f.func = volt(K, f.func)
    # Update derivative part
    f.jacobian = _adchebfun_mtimes(operatorBlock_volt(K, f.domain, varargin...), f.jacobian)
    # VOLT is a linear operation, so no need to update linearity info.
    return f
end

"""
    jump(u::ADChebfun, x, c=0)

Port of adchebfun/jump: the ADCHEBFUN `u(x, "right") - u(x, "left") - c`;
`x` becomes a breakpoint of the domain and an explicit jump location.
"""
function jump(u::ADChebfun, x, c = 0)
    u = copy(u)
    # Update the domain, introducing a break at the jump location
    u.domain = _adchebfun_union(u.domain, x)
    # Compute the value of the jump
    u.func = jump(u.func, x, c)
    # Derivative part
    u.jacobian = _adchebfun_mtimes(functionalBlock_jump(x, u.domain, 0), u.jacobian)
    # Signal that an explicit jump condition has been given, so that
    # automatic continuity won't be applied.
    u.jumpLocations = _adchebfun_union(u.jumpLocations, x)
    return u
end

"""
    sum(f::ADChebfun)
    sum(f::ADChebfun, a, b)

Port of adchebfun/sum: the definite integral of an ADCHEBFUN over its domain
(or over the subinterval [a, b]).  The result is an ADCHEBFUN whose FUNC is a
scalar and whose derivative is a functional.
"""
function Base.sum(f::ADChebfun)
    f = copy(f)
    # Compute the definite integral of the CHEBFUN part.
    f.func = sum(f.func)
    # Update derivative information
    f.jacobian = _adchebfun_mtimes(functionalBlock_sum(f.domain), f.jacobian)
    return f
end
function Base.sum(f::ADChebfun, a, b)
    # In the case we got passed in a subdomain of F.DOMAIN, first ensure the
    # points actually make up a subdomain
    if (a < f.domain[1]) || (b > f.domain[end])
        cheb_error("CHEBFUN:ADCHEBFUN:sum:domain",
                   "Domain passed to SUM must be a subdomain of the original domain.")
    end
    # Now call cumsum:
    f = cumsum(f)
    # The desired result is the difference of the output from above evaluated
    # at the points B and A.
    return minus(feval(f, b), feval(f, a))
end
Base.sum(f::ADChebfun, a) =
    cheb_error("CHEBFUN:ADCHEBFUN:sum:nargin", "The sum method of ADCHEBFUN expects one or three inputs.")

"""
    integral(f::ADChebfun, ...)

Port of adchebfun/integral: synonym for `sum`.
"""
integral(f::ADChebfun, varargin...) = sum(f, varargin...)

"""
    mean(f::ADChebfun)

Port of adchebfun/mean: the mean value of an ADCHEBFUN on a bounded domain.
"""
function mean(f::ADChebfun)
    # Check to see if the domain is unbounded:
    dom = f.domain
    infEnds = isinf.(dom[[1, end]])
    if any(infEnds)
        cheb_error("CHEBFUN:ADCHEBFUN:mean:domain",
                   "The adchebfun/mean() method only supports finite domains")
    end
    # Compute the mean, which is easy on a bounded domain.
    return mrdivide(sum(f), dom[end] - dom[1])
end

"""
    innerProduct(f, g)

Port of adchebfun/innerProduct: `sum(f .* g)` for ADCHEBFUN (and CHEBFUN /
scalar) arguments.
"""
innerProduct(f::ADChebfun, g::ADChebfun) = sum(times(f, g))
innerProduct(f::ADChebfun, g::_ADOther) = sum(times(f, g))
innerProduct(f::_ADOther, g::ADChebfun) = sum(times(f, g))

"""
    norm(f::ADChebfun[, p])

Port of adchebfun/norm: for the 2-norm (default, `2` or "fro") an ADCHEBFUN
with the Frechet derivative of the norm; otherwise the norm of the CHEBFUN
part (a number).
"""
function LinearAlgebra.norm(f::ADChebfun, varargin...)
    if length(varargin) == 0 || _adchebfun_isfro(varargin[1]) ||
       (varargin[1] isa Number && varargin[1] == 2)
        f = copy(f)
        # Linearity information
        f.linearity = iszero(f.jacobian)
        # Update derivative part
        f.jacobian = _adchebfun_mtimes(functionalBlock_inner(f.func, f.domain), f.jacobian)
        # Update CHEBFUN part
        f.func = norm(f.func, 2)
        # Update Jacobian
        f.jacobian = _adchebfun_mtimes(f.jacobian, 1 / f.func)
        # Return
        return f
    else
        return norm(f.func, varargin...)
    end
end
LinearAlgebra.norm(f::ADChebfun, p::Real) = invoke(norm, Tuple{ADChebfun,Vararg{Any}}, f, p)
LinearAlgebra.norm(f::ADChebfun) = invoke(norm, Tuple{ADChebfun,Vararg{Any}}, f)
_adchebfun_isfro(s::Union{AbstractString,Symbol}) = String(s) == "fro"
_adchebfun_isfro(s) = false

"""
    deflationFun(Nu, u, r, p, alp, type)

Port of adchebfun/deflationFun: the deflated operator (Farrell, Birkisson,
Funke 2015) for the undeflated operator value `Nu` at the ADCHEBFUN `u`, the
roots `r` (a CHEBFUN, array-valued CHEBFUN or a vector of CHEBFUNs) to
deflate, power `p`, shift `alp` and norm `type` ("L2" or "H1").  The calling
sequence follows chebop/deflate.
"""
function deflationFun(Nu::ADChebfun, u::ADChebfun, r, p, alp, type)
    Nu = copy(Nu)
    # Extract the function part of U (current guess of solution) and the
    # undeflated operator:
    u = u.func
    ffunc = Nu.func
    # Ensure we're working with a cell of CHEBFUN objects.
    if r isa ChebFun || r isa Quasimatrix
        r = mat2cell(r)
    end
    # Initialise a variable for the derivative of the deflated operator:
    defDeriv = 0
    # Compute the norms between the function and the roots.
    normProduct = 1.0
    if String(type) == "L2"
        # Deflate each root, as described on p. 168 in [1].
        for rCounter in 1:length(r)
            ur = minus(u, r[rCounter])
            currNorm2 = norm(ur, "fro")^2
            currRecipNorm = 1 / currNorm2
            normProduct *= currNorm2
            defDeriv = _adchebfun_plus(defDeriv,
                kron(ffunc, mtimes(currRecipNorm, adjoint(ur)), "op"))
        end
    else
        # Differentiation operator on the domain
        D = operatorBlock_diff(u.domain)
        # Deflate each root, as described on p. 168 in [1].
        for rCounter in 1:length(r)
            ur = minus(u, r[rCounter])
            dur = diff(ur)
            currNorm2 = norm(ur, "fro")^2 + norm(dur, "fro")^2
            currRecipNorm = 1 / currNorm2
            normProduct *= currNorm2
            defDeriv = _adchebfun_plus(_adchebfun_plus(defDeriv,
                    kron(ffunc, mtimes(currRecipNorm, adjoint(ur)), "op")),
                mtimes(kron(ffunc, mtimes(currRecipNorm, adjoint(dur)), "op"), D))
        end
    end
    # Match the order of operations used for the undeflated residual's scaling
    # in chebmatrix/deflationFun so that both paths round the same way.
    normFun = 1 / mpower(normProduct, p / 2)
    # Derivative of the deflation part
    defDeriv = _adchebfun_mtimes(p * normFun, defDeriv)
    # Complete derivative of the deflation operator:
    Nu.jacobian = _adchebfun_minus(_adchebfun_mtimes(Nu.jacobian, normFun + alp), defDeriv)
    # Deflated function
    Nu.func = _adchebfun_mtimes(ffunc, alp + normFun)
    return Nu
end

# ----------------------------------------------------------------- queries --
"""
    get(f::ADChebfun, prop[, pos])

Port of adchebfun/get: the property `prop` ("func", "jacobian", "linearity",
"domain", "jumpLocations") of an ADCHEBFUN, or the vertical concatenation of
the properties of the elements of an ADCHEBFUN array.  With `pos`, the
property of the element in position `pos`.
"""
function get(f::Union{ADChebfun,AbstractArray{<:ADChebfun}}, prop::Union{AbstractString,Symbol})
    if String(prop) == "jumpLocations"
        cheb_error("Must specify position.")
    end
    vals = f isa ADChebfun ? Any[getproperty(f, Symbol(prop))] :
           Any[getproperty(fk, Symbol(prop)) for fk in f]
    return _adchebfun_vertcat(vals)
end
get(f::Union{ADChebfun,AbstractArray{<:ADChebfun}}, prop::Union{AbstractString,Symbol}, pos::Integer) =
    getproperty(_adchebfun_elem(f, pos), Symbol(prop))

# MATLAB vertcat of a comma-separated list of property values.
function _adchebfun_vertcat(vals)
    length(vals) == 1 && return vals[1]
    if any(v -> v isa Union{LinBlock,AbstractChebMatrix}, vals)
        return _linop_vcat(vals...)
    elseif any(v -> v isa Union{ChebFun,Quasimatrix}, vals)
        return _chebfun_vertcat(vals...)
    elseif all(v -> v isa Number, vals)
        return [vals...]
    else
        return vcat([v isa Number ? fill(v, 1, 1) : (v isa AbstractVector ? reshape(v, 1, :) : v)
                     for v in vals]...)
    end
end

"""
    getElement(f, pos)

Port of adchebfun/getElement: the ADCHEBFUN in position `pos` of an ADCHEBFUN
array.
"""
getElement(f::Union{ADChebfun,AbstractArray{<:ADChebfun}}, pos) = _adchebfun_elem(f, pos)

"""
    hscale(f::ADChebfun)

Port of adchebfun/hscale: horizontal scale of the FUNC part.
"""
hscale(f::ADChebfun) = hscale(f.func)

"""
    vscale(f::ADChebfun)

Port of adchebfun/vscale: vertical scale of the FUNC part.
"""
vscale(f::ADChebfun) = vscale(f.func)

"""
    isLinear(f::ADChebfun)

Port of adchebfun/isLinear: true if all entries of `f.linearity` are 1.
"""
isLinear(f::ADChebfun) = _adchebfun_all(f.linearity)

"""
    domain(f::ADChebfun)

Port of @adchebfun/domain.m: the domain of the FUNC part if it is not a
scalar, otherwise the domain property of `f`.
"""
function domain(f::ADChebfun, varargin...)
    if !_adchebfun_isnumeric(f.func)
        return domain(f.func, varargin...)
    else
        tmp = chebfun(0, f.domain)
        return domain(tmp, varargin...)
    end
end

# ----------------------------------------------------------------- seeding --
"""
    u = seed(u::ADChebfun, k, v)

Port of adchebfun/seed: reseed the derivative of the ADCHEBFUN `u` so that
it consists of `numel(v)` blocks; all blocks except the `k`th one are zero.
If `v[j]` is true, block `j` is an OPERATORBLOCK (identity if `j == k`, zero
operator otherwise); if false, block `j` is a CHEBFUN (the constant 1 if
`j == k`, the zero function otherwise; derivatives with respect to scalar
parameters).  `seed(u, k, m)` with a positive integer `m > 1` is shorthand for
`seed(u, k, trues(m))`.
"""
function seed(u::ADChebfun, k, v)
    u = copy(u)
    # Domain information
    dom = u.domain
    # Do we just want one block?
    if (length(v) == 1) && (v[1] < 2)
        if v[1] != 0
            # Initialize as an OPERATORBLOCK
            u.jacobian = operatorBlock_eye(dom)
        else
            # Initialize as a CHEBFUN
            u.jacobian = chebfun(1, dom)
        end
        # Reset linearity information
        u.linearity = 1
    else        # Multiple blocks involved
        # Check whether the shortcut was being used
        if length(v) == 1
            m = Int(v[1])
            v = trues(m)
        else
            # If not, we will be needing numel(v) blocks
            m = length(v)
            v = Bool[x != 0 for x in vec(collect(v))]
        end
        # Populate a cell operators / functions as required.
        blocks = Matrix{Any}(undef, 1, m)
        Z = operatorBlock_zeros(dom)
        z = chebfun(0, dom)
        for j in 1:m
            blocks[1, j] = v[j] ? Z : z
        end
        # The Kth block is the identity operator / function.
        if v[k]
            blocks[1, k] = operatorBlock_eye(dom)
        else
            blocks[1, k] = chebfun(1, dom)
        end
        # Convert the cell-array to a CHEBMATRIX and assign to the derivative
        # field of U:
        u.jacobian = chebmatrix(blocks)
        # Initialise linearity information. The output is linear in all
        # variables.
        u.linearity = ones(1, m)
    end
    return u
end

# ------------------------------------------------------------- arithmetic --
"""
    plus(f, g)  /  f + g  /  f .+ g

Port of adchebfun/plus: addition of ADCHEBFUN objects (and CHEBFUNs or
scalars).
"""
plus(f::ADChebfun, g::ADChebfun) = _adchebfun_plus2(f, g)
plus(f::ADChebfun, g::_ADOther) = _adchebfun_plus2(f, g)
plus(f::_ADOther, g::ADChebfun) = _adchebfun_plus2(f, g)
plus(f::AbstractArray{<:ADChebfun}, g) = _adchebfun_vectorizeOp(f, g, plus)
plus(f::Union{_ADOther,ADChebfun}, g::AbstractArray{<:ADChebfun}) = _adchebfun_vectorizeOp(f, g, plus)

function _adchebfun_plus2(f, g)
    # If F is not an ADCHEBFUN, we know G is, so add to the CHEBFUN part of G.
    if !(f isa ADChebfun)
        g = copy(g)
        g.func = _adchebfun_plus(f, g.func)
        f = g      # Swap for output argument
    # If G is not an ADCHEBFUN, we know F is, so add to the CHEBFUN part of F.
    elseif !(g isa ADChebfun)
        f = copy(f)
        f.func = _adchebfun_plus(f.func, g)
    # ADCHEBFUN + ADCHEBFUN
    else
        f = copy(f)
        # Update linearity information
        f.linearity = _adchebfun_and(f.linearity, g.linearity)
        # Value part
        f.func = _adchebfun_plus(f.func, g.func)
        # Jumps
        f.jumpLocations = _adchebfun_union(f.jumpLocations, g.jumpLocations)
        # Derivative part
        f.jacobian = _adchebfun_plus(f.jacobian, g.jacobian)
    end
    # Need to update domain in case new breakpoints were introduced
    return _adchebfun_updateDomain(f)
end

"""
    minus(f, g)  /  f - g

Port of adchebfun/minus: `plus(f, -g)`.
"""
minus(f::ADChebfun, g::ADChebfun) = plus(f, uminus(g))
minus(f::ADChebfun, g::_ADOther) = plus(f, _adchebfun_uminus(g))
minus(f::_ADOther, g::ADChebfun) = plus(f, uminus(g))
minus(f::AbstractArray{<:ADChebfun}, g) = plus(f, _adchebfun_neg(g))
minus(f::Union{_ADOther,ADChebfun}, g::AbstractArray{<:ADChebfun}) = plus(f, uminus(g))
_adchebfun_neg(g::Union{ADChebfun,AbstractArray{<:ADChebfun}}) = uminus(g)
_adchebfun_neg(g) = _adchebfun_uminus(g)

"""
    uminus(f::ADChebfun)  /  -f

Port of adchebfun/uminus.
"""
function uminus(f::ADChebfun)
    f = copy(f)
    f.func = _adchebfun_uminus(f.func)
    f.jacobian = _adchebfun_uminus(f.jacobian)
    return f
end
uminus(f::AbstractArray{<:ADChebfun}) = map(uminus, f)

"""Port of adchebfun/uplus (does nothing)."""
uplus(f::ADChebfun) = f
uplus(f::AbstractArray{<:ADChebfun}) = f

"""
    times(f, g)  /  f .* g

Port of adchebfun/times: multiplication of ADCHEBFUN objects (and CHEBFUNs
or scalars), with linearity detection.
"""
times(f::ADChebfun, g::ADChebfun) = _adchebfun_times2(f, g)
times(f::ADChebfun, g::_ADOther) = _adchebfun_times2(f, g)
times(f::_ADOther, g::ADChebfun) = _adchebfun_times2(f, g)
times(f::AbstractArray{<:ADChebfun}, g) = _adchebfun_vectorizeOp(f, g, times)
times(f::Union{_ADOther,ADChebfun}, g::AbstractArray{<:ADChebfun}) = _adchebfun_vectorizeOp(f, g, times)

function _adchebfun_times2(f, g)
    if _adchebfun_isnumeric(g)                 # ADCHEBFUN.*SCALAR
        f = copy(f)
        f.func = _adchebfun_mtimes(f.func, g)
        f.jacobian = _adchebfun_mtimes(f.jacobian, g)
    elseif _adchebfun_isnumeric(f)             # SCALAR.*ADCHEBFUN
        g = copy(g)
        g.func = _adchebfun_mtimes(f, g.func)
        g.jacobian = _adchebfun_mtimes(f, g.jacobian)
        # Swap variables for output
        f = g
    elseif !(g isa ADChebfun)                  # ADCHEBFUN.*CHEBFUN
        f = copy(f)
        f.jacobian = _adchebfun_mtimes(_adchebfun_mult(g, f.domain), f.jacobian)
        f.func = _adchebfun_times(f.func, g)
        # Update domain in case new breakpoints were introduced.
        f = _adchebfun_updateDomain(f)
    elseif !(f isa ADChebfun)                  # CHEBFUN.*ADCHEBFUN
        g = copy(g)
        g.jacobian = _adchebfun_mtimes(_adchebfun_mult(f, g.domain), g.jacobian)
        g.func = _adchebfun_times(f, g.func)
        # Update domain in case new breakpoints were introduced.
        g = _adchebfun_updateDomain(g)
        # Swap variables for output
        f = g
    else                                       # ADCHEBFUN.*ADCHEBFUN
        f = copy(f)
        f.jacobian = _adchebfun_plus(
            _adchebfun_mtimes(_adchebfun_mult(f.func, f.domain), g.jacobian),
            _adchebfun_mtimes(_adchebfun_mult(g.func, g.domain), f.jacobian))
        f.func = _adchebfun_times(f.func, g.func)
        # Rather complicated linearity information
        fz = iszero(f.jacobian)
        gz = iszero(g.jacobian)
        f.linearity = _adchebfun_and(_adchebfun_and(f.linearity, g.linearity),
            _adchebfun_or(_adchebfun_all(fz) || _adchebfun_all(gz), _adchebfun_and(fz, gz)))
        # Update domain in case new breakpoints were introduced.
        f = _adchebfun_updateDomain(f)
    end
    return f
end

"""
    rdivide(f, g)  /  f ./ g

Port of adchebfun/rdivide: division of ADCHEBFUN objects (and CHEBFUNs or
scalars).
"""
rdivide(f::ADChebfun, g::ADChebfun) = _adchebfun_rdivide2(f, g)
rdivide(f::ADChebfun, g::_ADOther) = _adchebfun_rdivide2(f, g)
rdivide(f::_ADOther, g::ADChebfun) = _adchebfun_rdivide2(f, g)
rdivide(f::AbstractArray{<:ADChebfun}, g) = _adchebfun_vectorizeOp(f, g, rdivide)
rdivide(f::Union{_ADOther,ADChebfun}, g::AbstractArray{<:ADChebfun}) = _adchebfun_vectorizeOp(f, g, rdivide)

function _adchebfun_rdivide2(f, g)
    if _adchebfun_isnumeric(g) || !(g isa ADChebfun)
        # ADCHEBFUN./SCALAR or ADCHEBFUN./CHEBFUN
        return times(f, _adchebfun_rdivide(1, g))
    elseif _adchebfun_isnumeric(f) || !(f isa ADChebfun)
        # SCALAR./ADCHEBFUN or CHEBFUN./ADCHEBFUN
        g = copy(g)
        # Temporarily store the function of 1./g
        tmp = _adchebfun_rdivide(1, g.func)
        # Update function part
        g.func = _adchebfun_times(f, tmp)
        # Linearity information
        g.linearity = iszero(g.jacobian)
        # Derivative part
        g.jacobian = _adchebfun_mtimes(_adchebfun_mult(-_ADX(f) * _ADX(tmp)^2, g.domain),
                                       g.jacobian)
        # Update domain in case new breakpoints were introduced
        g = _adchebfun_updateDomain(g)
        # Swap variables for output
        return g
    else                                       # ADCHEBFUN./ADCHEBFUN
        f = copy(f)
        # Temporarily store the function of 1./g
        tmp = _adchebfun_rdivide(1, g.func)
        # Derivative part
        f.jacobian = _adchebfun_minus(
            _adchebfun_mtimes(_adchebfun_mult(tmp, f.domain), f.jacobian),
            _adchebfun_mtimes(_adchebfun_mult(_ADX(f.func) * _ADX(tmp)^2, g.domain), g.jacobian))
        # Function part
        f.func = _adchebfun_times(f.func, tmp)
        # Rather complicated linearity information.
        gz = iszero(g.jacobian)
        f.linearity = _adchebfun_and(_adchebfun_and(f.linearity, gz),
                                     _adchebfun_or(_adchebfun_all(gz), iszero(f.jacobian)))
        # Update domain in case new breakpoints were introduced.
        return _adchebfun_updateDomain(f)
    end
end

"""
    power(f, b)  /  f .^ b

Port of adchebfun/power: ADCHEBFUN.^ADCHEBFUN, ADCHEBFUN.^(scalar or
CHEBFUN) and (scalar or CHEBFUN).^ADCHEBFUN.
"""
power(f::ADChebfun, b::ADChebfun) = _adchebfun_power2(f, b)
power(f::ADChebfun, b::_ADOther) = _adchebfun_power2(f, b)
power(f::_ADOther, b::ADChebfun) = _adchebfun_power2(f, b)
power(f::AbstractArray{<:ADChebfun}, b) = _adchebfun_vectorizeOp(f, b, power)

function _adchebfun_power2(f, b)
    if f isa ADChebfun && b isa ADChebfun
        # ADCHEBFUN.^ADCHEBFUN
        f = copy(f)
        # Linearity information
        f.linearity = _adchebfun_and(_adchebfun_and(_adchebfun_and(iszero(f.jacobian),
            iszero(b.jacobian)), f.linearity), b.linearity)
        # Temporarily store the function value to be returned
        tmp = _adchebfun_power(f.func, b.func)
        # Derivative information
        F = _ADX(f.func)
        B = _ADX(b.func)
        f.jacobian = _adchebfun_plus(
            _adchebfun_mtimes(_adchebfun_mult(B * F^(B - 1), f.domain), f.jacobian),
            _adchebfun_mtimes(_adchebfun_mult(_ADX(tmp) * log(F), f.domain), b.jacobian))
        # Assign the function value
        f.func = tmp
    elseif f isa ADChebfun
        # ADCHEBFUN.^SCALAR or ADCHEBFUN.^CHEBFUN
        if _adchebfun_isnumeric(b)
            if b == 1
                # Nothing to do!
                return f
            elseif b == 0
                f = copy(f)
                f.func = _adchebfun_power(f.func, 0)
                f.jacobian = _adchebfun_mtimes(0, f.jacobian)
                f.linearity = true
                return f
            end
        end
        f = copy(f)
        # Linearity information
        f.linearity = iszero(f.jacobian)
        # Update derivative of function value
        f.jacobian = _adchebfun_mtimes(
            _adchebfun_mult(_ADX(b) * _ADX(_adchebfun_power(f.func, _adchebfun_minus(b, 1))),
                            f.domain), f.jacobian)
        f.func = _adchebfun_power(f.func, b)
    else
        # SCALAR.^ADCHEBFUN or CHEBFUN.^ADCHEBFUN
        b = copy(b)
        b.linearity = iszero(b.jacobian)
        b.func = _adchebfun_power(f, b.func)
        b.jacobian = _adchebfun_mtimes(_adchebfun_mult(_ADX(b.func) * log(_ADX(f)), b.domain),
                                       b.jacobian)
        # Swap variables to get output of method
        f = b
    end
    # Check whether new breakpoints have to be introduced.
    return _adchebfun_updateDomain(f)
end

"""
    mtimes(f, g)  /  f * g

Port of adchebfun/mtimes: multiplication of an ADCHEBFUN by a scalar
(otherwise an error is thrown; use `f .* g`).
"""
function _adchebfun_mtimes2(f, g)
    # If either input is numeric, call times. Otherwise, throw an error.
    if _adchebfun_isnumeric(f) || _adchebfun_isnumeric(g)
        return times(f, g)
    else
        cheb_error("CHEBFUN:ADCHEBFUN:mtimes:dims",
                   "Matrix dimensions must agree. Use f.*g to multiply two ADCHEBFUN or CHEBFUN objects.")
    end
end
mtimes(f::ADChebfun, g::ADChebfun) = _adchebfun_mtimes2(f, g)
mtimes(f::ADChebfun, g::_ADOther) = _adchebfun_mtimes2(f, g)
mtimes(f::_ADOther, g::ADChebfun) = _adchebfun_mtimes2(f, g)

"""
    mrdivide(f, g)  /  f / g

Port of adchebfun/mrdivide: division of an ADCHEBFUN by a scalar
(otherwise an error is thrown; use `f ./ g`).
"""
function _adchebfun_mrdivide2(f, g)
    # If second input is numeric, call rdivide. Otherwise, throw an error.
    if _adchebfun_isnumeric(g)
        return rdivide(f, g)
    else
        cheb_error("CHEBFUN:ADCHEBFUN:mrdivide:dims",
                   "Matrix dimensions must agree. Use f./g to divide ADCHEBFUN objects.")
    end
end
mrdivide(f::ADChebfun, g::ADChebfun) = _adchebfun_mrdivide2(f, g)
mrdivide(f::ADChebfun, g::_ADOther) = _adchebfun_mrdivide2(f, g)
mrdivide(f::_ADOther, g::ADChebfun) = _adchebfun_mrdivide2(f, g)

# Julia operators with MATLAB meaning.
Base.:+(f::ADChebfun, g::ADChebfun) = plus(f, g)
Base.:+(f::ADChebfun, g::_ADOther) = plus(f, g)
Base.:+(f::_ADOther, g::ADChebfun) = plus(f, g)
Base.:-(f::ADChebfun, g::ADChebfun) = minus(f, g)
Base.:-(f::ADChebfun, g::_ADOther) = minus(f, g)
Base.:-(f::_ADOther, g::ADChebfun) = minus(f, g)
Base.:-(f::ADChebfun) = uminus(f)
Base.:+(f::ADChebfun) = f
Base.:*(f::ADChebfun, g::ADChebfun) = mtimes(f, g)
Base.:*(f::ADChebfun, g::_ADOther) = mtimes(f, g)
Base.:*(f::_ADOther, g::ADChebfun) = mtimes(f, g)
Base.:/(f::ADChebfun, g::ADChebfun) = mrdivide(f, g)
Base.:/(f::ADChebfun, g::_ADOther) = mrdivide(f, g)
Base.:/(f::_ADOther, g::ADChebfun) = mrdivide(f, g)

# -------------------------------------------------------- private methods --
"""
    _adchebfun_updateDomain(f)

Port of the private method adchebfun/updateDomain: various ADCHEBFUN methods
can introduce new breakpoints in the CHEBFUN part; update the domain of `f`
and of its derivative to agree.
"""
function _adchebfun_updateDomain(f::ADChebfun)
    f = copy(f)
    # If the func part is a CHEBFUN
    if f.func isa ChebFun || f.func isa Quasimatrix
        f.domain = _adchebfun_union(f.domain, _adchebfun_dom(f.func))
    end
    jac = f.jacobian
    f.domain = _adchebfun_union(f.domain, _adchebfun_dom(jac.domain))
    jac = copy(jac)
    jac.domain = f.domain
    f.jacobian = jac
    return f
end

"""
    _adchebfun_vectorizeOp(f, g, op)

Port of the private method adchebfun/vectorizeOp: apply the binary `op`
elementwise to ADCHEBFUN arrays.
"""
function _adchebfun_vectorizeOp(f, g, op)
    # Ensure f, g, and out are ADCHEBFUNS:
    if f isa ADChebfun || f isa AbstractArray{<:ADChebfun}
        d = _adchebfun_elem(f, 1).domain
        if !(g isa ADChebfun || g isa AbstractArray{<:ADChebfun})
            g = adchebfun(g, d)
        end
    else
        f = adchebfun(f, _adchebfun_elem(g, 1).domain)
    end
    nf = numel(f)
    ng = numel(g)
    # Vectorize the operator:
    if ng == nf
        out = [op(_adchebfun_elem(f, k), _adchebfun_elem(g, k)) for k in 1:ng]
        return f isa AbstractArray ? reshape(out, size(f)) : reshape(out, size(g))
    elseif ng == 1
        return map(fk -> op(fk, _adchebfun_elem(g, 1)), f)
    elseif nf == 1
        return map(gk -> op(_adchebfun_elem(f, 1), gk), g)
    else
        cheb_error("CHEBFUN:ADCHEBFUN:vectorizeOp:dimagree", "Matrix dimensions must agree.")
    end
end
