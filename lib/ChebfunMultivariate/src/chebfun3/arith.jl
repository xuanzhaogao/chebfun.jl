# Arithmetic and elementary functions of @chebfun3: plus.m, minus.m,
# uminus.m, uplus.m, times.m, mtimes.m, rdivide.m, mrdivide.m, ldivide.m,
# mldivide.m, power.m, compose.m, abs.m, sqrt.m, log.m, exp.m, sin.m, cos.m,
# tan.m, tand.m, tanh.m, sinh.m, cosh.m, real.m, imag.m, conj.m, complex.m.

# The MATLAB handle @(x,y,z) feval(f, x, y, z) (vectorised).
_c3fev(f::ChebFun3) = (x, y, z) -> feval(f, x, y, z)

# ----------------------------------------------------------------- plus -----
"""
    h = plus(f, g)      (f + g)

Port of @chebfun3/plus.m: the sum of two chebfun3 objects (or a chebfun3
and a number), computed by the constructor with a tolerance relative to the
condition number of the sum.
"""
function plus(f::ChebFun3, g::ChebFun3)
    if isempty(g) || isempty(f)               # CHEBFUN3 + []
        return ChebFun3()
    end
    if !domainCheck(f, g)
        cheb_error("CHEBFUN:CHEBFUN3:plus:domain", "Inconsistent domains.")
    end
    if iszero(f)
        return g
    elseif iszero(g)
        return f
    end
    m = 51 # size of sampling grid
    if (!isPeriodicTech(f) && !isPeriodicTech(g)) || (isPeriodicTech(f) && isPeriodicTech(g))
        hVals = sample(f, m, m, m) .+ sample(g, m, m, m)
    else
        xxf, yyf, zzf = chebpts3(m, m, m, f.domain)
        xxg, yyg, zzg = chebpts3(m, m, m, g.domain)
        hVals = feval(f, xxf, yyf, zzf) .+ feval(g, xxg, yyg, zzg)
    end
    hVscale = mmaximum(vec(abs.(hVals)))
    vscaleFG = [vscale(f), vscale(g)]
    kappa = sum(vscaleFG) / hVscale
    pref = chebfunpref()
    prefStruct = pref.cheb3Prefs
    eps_ = prefStruct.chebfun3eps
    tol = eps_ * kappa
    ff = f; gg = g
    return chebfun3(VecOp((x, y, z) -> feval(ff, x, y, z) .+ feval(gg, x, y, z)),
                    f.domain, "eps", tol)
end
function plus(f::ChebFun3, g::Number)          # CHEBFUN3 + DOUBLE
    isempty(f) && return ChebFun3()
    g = chebfun3(g, f.domain)
    return plus(f, g)
end
function plus(f::ChebFun3, g::AbstractArray{<:Number})
    (isempty(g) || isempty(f)) && return ChebFun3()
    length(g) == 1 && return plus(f, first(g))
    return plus(f, chebfun3(g, f.domain))
end
plus(g::Union{Number,AbstractArray{<:Number}}, f::ChebFun3) = plus(f, g)
plus(f::ChebFun3, g) = cheb_error("CHEBFUN:CHEBFUN3:plus:unknown",
    "Undefined function 'plus' for input arguments of type chebfun3 and $(typeof(g)).")

"""
    minus(f, g)    (f - g)

Port of @chebfun3/minus.m: `plus(f, uminus(g))`.
"""
minus(f::ChebFun3, g::ChebFun3) = plus(f, uminus(g))
minus(f::ChebFun3, g::Union{Number,AbstractArray{<:Number}}) = plus(f, -g)
minus(f::Union{Number,AbstractArray{<:Number}}, g::ChebFun3) = plus(f, uminus(g))

"""
    uminus(f::ChebFun3)    (-f)

Port of @chebfun3/uminus.m.
"""
function uminus(F::ChebFun3)
    isempty(F) && return F
    F = copy(F)
    F.core = -F.core
    return F
end

"""Port of @chebfun3/uplus.m."""
uplus(f::ChebFun3) = f

# ---------------------------------------------------------------- times -----
"""
    h = times(f, g)    (f .* g)

Port of @chebfun3/times.m: pointwise product of chebfun3 objects, of a
chebfun3 and a number, or of a chebfun3 and a chebfun3v.
"""
function times(f::ChebFun3, g::ChebFun3)
    if domainCheck(f, g)
        ff = f; gg = g
        return chebfun3(VecOp((x, y, z) -> feval(ff, x, y, z) .* feval(gg, x, y, z)), f.domain)
    end
    cheb_error("CHEBFUN:CHEBFUN3:times:domain", "Inconsistent domains")
end
times(f::ChebFun3, g::Union{Number,AbstractArray{<:Number}}) = mtimes(f, g)
times(g::Union{Number,AbstractArray{<:Number}}, f::ChebFun3) = times(f, g)
function times(f::ChebFun3, g::ChebFun3v)
    h = copy(g)
    h.components = [times(f, gc) for gc in g.components]
    return h
end
times(f::ChebFun3, g) = cheb_error("CHEBFUN:CHEBFUN3:times:unknown",
    "Undefined function 'mtimes' for input arguments of type chebfun3 and $(typeof(g)).")

"""
    h = mtimes(f, g)    (f * g)

Port of @chebfun3/mtimes.m: `f * c` for a number `c` scales the core;
`f * g` with a ChebFun `g` is the mode-1 contraction (a chebfun2); `f * g`
with a chebfun2 `g` is the mode-1 contraction (a chebfun3); with a chebfun3v
it is the componentwise product.
"""
function mtimes(f::ChebFun3, g::Union{Number,AbstractArray{<:Number}})
    if length(g) == 1
        g = first(g)
        if g == 0 # This makes factor quasimatrices also zero.
            return chebfun3(VecOp((x, y, z) -> zeros(size(x))), f.domain)
        end
        h = copy(f)
        h.core = h.core .* g
        return h
    end
    cheb_error("CHEBFUN:CHEBFUN3:mtimes:size", "Sizes are inconsistent.")
end
mtimes(c::Union{Number,AbstractArray{<:Number}}, f::ChebFun3) = mtimes(f, c)
function mtimes(f::ChebFun3, g::ChebFun)       # CHEBFUN3 * CHEBFUN: Mode-1 only for now.
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    X = innerProduct(fCols, g)
    temp = _c3squeeze(txm(ChebFun3, fCore, permutedims(_c3mat(X)), 1))
    F = svd(temp)
    U, S, V = F.U, F.S, F.V
    h = chebfun2()
    h.rows = mtimes(fRows, U)
    h.cols = mtimes(fTubes, V)
    h.pivotValues = 1 ./ S
    h.domain = f.domain[3:6]
    return h
end
function mtimes(f::ChebFun3, g::ChebFun3v)     # CHEBFUN3 * CHEBFUN3V
    h = copy(g)
    h.components = [times(f, gc) for gc in g.components]
    return h
end
mtimes(f::ChebFun3, g::ChebFun3) = cheb_error("CHEBFUN:CHEBFUN3:mtimes",
    "CHEBFUN3 does not support this operation.")
function mtimes(f::ChebFun3, g)
    if _c3isa(g, :ChebFun2)                    # CHEBFUN3 * CHEBFUN2: Mode 1 only.
        fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
        gRows = g.rows   # rows correspond to the 1st variable of g.
        gCols = g.cols   # cols correspond to the 2nd variable of g.
        gPivots = diagm(1 ./ _c3vec(g.pivotValues))
        X = innerProduct(fCols, gRows)
        temp = _c3squeeze(txm(ChebFun3, fCore, permutedims(_c3mat(X)), 1))
        h = ChebFun3()
        h.cols = gCols   # 1st variable of g sits in place of 1st variable of h.
        h.rows = fRows   # 2nd variable of h is the 2nd variable of f.
        h.tubes = fTubes # 3rd variable of h is 3rd variable of f.
        h.core = txm(ChebFun3, temp, gPivots, 1)
        h.domain = [g.domain[3:4]; f.domain[3:6]]
        return h
    end
    cheb_error("CHEBFUN:CHEBFUN3:mtimes:unknown",
               "Undefined function 'mtimes' for input arguments of type chebfun3 and $(typeof(g)).")
end

# -------------------------------------------------------------- rdivide -----
"""
    h = rdivide(f, g)    (f ./ g)

Port of @chebfun3/rdivide.m.
"""
function rdivide(f::ChebFun3, g::ChebFun3)
    (isempty(f) || isempty(g)) && return ChebFun3()
    if !domainCheck(f, g)
        cheb_error("CHEBFUN:CHEBFUN3:rdivide:domains", "Domains inconsistent.")
    end
    ff = f; gg = g
    return chebfun3(VecOp((x, y, z) -> feval(ff, x, y, z) ./ feval(gg, x, y, z)), f.domain)
end
function rdivide(f::ChebFun3, g::Number)       # CHEBFUN3 ./ double
    isempty(f) && return ChebFun3()
    if g == 0
        cheb_error("CHEBFUN:CHEBFUN3:rdivide:divByZero", "Division by zero or near zero.")
    end
    return times(f, 1 / g)
end
function rdivide(f::Number, g::ChebFun3)       # double ./ CHEBFUN3
    isempty(g) && return ChebFun3()
    ss, zeroVal, _ = _chebfun3_singleSignTest(g)
    if ss && !zeroVal
        gg = g; c = f
        return chebfun3(VecOp((x, y, z) -> c ./ feval(gg, x, y, z)), g.domain)
    end
    cheb_error("CHEBFUN:CHEBFUN3:rdivide:zero", "Attempting to invert a CHEBFUN3 with a root.")
end
rdivide(f::ChebFun3, g) = cheb_error("CHEBFUN:CHEBFUN3:rdivide:badInputs", "Unrecognised operation.")

"""
    mrdivide(f::ChebFun3, c)    (f / c)

Port of @chebfun3/mrdivide.m: division by a scalar.
"""
function mrdivide(f::ChebFun3, g::Number)
    isempty(f) && return f
    if g == 0
        cheb_error("CHEBFUN:CHEBFUN3:mrdivide:divisionByZero", "Division by zero.")
    end
    f = copy(f)
    f.core = f.core ./ g
    return f
end
mrdivide(f::ChebFun3, g) = cheb_error("CHEBFUN:CHEBFUN3:mrdivide:mrdivide",
                                      "Not supported. Did you mean ./ ?")

"""Port of @chebfun3/ldivide.m: `ldivide(f, g) = rdivide(g, f)`."""
ldivide(f::ChebFun3, g::Union{ChebFun3,Number}) = rdivide(g, f)
ldivide(f::Number, g::ChebFun3) = rdivide(g, f)

"""
    mldivide(c, f::ChebFun3)    (c \\ f)

Port of @chebfun3/mldivide.m: division by a scalar.
"""
function mldivide(f, g::ChebFun3)
    isempty(g) && return g
    if !(f isa Number)
        cheb_error("CHEBFUN:CHEBFUN3:mldivide:nonScalar", "Division must be by a scalar.")
    end
    return ldivide(f, g)
end
function mldivide(f::ChebFun3, g)
    isempty(f) && return f
    cheb_error("CHEBFUN:CHEBFUN3:mldivide:nonScalar", "Division must be by a scalar.")
end

# ---------------------------------------------------------------- power -----
"""
    f .^ n    (power(f, n))

Port of @chebfun3/power.m: pointwise power of chebfun3 objects and/or
scalars.
"""
function power(f::ChebFun3, n::Number)          # CHEBFUN3 .^ DOUBLE
    isempty(f) && return ChebFun3()
    if mround(n) != n
        if isreal(f)
            ss, _, _ = _chebfun3_singleSignTest(f)
            if !ss
                cheb_error("CHEBFUN:CHEBFUN3:power:fractional",
                           "Sign change detected. Unable to represent the result.")
            end
        end
    end
    ff = f; nn = n
    return chebfun3(VecOp((x, y, z) -> mpower(feval(ff, x, y, z), nn)), f.domain)
end
function power(f::Number, n::ChebFun3)          # DOUBLE .^ CHEBFUN3
    isempty(n) && return ChebFun3()
    c = f; nn = n
    return chebfun3(VecOp((x, y, z) -> mpower.(c, feval(nn, x, y, z))), n.domain)
end
function power(f::ChebFun3, n::ChebFun3)        # CHEBFUN3 .^ CHEBFUN3
    (isempty(f) || isempty(n)) && return ChebFun3()
    if !domainCheck(f, n)
        cheb_error("CHEBFUN:CHEBFUN3:power:domain", "Domains must be the same.")
    end
    ff = f; nn = n
    return chebfun3(VecOp((x, y, z) -> mpower.(feval(ff, x, y, z), feval(nn, x, y, z))), f.domain)
end
power(f::ChebFun3, n) = cheb_error("CHEBFUN:CHEBFUN3:power:inputs",
    "Inputs must be either CHEBFUN3 objects or scalars.")

# -------------------------------------------------------------- compose -----
_subsref_iscomposable(::ChebFun3) = true

"""
    compose(f::ChebFun3, op)
    compose(f::ChebFun3, op, g)
    compose(f::ChebFun3, G::ChebFun)   (G with 1, 2 or 3 columns)

Port of @chebfun3/compose.m: `op(f)` for a scalar function `op` (evaluated
pointwise), `op(f, g)` for a function of two variables, or `G(f)` for a
ChebFun `G` (a chebfun3, or a chebfun3v if `G` has 2 or 3 columns); `G` may
also be a chebfun2 or chebfun2v, giving `G(real(f), imag(f))`.
"""
function compose(f::ChebFun3, op::ChebFun)
    if !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN3:COMPOSE:Complex",
                   "Composition of a CHEBFUN and a complex CHEBFUN3 is not defined.")
    end
    if length(op.domain) > 2
        cheb_warn("CHEBFUN:CHEBFUN3:compose:pieces",
                  "The composition of a CHEBFUN with several pieces and a CHEBFUN3\n" *
                  "might be inaccurate.")
    end
    vals = minandmax3est(f)          # Estimate of image(f).
    tol = 100 * chebfun3eps() * max(vscale(f), _c3maxscalar(vscale(op))) * norm(f.domain, Inf)
    if !isSubset(vals, op.domain, tol)
        cheb_error("CHEBFUN:CHEBFUN3:COMPOSE:DomainMismatch",
                   "OP(F) is not defined, since image(F) is not contained in domain(OP).")
    end
    nColumns = numColumns(op)
    if nColumns <= 3
        pref = chebfunpref()
        if isPeriodicTech(f)
            pref.tech = _c3tech(f.rows[:, 1])
        end
        F = nothing
        for jj in 1:nColumns
            opcolumn = op[:, jj]
            ff = f
            Fj = chebfun3(VecOp((x, y, z) -> _c3feval_shape(opcolumn, feval(ff, x, y, z))),
                          f.domain, pref)
            F = jj == 1 ? Fj : vcat(F, Fj)
        end
        return F
    end
    cheb_error("CHEBFUN:CHEBFUN3:COMPOSE:Columns",
               "The CHEBFUN object must have 1, 2, or 3 columns.")
end
function compose(f::ChebFun3, op, g = nothing)
    if _c3isa(op, :ChebFun2) || _c3isa(op, :ChebFun2v)
        F = vcat(real(f), imag(f))
        return compose(F, op)
    end
    if g === nothing
        pref = chebfunpref()
        if isPeriodicTech(f)
            pref.tech = _c3tech(f.rows[:, 1])
        end
        ff = f; o = op
        return chebfun3(VecOp((x, y, z) -> applyelem(o, feval(ff, x, y, z))), f.domain, pref)
    end
    if g isa Number               # promote
        g = chebfun3(g, f.domain)
    end
    ff = f; gg = g; o = op
    return chebfun3(VecOp((x, y, z) -> applyelem(o, feval(ff, x, y, z), feval(gg, x, y, z))),
                    f.domain)
end
function compose(f::Number, op, g::ChebFun3)
    return compose(chebfun3(f, g.domain), op, g)
end
# The CHEBFUN3 / CHEBFUN3V branches of @chebfun/compose.m: OP(F) for a chebfun F
# with three (real) columns, i.e., OP evaluated along the curve F.
"""
    compose(F::ChebFun, op::ChebFun3)     (op(F(:,1), F(:,2), F(:,3)))
    compose(F::ChebFun, op::ChebFun3v)

The CHEBFUN3 and CHEBFUN3V branches of @chebfun/compose.m: compose a chebfun
`F` with three real columns (a curve) with a chebfun3 (a ChebFun) or a
chebfun3v (a ChebFun with one column per component).
"""
function compose(f::AbstractChebfun, op::ChebFun3)
    if size(f, 2) == 3
        # Extract the columns of f:
        x = extractColumns(f, 1)
        y = extractColumns(f, 2)
        z = extractColumns(f, 3)
        # Make sure all components are real-valued.
        if !isreal(x) || !isreal(y) || !isreal(z)
            cheb_error("CHEBFUN:CHEBFUN:compose:complex3",
                       "CHEBFUN3(F) is defined for a chebfun F with three real columns.")
        end
        o = op
        h = VecOp(t -> feval(o, feval(x, t), feval(y, t), feval(z, t)))
        if isPeriodicTech(x) && isPeriodicTech(y) && isPeriodicTech(z)
            # OP(f) should be periodic if f is:
            return chebfun(h, x.domain, "trig")
        else
            return chebfun(h, x.domain)
        end
    end
    cheb_error("CHEBFUN:CHEBFUN:compose:Cheb3ofCheb",
               "CHEBFUN3(F) is defined for a chebfun F with three columns.")
end
function compose(f::AbstractChebfun, op::ChebFun3v)
    if size(f, 2) == 3
        # Call compose for each component of OP.
        F = compose(f, op.components[1])
        for jj in 2:op.nComponents
            F = hcat(F, compose(f, op.components[jj]))
        end
        return F
    end
    cheb_error("CHEBFUN:CHEBFUN:compose:Cheb3VofCheb",
               "CHEBFUN3V(F) is defined for a chebfun F with three columns.")
end

_c3maxscalar(v::Number) = v
_c3maxscalar(v::AbstractArray) = mmaximum(vec(v))
# Evaluate a ChebFun at an array of values, keeping the shape.
function _c3feval_shape(F::ChebFun, V)
    V isa Number && return feval(F, V)
    return reshape(feval(F, vec(V)), size(V))
end

# ------------------------------------------------- elementary functions -----
"""
    abs(f::ChebFun3)

Port of @chebfun3/abs.m: absolute value (real `f` must not change sign).
"""
function Base.abs(f::ChebFun3)
    isempty(f) && return f
    if isreal(f)
        ss, _, ispos = _chebfun3_singleSignTest(f)   # TRUE if there is no sign change.
        if ss
            return ispos ? f : uminus(f)
        end
        cheb_error("CHEBFUN:CHEBFUN3:abs:notSmooth",
                   "Sign change detected. Unable to represent the result.")
    end
    return compose(f, abs)
end

"""
    sqrt(f::ChebFun3)

Port of @chebfun3/sqrt.m (real `f` must not change sign).
"""
function Base.sqrt(f::ChebFun3)
    isempty(f) && return f
    if isreal(f)
        ss, _, _ = _chebfun3_singleSignTest(f)
        if !ss
            cheb_error("CHEBFUN:CHEBFUN3:sqrt:notSmooth",
                       "Sign change detected. Unable to represent the result.")
        end
    end
    return compose(f, VecOp(msqrt))
end

"""
    log(f::ChebFun3)

Port of @chebfun3/log.m (real `f` must not change sign).
"""
function Base.log(f::ChebFun3)
    isempty(f) && return f
    if isreal(f)
        ss, _, _ = _chebfun3_singleSignTest(f)
        if !ss
            cheb_error("CHEBFUN:CHEBFUN3:log:notSmooth",
                       "Sign change detected. Unable to represent the result.")
        end
    end
    return compose(f, VecOp(mlog))
end

# exp, sin, cos, tan, tand, tanh, sinh, cosh: resample the composition.
for (fn, mf) in ((:exp, :mexp), (:sin, :(x -> sin.(x))), (:cos, :(x -> cos.(x))),
                 (:tan, :mtan), (:tand, :(x -> tand.(x))), (:tanh, :mtanh),
                 (:sinh, :msinh), (:cosh, :mcosh))
    @eval function Base.$fn(f::ChebFun3)
        isempty(f) && return f
        ff = f
        op = VecOp((x, y, z) -> ($mf)(feval(ff, x, y, z)))   # Resample.
        return chebfun3(op, f.domain)                        # Call constructor.
    end
end

"""Port of @chebfun3/real.m."""
Base.real(f::ChebFun3) = isempty(f) ? f : compose(f, real)
"""Port of @chebfun3/imag.m."""
Base.imag(f::ChebFun3) = isempty(f) ? f : compose(f, imag)
"""Port of @chebfun3/conj.m."""
Base.conj(f::ChebFun3) = isempty(f) ? f : compose(f, conj)

"""
    complex(f::ChebFun3, g::ChebFun3)

Port of @chebfun3/complex.m: `f + 1i*g` for real `f`, `g`.
"""
function Base.complex(f::ChebFun3, g::ChebFun3)
    if !isreal(f) || !isreal(g)
        cheb_error("CHEBFUN:CHEBFUN3:complex:notReal1", "Inputs must be real.")
    end
    return plus(f, mtimes(1im, g))
end

# ------------------------------------------------------ Julia operators -----
Base.:+(f::ChebFun3, g::Union{ChebFun3,Number}) = plus(f, g)
Base.:+(f::Number, g::ChebFun3) = plus(f, g)
Base.:+(f::ChebFun3) = uplus(f)
Base.:-(f::ChebFun3, g::Union{ChebFun3,Number}) = minus(f, g)
Base.:-(f::Number, g::ChebFun3) = minus(f, g)
Base.:-(f::ChebFun3) = uminus(f)
Base.:*(f::ChebFun3, g::Union{Number,ChebFun,ChebFun2,ChebFun3,ChebFun3v}) = mtimes(f, g)
Base.:*(f::Number, g::ChebFun3) = mtimes(f, g)
Base.:/(f::ChebFun3, g) = mrdivide(f, g)
Base.:\(f::Number, g::ChebFun3) = mldivide(f, g)
