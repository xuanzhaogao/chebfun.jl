# Arithmetic of SINGFUN objects.  Ports of @singfun/plus.m, minus.m,
# times.m, mtimes.m, rdivide.m, ldivide.m, mrdivide.m, mldivide.m, power.m,
# uminus.m, uplus.m.
#
# SINGFUN is the superior class with respect to SMOOTHFUNs (MATLAB
# InferiorClasses), so the mixed SINGFUN/SMOOTHFUN/double methods live here.
# They are defined for SmoothFun and, to avoid method ambiguities with
# untyped methods of the techs, also explicitly for the abstract and concrete
# tech types (ChebTech, ChebTech1, ChebTech2, TrigTech).

const _SF_OTHERS = (:SmoothFun, :ChebTech, :ChebTech1, :ChebTech2, :TrigTech, :Number)

# ------------------------------------------------------------------ plus -----
"""
    plus(f, g)

Port of @singfun/plus.m: sum of SINGFUN, SMOOTHFUN and double objects.
Returns a SMOOTHFUN if the result has no singular factors.
"""
function _singfun_plus(f, g)
    # Check for emptiness:
    if isempty(f) || isempty(g)
        return singfun()
    end

    # Cast doubles to SINGFUNs:
    if f isa Number
        # Remove trivial zero case:
        if f == 0
            return g
        end
        f = make(typeof(g.smoothPart), f)
        f = singfun_smoothFun2SingFun(f)
    elseif g isa Number
        if g == 0
            return f
        end
        g = make(typeof(f.smoothPart), g)
        g = singfun_smoothFun2SingFun(g)
    end

    # Cast SMOOTHFUNs to SINGFUNs:
    if f isa SmoothFun
        f = singfun_smoothFun2SingFun(f)
    elseif g isa SmoothFun
        g = singfun_smoothFun2SingFun(g)
    end

    # Exponents and tolerances:
    fExps = f.exponents
    gExps = g.exponents
    tolExps = chebfunpref().blowupPrefs.exponentTol
    tolSmth = 1e3 * eps()

    if all(abs.(fExps .- gExps) .< tolExps)
        # The exponents are the same:
        s = copy(f)
        s.smoothPart = plus(f.smoothPart, g.smoothPart)
        # Check for zero smooth part:
        if _sf_scalar(normest(s.smoothPart)) < tolSmth
            s = singfun_zeroSingFun()
        end

    elseif all(abs.(mround(fExps .- gExps) .- (fExps .- gExps)) .< tolExps)
        # The exponents differ by integers: factor out the common part.
        factorF = x -> 1 + 0 * x
        factorG = x -> 1 + 0 * x
        newExps = zeros(2)
        for side in 1:2
            pair = [fExps[side], gExps[side]]
            k = msortperm(pair)
            e = pair[k]
            newExps[side] = e[1]
            de = e[2] - e[1]
            if side == 1
                newFactor = x -> fdpow(1 + x, de)
            else
                newFactor = x -> fdpow(1 - x, de)
            end
            if k[1] == 1
                oldG = factorG
                factorG = x -> oldG(x) * newFactor(x)
            else
                oldF = factorF
                factorF = x -> oldF(x) * newFactor(x)
            end
        end
        s = copy(f)
        s.smoothPart = plus(times(f.smoothPart, make(typeof(f.smoothPart), factorF)),
                            times(g.smoothPart, make(typeof(g.smoothPart), factorG)))
        s.exponents = newExps
        if _sf_scalar(normest(s.smoothPart)) < tolSmth
            s = singfun_zeroSingFun()
        end

    else
        # Non-integer difference in the exponents.
        if iszero(f)
            return g
        elseif iszero(g)
            return f
        end
        cheb_warn("CHEBFUN:SINGFUN:plus:exponentDiff",
                  "Non-integer difference in the exponents of the two SINGFUN objects: The result may not be accurate.")
        ff = f
        gg = g
        op = VecOp(x -> feval(ff, x) .+ feval(gg, x))
        vScale = _sf_scalar(get(f, :vscale)) + _sf_scalar(get(g, :vscale))
        exps = mmin(fExps, gExps)
        data = MStruct(exponents = exps, vscale = vScale)
        s = singfun(op, data, nothing)
    end

    # Return a SMOOTHFUN if the result is smooth:
    if issmooth(s)
        s = s.smoothPart
    end
    return s
end

plus(f::SingFun, g::SingFun) = _singfun_plus(f, g)
+(f::SingFun, g::SingFun) = _singfun_plus(f, g)
for T in _SF_OTHERS
    @eval plus(f::SingFun, g::$T) = _singfun_plus(f, g)
    @eval plus(f::$T, g::SingFun) = _singfun_plus(f, g)
    @eval +(f::SingFun, g::$T) = _singfun_plus(f, g)
    @eval +(f::$T, g::SingFun) = _singfun_plus(f, g)
end

# ----------------------------------------------------------------- minus -----
"""Port of @singfun/minus.m: `plus(f, -g)`."""
minus(f::SingFun, g::SingFun) = plus(f, uminus(g))
-(f::SingFun, g::SingFun) = minus(f, g)
for T in _SF_OTHERS
    @eval minus(f::SingFun, g::$T) = plus(f, -g)
    @eval minus(f::$T, g::SingFun) = plus(f, uminus(g))
    @eval -(f::SingFun, g::$T) = minus(f, g)
    @eval -(f::$T, g::SingFun) = minus(f, g)
end

# ---------------------------------------------------------- uminus/uplus -----
"""Port of @singfun/uminus.m."""
function uminus(f::SingFun)
    f = copy(f)
    f.smoothPart = uminus(f.smoothPart)
    return f
end
-(f::SingFun) = uminus(f)

"""Port of @singfun/uplus.m."""
uplus(f::SingFun) = f
+(f::SingFun) = f

# ----------------------------------------------------------------- times -----
"""
    times(f, g)

Port of @singfun/times.m: pointwise product of SINGFUN, SMOOTHFUN and double
objects.  Returns a SMOOTHFUN if the result has no singular factors.
"""
function _singfun_times(f, g)
    # Check for emptiness:
    if isempty(f) || isempty(g)
        return singfun()
    end

    if f isa Number || f isa SmoothFun
        # DOUBLE or SMOOTHFUN .* SINGFUN:
        h = copy(g)
        h.smoothPart = times(f, g.smoothPart)
    elseif g isa Number || g isa SmoothFun
        # SINGFUN .* DOUBLE or SMOOTHFUN:
        h = copy(f)
        h.smoothPart = times(g, f.smoothPart)
    else
        # SINGFUN .* SINGFUN: multiply the smooth parts, add the exponents.
        h = singfun()
        h.smoothPart = times(f.smoothPart, g.smoothPart)
        h.exponents = f.exponents .+ g.exponents
    end

    # Cancel and simplify the exponents:
    h = cancelExponents(h)
    h = simplify(h)

    # Return a SMOOTHFUN if the result is smooth:
    if issmooth(h)
        h = h.smoothPart
    end
    return h
end

times(f::SingFun, g::SingFun) = _singfun_times(f, g)
for T in _SF_OTHERS
    @eval times(f::SingFun, g::$T) = _singfun_times(f, g)
    @eval times(f::$T, g::SingFun) = _singfun_times(f, g)
end

# ---------------------------------------------------------------- mtimes -----
"""
    mtimes(f::SingFun, c::Number)

Port of @singfun/mtimes.m: multiplication by a scalar (`f * c`, `c * f`).
(MATLAB returns `[]` for an empty input; here an empty SINGFUN.)
"""
function mtimes(f::SingFun, c::Number)
    if isempty(f)
        return singfun()
    end
    f = copy(f)
    f.smoothPart = f.smoothPart * c
    return f
end
mtimes(c::Number, f::SingFun) = mtimes(f, c)
function mtimes(f::SingFun, c::AbstractArray{<:Number})
    if isempty(f) || isempty(c)
        return singfun()
    elseif numel(c) > 1
        cheb_error("CHEBFUN:SINGFUN:mtimes:size", "Inner matrix dimensions must agree.")
    end
    return mtimes(f, c[1])
end
mtimes(c::AbstractArray{<:Number}, f::SingFun) = mtimes(f, c)
mtimes(f::SingFun, c::SingFun) =
    cheb_error("CHEBFUN:SINGFUN:mtimes:singfunMtimesSingfun", "Use .* to multiply SINGFUN objects.")
mtimes(f::SingFun, c::OneFun) =
    cheb_error("CHEBFUN:SINGFUN:mtimes:singfunMtimesUnknown",
               "mtimes does not know how to multiply a SINGFUN and a $(typeof(c)).")
for T in (:SmoothFun, :ChebTech, :ChebTech1, :ChebTech2, :TrigTech)
    @eval mtimes(c::$T, f::SingFun) = mtimes(f, c)
end
*(f::SingFun, c::Number) = mtimes(f, c)
*(c::Number, f::SingFun) = mtimes(f, c)
*(f::SingFun, g::SingFun) = mtimes(f, g)
for T in (:SmoothFun, :ChebTech, :ChebTech1, :ChebTech2, :TrigTech)
    @eval *(f::SingFun, g::$T) = mtimes(f, g)
    @eval *(f::$T, g::SingFun) = mtimes(f, g)
end

# --------------------------------------------------------------- rdivide -----
"""
    rdivide(f, g)

Port of @singfun/rdivide.m: pointwise division of SINGFUN, SMOOTHFUN and
double objects.  Returns a SMOOTHFUN if the result has no singular factors.
"""
function _singfun_rdivide(f, g)
    # Check for emptiness:
    if isempty(f) || isempty(g)
        return singfun()
    end

    # Division by a DOUBLE or a SMOOTHFUN:
    if g isa Number || g isa SmoothFun
        s = copy(f)
        s.smoothPart = times(g isa Number ? 1 / g : rdivide(1, g), f.smoothPart)
        if issmooth(s)
            s = s.smoothPart
        end
        return s
    end

    # Cast a DOUBLE or a SMOOTHFUN numerator to a SINGFUN:
    if f isa Number
        f = make(typeof(g.smoothPart), f)
        f = singfun_smoothFun2SingFun(f)
    end
    if f isa SmoothFun
        f = singfun_smoothFun2SingFun(f)
    end

    # Extract the boundary roots of the denominator:
    g = extractBoundaryRoots(g)[1]
    boundaryValues = [_sf_scalar(get(g.smoothPart, :lval)), _sf_scalar(get(g.smoothPart, :rval))]
    tol = 1e2 * _sf_scalar(get(g, :vscale)) * eps()

    if all(abs.(boundaryValues) .> tol)
        # The smooth part of the denominator has no roots at the endpoints:
        # divide the smooth parts and subtract the exponents.
        pref = MStruct(extrapolate = true)
        fs = f.smoothPart
        gs = g.smoothPart
        h = singfun_constructSmoothPart(VecOp(x -> feval_mat(fs, x) ./ feval_mat(gs, x)),
                                        nothing, pref)
        data = MStruct(exponents = f.exponents .- g.exponents)
        s = singfun(h, data)
    else
        # Construct the quotient directly, detecting its exponents:
        ff = f
        gg = g
        s = singfun(VecOp(x -> feval(ff, x) ./ feval(gg, x)))
    end

    # Cancel and simplify the exponents:
    s = cancelExponents(s)
    s = simplify(s)

    # Return a SMOOTHFUN if the result is smooth:
    if issmooth(s)
        s = s.smoothPart
    end
    return s
end

rdivide(f::SingFun, g::SingFun) = _singfun_rdivide(f, g)
"""Port of @singfun/ldivide.m: `rdivide(g, f)`."""
ldivide(f::SingFun, g::SingFun) = _singfun_rdivide(g, f)
"""Port of @singfun/mrdivide.m: `rdivide(A, B)`."""
mrdivide(f::SingFun, g::SingFun) = rdivide(f, g)
"""Port of @singfun/mldivide.m: `ldivide(A, B)`."""
mldivide(f::SingFun, g::SingFun) = ldivide(f, g)
/(f::SingFun, g::SingFun) = mrdivide(f, g)
\(f::SingFun, g::SingFun) = mldivide(f, g)
for T in _SF_OTHERS
    @eval rdivide(f::SingFun, g::$T) = _singfun_rdivide(f, g)
    @eval rdivide(f::$T, g::SingFun) = _singfun_rdivide(f, g)
    @eval ldivide(f::SingFun, g::$T) = _singfun_rdivide(g, f)
    @eval ldivide(f::$T, g::SingFun) = _singfun_rdivide(g, f)
    @eval mrdivide(f::SingFun, g::$T) = rdivide(f, g)
    @eval mrdivide(f::$T, g::SingFun) = rdivide(f, g)
    @eval mldivide(f::SingFun, g::$T) = ldivide(f, g)
    @eval mldivide(f::$T, g::SingFun) = ldivide(f, g)
    @eval /(f::SingFun, g::$T) = mrdivide(f, g)
    @eval /(f::$T, g::SingFun) = mrdivide(f, g)
    @eval \(f::SingFun, g::$T) = mldivide(f, g)
    @eval \(f::$T, g::SingFun) = mldivide(f, g)
end

# ----------------------------------------------------------------- power -----
"""
    power(f::SingFun, b::Number)

Port of @singfun/power.m: `f.^b`.  Boundary roots of the smooth part are
first extracted, so that the exponents carry the singular behaviour.
"""
function power(f::SingFun, b::Number)
    # Extract the boundary roots:
    f = extractBoundaryRoots(f)[1]
    f = copy(f)
    # Exponents of the result:
    f.exponents = b .* f.exponents
    # Power of the smooth part:
    f.smoothPart = power(f.smoothPart, b)
    # Simplify the exponents:
    return simplifyExponents(f)
end
