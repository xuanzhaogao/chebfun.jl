# Port of @deltafun arithmetic:
#   plus.m, minus.m, uminus.m, uplus.m, times.m, mtimes.m, rdivide.m,
#   mrdivide.m, ldivide.m, abs.m, real.m, imag.m, conj.m
#
# DELTAFUN is superior to BNDFUN/UNBNDFUN in MATLAB, so all mixed
# DeltaFun/ClassicFun and DeltaFun/double operations live here.  Mixed methods
# are written for the concrete classicfun types (BndFun, UnbndFun) so that they
# are more specific than any generic `(f::BndFun, g)` method of the classicfun
# component (avoids method ambiguities).

const _DFClassic = (:BndFun, :UnbndFun)

# MATLAB `-g` for any operand.
_df_neg(g::_DFNum) = -g
_df_neg(g) = uminus(g)

# --------------------------------------------------------------------- plus --
"""
    plus(f, g)

Port of @deltafun/plus.m: `f + g` where at least one argument is a DeltaFun
and the other a DeltaFun, ClassicFun or number.  Returns a DeltaFun, or the
funPart (a ClassicFun) if no delta functions remain.
"""
function _deltafun_plus(f, g)
    # If one of the arguments is empty:
    if isempty(f) || isempty(g)
        # Return with an empty DELTAFUN:
        return DeltaFun()
    end

    # One of the arguments is necessarily a DELTAFUN object. Ensure it is f:
    if !(f isa DeltaFun)
        return _deltafun_plus(g, f)
    end

    # Cast g to a DELTAFUN if it is a double or a different kind of FUN:
    if g isa _DFNum
        g = deltafun(plus(mtimes(0, f.funPart), g))
    elseif g isa Fun
        g = deltafun(g)
    end

    # Add the funParts:
    funPart = plus(f.funPart, g.funPart)

    # Add the delta functions:
    deltaMag, deltaLoc = deltafun_mergeDeltas(f.deltaMag, f.deltaLoc,
                                              g.deltaMag, g.deltaLoc)

    # Assemble the output DELTAFUN:
    s = deltafun(funPart, MStruct(deltaMag = deltaMag, deltaLoc = deltaLoc))

    # Simplify:
    s isa DeltaFun && (s = simplifyDeltas(s))
    return s
end

"""Port of @deltafun/minus.m: `plus(f, -g)`."""
_deltafun_minus(f, g) = _deltafun_plus(f, _df_neg(g))

for (fn, impl) in ((:plus, :_deltafun_plus), (:minus, :_deltafun_minus))
    @eval begin
        $fn(f::DeltaFun, g::DeltaFun) = $impl(f, g)
        $fn(f::DeltaFun, g::_DFNum) = $impl(f, g)
        $fn(f::_DFNum, g::DeltaFun) = $impl(f, g)
    end
    for T in _DFClassic
        @eval begin
            $fn(f::DeltaFun, g::$T) = $impl(f, g)
            $fn(f::$T, g::DeltaFun) = $impl(f, g)
        end
    end
end

"""Port of @deltafun/uminus.m."""
function uminus(f::DeltaFun)
    f = copy(f)
    # Negate the FUNPART:
    f.funPart === nothing || (f.funPart = uminus(f.funPart))
    # Negate the impulses:
    f.deltaMag = -f.deltaMag
    return f
end

"""Port of @deltafun/uplus.m."""
uplus(f::DeltaFun) = f

# -------------------------------------------------------------------- times --
"""
    times(f, g)

Port of @deltafun/times.m: pointwise product `f .* g` where at least one
argument is a DeltaFun and the other a DeltaFun, ClassicFun or scalar.
Products of delta functions with smooth functions use
`<f*delta^(n), phi> = sum_j (-1)^(n-j) C(n,j) f^(n-j) delta^(j)`.
"""
function _deltafun_times(f, g)
    # Empty case:
    h = DeltaFun()
    (isempty(f) || isempty(g)) && return h

    # Make sure F is a DELTAFUN and copy the other input in g:
    if !(f isa DeltaFun)
        return _deltafun_times(g, f)
    end

    # Multiplication by a scalar
    if g isa Number
        h = copy(f)
        # Scale everything and return:
        h.funPart = mtimes(g, f.funPart)
        h.deltaMag = g * h.deltaMag
        return simplifyDeltas(h)
    end

    # Multiplication by a FUN:
    if g isa ClassicFun
        # Upgrade to a DELTAFUN:
        g = deltafun(g, nothing, nothing)
    end

    # Multiplication of two DELTAFUNs:
    if g isa DeltaFun
        funPart = times(f.funPart, g.funPart)

        if !isempty(f.deltaLoc) && !isempty(g.deltaLoc)
            if !isempty(deltafun_numIntersect(f.deltaLoc, g.deltaLoc)[1])
                cheb_error("CHEBFUN:DELTAFUN:times:times",
                           "Delta functions at same points can not be multiplied")
            end
        end

        deltaMag1 = isempty(f.deltaLoc) ? zeros(0, 0) :
                    _deltafun_funTimesDelta(g.funPart, f.deltaMag, f.deltaLoc)
        deltaMag2 = isempty(g.deltaLoc) ? zeros(0, 0) :
                    _deltafun_funTimesDelta(f.funPart, g.deltaMag, g.deltaLoc)

        # Merge delta functions:
        deltaMag, deltaLoc = deltafun_mergeDeltas(deltaMag1, f.deltaLoc,
                                                  deltaMag2, g.deltaLoc)

        # Assemble the DELTAFUN:
        h = deltafun(funPart, MStruct(deltaMag = deltaMag, deltaLoc = deltaLoc))
    else
        # Class of g unknown, throw an error:
        cheb_error("CHEBFUN:DELTAFUN:times:unknownType", "unknown argument type")
    end

    # Check if after multiplication h has become smooth:
    h isa DeltaFun && (h = simplifyDeltas(h))
    return h
end

# What is the distribution f times a sum of derivatives of delta functions all
# located at the same point x?  This is given by the formula:
#   < f*delta^(n), phi > = sum < (-1)^(n-j) (n_C_j) * f^(n-j)delta^(j), phi>
function _deltafun_funTimesDelta(f, deltaMag, deltaLoc)
    # Make sure there are no redundant rows:
    deltaMag = deltafun_cleanRows(deltaMag)

    # Highest order delta function:
    n = size(deltaMag, 1)
    m = length(deltaLoc)

    # Get all the scaled derivatives needed and store them in a matrix:
    rows = Vector{Any}(undef, n)
    fk = f
    for k in 1:n
        rows[k] = (-1)^(k - 1) .* vec([feval(fk, deltaLoc);])
        fk = diff(fk)
    end
    T = promote_type(Float64, (eltype(r) for r in rows)..., eltype(deltaMag))
    Fd = zeros(T, n, m)
    for k in 1:n
        Fd[k, :] = rows[k]
    end

    D = zeros(T, n, m)
    for j in 1:m
        derivativeCol = Fd[:, j]
        for i in 1:n
            w = zeros(i)
            for k in 1:i
                w[k] = binomial(i - 1, k - 1)
            end
            D[1:i, j] = D[1:i, j] + w .* reverse(derivativeCol[1:i]) * deltaMag[i, j]
        end
    end
    return D
end

for T in _DFClassic
    @eval begin
        times(f::DeltaFun, g::$T) = _deltafun_times(f, g)
        times(f::$T, g::DeltaFun) = _deltafun_times(f, g)
    end
end
times(f::DeltaFun, g::DeltaFun) = _deltafun_times(f, g)
times(f::DeltaFun, g::Number) = _deltafun_times(f, g)
times(f::Number, g::DeltaFun) = _deltafun_times(f, g)

# ------------------------------------------------------------------- mtimes --
"""
    mtimes(f, c)

Port of @deltafun/mtimes.m: `f * c` or `c * f` for a DeltaFun `f` and a
scalar `c`.  (DeltaFun * DeltaFun is an error: use `.*` / `times`.)
"""
function _deltafun_mtimes(f, c)
    if isempty(f) || isempty(c)          # DELTAFUN * [] = []
        return DeltaFun()
    elseif !(f isa DeltaFun)              # First input is not a DELTAFUN
        # C must be a DELTAFUN and F a scalar double. Call MTIMES again.
        return _deltafun_mtimes(c, f)
    elseif c isa _DFNum                   # DELTAFUN * double
        # DOUBLE*DELTAFUN requires that the double to be scalar.
        if length(c) != 1
            cheb_error("CHEBFUN:DELTAFUN:mtimes:size", "Inner matrix dimensions must agree.")
        end
        c = c isa Number ? c : first(c)
        f = copy(f)
        # Multiply c with the smooth part:
        f.funPart = mtimes(f.funPart, c)
        f.deltaMag = f.deltaMag * c
        return f
    elseif c isa DeltaFun                 # DELTAFUN * DELTAFUN
        cheb_error("CHEBFUN:DELTAFUN:mtimes:deltafunMtimesdeltafun",
                   "Use .* to multiply DELTAFUN objects.")
    else                                  # DELTAFUN * ???
        cheb_error("CHEBFUN:DELTAFUN:mtimes:deltafunMtimesUnknown",
                   "mtimes does not know how to multiply a DELTAFUN and a $(lowercase(string(nameof(typeof(c))))).")
    end
end
mtimes(f::DeltaFun, c::DeltaFun) = _deltafun_mtimes(f, c)
mtimes(f::DeltaFun, c::_DFNum) = _deltafun_mtimes(f, c)
mtimes(c::_DFNum, f::DeltaFun) = _deltafun_mtimes(c, f)
for T in _DFClassic
    @eval begin
        mtimes(f::DeltaFun, c::$T) = _deltafun_mtimes(f, c)
        mtimes(c::$T, f::DeltaFun) = _deltafun_mtimes(c, f)
    end
end

# ------------------------------------------------------------------ rdivide --
"""
    rdivide(f, g)

Port of @deltafun/rdivide.m: `f ./ g`.  Only defined if `g` has no delta
functions (and no roots).
"""
function _deltafun_rdivide(f, g)
    # Case of empty arguments:
    if isempty(f) || isempty(g)
        # Return an empty DELTAFUN:
        return DeltaFun()
    end

    # Check if inputs are other than DELTAFUNs, CLASSICFUNs or doubles.
    if !(f isa Union{DeltaFun,ClassicFun,_DFNum}) || !(g isa Union{DeltaFun,ClassicFun,_DFNum})
        cheb_error("CHEBFUN:DELTAFUN:rdivide:rdivide",
                   "Input can only be a DELTAFUN, a CLASSICFUN or a double")
    end

    # Reciprocal: ( CLASSICFUN or DOUBLE ). / DELTAFUN
    if f isa _DFNum || (f isa ClassicFun && g isa DeltaFun)
        if anyDelta(g)
            cheb_error("CHEBFUN:DELTAFUN:rdivide:rdivide",
                       "Division by delta functions is not defined.")
        end
        # A smooth function is returned in this case:
        return rdivide(f, g.funPart)
    end

    # DELTAFUN./DOUBLE
    if f isa DeltaFun && g isa _DFNum
        # (Only a scalar double is meaningful here: 1/g is MATLAB mrdivide.)
        if g isa AbstractArray
            length(g) == 1 || cheb_error("CHEBFUN:DELTAFUN:rdivide:size",
                                         "Matrix dimensions must agree.")
            g = first(g)
        end
        # Copy the DELTAFUN in the output:
        s = copy(f)
        # Divide the funPart with the double g:
        s.funPart = mtimes(1 / g, f.funPart)
        # Update the delta functions:
        s.deltaMag = 1 / g * s.deltaMag
        if !anyDelta(s)
            s = s.funPart
        end
        return s
    end

    # DELTAFUN./CLASSICFUN
    if f isa DeltaFun && g isa ClassicFun
        # Take reciprocal and make a DELTAFUN:
        g = deltafun(rdivide(1, g), nothing, nothing)
        # Now, multiply:
        return times(f, g)
    end

    # DELTAFUN./DELTAFUN
    if f isa DeltaFun && g isa DeltaFun
        if anyDelta(g)
            cheb_error("CHEBFUN:DELTAFUN:rdivide:rdivide",
                       "Division by delta functions is not defined.")
        end
        # Take reciprocal of the funPart only and make a DELTAFUN:
        g = deltafun(rdivide(1, g.funPart), nothing, nothing)
        # Now, multiply:
        return times(f, g)
    end
    return nothing
end

"""Port of @deltafun/ldivide.m: `f .\\ g = g ./ f`."""
_deltafun_ldivide(f, g) = _deltafun_rdivide(g, f)

for (fn, impl) in ((:rdivide, :_deltafun_rdivide), (:ldivide, :_deltafun_ldivide),
                   (:mrdivide, :_deltafun_rdivide))
    @eval begin
        $fn(f::DeltaFun, g::DeltaFun) = $impl(f, g)
        $fn(f::DeltaFun, g::_DFNum) = $impl(f, g)
        $fn(f::_DFNum, g::DeltaFun) = $impl(f, g)
    end
    for T in _DFClassic
        @eval begin
            $fn(f::DeltaFun, g::$T) = $impl(f, g)
            $fn(f::$T, g::DeltaFun) = $impl(f, g)
        end
    end
end

# ------------------------------------------------- Julia operator syntax -----
# + and - (MATLAB plus/minus), * (MATLAB mtimes), / (MATLAB mrdivide).
+(f::DeltaFun) = uplus(f)
-(f::DeltaFun) = uminus(f)
for (op, fn) in ((:+, :plus), (:-, :minus), (:*, :mtimes), (:/, :mrdivide))
    @eval begin
        $op(f::DeltaFun, g::DeltaFun) = $fn(f, g)
        $op(f::DeltaFun, g::_DFNum) = $fn(f, g)
        $op(f::_DFNum, g::DeltaFun) = $fn(f, g)
    end
    for T in _DFClassic
        @eval begin
            $op(f::DeltaFun, g::$T) = $fn(f, g)
            $op(f::$T, g::DeltaFun) = $fn(f, g)
        end
    end
end

# ------------------------------------------------ abs, real, imag, conj -------
"""Port of @deltafun/abs.m (assumes the funPart has no roots)."""
function Base.abs(f::DeltaFun, varargin...)
    f = copy(f)
    # Take the absolute values:
    f.funPart === nothing || (f.funPart = abs(f.funPart, varargin...))
    f.deltaMag = abs.(f.deltaMag)
    return f
end

"""Port of @deltafun/real.m."""
function Base.real(f::DeltaFun)
    isempty(f) && return f
    f = copy(f)
    # Compute the real part of the classical part of F.
    f.funPart = real(f.funPart)
    f.deltaMag = real.(f.deltaMag)
    return simplifyDeltas(f)
end

"""Port of @deltafun/imag.m."""
function Base.imag(f::DeltaFun)
    isempty(f) && return f
    f = copy(f)
    # Compute the imaginary part of the values:
    f.funPart = imag(f.funPart)
    f.deltaMag = imag.(f.deltaMag)
    return simplifyDeltas(f)
end

"""Port of @deltafun/conj.m."""
function Base.conj(f::DeltaFun)
    f = copy(f)
    # Conjugate the classical part:
    f.funPart === nothing || (f.funPart = conj(f.funPart))
    f.deltaMag = conj.(f.deltaMag)
    return f
end
