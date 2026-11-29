# Core of the @chebtech abstract class: preferences, construction
# (@chebtech1/chebtech1.m, @chebtech2/chebtech2.m, populate, constructorTurbo),
# evaluation (feval, clenshaw), basic queries (length, size, vscale, lval,
# rval, points, get, isempty), prolong, extrapolate and simplify.

isnumeric_op(op) = op isa Number || op isa AbstractArray{<:Number}

_isemptyval(v) = v === nothing || (v isa AbstractArray && isempty(v)) ||
                 (v isa AbstractString && isempty(v))

"""
    _isdouble(x)

MATLAB `isa(x, 'double')` for the numeric types that appear in ported code:
Julia floats and default `Int`s (MATLAB numeric literals are doubles) count
as doubles, `Bool` and the other integer types (MATLAB logical, uint8, ...)
do not.
"""
_isdouble(::Bool) = false
_isdouble(::Union{Int8,Int16,Int32,UInt8,UInt16,UInt32,UInt64,Int128,UInt128}) = false
_isdouble(::Complex{Bool}) = true
_isdouble(x::Complex) = _isdouble(real(x))
_isdouble(::Number) = true
_isdouble(x::AbstractArray{T}) where {T} =
    !(T <: Union{Bool,Int8,Int16,Int32,UInt8,UInt16,UInt32,UInt64,Int128,UInt128})
_isdouble(::Any) = false
_classname(x) = x isa Bool ? "logical" : x isa UInt8 ? "uint8" : x isa UInt16 ? "uint16" :
                x isa UInt32 ? "uint32" : x isa UInt64 ? "uint64" : x isa Int8 ? "int8" :
                x isa Int16 ? "int16" : x isa Int32 ? "int32" : x isa ChebTech ? "chebtech" :
                lowercase(string(nameof(typeof(x))))

# ------------------------------------------------------- column-wise FFTs ---
# MATLAB's fft/ifft of a matrix give, column by column, bitwise the same
# result as the transform of each column alone.  FFTW's batched plans (used
# by Julia's fft(A, 1)) do not, so the columns of array-valued chebtechs would
# differ at rounding level from scalar ones (changing chopping decisions).
# These helpers transform each column separately.  As in MATLAB, the forward
# transform of real input is a real-to-complex transform, so its output is
# exactly conjugate symmetric (this makes e.g. products of real chebtechs
# real).  The inverse divides by N (as MATLAB does; Julia's ifft multiplies by
# 1/N) and gives real values for conjugate-symmetric input.  (MATLAB uses a
# c2r transform there, and so do we; with the FFTW build MATLAB uses, see
# `use_fftw_library`, all transforms agree with MATLAB bit for bit.)

# MATLAB fft / ifft of one column, through the MATLAB-semantics FFT layer
# (src/compat/fft.jl): r2c for real data, c2r for conjugate-symmetric inverse
# transforms, division by N afterwards.
function _fftvec(x::AbstractVector)
    N = length(x)
    N == 0 && return ComplexF64[]
    all(v -> imag(v) == 0, x) && return _mfft_col(Float64.(real.(x)))
    return _mfft_col(ComplexF64.(x))
end

_isconjsym(x::AbstractVector) =
    imag(x[1]) == 0 && all(k -> x[k] == conj(x[length(x)-k+2]), 2:length(x))

function _ifftvec(x::AbstractVector)
    N = length(x)
    N == 0 && return ComplexF64[]
    xc = ComplexF64.(x)
    _isconjsym(xc) && return complex.(_fft_c2r(xc, N) ./ N)
    return _fft_c2c(xc, 1) ./ N
end

function _fftcols(A::AbstractVecOrMat; inverse::Bool = false)
    tr = inverse ? _ifftvec : _fftvec
    A isa AbstractVector && return tr(A)
    n, m = size(A)
    out = Matrix{ComplexF64}(undef, n, m)
    for j in 1:m
        out[:, j] = tr(view(A, :, j))
    end
    return out
end
_ifftcols(A) = _fftcols(A; inverse = true)

# MATLAB ifft: real output when every column is conjugate symmetric.
function _mifftcols(A::AbstractMatrix)
    y = _ifftcols(A)
    for j in axes(A, 2)
        _isconjsym(view(A, :, j)) || return y
    end
    return real.(y)
end

# ------------------------------------------------- MATLAB summation order ---
# MATLAB R2025a's sum of a column of length n adds sequentially for n <= 43,
# and for 44 <= n (up to at least 65537; larger sums are multithreaded) uses
# four interleaved accumulators (element i goes to accumulator mod(i-1,4)+1)
# that are added in order at the end, ((a1+a2)+a3)+a4.  (Determined by
# bitwise comparison with MATLAB on random data for n = 1:80 and up to
# 65537.)  Julia's sum is pairwise, which differs in the last bits.
function _msum(x::AbstractVector{T}) where {T<:Number}
    n = length(x)
    z = zero(float(T))
    if n <= 43
        s = z
        @inbounds for i in 1:n
            s += x[i]
        end
        return s
    end
    a1 = z; a2 = z; a3 = z; a4 = z
    i = 1
    @inbounds while i + 3 <= n
        a1 += x[i]; a2 += x[i+1]; a3 += x[i+2]; a4 += x[i+3]
        i += 4
    end
    @inbounds i <= n && (a1 += x[i]; i += 1)
    @inbounds i <= n && (a2 += x[i]; i += 1)
    @inbounds i <= n && (a3 += x[i]; i += 1)
    return ((a1 + a2) + a3) + a4
end
"""MATLAB `sum(A, 1)` (column sums, 1 x m) with MATLAB's summation order."""
_msumcols(A::AbstractMatrix) = reshape([_msum(view(A, :, j)) for j in axes(A, 2)], 1, :)

# ------------------------------------------------------------- techPref ------
"""
    techPref(ChebTech2)            -> default chebtech preferences (MStruct)
    techPref(ChebTech2, inPref)    -> defaults merged with `inPref`

Port of `chebtech.techPref`.  `inPref` may be an MStruct of tech preferences
or a `ChebfunPref`.  Unknown preference names in an MStruct give the warning
`CHEBFUN:CHEBTECH:techPref:unknownPref` (as in MATLAB).
"""
function techPref(::Type{<:ChebTech})
    return MStruct(chebfuneps = 2.0^-52,
                   minSamples = 17,
                   maxLength = 2^16 + 1,
                   fixedLength = NaN,
                   extrapolate = false,
                   sampleTest = true,
                   refinementFunction = "nested",
                   happinessCheck = "standard",
                   useTurbo = false)
end
function techPref(T::Type{<:ChebTech}, inPref::MStruct)
    outPref = techPref(T)
    for givenPref in fieldnames_m(inPref)
        if !isfield(outPref, givenPref)
            cheb_warn("CHEBFUN:CHEBTECH:techPref:unknownPref",
                      "Unrecognized input preference '$(givenPref)'.")
        end
    end
    return mergestructs(outPref, inPref)
end
techPref(T::Type{<:ChebTech}, ::Nothing) = techPref(T)
techPref(f::ChebTech, args...) = techPref(typeof(f), args...)

"""Port of `chebtech.parseDataInputs` (returns a copy of `data`)."""
function chebtech_parseDataInputs(data, pref = nothing)
    data = (data === nothing || (data isa AbstractArray && isempty(data))) ? MStruct() : copy(data)
    if !isfield(data, :vscale) || _isemptyval(data.vscale)
        data.vscale = 0.0
    end
    if !isfield(data, :hscale) || _isemptyval(data.hscale)
        data.hscale = 1.0
    end
    return data
end
parseDataInputs(::Type{<:ChebTech}, data, pref = nothing) = chebtech_parseDataInputs(data, pref)

# ---------------------------------------------------------- constructors -----
_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
                 (op isa AbstractString && isempty(op))

# Shared part of the class constructors @chebtech1/chebtech1.m and
# @chebtech2/chebtech2.m.  Returns (obj, values, isnum) or `nothing` if the
# constructor returned early.
function _chebtech_construct(T::Type{<:ChebTech}, op, data, pref)
    _isemptyop(op) && return T()
    data = (data === nothing || (data isa AbstractArray && isempty(data))) ? MStruct() : data
    pref = (pref === nothing || (pref isa AbstractArray && isempty(pref))) ? techPref(T) :
           techPref(T, pref)
    data = chebtech_parseDataInputs(data, pref)

    # Force a fixed length if requested:
    if !(isnumeric_op(op) || op isa ValsCoeffs) && !isnan(pref.fixedLength) && !pref.useTurbo
        op = evalop(op, chebpts(T, Int(pref.fixedLength)))
    end

    # Actual construction takes place here:
    obj, values = populate(T(), op, data, pref)

    if isnumeric_op(op) || op isa ValsCoeffs
        # Set length of obj to PREF.FIXEDLENGTH (if it is non-trivial).
        if !isnan(pref.fixedLength)
            obj = prolong(obj, Int(pref.fixedLength))
        end
        return obj
    elseif obj.ishappy
        if pref.useTurbo
            obj = constructorTurbo(obj, op, pref)
        end
        return obj
    end
    return _chebtech_unhappy(obj, values, pref)
end

# Final step of the chebtech1 constructor for unhappy results.
function _chebtech_unhappy(obj::ChebTech1, values, pref)
    if any(isnan, obj.coeffs)
        cheb_error("CHEBFUN:CHEBTECH1:chebtech1:nanEval",
                   "Function returned NaN when evaluated.")
    end
    return obj
end

# Final step of the chebtech2 constructor for unhappy results.
function _chebtech_unhappy(obj::ChebTech2, values, pref)
    if pref.extrapolate
        # Check for NaNs in interior only (because extrapolate was on):
        if size(obj.coeffs, 1) > 2 && any(isnan, obj.coeffs[2:end-1, :])
            cheb_error("CHEBFUN:CHEBTECH2:chebtech2:nanEval",
                       "Function returned NaN when evaluated.")
        end
        # We may still have NaNs at the end points, so we extrapolate:
        valuesTemp = extrapolate(obj, values)[1]
        obj = copy(obj)
        obj.coeffs = vals2coeffs(ChebTech2, valuesTemp)
    elseif any(isnan, obj.coeffs)
        cheb_error("CHEBFUN:CHEBTECH2:chebtech2:nanEval2",
                   "Function returned NaN when evaluated.")
    end
    return obj
end

"""
    chebtech1(op, data=nothing, pref=nothing)

MATLAB constructor `chebtech1(op, data, pref)` (Chebyshev technology on
1st-kind points).  `op` may be a function (evaluated pointwise), a `VecOp`, a
matrix of values at 1st-kind Chebyshev points, or `ValsCoeffs(nothing, c)`
(MATLAB `{[], c}`).  `chebtech1()` is an empty ChebTech1.
"""
chebtech1(op = nothing, data = nothing, pref = nothing) = _chebtech_construct(ChebTech1, op, data, pref)

"""
    chebtech2(op, data=nothing, pref=nothing)

MATLAB constructor `chebtech2(op, data, pref)` (2nd-kind points).  See
[`chebtech1`](@ref).
"""
chebtech2(op = nothing, data = nothing, pref = nothing) = _chebtech_construct(ChebTech2, op, data, pref)

"""`make(ChebTech1, args...)` / `make(ChebTech2, args...)`: MATLAB `f.make(...)`."""
make(::Type{ChebTech1}, args...) = chebtech1(args...)
make(::Type{ChebTech2}, args...) = chebtech2(args...)
make(f::ChebTech, args...) = make(typeof(f), args...)

"""`returnValsDisc(ChebTech1)`: the value discretization (`chebcolloc1` / `chebcolloc2`)."""
returnValsDisc(::Type{ChebTech1}) = chebcolloc1
returnValsDisc(::Type{ChebTech2}) = chebcolloc2

"""
    f, values = populate(f::ChebTech, op, data, pref)

Port of @chebtech/populate.m.
"""
function populate(f::ChebTech, op, data = nothing, pref = nothing)
    f = copy(f)
    T = typeof(f)
    pref = pref === nothing ? techPref(T) : pref
    data = chebtech_parseDataInputs(data, pref)
    if isnumeric_op(op) || op isa ValsCoeffs
        if isnumeric_op(op)
            values = floatmat(op)
            if !all(isnan, values)
                values = extrapolate(f, values)[1]
            end
            f.coeffs = vals2coeffs(T, values)
        else
            values = op.values === nothing ? zeros(0, 0) : op.values
            f.coeffs = op.coeffs
        end
        f.ishappy = true
        return f, values
    end

    values = zeros(0, 0)
    ishappy = false
    while true
        # Call the appropriate refinement routine:
        values, giveUp = refine(T, op, values, pref)
        giveUp && break

        # Update vertical scale (only include finite values):
        valuesTemp = copy(values)
        valuesTemp[.!isfinite.(values)] .= 0
        data.vscale = mmax(data.vscale, mmax(abs.(valuesTemp)))

        # Extrapolate out NaNs:
        values, maskNaN, maskInf = extrapolate(f, values)

        # Compute the Chebyshev coefficients:
        f.coeffs = vals2coeffs(T, values)

        # Check for happiness:
        ishappy, cutoff = happinessCheck(f, op, values, data, pref)

        if ishappy
            f = prolong(f, cutoff)
            break
        end

        # Replace any NaNs or Infs we may have extrapolated:
        values = copy(values)
        values[maskNaN, :] .= NaN
        values[maskInf, :] .= Inf
    end
    f.ishappy = ishappy
    return f, values
end

"""
    refine(T, op, values, pref) -> (values, giveUp)

Port of @chebtech1/refine.m and @chebtech2/refine.m: dispatch to the
'nested' or 'resampling' refinement strategies, or call a user-supplied
`pref.refinementFunction(op, values, pref)`.
"""
function refine(T::Type{<:ChebTech}, op, values = zeros(0, 0), pref = techPref(T))
    refFunc = pref.refinementFunction
    if refFunc isa Union{AbstractString,Symbol} && lowercase(String(refFunc)) == "nested"
        values, giveUp = _refineNested(T, op, values, pref)
    elseif refFunc isa Union{AbstractString,Symbol} && lowercase(String(refFunc)) == "resampling"
        values, giveUp = _refineResampling(T, op, values, pref)
    else
        values, giveUp = refFunc(op, values, pref)
    end
    return floatmat(values), giveUp
end

# Grid size of the next 'resampling' refinement step (shared by refine and
# compose).  Returns (n, giveUp); giveUp == true means stop.
function _resamplingSize(values, pref)
    if isempty(values)
        # Choose initial n based upon minSamples:
        n = 2^ceil(Int, log2(pref.minSamples - 1)) + 1
    else
        # (Approximately) powers of sqrt(2):
        pow = log2(size(values, 1) - 1)
        if pow == floor(pow) && pow > 5
            n = Int(mround(mpower(2.0, floor(pow) + 0.5))) + 1
            n = n - mod(n, 2) + 1
        else
            n = 2^(Int(floor(pow)) + 1) + 1
        end
    end
    # n is too large:
    if n > pref.maxLength
        # Don't give up if we haven't sampled at least once.
        if isempty(values)
            return Int(pref.maxLength), false
        else
            return n, true
        end
    end
    return n, false
end

# ------------------------------------------------------- happiness checks ----
"""
    ishappy, cutoff = happinessCheck(f, op, values, data, pref)

Port of @chebtech/happinessCheck.m.  `pref.happinessCheck` may be "standard",
"classic", "strict", "loose", "plateau" or a function
`(f, values, data, pref) -> (ishappy, cutoff)`.  As in MATLAB,
`happinessCheck(f, pref::MStruct)` is accepted.
"""
function happinessCheck(f::ChebTech, op = nothing, values = nothing, data = nothing, pref = nothing)
    if op isa MStruct && values === nothing && data === nothing && pref === nothing
        pref = op
        op = nothing
    end
    if pref === nothing
        pref = techPref(f)
    end
    values = values === nothing ? zeros(0, 0) : values
    data = chebtech_parseDataInputs(data, pref)
    data.vscale = mmax(data.vscale, vscale(f))

    hc = pref.happinessCheck
    if hc isa Union{AbstractString,Symbol}
        h = lowercase(String(hc))
        if h == "standard"
            ishappy, cutoff = standardCheck(f, values, data, pref)
        elseif h == "classic"
            ishappy, cutoff = classicCheck(f, values, data, pref)
        elseif h == "strict"
            ishappy, cutoff = strictCheck(f, values, data, pref)
        elseif h == "loose"
            ishappy, cutoff = looseCheck(f, values, data, pref)
        elseif h == "plateau"
            ishappy, cutoff = plateauCheck(f, values, data, pref)
        else
            ishappy, cutoff = getfield(@__MODULE__, Symbol(hc))(f, values, data, pref)
        end
    else
        ishappy, cutoff = hc(f, values, data, pref)
    end

    # Check also that sampleTest is happy:
    if ishappy && op !== nothing && !isnumeric_op(op) && pref.sampleTest
        ishappy = sampleTest(op, values, f, data, pref)
        if !ishappy
            # It wasn't. Revert cutoff value.
            cutoff = size(values, 1)
        end
    end
    return ishappy, cutoff
end

# A tolerance (scalar or vector) as a 1 x m Float64 row.
_rowtol(t::Number) = fill(float(t), 1, 1)
_rowtol(t::AbstractArray) = rowmat(float.(t))

# Tolerance from the pref argument of the check functions.
_checkTol(f, pref) = pref === nothing ? techPref(f).chebfuneps :
                     (pref isa Union{Number,AbstractArray} ? pref : pref.chebfuneps)

"""
    ishappy, cutoff = standardCheck(f, values, data, pref)

Port of @chebtech/standardCheck.m (uses `standardChop`).
"""
function standardCheck(f::ChebTech, values = nothing, data = nothing, pref = nothing)
    coeffs = f.coeffs
    n, m = size(coeffs)
    if mtrue(many(isnan.(coeffs)))
        cheb_error("CHEBFUN:CHEBTECH:standardCheck:nanEval",
                   "Function returned NaN when evaluated.")
    end
    data = chebtech_parseDataInputs(data, pref)
    tol = _rowtol(_checkTol(f, pref))
    if size(tol, 2) != m
        tol = ones(1, m) .* mmaximum(vec(tol))
    end
    if values === nothing || isempty(values)
        values = coeffs2vals(typeof(f), coeffs)
    end
    values = floatmat(values)
    vscaleF = mmaxdim(abs.(values), 1)
    tol = tol .* mmax(data.hscale, data.vscale ./ vscaleF)
    ishappy = falses(m)
    cutoff = zeros(Int, m)
    for k in 1:m
        cutoff[k] = standardChop(coeffs[:, k], tol[k])
        ishappy[k] = cutoff[k] < n
        ishappy[k] || break
    end
    return all(ishappy), maximum(cutoff)
end

"""
    ishappy, cutoff = classicCheck(f, values, data, pref)

Port of @chebtech/classicCheck.m (the Chebfun v4 happiness check).
"""
function classicCheck(f::ChebTech, values = nothing, data = nothing, pref = nothing)
    n = length(f)
    m = size(f.coeffs, 2)
    ishappy = false
    epslevel = _checkTol(f, pref)
    epslevel = epslevel isa Number ? fill(float(epslevel), 1, m) : _rowtol(epslevel)
    if n < 2
        return ishappy, n
    end
    if any(isnan, f.coeffs)
        cheb_error("CHEBFUN:CHEBTECH:classicCheck:nanEval",
                   "Function returned NaN when evaluated.")
    end
    if values === nothing || isempty(values)
        values = coeffs2vals(typeof(f), f.coeffs)
    end
    values = floatmat(values)
    data = chebtech_parseDataInputs(data, pref)
    dvscale = data.vscale
    if mmaximum(vec([dvscale;])) == 0
        return true, 1
    elseif any(isinf, dvscale)
        return ishappy, n
    else
        dvscale = dvscale isa Number ? (dvscale == 0 ? 1.0 : float(dvscale)) :
                  map(v -> v == 0 ? one(v) : v, float.(dvscale))
        data.vscale = dvscale
    end

    # Scale the coefficients by vscale:
    ac = abs.(f.coeffs) ./ dvscale

    # Happiness requirements:
    testLength, epslevel = _happinessRequirements(values, f.coeffs, points(f), data, epslevel)

    if mtrue(mmax(ac[end-testLength+1:end, :]) .< epslevel)
        # We have converged! Chop tail:
        ishappy = true
        rowsWithLargeCoeffs = vec(any(ac .>= epslevel; dims = 2))
        Tloc = findlast(rowsWithLargeCoeffs)
        if Tloc === nothing
            return ishappy, 1
        end
        Tloc += 1
        # Compute the cumulative max of eps/4 and the tail entries:
        t = 0.25 * eps() * ones(1, size(ac, 2))
        ac = ac[end:-1:Tloc, :]
        for k in 1:size(ac, 1)
            ind = vec(ac[k:k, :] .< t)
            ac[k, ind] = t[ind]
            ind = vec(ac[k:k, :] .>= t)
            t[ind] = ac[k, ind]
        end
        # Tbpb = log(1e3*epslevel)./(len - Tloc + 1):
        bang = mlog(1e3 .* (epslevel ./ ac))
        buck = collect((n-1):-1:(Tloc-1))
        Tbpb = bang ./ buck
        sub = Tbpb[3:n-Tloc+1, :]
        if size(sub, 1) == 1
            perColTchop = mfindmax(vec(sub))[2]
        else
            perColTchop = [mfindmax(sub[:, j])[2] for j in axes(sub, 2)]
        end
        Tchop = minimum(perColTchop)
        cutoff = n - Tchop - 2
    else
        cutoff = 0
    end
    return ishappy, cutoff
end

# Port of the subfunction happinessRequirements of classicCheck.m.
function _happinessRequirements(values, coeffs, x, data, epslevel)
    n = size(values, 1)
    minPrec = 1e-4
    testLength = min(n, max(5, Int(mround((n - 1) / 8))))
    tailErr = eps() * testLength
    tailErr = min(tailErr, minPrec)
    dy = Base.diff(values; dims = 1)
    dx = Base.diff(x) * ones(1, size(values, 2))
    gradEst = mmax(abs.(dy ./ dx))
    condEst = eps(data.hscale) ./ data.vscale .* gradEst
    condEst = mmin(condEst, minPrec)
    epslevel = mmax(mmax(epslevel, condEst), tailErr)
    return testLength, epslevel
end

"""
    ishappy, cutoff = strictCheck(f, values, data, pref)

Port of @chebtech/strictCheck.m.
"""
function strictCheck(f::ChebTech, values = nothing, data = nothing, pref = nothing)
    n = length(f)
    m = size(f.coeffs, 2)
    ishappy = false
    epslevel = _checkTol(f, pref)
    epslevel = epslevel isa Number ? fill(float(epslevel), 1, m) : _rowtol(epslevel)
    if n < 2
        return ishappy, n
    end
    data = chebtech_parseDataInputs(data, pref)
    if mmaximum(vec([data.vscale;])) == 0
        return true, 1
    elseif any(isinf, data.vscale)
        return ishappy, n
    end
    if any(isnan, f.coeffs)
        cheb_error("CHEBFUN:CHEBTECH:strictCheck:nanEval",
                   "Function returned NaN when evaluated.")
    end
    testLength = min(n, max(5, Int(mround((n - 1) / 8))))
    ac = abs.(f.coeffs) ./ data.vscale
    c = copy(f.coeffs)
    c[ac .<= epslevel] .= 0
    tail = c[end-testLength+1:end, :]
    if !any(!iszero, tail)
        rowmax = [mfindmax(c[i, :])[1] for i in axes(c, 1)]
        cutoff = findlast(v -> real(v) > 0, rowmax)
        cutoff = cutoff === nothing ? n : cutoff
        ishappy = true
    else
        cutoff = n
    end
    return ishappy, cutoff
end

"""Port of @chebtech/looseCheck.m (not implemented in MATLAB either)."""
function looseCheck(f::ChebTech, values = nothing, data = nothing, pref = nothing)
    cheb_error("CHEBFUN:CHEBTECH:looseCheck:notDone", "This file is not implemented yet.")
end

"""
    ishappy, cutOff = plateauCheck(f, values, data, pref)

Port of @chebtech/plateauCheck.m.
"""
function plateauCheck(f::ChebTech, values = nothing, data = nothing, pref = nothing)
    epslevel = _checkTol(f, pref)
    epslevel = epslevel isa Number ? epslevel : mmaximum(vec(epslevel))
    coeff = f.coeffs
    n = max(size(coeff)...)          # MATLAB length()
    if mtrue(many(isnan.(coeff)))
        cheb_error("CHEBFUN:CHEBTECH:plateauCheck:nanEval",
                   "Function returned NaN when evaluated.")
    end
    if values === nothing || isempty(values)
        values = coeffs2vals(typeof(f), coeff)
    end
    data = chebtech_parseDataInputs(data, pref)
    maxvals = mmaxdim(abs.(floatmat(values)), 1)
    if mmaximum(vec(maxvals)) == 0
        return true, 1
    elseif any(isinf, maxvals)
        return false, n
    end
    n90 = ceil(Int, 0.90 * n)
    absCoeff = abs.(coeff[1:n90, :])
    vscl = mmaxdim(absCoeff, 1)
    vscl = mmax([vscl; fill(0.0, 1, size(vscl, 2)) .+ data.vscale])
    absCoeff = absCoeff * Diagonal(vec(1 ./ vscl))
    numCol = size(coeff, 2)
    ishappy = falses(numCol)
    cutOff = zeros(Int, numCol)
    for m in 1:numCol
        ishappy[m], _, cutOff[m] = _plateauCheckColumn(absCoeff[:, m], epslevel)
        ishappy[m] || break
    end
    return all(ishappy), maximum(cutOff)
end

# MATLAB filter(b, a, x) (direct form II transposed).
function _mfilter(b::AbstractVector, a::AbstractVector, x::AbstractVector)
    nb = max(length(a), length(b))
    bb = zeros(nb); bb[1:length(b)] = b
    aa = zeros(nb); aa[1:length(a)] = a
    bb = bb ./ aa[1]
    aa = aa ./ aa[1]
    z = zeros(promote_type(eltype(x), Float64), nb)
    y = similar(z, length(x))
    for k in eachindex(x)
        xk = x[k]
        yk = bb[1] * xk + z[1]
        for i in 1:nb-2
            z[i] = bb[i+1] * xk + z[i+1] - aa[i+1] * yk
        end
        if nb >= 2
            z[nb-1] = bb[nb] * xk - aa[nb] * yk
        end
        y[k] = yk
    end
    return y
end

function _plateauCheckColumn(absCoeff::AbstractVector, epslevel)
    ishappy = false
    n = length(absCoeff)
    idx = findlast(>=(epslevel / 50), absCoeff)
    cutoff = idx === nothing ? nothing : 4 + idx
    if cutoff !== nothing && cutoff < 0.95 * n
        ishappy = true
    else
        thresh = max((2 / 3) * mlog(epslevel), mlog(1e-7))
        logAbs = mlog(absCoeff)
        logAbs = mmax(logAbs, mlog(eps() / 1000))
        winSize = 6
        winMax = logAbs
        for k in 1:winSize
            winMax = mmax(winMax[1:end-1], logAbs[k+1:end])
        end
        n = length(winMax)
        lag = 6
        LPA = [1; zeros(lag - 1); -2; zeros(lag - 1); 1] ./ (lag^2)
        LPB = [1.0, -2.0, 1.0]
        smoothLAC = _mfilter(LPA, LPB, winMax)
        i1 = findfirst(<(thresh), smoothLAC)
        if i1 === nothing
            return ishappy, epslevel, (cutoff === nothing ? n : cutoff)
        end
        tOK = i1 - lag
        if n - tOK < 16
            return ishappy, epslevel, (cutoff === nothing ? n : cutoff)
        end
        LSWindow = 24
        A = [ones(LSWindow) collect(1:LSWindow) ./ LSWindow]
        index = (0:LSWindow-1) .+ transpose(1:length(smoothLAC)-LSWindow)
        LSLines = A \ smoothLAC[index]
        slopes = LSLines[2, :]
        slopes = [fill(NaN, LSWindow); slopes]
        slopeMin = mminimum(slopes)
        tstart = findlast(<(0.3 * slopeMin), slopes)
        if tstart === nothing
            slow = Int[]
        else
            isSlow = slopes[tstart:end] .> 0.01 * slopeMin
            slow = tstart - 1 .+ findall(isSlow)
        end
        numHits = 6
        first = length(slow) >= numHits ?
                findfirst(==(numHits - 1), slow[numHits:end] .- slow[1:end-numHits+1]) : nothing
        cutoff = first === nothing ? n : slow[first]
        if cutoff < n
            ishappy = true
        end
    end
    if ishappy
        winEnd = min(n, cutoff + 6)
        epslevel = mmaximum(absCoeff[cutoff:winEnd])
    else
        epslevel = absCoeff[n]
    end
    epslevel = max(epslevel, eps())
    return ishappy, epslevel, cutoff
end

"""
    ishappy, cutoff = linopV4Check(f, values, pref)

Port of @chebtech/linopV4Check.m (Chebfun v4 linop happiness check).
"""
function linopV4Check(f::ChebTech, values = nothing, pref = nothing)
    if pref === nothing
        pref = techPref(f)
        epslevel = pref.chebfuneps
    elseif pref isa Union{Number,AbstractArray}
        epslevel = pref
        pref = techPref(f)
    else
        epslevel = pref.chebfuneps
    end
    coeff = f.coeffs
    n = max(size(coeff)...)
    if mtrue(many(isnan.(coeff)))
        cheb_error("CHEBFUN:FUN:plateauCheck:NaNeval", "Function returned NaN when evaluated.")
    end
    if values === nothing || isempty(values)
        values = coeffs2vals(typeof(f), coeff)
    end
    maxvals = mmaxdim(abs.(floatmat(values)), 1)
    if mmaximum(vec(maxvals)) == 0
        return true, 1
    elseif any(isinf, maxvals)
        return false, n
    end
    n90 = ceil(Int, 0.90 * n)
    absCoeff = abs.(coeff[end:-1:end+1-n90, :])
    vscl = mmaxdim(absCoeff, 1)
    vscl = mmaximum([vec(vscl); vec(vscale(f))])
    absCoeff = absCoeff ./ vscl
    numCol = size(coeff, 2)
    ishappy = falses(numCol)
    cutoff = zeros(Int, numCol)
    for m in 1:numCol
        ishappy[m], _, cutoff[m] = _linopV4CheckColumn(absCoeff[:, m], pref.chebfuneps)
        ishappy[m] || break
    end
    return all(ishappy), cutoff
end

function _linopV4CheckColumn(absCoeff::AbstractVector, epslevel)
    ishappy = false
    n = length(absCoeff)
    idx = findlast(>=(epslevel / 50), absCoeff)
    cutoff = idx === nothing ? n : 4 + idx
    if idx !== nothing && cutoff < 0.95 * n
        ishappy = true
    else
        thresh = max((2 / 3) * mlog(epslevel), mlog(1e-7))
        logAbs = mlog(absCoeff)
        logAbs = mmax(logAbs, mlog(eps() / 1000))
        winSize = 6
        winMax = logAbs
        for k in 1:winSize
            winMax = mmax(winMax[1:end-1], logAbs[k+1:end])
        end
        n = length(winMax)
        tOK = findfirst(<(thresh), winMax)
        if tOK === nothing || n - tOK < 16
            return ishappy, epslevel, cutoff
        end
        diffMax = Base.diff(_mconv([1, 1, 1, 1] ./ 4, winMax[tOK:end]))
        winMinDiffMax = mmin(diffMax[1:end-1], diffMax[2:end])
        mn = mminimum(winMinDiffMax)
        c = findall(>(0.01 * mn), winMinDiffMax)
        c = c[1:min(3, length(c))]
        if isempty(c)
            cutoff = n
        else
            cutoff = c[end] + tOK + 2 + 3
        end
        if cutoff < n
            ishappy = true
        end
    end
    if ishappy
        winEnd = min(n, cutoff + 4)
        epslevel = mmaximum(absCoeff[cutoff:winEnd])
    else
        epslevel = absCoeff[n]
    end
    epslevel = max(epslevel, eps())
    return ishappy, epslevel, cutoff
end

# MATLAB conv(u, v) (full).
function _mconv(u::AbstractVector, v::AbstractVector)
    nu, nv = length(u), length(v)
    w = zeros(promote_type(eltype(u), eltype(v)), nu + nv - 1)
    for i in 1:nu, j in 1:nv
        w[i+j-1] += u[i] * v[j]
    end
    return w
end

"""
    pass = sampleTest(op, values, f, data, pref)

Port of @chebtech/sampleTest.m: compare `op` and `f` at two arbitrary points.
"""
function sampleTest(op, values, f::ChebTech, data, pref)
    tol = sqrt(max(eps(), pref.chebfuneps))
    vscaleF = mmaxdim(abs.(floatmat(values)), 1)
    tol = tol .* mmax(data.hscale .* vscaleF, data.vscale)
    xeval = [-0.357998918959666, 0.036785641195074]
    vFun = feval_mat(f, xeval)
    vOp = evalop(op, xeval)
    err = abs.(vOp .- vFun)
    return mtrue(mmax(abs.(err)) .<= tol)
end

# ------------------------------------------------------------- extrapolate ---
"""
    values, maskNaN, maskInf = extrapolate(f, values)

Port of @chebtech/extrapolate.m: replace NaN/Inf rows of `values` (samples at
the Chebyshev points of `f`'s type) by barycentric extrapolation.
"""
function extrapolate(f::ChebTech, values)
    vin = values
    values = floatmat(values)
    maskNaN = vec(any(isnan.(values); dims = 2))
    maskInf = vec(any(isinf.(values); dims = 2))
    mask = maskNaN .| maskInf
    if any(mask)
        values = copy(values)
        n = size(values, 1)
        x = chebpts(typeof(f), n)
        xgood = x[.!mask]
        if isempty(xgood)
            cheb_error("CHEBFUN:CHEBTECH:extrapolate:nansInfs", "Too many NaNs/Infs to handle.")
        end
        xbad = x[mask]
        w = barywts(typeof(f), n)
        w = w[.!mask]
        for k in eachindex(xbad)
            w = w .* (xgood .- xbad[k])
        end
        newvals = zeros(eltype(values), length(xbad), size(values, 2))
        good = values[.!mask, :]
        for k in eachindex(xbad)
            w2 = w ./ (xbad[k] .- xgood)
            # MATLAB: (w2.'*values(~mask,:)) / sum(w2).  Both sums are formed
            # sequentially, in the same order: that is MATLAB's order for up
            # to 43 good points (where MATLAB's numerator also agrees with it
            # most often); for more points MATLAB's numerator is an MKL
            # product whose order cannot be reproduced.  Summing numerator and
            # denominator alike keeps constant data exact (as MATLAB does on
            # small grids), and on a test battery gave extrapolation errors
            # ~10x below MATLAB's own (this sum is cancellation-prone at an
            # endpoint where the function vanishes).
            den = zero(eltype(w2))
            for i in eachindex(w2)
                den += w2[i]
            end
            for j in axes(good, 2)
                s = zero(eltype(newvals))
                for i in eachindex(w2)
                    s += w2[i] * good[i, j]
                end
                newvals[k, j] = s / den
            end
        end
        values[mask, :] = newvals
    elseif vin isa AbstractVector
        return vec(values), maskNaN, maskInf
    end
    return (vin isa AbstractVector ? vec(values) : values), maskNaN, maskInf
end
extrapolate(::Type{T}, values) where {T<:ChebTech} = extrapolate(T(), values)

# ------------------------------------------------------------------ prolong --
"""Port of @chebtech/prolong.m: pad with zeros or truncate to `nOut` coefficients."""
function prolong(f::ChebTech, nOut::Integer)
    nIn = size(f.coeffs, 1)
    nDiff = nOut - nIn
    nDiff == 0 && return f
    f = copy(f)
    if nDiff > 0
        m = size(f.coeffs, 2)
        f.coeffs = [f.coeffs; zeros(eltype(f.coeffs), nDiff, m)]
    else
        f.coeffs = f.coeffs[1:max(nOut, 0), :]
    end
    return f
end
prolong(f::ChebTech, nOut::Real) = prolong(f, Int(nOut))

# --------------------------------------------------------- basic queries -----
"""
    vscale(f::ChebTech)

Port of @chebtech/vscale.m: maximum absolute value of the values at the
Chebyshev points, per column (a 1 x m Matrix; `0.0` for an empty chebtech).
"""
function vscale(f::ChebTech)
    c = f.coeffs
    if isempty(c)
        return 0.0
    elseif size(c, 1) == 1
        return abs.(c)
    end
    vals = coeffs2vals(typeof(f), c)
    return mmaxdim(abs.(vals), 1)
end

"""Port of @chebtech/getvscl.m (same as vscale)."""
function getvscl(f::ChebTech)
    isempty(f.coeffs) && return 0.0
    vals = coeffs2vals(typeof(f), f.coeffs)
    return mmaxdim(abs.(vals), 1)
end

"""Port of @chebtech/isempty.m."""
Base.isempty(f::ChebTech) = isempty(f.coeffs)
"""Port of @chebtech/length.m (number of coefficients)."""
Base.length(f::ChebTech) = size(f.coeffs, 1)
"""Port of @chebtech/size.m."""
Base.size(f::ChebTech) = size(f.coeffs)
Base.size(f::ChebTech, d::Integer) = size(f.coeffs, d)
ishappy(f::ChebTech) = f.ishappy

"""Port of @chebtech/lval.m: value at -1 (1 x m row)."""
function lval(f::ChebTech)
    c = copy(f.coeffs)
    c[2:2:end, :] .= -c[2:2:end, :]
    return _msumcols(c)
end
"""Port of @chebtech/rval.m: value at +1 (1 x m row)."""
rval(f::ChebTech) = _msumcols(f.coeffs)

"""Port of @chebtech/points.m: the Chebyshev points of `f`'s type."""
points(f::ChebTech) = chebpts(typeof(f), length(f))

"""
    get(f::ChebTech, prop)

Port of @chebtech1/get.m and @chebtech2/get.m.  `prop` is one of "coeffs",
"ishappy", "points", "lval", "rval", "values", "vscale", "tech".
"""
function get(f::ChebTech, prop::Union{Symbol,AbstractString})
    p = Symbol(prop)
    if p === :coeffs
        return f.coeffs
    elseif p === :ishappy
        return f.ishappy
    elseif p === :points
        return points(f)
    elseif p === :lval
        return lval(f)
    elseif p === :rval
        return rval(f)
    elseif p === :values
        return coeffs2vals(typeof(f), f.coeffs)
    elseif p === :vscale
        return vscale(f)
    elseif p === :tech
        return typeof(f)
    end
    T = f isa ChebTech1 ? "CHEBTECH1" : "CHEBTECH2"
    cheb_error("CHEBFUN:$T:get:propName",
               "Unknown property name '$prop' for object of type $T.")
end

# --------------------------------------------------------------- evaluation --
"""
    feval(f::ChebTech, x)

Port of @chebtech/feval.m: evaluate `f` at the points `x` by Clenshaw's
algorithm (or `chebfun_ndct` for very large problems).  For a scalar-valued
`f` the result has the shape of `x` (scalar for scalar `x`); for an
array-valued `f` with m columns, a column `x` gives a length(x) x m Matrix
and a p x q matrix `x` gives a p x (q*m) Matrix (MATLAB layout).
"""
function feval(f::ChebTech, x)
    isempty(f) && return Float64[]
    n, m = size(f)
    if x isa Number
        y = clenshaw([x], f.coeffs)
        return m == 1 ? y[1] : reshape(y, 1, m)
    end
    sizex = size(x)
    ndimsx = ndims(x)
    xv = vec(collect(x))
    if m > 1 && ndimsx > 2
        cheb_error("CHEBFUN:CHEBTECH:feval:evalArrayAtNDArray",
                   "Evaluation of a CHEBTECH with more than one column at inputs " *
                   "with more than two dimensions is not supported.")
    end
    if n <= 4000 || length(xv) <= 4000
        y = clenshaw(xv, f.coeffs)
    else
        y = chebfun_ndct(xv, f.coeffs)
    end
    if m == 1
        return x isa AbstractVector ? vec(y) : reshape(y, sizex)
    elseif ndimsx == 2
        return reshape(y, sizex[1], :)
    end
    return y
end
(f::ChebTech)(x) = feval(f, x)

"""Evaluate at a vector of points, always returning a length(x) x m Matrix."""
function feval_mat(f, x::AbstractVector)
    y = feval(f, x)
    return y isa AbstractVector ? reshape(y, :, 1) : (y isa Number ? fill(y, 1, 1) : y)
end

"""
    clenshaw(x, c)

Port of the static method `chebtech.clenshaw`: evaluate the Chebyshev series
with coefficients `c` (a vector, or an n x m matrix of columns) at the points
`x` (scalar or vector).  Returns a scalar for scalar `x` and vector `c`, a
Vector for vector `c`, and a length(x) x m Matrix for matrix `c`.
"""
function clenshaw(x::AbstractVecOrMat, c::AbstractMatrix)
    if x isa AbstractMatrix && size(x, 2) > 1
        cheb_warn("CHEBFUN:CHEBTECH:clenshaw:xDim",
                  "Evaluation points should be a column vector.")
    end
    xv = vec(x)
    if size(c, 2) == 1
        return reshape(_clenshaw_scl(xv, view(c, :, 1)), :, 1)
    end
    return _clenshaw_vec(xv, c)
end
clenshaw(x::AbstractVecOrMat, c::AbstractVector) = _clenshaw_scl(vec(x), c)
clenshaw(x::Number, c::AbstractVector) = _clenshaw_scl([x], c)[1]
clenshaw(x::Number, c::AbstractMatrix) = size(c, 2) == 1 ? _clenshaw_scl([x], view(c, :, 1))[1] :
                                         _clenshaw_vec([x], c)
clenshaw(x, c::Number) = clenshaw(x, [c])

function _clenshaw_scl(x::AbstractVector, c::AbstractVector)
    T = promote_type(eltype(x), eltype(c), Float64)
    nx = length(x)
    y = Vector{T}(undef, nx)
    n = length(c) - 1
    @inbounds for i in 1:nx
        xi = 2 * x[i]
        bk1 = zero(T)
        bk2 = zero(T)
        for k in (n+1):-2:3
            bk2 = c[k] + xi * bk1 - bk2
            bk1 = c[k-1] + xi * bk2 - bk1
        end
        if isodd(n)
            tmp = bk1
            bk1 = c[2] + xi * bk1 - bk2
            bk2 = tmp
        end
        y[i] = c[1] + 0.5 * xi * bk1 - bk2
    end
    return y
end

function _clenshaw_vec(x::AbstractVector, c::AbstractMatrix)
    m = size(c, 2)
    T = promote_type(eltype(x), eltype(c), Float64)
    y = Matrix{T}(undef, length(x), m)
    for j in 1:m
        y[:, j] = _clenshaw_scl(x, view(c, :, j))
    end
    return y
end

# ---------------------------------------------------------------- simplify ---
"""
    simplify(f::ChebTech, tol=chebfuneps)

Port of @chebtech/simplify.m: remove trailing coefficients below the relative
tolerance `tol` (scalar or 1 x m) using `standardChop`.
"""
function simplify(f::ChebTech, tol = nothing)
    isempty(f) && return f
    f.ishappy || return f
    nold = length(f)
    N = max(17, Int(mround(nold * 1.25 + 5)))
    f = prolong(f, N)
    coeffs = f.coeffs
    n, m = size(coeffs)
    coeffs = vals2coeffs(ChebTech2, coeffs2vals(ChebTech2, coeffs))
    if tol === nothing
        tol = techPref(ChebTech2).chebfuneps
    end
    tol = _rowtol(tol)
    if size(tol, 2) != m
        tol = mmaximum(vec(tol)) .* ones(1, m)
    end
    cutoff = 1
    for k in 1:m
        cutoff = max(cutoff, standardChop(coeffs[:, k], tol[k]))
    end
    cutoff = min(cutoff, nold)
    f = copy(f)
    f.coeffs = f.coeffs[1:cutoff, :]
    return f
end

# -------------------------------------------------------- constructorTurbo ---
"""
    constructorTurbo(f, op, pref)

Port of @chebtech/constructorTurbo.m: recompute the coefficients of the happy
chebtech `f` (constructed from `op`) by contour integration in the complex
plane, giving 2*length(f) (or pref.fixedLength) coefficients.
"""
function constructorTurbo(f::ChebTech, op, pref)
    if !isnan(pref.fixedLength)
        n = Int(pref.fixedLength)
    else
        n = 2 * length(f)
    end
    rhoCheb = mexp(abs(mlog(eps())) / length(f))
    rho = mpower(rhoCheb, 2 / 3)
    c = _chebCoeffsTurbo(op, rho, n)
    f = copy(f)
    if isreal(f)
        f.coeffs = real.(c)
    elseif isreal(im .* f.coeffs)
        f.coeffs = imag.(c)
    else
        f.coeffs = c
    end
    return f
end

function _chebCoeffsTurbo(op, rho, n)
    K = 4 * n
    z = exp.(2 * pi * im .* collect(0:K-1) ./ K)
    gz = evalop(op, (rho .* z .+ 1 ./ (rho .* z)) ./ 2)
    c = (_fftcols(gz) ./ K) ./ mpower(rho, collect(0.0:K-1))
    return [c[1:1, :]; 2 .* c[2:n, :]]
end
