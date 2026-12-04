# Core of the @trigtech class: preferences, constructor, construction
# (populate/refine), happiness checks and static methods.
#
# Ported from @trigtech/{trigtech,techPref,make,parseDataInputs,populate,
# refine,happinessCheck,standardCheck,classicCheck,plateauCheck,sampleTest,
# trigpts,quadwts,vals2coeffs,coeffs2vals,alias,diffmat,tensorGrid}.m
#
# Storage (see types_core.jl): `values` (n x m values at trigpts(TrigTech, n)),
# `coeffs` (n x m complex exponential coefficients, stored from the most
# negative to the most positive wave number), `ishappy`, `isReal` (length m).

# ------------------------------------------------------------- helpers -------

"""Port of MATLAB's built-in `linspace` (including its symmetric branch used
when `d1 == -d2`)."""
function _trigtech_mlinspace(d1::Float64, d2::Float64, n::Integer)
    n1 = n - 1
    if d1 == -d2 && n > 2
        y = [k * (d2 / n1) for k in (-n1):2:n1]
        y[1] = d1
        y[end] = d2
        if rem(n1, 2) == 0
            y[div(n1, 2)+1] = 0.0
        end
        return y
    end
    n <= 0 && return Float64[]
    y = [d1 + k * (d2 - d1) / n1 for k in 0:n1]
    if length(y) == 1
        y[1] = d2
    elseif d1 == d2
        y .= d1
    else
        y[1] = d1
        y[end] = d2
    end
    return y
end

"""MATLAB truth value of a preference flag (true/false/0/1/"on"/"off")."""
_tt_true(x::Bool) = x
_tt_true(x::Number) = x != 0
_tt_true(x::AbstractString) = lowercase(x) in ("on", "true", "1", "yes")
_tt_true(x::AbstractArray) = mtrue(x)
_tt_true(::Nothing) = false

"""Is `x` a MATLAB `double` (the only numeric type trigtech methods accept)?
Julia integers and the imaginary unit `im` (Complex{Bool}) count as double."""
const _TTDouble = Union{AbstractFloat,Signed,Complex{<:Union{AbstractFloat,Signed,Bool}}}
_tt_isdouble(x) = x isa _TTDouble ||
                  (x isa AbstractArray && (isempty(x) || eltype(x) <: _TTDouble))
"""MATLAB class name of `x` (for error messages)."""
function _tt_mclass(x)
    x isa TrigTech && return "trigtech"
    T = x isa AbstractArray ? eltype(x) : typeof(x)
    T <: Bool && return "logical"
    T <: Union{Float64,Signed,Complex} && return "double"
    T <: Float32 && return "single"
    T <: Unsigned && return lowercase(string(T))
    return lowercase(string(nameof(T)))
end

"""MATLAB `any(x(:))` (NaN entries are ignored)."""
_tt_anynz(x) = any(v -> !isnan(v) && v != 0, x)

"""MATLAB `f.values(:, isReal) = real(f.values(:, isReal))`."""
function _tt_realcols(V::AbstractMatrix, isReal)
    eltype(V) <: Real && return V
    idx = [j for j in findall(identity, collect(Bool, vec([isReal;]))) if j <= size(V, 2)]
    isempty(idx) && return V
    W = copy(V)
    for j in idx
        W[:, j] .= real.(W[:, j])
    end
    return narrowreal(W)
end

"""Evaluate `f` at the points `x`, always returning a length(x) x m Matrix."""
function _tt_fevalmat(f, x::AbstractVector)
    y = feval(f, x)
    y isa Number && return fill(y, 1, 1)
    return y isa AbstractVector ? reshape(y, :, 1) : y
end

"""MATLAB `fft(X, [], 1)`.  Real input uses a real-to-complex transform, so the
output is exactly conjugate symmetric (as in MATLAB)."""
function _tt_fft(X::AbstractMatrix)
    n, m = size(X)
    n == 0 && return complex(float(X))
    return mfft(X, nothing, 1)
end

"""MATLAB `ifft(X, [], 1)`: the output is real (complex-to-real transform)
when every column of X is exactly conjugate symmetric.  As in MATLAB, the
unnormalised transform is divided by n."""
function _tt_ifft(X::AbstractMatrix)
    n = size(X, 1)
    n == 0 && return complex(float(X))
    return mifft(X, nothing, 1)
end
function _tt_isconjsym(X::AbstractMatrix)
    n = size(X, 1)
    for j in axes(X, 2)
        imag(X[1, j]) == 0 || return false
        for k in 2:n
            X[k, j] == conj(X[n-k+2, j]) || return false
        end
    end
    return true
end

"""(-1)^k for the wave numbers of an n-term expansion (MATLAB even_odd_fix)."""
function _tt_evenOddFix(n::Integer)
    ks = isodd(n) ? ((-(n - 1) ÷ 2):((n - 1) ÷ 2)) : ((-n ÷ 2):(n ÷ 2 - 1))
    return [iseven(k) ? 1.0 : -1.0 for k in ks]
end

"""
Pair the coefficients of wave numbers k and -k (as in trigtech standardCheck
and simplify): input `coeffs` = abs(f.coeffs(end:-1:1, :)) (n x m); output
[c_0; c_1+c_-1; c_1+c_-1; c_2+c_-2; ...] suitable for standardChop.
"""
function _tt_pairCoeffs(coeffs::AbstractMatrix)
    n = size(coeffs, 1)
    if iseven(n)
        h = n ÷ 2
        c = [coeffs[n:n, :]; coeffs[(n-1):-1:(h+1), :] .+ coeffs[1:(h-1), :]; coeffs[h:h, :]]
    else
        h = (n + 1) ÷ 2
        c = [coeffs[n:-1:(h+1), :] .+ coeffs[1:(h-1), :]; coeffs[h:h, :]]
    end
    c = c[end:-1:1, :]
    return [c[1:1, :]; repeat(c[2:end, :], inner = (2, 1))]
end

# ---------------------------------------------------------- preferences -----

"""
    techPref(TrigTech)        -> default TRIGTECH preferences (MStruct)
    techPref(TrigTech, q)     -> defaults merged with q

Port of `trigtech.techPref`.  Fields: chebfuneps (2^-52), gridType (2),
minSamples (17), maxLength (2^16), fixedLength (NaN), extrapolate (false),
sampleTest (true), refinementFunction ("nested"), happinessCheck
("standard").
"""
function techPref(::Type{TrigTech})
    return MStruct(chebfuneps = 2.0^-52,
                   gridType = 2,
                   minSamples = 17,
                   maxLength = 2^16,
                   fixedLength = NaN,
                   extrapolate = false,
                   sampleTest = true,
                   refinementFunction = "nested",
                   happinessCheck = "standard")
end
function techPref(::Type{TrigTech}, inPref::MStruct)
    outPref = techPref(TrigTech)
    for givenPref in fieldnames_m(inPref)
        if !isfield(outPref, givenPref)
            cheb_warn("CHEBFUN:TRIGTECH:techPref:unknownPref",
                      "Unrecognized input preference '$givenPref'.")
        end
    end
    return chebfunpref_mergeTechPrefs(outPref, inPref)
end
techPref(::Type{TrigTech}, ::Nothing) = techPref(TrigTech)
techPref(f::TrigTech, args...) = techPref(TrigTech, args...)

"""Port of `trigtech.parseDataInputs` (returns a copy)."""
function trigtech_parseDataInputs(data = nothing, pref = nothing)
    data = data isa MStruct ? copy(data) : MStruct()
    if !isfield(data, :vscale) || _isemptyval(data.vscale)
        data.vscale = 0.0
    end
    if !isfield(data, :hscale) || _isemptyval(data.hscale)
        data.hscale = 1.0
    end
    return data
end

# ---------------------------------------------------------- constructor -----

_tt_fixedLength(pref) = (fl = pref.fixedLength; (_isemptyval(fl) || isnan(fl)) ? nothing : Int(fl))

"""
    trigtech(op, data=nothing, pref=nothing)

MATLAB constructor `trigtech(op, data, pref)`: approximate a smooth periodic
function on [-1, 1].  `op` may be a function (evaluated pointwise; return a
vector/tuple for array-valued functions), a `VecOp`, a matrix of values at
`trigpts(TrigTech, n)` (one column per function), or `ValsCoeffs(nothing,
coeffs)` (MATLAB `{[], coeffs}`).  `data` is an MStruct with optional fields
`vscale`, `hscale`; `pref` an MStruct of tech preferences (see
`techPref(TrigTech)`) or a ChebfunPref.
"""
function trigtech(op = nothing, data = nothing, pref = nothing)
    if op === nothing || (op isa AbstractArray && isempty(op))
        return TrigTech()
    end
    data = _isemptyval(data) ? MStruct() : data
    pref = _isemptyval(pref) ? techPref(TrigTech) : techPref(TrigTech, pref)
    data = trigtech_parseDataInputs(data, pref)
    nfix = _tt_fixedLength(pref)

    # Force nonadaptive construction if PREF.FIXEDLENGTH is numeric: evaluate
    # also at x = 1 and use the average of f(-1) and f(1) for f(-1).
    if !(isnumeric_op(op) || op isa ValsCoeffs) && nfix !== nothing
        vals = evalop(op, [trigpts(TrigTech, nfix); 1.0])
        vals = _tt_averageEnds(vals)
        op = vals
    end

    obj = populate(TrigTech(), op, data, pref)

    if (isnumeric_op(op) || op isa ValsCoeffs) && nfix !== nothing
        obj = prolong(obj, nfix)
    end
    return obj
end

"""values(1,:) = 0.5*(values(1,:) + values(end,:)); values = values(1:end-1,:)"""
function _tt_averageEnds(vals::AbstractMatrix)
    T = promote_type(eltype(vals), Float64)
    out = Matrix{T}(vals[1:end-1, :])
    if size(out, 1) >= 1
        out[1, :] = 0.5 .* (vals[1, :] .+ vals[end, :])
    end
    return out
end

"""`make(TrigTech, args...)` = `trigtech(args...)` (port of trigtech.make)."""
make(::Type{TrigTech}, args...) = trigtech(args...)
make(f::TrigTech, args...) = make(TrigTech, args...)

"""Port of smoothfun/isPeriodicTech (false for non-periodic techs)."""
isPeriodicTech(f::SmoothFun) = false

"""TRIGTECH is a periodic technology."""
isPeriodicTech(f::TrigTech) = true

"""Port of `trigtech.returnValsDisc` (the trigcolloc discretization)."""
function returnValsDisc(::Type{TrigTech})
    factories = _tech_valsdisc_factories[]
    factories === nothing || return factories[3]
    cheb_error("CHEBFUN:TRIGTECH:returnValsDisc:notAvailable",
               "The trigcolloc discretization is not available.")
end

# ------------------------------------------------------------- populate -----

"""
    populate(f::TrigTech, op, data, pref) -> f

Port of @trigtech/populate.m.  Numeric `op` (values) or `ValsCoeffs` give a
non-adaptive construction; otherwise `op` is sampled on finer and finer
equispaced grids until happy.
"""
function populate(f::TrigTech, op, data = MStruct(), pref = nothing)
    f = copy(f)
    pref = pref === nothing ? techPref(TrigTech) : pref
    data = trigtech_parseDataInputs(data)

    if isnumeric_op(op) || op isa ValsCoeffs
        if isnumeric_op(op)
            f.values = op
            f.coeffs = vals2coeffs(TrigTech, f.values)
        else
            f.coeffs = op.coeffs
            f.values = coeffs2vals(TrigTech, f.coeffs)
        end
        f.ishappy = true
        vscl = mmax(data.vscale, vscale(f))
        f.isReal = mmax(abs.(imag.(f.values))) .<= 3 .* (eps() .* vscl)
        f.values = _tt_realcols(f.values, f.isReal)
        return f
    end

    # Adaptive construction.
    f.values = zeros(0, 0)
    pseudoRand = 0.376989633393435
    rndVal = evalop(op, [2 * pseudoRand - 1])
    if any(isnan, rndVal) || any(isinf, rndVal)
        cheb_error("CHEBFUN:TRIGTECH:populate:isNan",
                   "Cannot handle functions that evaluate to Inf or NaN.")
    end
    f.isReal = [isreal(v) for v in vec(rndVal)]

    ishappy = nothing
    values = zeros(0, 0)
    while true
        values, giveUp = refine(TrigTech, op, values, pref)
        f.values = values
        giveUp && break
        valuesTemp = copy(f.values)
        valuesTemp[.!isfinite.(f.values)] .= 0
        data.vscale = mmax(data.vscale, mmax(abs.(valuesTemp)))
        f.coeffs = vals2coeffs(TrigTech, f.values)
        ishappy, cutoff = happinessCheck(f, op, f.values, data, pref)
        if ishappy
            f = prolong(f, cutoff)
            break
        end
    end
    if ishappy === nothing
        cheb_error("MATLAB:UndefinedFunction", "Unrecognized function or variable 'ishappy'.")
    end
    f.ishappy = ishappy
    f.values = _tt_realcols(f.values, f.isReal)
    return f
end

# --------------------------------------------------------------- refine -----

"""
    refine(TrigTech, op, values, pref) -> (values, giveUp)

Port of @trigtech/refine.m ('nested' and 'resampling' strategies).  Uses the
top-level `trigpts` (as the MATLAB code does).
"""
function refine(::Type{TrigTech}, op, values = zeros(0, 0), pref = techPref(TrigTech))
    refFunc = pref.refinementFunction
    if (refFunc isa AbstractString || refFunc isa Symbol) && lowercase(String(refFunc)) == "nested"
        return _trigtech_refineNested(op, values, pref)
    elseif (refFunc isa AbstractString || refFunc isa Symbol) && lowercase(String(refFunc)) == "resampling"
        return _trigtech_refineResampling(op, values, pref)
    else
        cheb_error("CHEBFUN:TRIGTECH:refine", "No user defined refinement options allowed")
    end
end

function _trigtech_refineResampling(op, values, pref)
    if isempty(values)
        n = 2.0^ceil(log2(pref.minSamples - 1))
    else
        pow = log2(size(values, 1))
        if pow == floor(pow) && pow > 5
            n = 3 * 2.0^(pow - 1)
        else
            n = 2.0^(floor(pow) + 1)
        end
    end
    if n > pref.maxLength
        return values, true
    end
    x = [trigpts(Int(n)); 1.0]
    vals = evalop(op, x)
    return _tt_averageEnds(vals), false
end

function _trigtech_refineNested(op, values, pref)
    if isempty(values)
        return _trigtech_refineResampling(op, values, pref)
    end
    n = 2 * size(values, 1)
    if n > pref.maxLength
        return values, true
    end
    x = trigpts(n)
    x = x[2:2:n]
    newvals = evalop(op, x)
    T = promote_type(eltype(values), eltype(newvals))
    out = Matrix{T}(undef, n, size(values, 2))
    out[1:2:n, :] = values
    out[2:2:n, :] = newvals
    return out, false
end

# ------------------------------------------------------------ happiness -----

"""
    happinessCheck(f::TrigTech, op, values, data, pref) -> (ishappy, cutoff)

Port of @trigtech/happinessCheck.m.
"""
function happinessCheck(f::TrigTech, op = nothing, values = nothing, data = nothing, pref = nothing)
    if pref === nothing
        if op isa MStruct && values === nothing && data === nothing
            pref = op
            op = nothing
        else
            pref = techPref(TrigTech)
        end
    end
    values = values === nothing ? zeros(0, 0) : values
    data = trigtech_parseDataInputs(data)
    data.vscale = mmax(data.vscale, vscale(f))

    hc = pref.happinessCheck
    if hc isa AbstractString || hc isa Symbol
        h = lowercase(String(hc))
        if h == "standard"
            ishappy, cutoff = standardCheck(f, values, data, pref)
        elseif h == "classic"
            ishappy, cutoff = classicCheck(f, values, data, pref)
        elseif h == "plateau"
            ishappy, cutoff = plateauCheck(f, values, data, pref)
        elseif h == "strict"
            cheb_error("CHEBFUN:TRIGTECH:happinessCheck:strictCheck",
                       "Strict check not implemented for TRIGTECH.  Please use classic check.")
        elseif h == "loose"
            cheb_error("CHEBFUN:TRIGTECH:happinessCheck:looseCheck",
                       "Loose check not implemented for TRIGTECH.  Please use classic check.")
        else
            cheb_error("CHEBFUN:TRIGTECH:happinessCheck:unknown",
                       "Unknown happinessCheck '$hc'.")
        end
    else
        ishappy, cutoff = hc(f, values, data, pref)
    end

    # Check also that sampleTest is happy:
    if ishappy && op !== nothing && !isnumeric_op(op) && _tt_true(pref.sampleTest)
        ishappy = sampleTest(op, f, pref)
        if !ishappy
            cutoff = size(f.values, 1)
        end
    end
    return ishappy, cutoff
end

"""
    standardCheck(f::TrigTech, values, data, pref) -> (ishappy, cutoff)

Port of @trigtech/standardCheck.m (standardChop applied to the paired
coefficients |c_k| + |c_-k|; CUTOFF is always odd).
"""
function standardCheck(f::TrigTech, values = nothing, data = nothing, pref = nothing)
    coeffs = abs.(f.coeffs[end:-1:1, :])
    n, m = size(coeffs)
    if values === nothing || isempty(values)
        values = coeffs2vals(TrigTech, f.coeffs)
    end
    if values isa AbstractVector
        values = reshape(values, :, 1)
    end
    coeffs = _tt_pairCoeffs(coeffs)

    if mtrue(many(isnan.(coeffs)))
        cheb_error("CHEBFUN:TRIGTECH:standardCheck:nanEval",
                   "Function returned NaN when evaluated.")
    end

    if pref === nothing
        tol = techPref(TrigTech).chebfuneps
    elseif pref isa Number || pref isa AbstractArray
        tol = pref
    else
        tol = pref.chebfuneps
    end
    tol = rowmat(tol)
    if size(tol, 2) != m
        tol = ones(1, m) .* mmaximum(vec(tol))
    end

    data = trigtech_parseDataInputs(data)
    nrmf = mmaximum(abs.(values); dims = 1)
    tol = tol .* data.vscale ./ nrmf

    ishappy = falses(m)
    cutoff = zeros(Int, m)
    for k in 1:m
        cutoff[k] = standardChop(coeffs[:, k], tol[k])
        ishappy[k] = cutoff[k] < n
        if iseven(cutoff[k])
            cutoff[k] = cutoff[k] ÷ 2
        else
            cutoff[k] = (cutoff[k] - 1) ÷ 2
        end
        ishappy[k] || break
    end
    return all(ishappy), 2 * maximum(cutoff) + 1
end

"""
    classicCheck(f::TrigTech, values, data, pref) -> (ishappy, cutoff)

Port of @trigtech/classicCheck.m (the Chebfun v4 happiness test).
"""
function classicCheck(f::TrigTech, values = nothing, data = nothing, pref = nothing)
    n = length(f)
    ishappy = false
    if pref === nothing
        epslevel = techPref(TrigTech).chebfuneps
    elseif pref isa Number || pref isa AbstractArray
        epslevel = pref
    else
        epslevel = pref.chebfuneps
    end
    epslevel = rowmat(epslevel)
    if length(epslevel) == 1
        epslevel = fill(epslevel[1], 1, size(f.coeffs, 2))
    end

    if n < 2
        return false, n
    end

    data = trigtech_parseDataInputs(data)
    vscl = rowmat(data.vscale)
    if mmaximum(vec(vscl)) == 0
        return true, 1
    elseif any(isinf, vscl)
        return false, n
    end
    vscl = map(v -> v == 0 ? eps() : v, vscl)
    data.vscale = vscl

    if any(isnan, f.coeffs)
        cheb_error("CHEBFUN:FUN:classicCheck:NaNeval", "Function returned NaN when evaluated.")
    end

    if values === nothing || isempty(values)
        values = coeffs2vals(TrigTech, f.coeffs)
    end
    if values isa AbstractVector
        values = reshape(values, :, 1)
    end

    absCoeffs = abs.(f.coeffs[end:-1:1, :])
    if iseven(n)
        h = n ÷ 2
        cf = [absCoeffs[n:n, :]; absCoeffs[(n-1):-1:(h+1), :] .+ absCoeffs[1:(h-1), :]; absCoeffs[h:h, :]]
    else
        h = (n + 1) ÷ 2
        cf = [absCoeffs[n:-1:(h+1), :] .+ absCoeffs[1:(h-1), :]; absCoeffs[h:h, :]]
    end
    nc = size(cf, 1)

    ac = abs.(cf) ./ vscl

    testLength, epslevel = _trigtech_happinessRequirements(values, cf,
                                                          trigpts(TrigTech, length(f)), data, epslevel)

    if all(mmax(ac[1:testLength, :]) .< epslevel)
        ishappy = true
        rowsWithLargeCoeffs = vec(any(ac .>= epslevel; dims = 2))
        Tloc = findfirst(rowsWithLargeCoeffs)
        if Tloc === nothing
            return true, 1
        end
        Tloc = Tloc - 1
        t = 0.25 * eps() .* ones(1, size(ac, 2))
        ac = ac[1:Tloc, :]
        for k in 1:size(ac, 1)
            ind = vec(ac[k:k, :] .< t)
            ac[k, ind] = t[1, ind]
            ind = vec(ac[k:k, :] .>= t)
            t[1, ind] = ac[k, ind]
        end
        bang = mlog(1e3 .* (epslevel ./ ac))
        buck = nc .- (1:Tloc)
        Tbpb = bang ./ buck
        sub = Tbpb[3:Tloc, :]
        if size(sub, 1) == 1
            perColTchop = [mfindmax(vec(sub))[2]]
        else
            perColTchop = [mfindmax(view(sub, :, j))[2] for j in axes(sub, 2)]
        end
        Tchop = minimum(perColTchop)
        cutoff = nc - Tchop - 2
        cutoff = 2 * cutoff - 1
    else
        cutoff = nc
    end
    return ishappy, cutoff
end

function _trigtech_happinessRequirements(values, coeffs, x, data, epslevel)
    n = size(coeffs, 1)
    minPrec = 1e-4
    testLength = min(n, max(3, Int(mround((n - 1) / 8))))
    tailErr = eps() * testLength
    tailErr = min(tailErr, minPrec)
    dy = Base.diff(values; dims = 1)
    dx = Base.diff(x) * ones(1, size(values, 2))
    gradEst = mmax(abs.(dy ./ dx))
    condEst = eps.(data.hscale) ./ data.vscale .* gradEst
    condEst = mmin(condEst, minPrec)
    epslevel = mmax(mmax(epslevel, condEst), tailErr)
    return testLength, epslevel
end

"""Port of @trigtech/plateauCheck.m (calls classicCheck)."""
plateauCheck(f::TrigTech, values = nothing, data = nothing, pref = nothing) =
    classicCheck(f, values, data, pref)

"""
    sampleTest(op, f::TrigTech, pref) -> Bool

Port of @trigtech/sampleTest.m: compare `op` and `f` at two points.
"""
function sampleTest(op, f::TrigTech, pref)
    tol = sqrt(max(pref.chebfuneps, eps()))
    tol = tol .* mmax(vscale(f))
    xeval = [-0.357998918959666, 0.036785641195074]
    vFun = _tt_fevalmat(f, xeval)
    vOp = evalop(op, xeval)
    err = abs.(vOp .- vFun)
    return all(mmax(err) .<= tol)
end

# -------------------------------------------------------- static methods -----

"""
    trigpts(TrigTech, n)                  -> x   (n equispaced points in [-1, 1))
    x, w = trigpts(TrigTech, n; nargout=2)  (also trapezoidal weights)

Port of the static method `trigtech.trigpts`.
"""
function trigpts(::Type{TrigTech}, n::Real; nargout::Int = 1)
    if n <= 0
        return nargout > 1 ? (Float64[], Float64[]) : Float64[]
    end
    n = Int(n)
    x = _trigtech_mlinspace(-1.0, 1.0, n + 1)
    x = x[1:end-1]
    nargout > 1 && return x, quadwts(TrigTech, n)
    return x
end

"""Trapezoidal-rule weights for `trigpts(TrigTech, n)` (port of
trigtech.quadwts; returned as a Vector)."""
quadwts(::Type{TrigTech}, n::Real) = fill(2 / n, max(Int(n), 0))

"""
    vals2coeffs(TrigTech, values)

Port of @trigtech/vals2coeffs.m: values at `trigpts(TrigTech, n)` to the n
complex-exponential coefficients (exactly real for exactly hermitian values,
exactly imaginary for skew-hermitian values).
"""
function vals2coeffs(::Type{TrigTech}, values::AbstractMatrix)
    n = size(values, 1)
    n <= 1 && return floatmat(values)
    vals = [values; values[1:1, :]]
    rv = conj.(vals[end:-1:1, :])
    isHerm = vec(mmaximum(abs.(vals .- rv); dims = 1) .== 0)
    isSkew = vec(mmaximum(abs.(vals .+ rv); dims = 1) .== 0)
    coeffs = (1 / n) .* fftshift(_tt_fft(values), 1)
    coeffs[:, isHerm] = real.(coeffs[:, isHerm])
    coeffs[:, isSkew] = im .* (imag.(coeffs[:, isSkew]) .+ 0.0)
    phase = _tt_evenOddFix(n)
    if eltype(coeffs) <: Complex
        # Keep the real cross term and clear imaginary zero signs as in MATLAB.
        coeffs = complex.(real.(coeffs) .* phase .- 0.0 .* imag.(coeffs),
                          imag.(coeffs) .* phase .+ 0.0)
    else
        coeffs = coeffs .* phase
    end
    return floatmat(coeffs)
end
vals2coeffs(T::Type{TrigTech}, values::AbstractVector) = vals2coeffs(T, reshape(values, :, 1))
vals2coeffs(::Type{TrigTech}, values::Number) = values

"""
    coeffs2vals(TrigTech, coeffs)

Port of @trigtech/coeffs2vals.m: inverse of `vals2coeffs(TrigTech, ...)`.
"""
function coeffs2vals(::Type{TrigTech}, coeffs::AbstractMatrix)
    n = size(coeffs, 1)
    n <= 1 && return floatmat(coeffs)
    coeffs = coeffs .* _tt_evenOddFix(n)
    isHerm = vec(mmaximum(abs.(imag.(coeffs)); dims = 1) .== 0)
    isSkew = vec(mmaximum(abs.(real.(coeffs)); dims = 1) .== 0)
    values = _tt_ifft(ifftshift(n .* coeffs, 1))
    vals = [values; values[1:1, :]]
    fv = conj.(vals[end:-1:1, :])
    hermvals = (vals .+ fv) ./ 2
    skewvals = (vals .- fv) ./ 2
    T = promote_type(eltype(values), eltype(hermvals))
    values = Matrix{T}(values)
    values[:, isHerm] = hermvals[1:end-1, isHerm]
    values[:, isSkew] = skewvals[1:end-1, isSkew]
    return floatmat(values)
end
coeffs2vals(T::Type{TrigTech}, coeffs::AbstractVector) = coeffs2vals(T, reshape(coeffs, :, 1))
coeffs2vals(::Type{TrigTech}, coeffs::Number) = coeffs

"""
    alias(TrigTech, coeffs, m)

Port of @trigtech/alias.m: alias the Fourier coefficients (columns of
`coeffs`) onto an m-point equispaced grid (zero padding if m > n).
"""
function alias(::Type{TrigTech}, coeffs::AbstractMatrix, m::Integer)
    n = size(coeffs, 1)
    nc = size(coeffs, 2)
    if m > n
        k = cld(m - n, 2)
        z = zeros(eltype(coeffs), k, nc)
        if iseven(n)
            coeffs = [coeffs[1:1, :] ./ 2; coeffs[2:n, :]; coeffs[1:1, :] ./ 2]
            coeffs = [z; coeffs; z[1:end-1, :]]
            if isodd(m)
                coeffs = coeffs[2:end, :]
            end
        else
            coeffs = [z; coeffs; z]
            if iseven(m)
                coeffs = coeffs[1:end-1, :]
            end
        end
        return coeffs
    end

    if iseven(n)
        coeffs = [0.5 .* coeffs[1:1, :]; coeffs[2:end, :]]
        coeffs = [coeffs; coeffs[1:1, :]]
        n = n + 1
    end

    if isodd(m)
        if m == 1
            h = (n - 1) ÷ 2
            constCoeffs = coeffs[h+1:h+1, :]
            posCoeffs = coeffs[h:-1:1, :]
            negCoeffs = coeffs[h+2:n, :]
            e = ones(1, cld(n - 1, 2))
            e[1:2:end] .= -1
            return constCoeffs .+ (e * posCoeffs .+ e * negCoeffs)
        else
            m2 = (m - 1) ÷ 2
            n2 = (n - 1) ÷ 2
            aliasedCoeffs = coeffs[n2-m2+1:n2+m2+1, :]
            for j in (-n2):(-m2-1)
                k = mod(j + m2 + 1, -m) + m2
                sgn = iseven(mod(j + k, 2)) ? 1.0 : -1.0
                iK = k + m2 + 1
                iJ = j + n2 + 1
                aliasedCoeffs[iK, :] = aliasedCoeffs[iK, :] .+ sgn .* coeffs[iJ, :]
                iK = -k + m2 + 1
                iJ = -j + n2 + 1
                aliasedCoeffs[iK, :] = aliasedCoeffs[iK, :] .+ sgn .* coeffs[iJ, :]
            end
            return aliasedCoeffs
        end
    else
        m2 = m ÷ 2
        n2 = (n - 1) ÷ 2
        aliasedCoeffs = coeffs[n2+1-m2:n2+m2, :]
        aliasedCoeffs = [aliasedCoeffs; -aliasedCoeffs[1:1, :]]
        for j in (-n2):(-m2)
            k = mod(j + m2, -m) + m2
            iK = k + m2 + 1
            iJ = j + n2 + 1
            aliasedCoeffs[iK, :] = aliasedCoeffs[iK, :] .+ coeffs[iJ, :]
            iK = -k + m2 + 1
            iJ = -j + n2 + 1
            aliasedCoeffs[iK, :] = aliasedCoeffs[iK, :] .+ coeffs[iJ, :]
        end
        aliasedCoeffs[1, :] = aliasedCoeffs[1, :] .+ aliasedCoeffs[end, :]
        return aliasedCoeffs[1:end-1, :]
    end
end
alias(T::Type{TrigTech}, coeffs::AbstractVector, m::Integer) = alias(T, reshape(coeffs, :, 1), m)

"""
    diffmat(TrigTech, n, p=1)

Port of @trigtech/diffmat.m: the n x n Fourier differentiation matrix of
order p (values at n equispaced points in [0, 2*pi)).
"""
function diffmat(::Type{TrigTech}, n::Integer, p::Integer = 1)
    h = 2 * pi / n
    sgn = [iseven(k) ? 1.0 : -1.0 for k in 1:(n-1)]
    n1 = floor(Int, (n - 1) / 2)
    n2 = ceil(Int, (n - 1) / 2)
    v = collect(1:n2) .* h ./ 2
    if p == 0
        return eye(n)
    end
    if p == 1
        if rem(n, 2) != 0
            tmp = csc.(v)
            col = [0.0; (pi / 2) .* sgn .* [tmp; reverse(tmp[1:n1])]]
        else
            tmp = cot.(v)
            col = [0.0; (pi / 2) .* sgn .* [tmp; -reverse(tmp[1:n1])]]
        end
        row = -col
    elseif p == 2
        if rem(n, 2) != 0
            tmp = csc.(v) .* cot.(v)
            col = pi^2 .* [-pi^2 / (3 * h^2) + 1 / 12; -0.5 .* sgn .* [tmp; -reverse(tmp[1:n1])]]
        else
            tmp = csc.(v) .^ 2
            col = pi^2 .* [-pi^2 / (3 * h^2) - 1 / 6; -0.5 .* sgn .* [tmp; reverse(tmp[1:n1])]]
        end
        row = col
    else
        n3 = rem(n + 1, 2) == 1 ? [(-n / 2) * rem(p + 1, 2)] : Float64[]
        waveNumber = im .* [collect(0.0:n1); n3; collect(-n1:-1.0)]
        e1 = zeros(n)
        e1[1] = 1.0
        col = mpower(Float64(pi), p) .* real.(vec(_tt_ifft(reshape(waveNumber .^ p, :, 1) .* _tt_fft(reshape(e1, :, 1)))))
        if rem(p, 2) != 0
            col = [0.0; col[2:n]]
            row = -col
        else
            row = col
        end
    end
    return toeplitz(col, row)
end

"""
    tensorGrid(TrigTech, N, dom)

Port of @trigtech/tensorGrid.m: equispaced tensor grid in 1D, 2D or 3D
(uses the top-level `trigpts(n, dom)`).  Returns a vector of points (1D) or a
vector of `ndgrid` arrays.
"""
function tensorGrid(::Type{TrigTech}, N, dom)
    dim = length(N)
    if dim == 1
        return trigpts(Int(N[1]), dom[1:2])
    elseif dim == 2
        xx = trigpts(Int(N[1]), dom[1:2])
        yy = trigpts(Int(N[2]), dom[3:4])
        return [[x for x in xx, y in yy], [y for x in xx, y in yy]]
    else
        xx = trigpts(Int(N[1]), dom[1:2])
        yy = trigpts(Int(N[2]), dom[3:4])
        zz = trigpts(Int(N[3]), dom[5:6])
        return [[x for x in xx, y in yy, z in zz], [y for x in xx, y in yy, z in zz],
                [z for x in xx, y in yy, z in zz]]
    end
end
