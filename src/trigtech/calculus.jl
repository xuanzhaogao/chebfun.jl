# Calculus, length changes, composition and linear algebra for @trigtech.
# (Ported from @trigtech/{sum,cumsum,diff,simplify,prolong,compose,restrict,
#  circconv,circshift,innerProduct,qr}.m)

# ------------------------------------------------------------------- sum -----

"""
    sum(f::TrigTech)        -> 1 x m row: integral over [-1, 1]
    sum(f::TrigTech, 2)     -> TRIGTECH: sum of the columns

Port of @trigtech/sum.m.
"""
function sum(f::TrigTech, dim::Integer = 1)
    n = size(f.values, 1)
    if dim == 2
        f = copy(f)
        f.values = sum(f.values; dims = 2)
        f.coeffs = sum(f.coeffs; dims = 2)
        f.isReal = all(f.isReal)
        return f
    end
    isempty(f) && return Float64[]
    out = 2 .* f.coeffs[floor(Int, (n + 2) / 2):floor(Int, (n + 2) / 2), :]
    return _tt_realcols(out, f.isReal)
end

# ---------------------------------------------------------------- cumsum -----

"""
    cumsum(f::TrigTech, m=1, dim=1)

Port of @trigtech/cumsum.m: the m-th indefinite integral with value 0 at -1
(only for functions with zero mean), or (dim = 2) cumulative sums of the
columns.
"""
function cumsum(f::TrigTech, m = nothing, dim::Integer = 1)
    isempty(f) && return f
    if _isemptyval(m)
        m = 1
    elseif m == 0
        return f
    end
    if dim == 1
        return _trigtech_cumsumContinuousDim(f, m)
    else
        return _trigtech_cumsumFiniteDim(f, m)
    end
end

function _trigtech_cumsumContinuousDim(f::TrigTech, m)
    c = Matrix{ComplexF64}(f.coeffs)
    numCoeffs = size(c, 1)
    fIsEven = iseven(numCoeffs)
    ind = fIsEven ? numCoeffs ÷ 2 + 1 : (numCoeffs + 1) ÷ 2
    if any(abs.(c[ind:ind, :]) .> 1e1 .* vscale(f) .* eps())
        cheb_error("CHEBFUN:TRIGTECH:cumsum:meanNotZero",
                   "Indefinite integrals are only possible for TRIGTECH objects with zero mean.")
    end
    if fIsEven
        c[numCoeffs÷2+1, :] .= 0
        c[1, :] = 0.5 .* c[1, :]
        c = [c; c[1:1, :]]
        highestDegree = numCoeffs ÷ 2
    else
        c[(numCoeffs+1)÷2, :] .= 0
        highestDegree = (numCoeffs - 1) ÷ 2
    end
    sumIndicies = collect((-highestDegree):highestDegree)
    integrationFactor = ((-im) ./ sumIndicies ./ pi) .^ m
    integrationFactor[highestDegree+1] = 0
    c = c .* integrationFactor
    if isodd(m) && fIsEven
        c[1, :] .= 0
        c[numCoeffs+1, :] .= 0
    end
    sgn = [iseven(k) ? 1.0 : -1.0 for k in sumIndicies]
    c[highestDegree+1, :] = -vec(sum(c .* sgn; dims = 1))
    if fIsEven
        c = c[1:end-1, :]
    end
    f = copy(f)
    f.values = _tt_realcols(coeffs2vals(TrigTech, c), f.isReal)
    f.coeffs = c
    f = simplify(f)
    lv = rowmat(get(f, :lval))
    f = copy(f)
    C = Matrix{promote_type(eltype(f.coeffs), eltype(lv))}(f.coeffs)
    C[1, :] = C[1:1, :] .- lv
    f.coeffs = C
    f.values = f.values .- lv
    return f
end

function _trigtech_cumsumFiniteDim(f::TrigTech, m)
    f = copy(f)
    for _ in 1:m
        f.values = cumsum(f.values; dims = 2)
        f.coeffs = cumsum(f.coeffs; dims = 2)
    end
    return f
end

# ------------------------------------------------------------------ diff -----

"""
    diff(f::TrigTech, k=1, dim=1)

Port of @trigtech/diff.m: k-th derivative (dim = 1) or k-th difference of
the columns (dim = 2).
"""
function diff(f::TrigTech, k = nothing, dim::Integer = 1)
    isempty(f) && return f
    if _isemptyval(k)
        k = 1
    elseif k == 0
        return f
    end
    if dim == 1
        return _trigtech_diffContinuousDim(f, k)
    else
        return _trigtech_diffFiniteDim(f, k)
    end
end

function _trigtech_diffFiniteDim(f::TrigTech, k)
    if k >= size(f, 2)
        return TrigTech()
    end
    f = copy(f)
    for _ in 1:k
        f.values = Base.diff(f.values; dims = 2)
        f.coeffs = Base.diff(f.coeffs; dims = 2)
        f.isReal = .!(Base.diff(Int.(.!f.isReal)) .!= 0)
    end
    return f
end

function _trigtech_diffContinuousDim(f::TrigTech, k)
    N = size(f.coeffs, 1)
    c = f.coeffs
    waveNumber = isodd(N) ? collect((-(N - 1) ÷ 2):((N - 1) ÷ 2)) : collect((-N ÷ 2):(N ÷ 2 - 1))
    c = c .* ((im * pi) .* waveNumber) .^ k
    v = coeffs2vals(TrigTech, c)
    v = _tt_realcols(v, f.isReal)
    f = copy(f)
    f.coeffs = c
    f.values = v
    return f
end

# -------------------------------------------------------------- simplify -----

"""
    simplify(f::TrigTech, tol=chebfuneps)

Port of @trigtech/simplify.m: remove trailing Fourier coefficients below the
relative tolerance `tol` (via standardChop on the paired coefficients).
"""
function simplify(f::TrigTech, tol = nothing)
    isempty(f) && return f
    f.ishappy || return f
    nold = length(f)
    N = max(17, Int(mround(nold * 1.25 + 5)))
    f = prolong(f, N)
    coeffs = abs.(f.coeffs[end:-1:1, :])
    n, m = size(coeffs)
    coeffs = vals2coeffs(TrigTech, coeffs2vals(TrigTech, coeffs))
    if tol === nothing
        tol = techPref(TrigTech).chebfuneps
    end
    tol = rowmat(tol)
    if size(tol, 2) != m
        tol = mmaximum(vec(tol)) .* ones(1, m)
    end
    isEven = iseven(n)
    coeffs = _tt_pairCoeffs(coeffs)
    cutoff = 1
    for k in 1:m
        cutoff = max(cutoff, standardChop(coeffs[:, k], tol[k]))
    end
    cutoff = min(cutoff, nold)
    cutoff = iseven(cutoff) ? cutoff ÷ 2 + 1 : (cutoff - 1) ÷ 2 + 1
    coeffs = f.coeffs
    if isEven
        coeffs = [0.5 .* coeffs[1:1, :]; coeffs[2:n, :]; 0.5 .* coeffs[1:1, :]]
        n = n + 1
    end
    mid = (n + 1) ÷ 2
    f = copy(f)
    f.coeffs = coeffs[mid-cutoff+1:mid+cutoff-1, :]
    f.values = coeffs2vals(TrigTech, f.coeffs)
    return f
end

# ---------------------------------------------------------------- prolong ----

"""
    prolong(f::TrigTech, nOut)

Port of @trigtech/prolong.m: change the length of f to nOut by zero padding
or truncating the Fourier coefficients.
"""
function prolong(f::TrigTech, nOut::Integer)
    n = length(f)
    nOut == n && return f
    coeffs = f.coeffs
    if iseven(n)
        coeffs = [0.5 .* coeffs[1:1, :]; coeffs[2:end, :]; 0.5 .* coeffs[1:1, :]]
        n = n + 1
    end
    f = copy(f)
    if nOut == n
        f.coeffs = coeffs
    elseif nOut > n
        kup = cld(nOut - n, 2)
        kdown = fld(nOut - n, 2)
        nc = size(coeffs, 2)
        f.coeffs = [zeros(eltype(coeffs), kup, nc); coeffs; zeros(eltype(coeffs), kdown, nc)]
    else
        kup = fld(n - nOut, 2)
        kdown = cld(n - nOut, 2)
        coeffs = coeffs[kup+1:end-kdown, :]
        if kup < kdown
            coeffs = [2 .* coeffs[1:1, :]; coeffs[2:end, :]]
        end
        f.coeffs = coeffs
    end
    f.values = _tt_realcols(coeffs2vals(TrigTech, f.coeffs), f.isReal)
    return f
end
prolong(f::TrigTech, nOut::Real) = prolong(f, Int(nOut))

# ---------------------------------------------------------------- compose ----

_tt_applyop(op::TrigTech, V) = _tt_tomat(feval(op, V), size(V, 1))
_tt_applyop(op::VecOp, V) = op.f(V)
_tt_applyop(op, V) = applyelem(op, V)
_tt_applyop(op::VecOp, V, W) = op.f(V, W)
_tt_applyop(op, V, W) = applyelem(op, V, W)
_tt_tomat(y::Number, n) = fill(y, 1, 1)
_tt_tomat(y::AbstractVector, n) = reshape(y, :, 1)
_tt_tomat(y::AbstractMatrix, n) = y

"""
    compose(f::TrigTech, op, g=nothing, data=nothing, pref=nothing)

Port of @trigtech/compose.m: construct `op(f)` (or `op(f, g)`); if `op` is
a TRIGTECH, construct `op ∘ f`.
"""
function compose(f::TrigTech, op, g = nothing, data = nothing, pref = nothing)
    pref = pref === nothing ? techPref(TrigTech) : techPref(TrigTech, pref)
    data = data isa MStruct ? data : MStruct()
    nfuns = _tt_isemptyarg(g) ? 1 : 2
    pref.minSamples = max(pref.minSamples, length(f))
    pref.chebfuneps = max(pref.chebfuneps, eps())
    pref.sampleTest = false
    if nfuns == 2
        if size(f, 2) != size(g, 2)
            cheb_error("CHEBFUN:TRIGTECH:compose:dim", "Matrix dimensions must agree.")
        end
        pref.minSamples = max(pref.minSamples, length(g))
    elseif op isa TrigTech
        if size(op, 2) > 1 && size(f, 2) > 1
            cheb_error("CHEBFUN:TRIGTECH:compose:arrval",
                       "Cannot compose two array-valued TRIGTECH objects.")
        end
        if norm(vec(f.values), Inf) > 1 + 2 * eps()
            cheb_error("CHEBFUN:TRIGTECH:compose:range",
                       "The range of f is not contained in the domain of g.")
        end
        pref.minSamples = max(pref.minSamples, length(op))
    end
    if pref.refinementFunction isa Union{AbstractString,Symbol}
        if nfuns == 1
            newop = VecOp(x -> _tt_applyop(op, _tt_fevalmat(f, x)))
        else
            newop = VecOp(x -> _tt_applyop(op, _tt_fevalmat(f, x), _tt_fevalmat(g, x)))
        end
    else
        newop = op
    end
    h = make(TrigTech, newop, data, pref)
    if !h.ishappy
        cheb_warn("TRIGTECH:TRIGTECH:compose:convfail",
                  "Composition with $(op) failed to converge with $(length(h)) points.")
    end
    return h
end

# --------------------------------------------------------------- restrict ----

"""
    restrict(f::TrigTech, s)

Port of @trigtech/restrict.m: restrict f to the subinterval [s(1), s(end)] of
[-1, 1] and rescale to [-1, 1] (the result must be periodic).
"""
function restrict(f::TrigTech, s)
    isempty(f) && return f
    s = Float64.(vec(collect(s)))
    if s[1] < -1 || s[end] > 1 || any(Base.diff(s) .<= 0)
        cheb_error("TRIGTECH:restrict:badinterval", "Not a valid interval.")
    elseif length(s) == 2 && s == [-1.0, 1.0]
        return f
    end
    numInts = length(s) - 1
    if numInts > 1
        cheb_error("CHEBFUN:TRIGTECH:restrict:multIntervals",
                   "Cannot restrict a TRIGTECH to multiple intervals.")
    end
    s1 = s[1]
    s2 = s[end]
    op = VecOp(x -> _tt_fevalmat(f, (0.5 .* [1 .- x  1 .+ x]) * [s1; s2]))
    data = MStruct(vscale = vscale(f))
    pref = techPref(TrigTech)
    pref.minSamples = min(length(f), pref.minSamples)
    F = make(TrigTech, op, data, pref)
    if f.ishappy && !F.ishappy
        cheb_error("CHEBFUN:TRIGTECH:restrict:notPeriodic",
                   "Restrict failed. Perhaps f is not periodic in [s(1), s(2)]?")
    end
    return F
end

# ------------------------------------------------------- circshift/circconv --

"""
    circshift(f::TrigTech, a)

Port of @trigtech/circshift.m: the function x -> f(x - a), shifted
circularly on [-1, 1].
"""
function Base.circshift(f::TrigTech, a::Number)
    n, m = size(f)
    a == 0 && return f
    if isodd(n)
        ks = (-(n - 1) ÷ 2):((n - 1) ÷ 2)
    else
        ks = (-n ÷ 2):(n ÷ 2 - 1)
    end
    base = exp(-im * pi * a)
    even_odd_fix = [base^k for k in ks]
    f = copy(f)
    f.coeffs = f.coeffs .* even_odd_fix
    f.values = coeffs2vals(TrigTech, f.coeffs)
    if !isreal(a)
        f.isReal = falses(size(f.coeffs, 2))
    end
    f.values = _tt_realcols(f.values, f.isReal)
    return f
end
function Base.circshift(f::TrigTech, a::AbstractArray)
    length(a) > 1 && cheb_error("CHEBFUN:TRIGTECH:circshift", "Only scalar-valued shifts are allowed")
    return circshift(f, a[1])
end

"""
    circconv(f::TrigTech, g::TrigTech)

Port of @trigtech/circconv.m: circular convolution of f and g on [-1, 1].
"""
function circconv(f::TrigTech, g::TrigTech)
    if isempty(f) || isempty(g)
        return TrigTech()
    end
    if size(f, 2) > 1 || size(g, 2) > 1
        cheb_error("CHEBFUN:TRIGTECH:conv:array", "No support for array-valued TRIGTECH objects.")
    end
    nf = size(f.coeffs, 1)
    ng = size(g.coeffs, 1)
    if nf > ng
        g = prolong(g, nf)
    elseif nf < ng
        f = prolong(f, ng)
    end
    n = size(f.coeffs, 1)
    g = circshift(g, -1)
    f = copy(f)
    f.values = (2 / n) .* _tt_ifft(_tt_fft(f.values) .* _tt_fft(g.values))
    f.coeffs = vals2coeffs(TrigTech, f.values)
    f = simplify(f)
    f = copy(f)
    f.ishappy = f.ishappy && g.ishappy
    f.isReal = [all(f.isReal) && all(g.isReal)]
    f.values = _tt_realcols(f.values, f.isReal)
    if f.ishappy
        f = simplify(f)
    end
    return f
end

# ----------------------------------------------------------- innerProduct ----

"""
    innerProduct(f::TrigTech, g::TrigTech)

Port of @trigtech/innerProduct.m: the matrix of L2 inner products
`(f_i, g_j)` over [-1, 1] (conjugate-linear in f).
"""
function innerProduct(f::TrigTech, g::TrigTech)
    (isempty(f) || isempty(g)) && return zeros(0, 0)
    n = length(f) + length(g)
    f = prolong(f, n)
    g = prolong(g, n)
    w = quadwts(TrigTech, n)
    out = (w .* f.values)' * g.values
    id = Float64.(f.isReal) * transpose(Float64.(g.isReal)) .!= 0
    if !(eltype(out) <: Real) && any(id)
        out = Matrix{eltype(out)}(out)
        out[id] = real.(out[id])
        out = narrowreal(out)
    end
    if isequal(f, g)
        dout = Diagonal(diag(out))
        out = out - dout + abs.(dout)
    end
    return Matrix(out)
end
function innerProduct(f::TrigTech, g::_TTNum)
    _tt_isemptyarg(g) && return zeros(0, 0)
    cheb_error("CHEBFUN:TRIGTECH:innerProduct:input",
               "innerProduct() only operates on two TRIGTECH objects.")
end
function innerProduct(f::_TTNum, g::TrigTech)
    (_tt_isemptyarg(f) || isempty(g)) && return zeros(0, 0)
    cheb_error("CHEBFUN:TRIGTECH:innerProduct:input",
               "innerProduct() only operates on two TRIGTECH objects.")
end

# --------------------------------------------------------------------- qr ----

"""
    Q = qr(f::TrigTech, outputFlag=nothing, methodFlag=nothing)
    Q, R = qr(f, ...; nargout=2)
    Q, R, E = qr(f, ...; nargout=3)

Port of @trigtech/qr.m: QR factorisation of an array-valued TRIGTECH
(columns of Q orthonormal w.r.t. the L2 inner product on [-1, 1]).
`methodFlag = "householder"` uses `abstractQR`; otherwise the values are
factorised with LAPACK (with column pivoting when nargout == 3).  With
`outputFlag = "vector"` (or 0) E is a permutation vector, else a matrix.
"""
function qr(f::TrigTech, outputFlag = nothing, methodFlag = nothing; nargout::Int = 1)
    if isempty(f)
        return nargout == 1 ? f : (nargout == 2 ? (f, zeros(0, 0)) : (f, zeros(0, 0), zeros(0, 0)))
    end
    defaultMethod = "built-in"
    defaultOutput = "matrix"
    methodFlag = _isemptyval(methodFlag) ? defaultMethod : methodFlag
    outputFlag = _isemptyval(outputFlag) ? defaultOutput : outputFlag

    if size(f, 2) == 1
        R = sqrt.(innerProduct(f, f))
        Q = rdivide(f, R)
        nargout == 1 && return Q
        nargout == 2 && return Q, R
        return Q, R, 1
    end

    if methodFlag isa Union{AbstractString,Symbol} && lowercase(String(methodFlag)) == "householder"
        Q, R, E = _trigtech_qr_householder(f, outputFlag, nargout)
    else
        Q, R, E = _trigtech_qr_builtin(f, outputFlag, nargout)
    end
    nargout == 1 && return Q
    nargout == 2 && return Q, R
    return Q, R, E
end

function _trigtech_qr_householder(f::TrigTech, flag, nargout)
    n, numCols = size(f)
    tol = mmax(eps() .* vscale(f))
    newN = 2 * max(n, numCols)
    A = get(prolong(f, newN), :values)
    x = trigpts(TrigTech, newN)
    w = quadwts(TrigTech, newN)
    ip = (a, b) -> transpose(w) * (conj.(a) .* b)
    E1 = cos.(pi .* x .* transpose(0:floor(Int, numCols / 2)))
    E1[:, 1] = E1[:, 1] ./ sqrt(2)
    E2 = sin.(pi .* x .* transpose(1:(ceil(Int, numCols / 2)-1)))
    E = zeros(size(A))
    E[:, [1; 2:2:size(E, 2)]] = E1
    E[:, 3:2:size(E, 2)] = E2
    Q, R = abstractQR(A, E, ip, v -> norm(v, Inf), tol)
    f = copy(f)
    f.values = Q
    f.coeffs = vals2coeffs(TrigTech, Q)
    f.isReal = fill(all(f.isReal), length(f.isReal))
    f = prolong(f, n)
    Eperm = nothing
    if nargout == 3
        if flag isa Union{AbstractString,Symbol} && String(flag) == "vector"
            Eperm = collect(1:numCols)
        else
            Eperm = eye(numCols)
        end
    end
    return f, R, Eperm
end

function _trigtech_qr_builtin(f::TrigTech, outputFlag, nargout)
    nf, mf = size(f)
    n = max(nf, mf)
    isRealF = all(f.isReal)
    f = prolong(f, n)
    f = copy(f)
    if isRealF
        f.values = real.(f.values)
    end
    E = nothing
    if nargout == 3
        F = qr(f.values, ColumnNorm())
        Q = Matrix(F.Q)[:, 1:mf]
        R = Matrix(F.R)
        E = F.p
        vec_out = (outputFlag isa Union{AbstractString,Symbol} && lowercase(String(outputFlag)) == "vector") ||
                  (outputFlag isa Number && outputFlag == 0)
        if !vec_out
            I = eye(mf)
            E = I[:, E]
        end
    else
        F = qr(f.values)
        Q = Matrix(F.Q)[:, 1:mf]
        R = Matrix(F.R)
    end
    s = sign.(diag(R))
    s[s .== 0] .= 1
    S = Diagonal(s)
    Q = Q * S
    R = S * R
    w = 2 / n
    W = sqrt(w)
    Q = Q / W
    R = W * R
    f.values = Q
    f.coeffs = vals2coeffs(TrigTech, Q)
    f.isReal = fill(isRealF, length(f.isReal))
    f = prolong(f, nf)
    return f, R, E
end
