# Port of @valsDiscretization: discretizations based on function values
# (collocation): @chebcolloc, @chebcolloc1, @chebcolloc2, @trigcolloc.

# ------------------------------------------------------------ constructors --
function _valsDiscretization_init(T, source = nothing, dimension = nothing, domain = nothing)
    disc = T(nothing, Float64[], Int[], Int[], Int[], nothing)
    if source === nothing || _cm_isempty(source)
        return disc
    end
    disc.source = source
    disc.domain = source.domain
    disc.dimAdjust = opDiscretization_getDimAdjust(source)
    disc.projOrder = opDiscretization_getProjOrder(source)
    if dimension !== nothing
        disc.dimension = dimension
    end
    if domain !== nothing
        disc.domain = domain
    end
    return disc
end

"""
    disc = chebcolloc2(source[, dimension[, domain]])

Port of the CHEBCOLLOC2 constructor: collocation discretization of the
LINOP / CHEBMATRIX / LINBLOCK `source` on Chebyshev points of the 2nd kind
(results are sampled on 1st-kind points).  `dimension` is the vector of
discretization sizes per subinterval; `domain` may introduce breakpoints.
`chebcolloc2()` is an empty discretization.
"""
chebcolloc2(args...) = _valsDiscretization_init(ChebColloc2, args...)

"""
    disc = chebcolloc1(source[, dimension[, domain]])

Port of the CHEBCOLLOC1 constructor: collocation on Chebyshev points of the
1st kind.
"""
chebcolloc1(args...) = _valsDiscretization_init(ChebColloc1, args...)

"""
    disc = trigcolloc(source[, dimension[, domain]])

Port of the TRIGCOLLOC constructor: Fourier collocation for periodic
problems (`dimAdjust` and `projOrder` are 0).
"""
function trigcolloc(args...)
    disc = _valsDiscretization_init(TrigColloc, args...)
    disc.dimAdjust = 0
    disc.projOrder = 0
    return disc
end

# MATLAB-style constructors called through the type (e.g. the result of
# `returnValsDisc(TrigTech)` or `typeof(disc)`).
ChebColloc1() = chebcolloc1()
ChebColloc1(source) = chebcolloc1(source)
ChebColloc1(source, dim) = chebcolloc1(source, dim)
ChebColloc1(source, dim, dom) = chebcolloc1(source, dim, dom)
ChebColloc2() = chebcolloc2()
ChebColloc2(source) = chebcolloc2(source)
ChebColloc2(source, dim) = chebcolloc2(source, dim)
ChebColloc2(source, dim, dom) = chebcolloc2(source, dim, dom)
TrigColloc() = trigcolloc()
TrigColloc(source) = trigcolloc(source)
TrigColloc(source, dim) = trigcolloc(source, dim)
TrigColloc(source, dim, dom) = trigcolloc(source, dim, dom)

function Base.show(io::IO, d::ValsDiscretization)
    print(io, nameof(typeof(d)), " discretization (dimension ", d.dimension, ", domain ",
          d.domain, ")")
end

"""
    dimVals = dimensionValues(disc, pref)

Port of the static `valsDiscretization.dimensionValues` (and the
coefficient-discretization version): the discretization sizes to try,
powers of 2 between `pref.minDimension` and `pref.maxDimension` (with
half-powers above 2^9 for value discretizations).
"""
function dimensionValues(disc::ValsDiscretization, pref)
    minPow = log2(pref.minDimension)
    maxPow = log2(pref.maxDimension)
    if minPow > maxPow
        cheb_error("CHEBFUN:VALSDISCRETIZATION:valsDiscretization:dimensionValues",
                   "Minimum discretiation specified is greater than maximum discretization specified.")
    end
    if maxPow <= 9
        powVec = _mcolon(minPow, 1.0, maxPow)
    elseif minPow >= 9
        powVec = _mcolon(minPow, 0.5, maxPow)
    else
        powVec = [_mcolon(minPow, 1.0, 9.0); _mcolon(9.5, 0.5, maxPow)]
    end
    return Int.(mround.(mpower.(2.0, powVec)))
end

# MATLAB colon a:d:b (elements a + k*d).
function _mcolon(a::Real, d::Real, b::Real)
    n = floor(Int, (b - a) / d + 1e-10)
    n < 0 && return Float64[]
    return Float64[a + k * d for k in 0:n]
end

# ------------------------------------------------------------- operators --
"""Port of valsDiscretization/eye: the identity matrix of size sum(dimension)."""
eye(disc::ValsDiscretization) = eye(sum(disc.dimension))

"""Port of valsDiscretization/zero: the zero row (zero functional)."""
Base.zero(disc::ValsDiscretization) = zeros(1, sum(disc.dimension))

"""Port of valsDiscretization/zeros: the zero matrix (zero operator)."""
Base.zeros(disc::ValsDiscretization) = zeros(sum(disc.dimension), sum(disc.dimension))

"""Port of valsDiscretization/mult: `diag(toValues(disc, f))`."""
mult(disc::ValsDiscretization, f) = _valsDiscretization_diagonal(vec(toValues(disc, f)))

@noinline function _valsDiscretization_diagonal(v::Vector{T}) where {T<:Union{Float64,ComplexF64}}
    n = length(v)
    A = zeros(T, n, n)
    @inbounds for k in 1:n
        A[k, k] += v[k]  # diagm adds each entry to a zero-initialized diagonal
    end
    return A
end

_valsDiscretization_diagonal(v) = Base.inferencebarrier(diagm)(0 => v)

"""Port of valsDiscretization/outer: the discretized outer product operator."""
function outer(disc::ValsDiscretization, f, g)
    x, w = functionPoints(disc; nargout = 2)
    fx = _asmat(feval(f, x))
    gx = _asmat(feval(g, x))
    w = repeat(w, size(fx, 2), 1)
    return fx * (w .* gx)
end

"""
    x, w, v, t = valsDiscretization_points(disc, pointsFun; nargout)
    x, w, v, t = valsDiscretization_points(d, n, pointsFun; nargout)

Port of the static `valsDiscretization.points`: the points (and quadrature
weights `w` (a row), barycentric weights `v`, angles `t`) of the
discretization, on each subinterval of the domain.
"""
function valsDiscretization_points(varargin...; nargout::Int = 1)
    if length(varargin) == 2
        disc = varargin[1]
        pointsFun = varargin[2]
        d = disc.domain
        n = disc.dimension
    elseif length(varargin) == 3
        d = varargin[1]
        n = varargin[2]
        pointsFun = varargin[3]
    else
        cheb_error("CHEBFUN:VALSDISCRETIZATION:points:nargin",
                   "Must be called with two or three arguments.")
    end
    numInt = length(n)
    x = Vector{Any}(undef, numInt)
    w = Vector{Any}(undef, numInt)
    v = Vector{Any}(undef, numInt)
    t = Vector{Any}(undef, numInt)
    out = nothing
    x0 = nothing
    for k in 1:numInt
        if k == 1 || n[k] != n[k-1]
            out = pointsFun(n[k], nargout)
            x0 = out[1]
        end
        x[k] = d[k+1] .* (x0 .+ 1) ./ 2 .+ d[k] .* (1 .- x0) ./ 2
        if nargout > 1
            dif = (d[k+1] - d[k]) / 2
            w[k] = vec(out[2]) .* dif
            if nargout > 2
                v[k] = out[3]
                if nargout > 3
                    t[k] = out[4]
                end
            end
        end
    end
    xx = numInt == 0 ? Float64[] : vcat(x...)
    nargout <= 1 && return xx
    ww = permutedims(vcat(w...))
    nargout == 2 && return (xx, ww)
    vv = vcat(v...)
    nargout == 3 && return (xx, ww, vv)
    return (xx, ww, vv, vcat(t...))
end

# pointsFun(n, nargout) for the Chebyshev and Fourier points (each returns a
# tuple (x, w, v, t), as many as requested).
function _chebpts1_fun(n, nargout)
    n == 0 && return (Float64[], Float64[], Float64[], Float64[])
    out = chebpts(ChebTech1, n; nargout = max(nargout, 1))
    return out isa Tuple ? out : (out,)
end
function _chebpts2_fun(n, nargout)
    n == 0 && return (Float64[], Float64[], Float64[], Float64[])
    out = chebpts(ChebTech2, n; nargout = max(nargout, 1))
    return out isa Tuple ? out : (out,)
end
function _trigpts_fun(n, nargout)
    out = trigpts(TrigTech, n; nargout = max(nargout, 1))
    return out isa Tuple ? out : (out,)
end

"""
    b = rhs(disc, f)

Port of valsDiscretization/rhs: the discretized right-hand side (the
CHEBMATRIX `f` evaluated at the equation points, with the constraint values
prepended).
"""
function rhs(disc::ValsDiscretization, f)
    xOut = equationPoints(disc)
    blocks = Matrix{Any}(undef, size(f.blocks))
    for k in eachindex(f.blocks)
        fk = f.blocks[k]
        if !(fk isa Number || fk isa AbstractArray{<:Number})
            blocks[k] = _asmat(feval(fk, xOut))
        else
            blocks[k] = _asmat(fk)
        end
    end
    b = _disc_cell2mat(blocks)
    L = disc.source
    if !isempty(L.constraint)
        b = [_asmat(L.constraint.values); b]
    end
    if !isempty(L.continuity)
        b = [_asmat(L.continuity.values); b]
    end
    return b
end

"""Port of valsDiscretization/scale: the maximum absolute value of the values."""
scale(disc::ValsDiscretization, uFun) = maximum(v -> maximum(abs.(v)), uFun)

# ------------------------------------------------------------ instantiate --
"""
    M, S = instantiate(disc)

Port of valsDiscretization/instantiate: evaluate the stacks of the blocks of
the source with this discretization (a matrix of blocks for a CHEBMATRIX
source).  `S` is empty for value discretizations.
"""
function instantiate(disc::ValsDiscretization)
    data = disc.source
    if data isa AbstractChebMatrix
        data = data.blocks
    end
    if data isa AbstractArray && !(data isa AbstractArray{<:Number})
        M = Matrix{Any}(undef, size(data))
        for j in 1:size(data, 1), k in 1:size(data, 2)
            discJK = extractBlock(disc, j, k)
            M[j, k] = instantiate(discJK)[1]
        end
    else
        M = _valsDiscretization_instantiateOne(disc, data)
    end
    return M, Any[]
end

function _valsDiscretization_instantiateOne(disc, item)
    if item isa LinBlock
        disc = copy(disc)
        disc.source = item
        return item.stack(disc)
    elseif item isa ChebFun
        return _asmat(toValues(disc, item))
    elseif item isa Number || item isa AbstractArray{<:Number}
        return _asmat(item)
    else
        cheb_error("CHEBFUN:VALSDISCRETIZATION:instantiate:instantiateOne", "Unrecognized item.")
    end
end

"""
    t = isFactored(disc)

Port of valsDiscretization/isFactored: is there a stored LU factorization of
the right size?
"""
function isFactored(disc::ValsDiscretization)
    t = false
    if disc.mldivideData !== nothing
        isFun = isFunVariable(disc.source)
        len = sum(isFun) * sum(disc.dimension) + sum(.!isFun)
        L = disc.mldivideData[1]
        if len == size(L, 1)
            t = true
        end
    end
    return t
end

"""
    v, disc = mldivide(disc, A, b)

Port of valsDiscretization/mldivide: solve `A v = b` by LU factorization with
row scaling (the factors are stored in `disc` for reuse).
"""
function mldivide(disc::ValsDiscretization, A, b)
    if isFactored(disc)
        L, U, p, s = disc.mldivideData
    else
        A = Matrix(A)
        # Row scaling to improve accuracy
        s = 1 ./ max.(1, vec(maximum(abs.(A), dims = 2)))
        A = s .* A
        F = lu(A, RowMaximum(); check = false)
        L, U, p = F.L, F.U, F.p
        disc = copy(disc)
        disc.mldivideData = (L, U, p, s)
    end
    sb = s .* b
    v = U \ (L \ sb[p, :])
    if size(v, 2) == 1
        v = vec(v)
    end
    return v, disc
end

"""
    E, P = expm(disc, t)

Port of valsDiscretization/expm: the discretized operator exponential
`exp(t*A)` (with the projection `P`) of the LINOP source.
"""
function expm(disc::ValsDiscretization, t)
    if t == 0
        _, P, _ = matrix(disc; nargout = 3)
        E = eye(size(P, 2))
    else
        PA, P, B = matrix(disc; nargout = 3)
        mRed, mOrig = size(P)
        Q = Matrix(_mvcat(B, Matrix(P))) \ [zeros(mOrig - mRed, mRed); eye(mRed)]
        PA = Matrix(PA)[size(B, 1)+1:end, :]
        E = exp((t * PA) * Q)
        E = (Q * E) * Matrix(P)
    end
    return E, P
end

# ---------------------------------------------------------------- chebcolloc --
"""
    E = compose(disc::ChebColloc, y)

Port of chebcolloc/compose: the discretized composition operator `u ->
u(y(x))`.
"""
function compose(disc::ChebColloc, y)
    n = disc.dimension
    x, _, v = functionPoints(disc; nargout = 3)
    offset = cumsum([0; n])
    N = offset[end]
    yx = _linop_evalfun(y, x)
    E = zeros(length(yx), N)
    intnum = chebfun_whichInterval(disc.domain, yx)
    intnum = mmax.(intnum, 1)
    intnum = Int.(mmin.(intnum, length(n)))
    for i in munique(intnum)
        j = intnum .== i
        active = offset[i] .+ (1:n[i])
        E[j, active] = barymat(yx[j], x[active], v[active])
    end
    return E
end

# Evaluate a CHEBFUN or a function at the points x (a vector).
_linop_evalfun(y::ChebFun, x) = vec(feval(y, x))
_linop_evalfun(y, x) = vec(evalop(y, x))

"""
    C = cumsum(disc::ChebColloc, m)

Port of chebcolloc/cumsum: the discretized m-fold indefinite integration
(piecewise, with the integral carried across the subintervals).
"""
function Base.cumsum(disc::ChebColloc, m::Integer)
    d = disc.domain
    n = disc.dimension
    if m == 0
        return eye(sum(n))
    end
    numIntervals = disc.numIntervals
    blocks = Vector{Any}(undef, numIntervals)
    for k in 1:numIntervals
        len = d[k+1] - d[k]
        blocks[k] = _disc_cumsummat(disc, n[k]) * (len / 2)  # Scaled cumsummats.
    end
    C = _blkdiag(blocks...)
    offset = 0
    for k in 1:numIntervals
        row = offset + n[k]
        cols = offset .+ (1:n[k])
        last = C[row:row, cols]
        offset = row
        C[offset+1:end, cols] = repeat(last, sum(n) - offset, 1)
    end
    return C^m
end

"""
    D = diff(disc::ChebColloc, m)

Port of chebcolloc/diff: the discretized m-th derivative (block diagonal).
"""
function Base.diff(disc::ChebColloc, m::Integer)
    if m == 0
        return eye(sum(disc.dimension))
    end
    numIntervals = disc.numIntervals
    n = disc.dimension
    d = disc.domain
    lengths = Base.diff(d)
    Dn = Dict{Int,Matrix{Float64}}()
    for nn in munique(n)
        Dn[nn] = _disc_diffmat(disc, nn, m)
    end
    blocks = Vector{Any}(undef, numIntervals)
    for k in 1:numIntervals
        blocks[k] = Dn[n[k]] * mpower(2 / lengths[k], m)
    end
    return _blkdiag(blocks...)
end

"""
    E = feval(disc::ChebColloc, location, direction)

Port of chebcolloc/feval: the row evaluating the discretized function at
`location` (from the left if `direction < 0`, the right if `> 0`).
"""
function feval(disc::ChebColloc, location, direction)
    n = disc.dimension
    x, _, v = functionPoints(disc; nargout = 3)
    offset = cumsum([0; n])
    N = offset[end]
    E = zeros(1, N)
    intnum = whichInterval(disc, location, direction)
    active = offset[intnum] .+ (1:n[intnum])
    E[1:1, active] = barymat(location, x[active], v[active])
    return E
end

"""
    F = fred(kernel, disc::ValsDiscretization[, oneVar])

Port of chebcolloc/fred and trigcolloc/fred: the discretized Fredholm
operator (kernel matrix times quadrature weights).
"""
function fred(kernel, disc::Union{ChebColloc,TrigColloc}, oneVar = false)
    oneVar = _linop_onevar(oneVar)
    x, s = functionPoints(disc; nargout = 2)
    n = disc.dimension
    if oneVar # Experimental
        K = _asmat(kernel(x))
    else
        X = repeat(x, 1, length(x))
        Y = permutedims(X)
        K = applyelem(kernel, X, Y)
    end
    return K * Diagonal(vec(s))
end

"""Port of chebcolloc/getExpmDimAdjust."""
function getExpmDimAdjust(disc::ChebColloc)
    expmDimAdjust = max.(getDiffOrder(disc.source), 0)
    return vec(maximum(expmDimAdjust, dims = 1))
end

"""
    F = inner(disc::ChebColloc, f)

Port of chebcolloc/inner: the row of quadrature weights times `f`.
"""
function inner(disc::ChebColloc, f)
    x, w = functionPoints(disc; nargout = 2)
    return w .* permutedims(_linop_evalfun(f, x))
end

"""
    PA, P, PS = reduce(disc::ChebColloc, A, S)

Port of chebcolloc/reduce: project the blocks of each column of the
discretized operator `A` to the (smaller) equation space by barycentric
interpolation from the function points to the equation points.
"""
function Base.reduce(disc::ChebColloc, A, S)
    r = _disc_row1(disc.projOrder)
    dim = disc.dimension
    dimAdjust = _disc_row1(disc.dimAdjust)
    if length(dimAdjust) == 1
        dimAdjust = fill(dimAdjust[1], size(A, 2))
    end
    PA = Vector{Any}(undef, size(A, 2))
    P = Vector{Any}(undef, size(A, 2))
    for k in 1:size(A, 2)
        PA[k], P[k] = _chebcolloc_reduceOne(disc, A[:, k], r[k], dim .+ dimAdjust[k])
    end
    P = _blkdiag(P...)
    PA = hcat(PA...)
    PS = P
    return PA, P, PS
end

function _chebcolloc_reduceOne(disc, A, m, n)
    disc = copy(disc)
    domain = disc.domain
    numInt = disc.numIntervals
    P = Vector{Any}(undef, numInt)
    for k in 1:numInt
        disc.domain = domain[k:k+1]
        disc.dimension = n[k] - m
        xOut, _, _, tOut = equationPoints(disc; nargout = 4)
        disc.dimension = n[k]
        xIn, _, baryWt, tIn = functionPoints(disc; nargout = 4)
        P[k] = barymat(xOut, xIn, baryWt, tOut, tIn, true)
    end
    P = _blkdiag(P...)
    PA = Vector{Any}(undef, length(A))
    for j in eachindex(A)
        if size(P, 2) == size(A[j], 1)
            PA[j] = P * A[j]
        else
            PA[j] = A[j]
        end
    end
    PA = vcat(map(_asmat, PA)...)
    if m == 0 && size(A[1], 2) < sum(n)
        P = eye(1)      # (MATLAB: eye(size(A, 2)) for the column of blocks)
    end
    return PA, P
end

"""Port of chebcolloc/sum: the row of quadrature weights."""
function Base.sum(disc::Union{ChebColloc,TrigColloc})
    _, S = functionPoints(disc; nargout = 2)
    return S
end

"""
    V = volt(kernel, disc::ChebColloc[, oneVar])

Port of chebcolloc/volt: the discretized Volterra operator (the kernel
matrix times the discretized indefinite integral).
"""
function volt(kernel, disc::ChebColloc, oneVar = false)
    oneVar = _linop_onevar(oneVar)
    x = functionPoints(disc)
    n = disc.dimension
    if oneVar
        V = _asmat(kernel(x))
    else
        X = repeat(x, 1, length(x))
        Y = permutedims(X)
        V = applyelem(kernel, X, Y)
    end
    disc = copy(disc)
    disc.source = operatorBlock_cumsum(disc.domain)
    return V .* matrix(disc, n)
end

# ---------------------------------------------------- chebcolloc1 / chebcolloc2 --
"""`returnTech(disc)`: the tech of the discretization (port of the static returnTech)."""
returnTech(::Union{ChebColloc1,Type{ChebColloc1}}) = ChebTech1
returnTech(::Union{ChebColloc2,Type{ChebColloc2}}) = ChebTech2
returnTech(::Union{TrigColloc,Type{TrigColloc}}) = TrigTech
returnTech(::typeof(chebcolloc1)) = ChebTech1
returnTech(::typeof(chebcolloc2)) = ChebTech2
returnTech(::typeof(trigcolloc)) = TrigTech

# The static diffmat/cumsummat of the class (see src/toplevel/colloc.jl).
_disc_diffmat(::ChebColloc1, N, k) = chebcolloc1_diffmat(N, k)
_disc_diffmat(::ChebColloc2, N, k) = chebcolloc2_diffmat(N, k)
_disc_cumsummat(::ChebColloc1, N) = chebcolloc1_cumsummat(N)
_disc_cumsummat(::ChebColloc2, N) = chebcolloc2_cumsummat(N)
# (cumsummat(N, disc) with a discretization constructor, see toplevel.)
cumsummat(::typeof(chebcolloc1), N::Integer) = chebcolloc1_cumsummat(N)
cumsummat(::typeof(chebcolloc2), N::Integer) = chebcolloc2_cumsummat(N)
cumsummat(::typeof(trigcolloc), N::Integer) = trigcolloc_cumsummat(N)

"""
    x, w, v, t = equationPoints(disc; nargout)

Port of chebcolloc1/equationPoints and chebcolloc2/equationPoints (both use
1st-kind Chebyshev points): the points where the equations are imposed.
"""
equationPoints(disc::ChebColloc; nargout::Int = 1) =
    valsDiscretization_points(disc, _chebpts1_fun; nargout = nargout)

"""
    x, w, v, t = functionPoints(disc; nargout)

Port of chebcolloc1/functionPoints (1st-kind points) and
chebcolloc2/functionPoints (2nd-kind points): the points where the
unknown functions are sampled.
"""
functionPoints(disc::ChebColloc1; nargout::Int = 1) =
    valsDiscretization_points(disc, _chebpts1_fun; nargout = nargout)
functionPoints(disc::ChebColloc2; nargout::Int = 1) =
    valsDiscretization_points(disc, _chebpts2_fun; nargout = nargout)

_disc_kind(::ChebColloc1) = 1
_disc_kind(::ChebColloc2) = 2
_disc_tech(::ChebColloc1) = ChebTech1
_disc_tech(::ChebColloc2) = ChebTech2

"""
    f = toFunctionIn(disc, values)

Port of chebcolloc1/toFunctionIn and chebcolloc2/toFunctionIn: the CHEBFUN
with the given values at the function points.
"""
function toFunctionIn(disc::ChebColloc, values)
    if disc.numIntervals > 1
        vals = _linop_mat2cell(values, disc.dimension)
    else
        vals = Any[values]
    end
    return chebfun(vals, disc.domain, "chebkind", _disc_kind(disc))
end

"""
    f = toFunctionOut(disc, values[, cutoff])

Port of chebcolloc1/toFunctionOut and chebcolloc2/toFunctionOut: the CHEBFUN
from the values at the equation (1st-kind) points, truncated to `cutoff`
coefficients if given.
"""
function toFunctionOut(disc::ChebColloc, values, cutoff = nothing)
    # Break into one cell per interval.
    if disc.numIntervals > 1
        vals = _linop_mat2cell(values, disc.dimension)
    else
        vals = Any[values]
    end
    m = _linop_cutoffs(cutoff, length(vals))
    # Cutoff coefficients
    for k in eachindex(vals)
        coeffs = vals2coeffs(ChebTech1, _asmat(vals[k]))
        coeffs = coeffs[1:Int(min(m[k], size(coeffs, 1))), :]
        vals[k] = coeffs2vals(_disc_tech(disc), coeffs)
    end
    # Convert the VALUES matrix into a CHEBFUN on the appropriate domain
    # (potentially an array-valued CHEBFUN).
    return chebfun(vals, disc.domain, "chebkind", _disc_kind(disc))
end

# MATLAB: m = cutoff (or inf); if length(m) ~= numel(values), m =
# max(m)*ones(numel(values), 1).  Returns a vector indexed linearly.
function _linop_cutoffs(cutoff, nvals)
    m = cutoff === nothing ? Inf : cutoff
    lenm = m isa Number ? 1 : maximum(size(m))
    if lenm != nvals
        mm = m isa Number ? m : (size(m, 1) == 1 || size(m, 2) == 1 ? maximum(m) : maximum(m, dims = 1))
        if mm isa AbstractArray && length(mm) > 1
            throw(DimensionMismatch("Inner matrix dimensions must agree."))
        end
        return fill(Float64(mm isa AbstractArray ? mm[1] : mm), nvals)
    end
    return m isa Number ? [Float64(m)] : Float64.(vec(m))
end

"""
    fx = toValues(disc, f)

Port of chebcolloc1/toValues and chebcolloc2/toValues: the values of the
CHEBFUN `f` at the function points (for CHEBCOLLOC2, one-sided values at the
interior breakpoints).
"""
function toValues(disc::ChebColloc1, f, varargin...)
    if f isa Number || f isa AbstractArray{<:Number}
        return f
    end
    x = functionPoints(disc)
    return feval(f, x)
end
function toValues(disc::ChebColloc2, f, varargin...)
    if f isa Number || f isa AbstractArray{<:Number}
        return f
    end
    x = functionPoints(disc)
    fx = copy(_asmat(feval(f, x)))
    n = disc.dimension
    csn = [0; cumsum(n)]       # Offsets into breakpoints
    dxloc = csn[2:end-1]
    if !isempty(dxloc)
        fx[dxloc, :] = _asmat(feval(f, x[dxloc], "left"))
        fx[dxloc .+ 1, :] = _asmat(feval(f, x[dxloc], "right"))
    end
    return size(fx, 2) == 1 ? vec(fx) : fx
end

# ------------------------------------------------------------------ trigcolloc --
"""Port of trigcolloc/cumsum (uses `trigcolloc_cumsummat`, which throws)."""
function Base.cumsum(disc::TrigColloc, m::Integer)
    dom = disc.domain
    n = disc.dimension
    if m == 0
        return eye(sum(n))
    end
    rescaleFactor = dom[2] - dom[1]
    C = trigcolloc_cumsummat(sum(n)) * (rescaleFactor / (2 * pi))
    return C^m
end

"""Port of trigcolloc/diff: the Fourier differentiation matrix."""
function Base.diff(disc::TrigColloc, m::Integer)
    dom = disc.domain
    n = disc.dimension
    if m == 0
        return eye(sum(n))
    end
    rescaleFactor = dom[2] - dom[1]
    return trigcolloc_diffmat(sum(n), m) * mpower(2 / rescaleFactor, m)
end

"""Port of trigcolloc/equationPoints and functionPoints (equispaced points)."""
equationPoints(disc::TrigColloc; nargout::Int = 1) =
    valsDiscretization_points(disc, _trigpts_fun; nargout = nargout)
functionPoints(disc::TrigColloc; nargout::Int = 1) =
    valsDiscretization_points(disc, _trigpts_fun; nargout = nargout)

"""Port of trigcolloc/getExpmDimAdjust (zeros)."""
getExpmDimAdjust(disc::TrigColloc) = 0 .* max.(getDiffOrder(disc.source), 0)

"""Port of trigcolloc/reduce: no projection."""
function Base.reduce(disc::TrigColloc, A, S)
    PA = _disc_cell2mat(A)
    P = sparse(1.0I, maximum(size(PA)), maximum(size(PA)))
    return PA, P, P
end

"""Port of trigcolloc/toFunctionIn: the periodic CHEBFUN with these values."""
toFunctionIn(disc::TrigColloc, values) = chebfun(values, disc.domain, "periodic")

"""
    f = toFunctionOut(disc::TrigColloc, values[, cutoff])

Port of trigcolloc/toFunctionOut: the periodic CHEBFUN from the values,
truncated to `cutoff` (made odd) Fourier coefficients if given.
"""
function toFunctionOut(disc::TrigColloc, values, cutoff = nothing)
    if cutoff !== nothing
        m = _trig_oddcutoff(cutoff)
    else
        m = Inf
    end
    numelv = length(values)
    if length(m) != numelv
        m = fill(maximum(m), numelv)
    else
        m = Float64.(vec(collect(m)))
    end
    values = _asmat(values)
    for k in 1:numelv
        coeffs = vals2coeffs(TrigTech, values)
        N = size(coeffs, 1)
        if iseven(N)
            coeffs = [0.5 .* coeffs[1:1, :]; coeffs[2:end, :]; 0.5 .* coeffs[1:end, :]]
            N = N + 1
        end
        C = cld(N, 2)
        m[k] = min(N, m[k])
        c = cld(Int(m[k]), 2)
        inds = (1:Int(m[k])) .+ (C - c)
        coeffs = coeffs[inds, :]
        values = coeffs2vals(TrigTech, coeffs)
    end
    return chebfun(values, disc.domain, "periodic")
end

# MATLAB: if ~mod(cutoff, 2), m = cutoff + 1, else m = cutoff (elementwise
# only when cutoff is a scalar; for arrays MATLAB's `if` tests all entries).
function _trig_oddcutoff(cutoff)
    if cutoff isa Number
        return iseven(Int(cutoff)) ? cutoff + 1 : cutoff
    else
        return mtrue(mod.(cutoff, 2) .== 0) ? cutoff .+ 1 : cutoff
    end
end

"""Port of trigcolloc/toValues: the values at the equispaced points."""
function toValues(disc::TrigColloc, f, varargin...)
    if f isa Number || f isa AbstractArray{<:Number}
        return f
    end
    x = functionPoints(disc)
    return feval(f, x)
end

"""Port of trigcolloc/volt: not supported."""
volt(kernel, disc::TrigColloc, varargin...) =
    cheb_error("CHEBFUN:trigcolloc:volt:noSupport", "No support for VOLT in @TRIGCOLLOC class.")
