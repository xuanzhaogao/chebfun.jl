# Ports of @coeffsDiscretization (discretizations based on coefficients),
# @ultraS (the ultraspherical spectral method) and @trigspec (the Fourier
# spectral method).

# ------------------------------------------------------------ constructors --
function _coeffsDiscretization_init(T, source = nothing, dimension = nothing, dom = nothing)
    disc = T(nothing, Float64[], Int[], Int[], Int[], Any[], nothing)
    if source === nothing || _cm_isempty(source)
        return disc
    end
    disc.source = source
    disc.domain = source.domain
    disc.coeffs = coeffsDiscretization_getCoeffs(source)
    disc.dimAdjust = opDiscretization_getDimAdjust(source)
    disc.projOrder = opDiscretization_getProjOrder(source)
    disc.outputSpace = coeffsDiscretization_getOutputSpace(source)
    if dimension !== nothing
        disc.dimension = dimension
    end
    if dom !== nothing
        disc.domain = domain_merge(dom, disc.domain)
    end
    return disc
end

"""
    disc = ultraS(source[, dimension[, domain]])

Port of the ULTRAS constructor: the ultraspherical spectral discretization
(Olver & Townsend) of the LINOP / CHEBMATRIX `source`.  Operators are
represented through the coefficients of the powers of the derivative
(`toCoeff`); operators without such a form (integral operators) are not
supported.
"""
ultraS(args...) = _coeffsDiscretization_init(UltraS, args...)

"""
    disc = trigspec(source[, dimension[, domain]])

Port of the TRIGSPEC constructor: the Fourier spectral discretization for
periodic problems (`dimAdjust` and `projOrder` are 0).
"""
function trigspec(args...)
    disc = _coeffsDiscretization_init(TrigSpec, args...)
    disc.dimAdjust = 0
    disc.projOrder = 0
    return disc
end

UltraS() = ultraS()
UltraS(source) = ultraS(source)
UltraS(source, dim) = ultraS(source, dim)
UltraS(source, dim, dom) = ultraS(source, dim, dom)
TrigSpec() = trigspec()
TrigSpec(source) = trigspec(source)
TrigSpec(source, dim) = trigspec(source, dim)
TrigSpec(source, dim, dom) = trigspec(source, dim, dom)

function Base.show(io::IO, d::CoeffsDiscretization)
    print(io, nameof(typeof(d)), " discretization (dimension ", d.dimension, ", domain ",
          d.domain, ")")
end

returnTech(::Union{UltraS,Type{UltraS}}) = ChebTech2
returnTech(::Union{TrigSpec,Type{TrigSpec}}) = TrigTech
returnTech(::typeof(ultraS)) = ChebTech2
returnTech(::typeof(trigspec)) = TrigTech

"""
    dimVals = dimensionValues(disc::CoeffsDiscretization, pref)

Port of the static `coeffsDiscretization.dimensionValues`: powers of 2
between `pref.minDimension` and `pref.maxDimension`.
"""
function dimensionValues(disc::CoeffsDiscretization, pref)
    minPow = log2(pref.minDimension)
    maxPow = log2(pref.maxDimension)
    if minPow > maxPow
        cheb_error("CHEBFUN:COEFFSDISCRETIZATION:dimensionValues",
                   "Minimum discretiation specified is greater than maximum discretization specified")
    end
    powVec = _mcolon(minPow, 1.0, maxPow)
    return Int.(mround.(mpower.(2.0, powVec)))
end

"""
    c = coeffsDiscretization_getCoeffs(source)

Port of the static `coeffsDiscretization.getCoeffs`: the coefficient forms
(`toCoeff`) of the blocks of `source` (empty where not available).
"""
function coeffsDiscretization_getCoeffs(source)
    if source isa AbstractChebMatrix
        c = Matrix{Any}(undef, size(source))
        for k in eachindex(c)
            c[k] = try
                toCoeff(source.blocks[k])
            catch
                Any[]
            end
        end
        return c
    else
        try
            c = Matrix{Any}(undef, 1, 1)
            c[1] = toCoeff(source)
            return c
        catch
            return Any[]
        end
    end
end

"""
    outputSpace = coeffsDiscretization_getOutputSpace(source)

Port of the static `coeffsDiscretization.getOutputSpace`: the
ultraspherical range space of each row (`max(diffOrder) - 1`, at least -1).
"""
function coeffsDiscretization_getOutputSpace(source)
    if source isa AbstractChebMatrix
        diffOrders = getDiffOrder(source)
    else
        diffOrders = fill(source.diffOrder, 1, 1)
    end
    return vec(max.(maximum(diffOrders, dims = 2) .- 1, -1))
end

"""
    T = coeffsDiscretization_sptoeplitz(col[, row])

Port of the static `coeffsDiscretization.sptoeplitz`: a sparse Toeplitz
matrix with first column `col` and first row `row` (the column wins a
diagonal conflict).
"""
function coeffsDiscretization_sptoeplitz(col, row = nothing)
    col = vec(collect(col))
    if row === nothing   # Symmetric case
        col = copy(col)
        col[1] = conj(col[1])
        row = col
        col = conj.(col)
    else
        row = vec(collect(row))
        if col[1] != row[1]
            cheb_warn("MATLAB:sptoeplitz:DiagonalConflict",
                      "First element of input column does not match first element of input row. \n" *
                      "         Column wins diagonal conflict.")
        end
    end
    m = length(col)
    n = length(row)
    T = promote_type(eltype(col), eltype(row))
    I = Int[]
    J = Int[]
    V = T[]
    for k in 1:m
        col[k] == 0 && continue
        for i in k:min(m, n + k - 1)
            push!(I, i); push!(J, i - k + 1); push!(V, col[k])
        end
    end
    for k in 2:n
        row[k] == 0 && continue
        for j in k:min(n, m + k - 1)
            push!(I, j - k + 1); push!(J, j); push!(V, row[k])
        end
    end
    return sparse(I, J, V, m, n)
end

"""Port of coeffsDiscretization/convertOperator: not representable."""
convertOperator(disc::CoeffsDiscretization, varargin...) =
    cheb_error("COEFFSDISCRETIZATION:instantiate:fail",
               "Cannot represent this operator. Suggest you use VALSDISCRETIZATION.")

"""
    discjk = extractBlock(disc::CoeffsDiscretization, j, k)

Port of coeffsDiscretization/extractBlock (also extracts the coefficient
form and the output space of the block).
"""
function extractBlock(disc::CoeffsDiscretization, j, k)
    discjk = invoke(extractBlock, Tuple{OpDiscretization,Any,Any}, disc, j, k)
    discjk.coeffs = disc.coeffs[j, k]
    discjk.outputSpace = disc.outputSpace[j]
    return discjk
end

"""
    M, S = instantiate(disc::CoeffsDiscretization)

Port of coeffsDiscretization/instantiate: the matrices `M` of the blocks
(and the conversion matrices `S` to the output space).
"""
function instantiate(disc::CoeffsDiscretization)
    data = disc.source
    if data isa AbstractChebMatrix
        data = data.blocks
    end
    if data isa AbstractArray && !(data isa AbstractArray{<:Number})
        M = Matrix{Any}(undef, size(data))
        S = Matrix{Any}(undef, size(data))
        for j in 1:size(data, 1), k in 1:size(data, 2)
            discJK = extractBlock(disc, j, k)
            M[j, k], S[j, k] = instantiate(discJK)
        end
        return M, S
    else
        return _coeffsDiscretization_instantiateOne(disc, data)
    end
end

function _coeffsDiscretization_instantiateOne(disc, item)
    if item isa OperatorBlock
        if !_cm_isempty(disc.coeffs)
            return quasi2diffmat(disc; nargout = 2)
        else
            return convertOperator(disc, item)
        end
    elseif item isa FunctionalBlock
        return _coeffsDiscretization_convertFunctional(disc, item)
    elseif item isa ChebFun
        M = _asmat(toValues(disc, item))
        if item.isTransposed
            M = permutedims(M)
        end
        return M, zeros(size(M))
    elseif item isa Number || item isa AbstractArray{<:Number}
        return _asmat(item), 1
    else
        cheb_error("COEFFSDISCRETIZATION:instantiate:inputType", "Unrecognized item type.")
    end
end

function _coeffsDiscretization_convertFunctional(disc, item)
    dim = disc.dimension
    dom = disc.domain
    tech = returnTech(disc)
    valsDisc = returnValsDisc(tech)
    valsDisc = valsDisc(item, dim, dom)
    M = matrix(valsDisc)
    cumsumDim = [0; cumsum(dim)]
    tmp = Vector{Any}(undef, length(dom) - 1)
    for l in eachindex(tmp)
        Ml = vec(M[cumsumDim[l] .+ (1:dim[l])])
        Ml = reverse(Ml)                                   # rot90(row)
        tmp[l] = permutedims(reverse(vec(coeffs2vals(tech, Ml))))  # rot90(., -1)
    end
    M = hcat(tmp...)
    return M, zeros(size(M))
end

"""
    E, P = expm(disc::CoeffsDiscretization, t)

Port of coeffsDiscretization/expm: the discretized operator exponential
(with the conversion to the output space inverted).
"""
function expm(disc::CoeffsDiscretization, t)
    if t == 0
        _, P, _ = matrix(disc; nargout = 3)
        E = eye(size(P, 2))
    else
        PA, P, B = matrix(disc; nargout = 3)
        mRed, mOrig = size(P)
        dims = disc.dimension
        S = zeros(mRed, mRed)
        olddim = 0
        outSpace = _disc_row1(disc.outputSpace)[1]
        for jj in eachindex(dims)
            newdim = olddim + dims[jj]
            convert = ultraS_convertmat(dims[jj], 0, outSpace)
            S[olddim+1:newdim, olddim+1:newdim] = Matrix(convert)
            olddim = newdim
        end
        Q = Matrix(_mvcat(B, Matrix(P))) \ [zeros(mOrig - mRed, mRed); eye(mRed)]
        PA = Matrix(PA)[size(B, 1)+1:end, :]
        E = exp((t * (S \ PA)) * Q)
        E = (Q * E) * Matrix(P)
    end
    return E, P
end

"""Port of coeffsDiscretization/merge (also the output spaces)."""
function Base.merge(A::CoeffsDiscretization, B::CoeffsDiscretization)
    A, B = invoke(merge, Tuple{OpDiscretization,OpDiscretization}, A, B)
    outputSpace = max.(A.outputSpace, B.outputSpace)
    A.outputSpace = outputSpace
    B.outputSpace = outputSpace
    return A, B
end

"""Port of coeffsDiscretization/scale: the maximum absolute value."""
function scale(disc::CoeffsDiscretization, uFun)
    tech = returnTech(disc)
    scl = zeros(length(uFun))
    for j in eachindex(uFun)
        tmp = coeffs2vals(tech, _asmat(uFun[j]))
        scl[j] = maximum(abs.(tmp))
    end
    return maximum(scl)
end

# ------------------------------------------------------------------ ultraS --
# UMFPACK's solve takes strided right-hand sides. Other layouts inherit backslash.
function mldivide(disc::UltraS, A::SparseMatrixCSC{T,I}, b::StridedVecOrMat) where
        {T<:Union{Float64,ComplexF64}, I<:SparseArrays.UMFPACK.UMFITypes}
    if size(A, 1) != size(A, 2)
        return A \ b, disc
    end
    # MATLAB's sparse backslash refines the solution. Julia disables this by
    # default, which can introduce spurious tails in the ultraspherical solve.
    control = SparseArrays.UMFPACK.get_umfpack_control(T, I)
    control[SparseArrays.UMFPACK.JL_UMFPACK_IRSTEP] = 2.0
    # Boundary and continuity rows can cause large pivot growth with
    # threshold pivoting. Require a maximum-magnitude pivot in the column.
    control[SparseArrays.UMFPACK.JL_UMFPACK_PIVOT_TOLERANCE] = 1.0
    control[SparseArrays.UMFPACK.JL_UMFPACK_SYM_PIVOT_TOLERANCE] = 1.0
    return lu(A; control = control) \ b, disc
end

"""
    S = convert(disc::UltraS, K1[, K2])

Port of ultraS/convert: the block-diagonal conversion from the C^(K1) to the
C^(K2+1) ultraspherical basis (default `K2 = disc.outputSpace`).
"""
function _ultraS_convert(A::UltraS, K1, K2 = nothing)
    if K2 === nothing
        K2 = A.outputSpace
    end
    K2 = _disc_row1(K2)[1]
    d = A.domain
    n = A.dimension
    numIntervals = length(d) - 1
    blocks = [ultraS_convertmat(n[k], K1, K2) for k in 1:numIntervals]
    return blockdiag(blocks...)
end

"""
    S = ultraS_convertmat(n, K1, K2)

Port of the static `ultraS.convertmat`: the n x n conversion matrix from
the C^(K1) to the C^(K2+1) basis.
"""
function ultraS_convertmat(n, K1, K2)
    return _ultraS_conversion_matrix(Int(n), K1:K2)
end

# Column j contains offsets 0, 2, ..., 2*min(number of conversions, (j-1)÷2).
# For each conversion, update from the highest offset so both terms still read
# the previous stage. The diagonal product precedes the superdiagonal product,
# as in sparse multiplication.
function _ultraS_conversion_matrix(n::Int, orders)
    n >= 0 || throw(ArgumentError("matrix dimension must be nonnegative"))
    isempty(orders) && return sparse(1.0I, n, n)
    n == 0 && return spzeros(n, n)
    bandwidth = min(length(orders), fld(n - 1, 2))
    diagonals = Matrix{Float64}(undef, n, length(orders))
    for (stage, lam) in enumerate(orders)
        diagonals[1, stage] = 1.0
        @inbounds for row in 2:n
            diagonals[row, stage] = lam == 0 ? 0.5 : lam / (lam + (row - 1))
        end
    end

    colptr = Vector{Int}(undef, n + 1)
    colptr[1] = 1
    @inbounds for col in 1:n
        colptr[col + 1] = colptr[col] + 1 + min(bandwidth, fld(col - 1, 2))
    end
    rows = Vector{Int}(undef, colptr[end] - 1)
    values = Vector{Float64}(undef, length(rows))
    band = Vector{Float64}(undef, bandwidth + 1)

    @inbounds for col in 1:n
        band[1] = 1.0
        limit = min(bandwidth, fld(col - 1, 2))
        for stage in axes(diagonals, 2)
            if stage <= limit
                row = col - 2 * (stage - 1)
                band[stage + 1] = -diagonals[row, stage] * band[stage]
            end
            for offset in min(stage - 1, limit):-1:1
                row = col - 2 * offset
                band[offset + 1] = diagonals[row, stage] * band[offset + 1] +
                                   (-diagonals[row + 2, stage]) * band[offset]
            end
            band[1] = diagonals[col, stage] * band[1]
        end
        ptr = colptr[col]
        for offset in limit:-1:0
            rows[ptr] = col - 2 * offset
            values[ptr] = band[offset + 1]
            ptr += 1
        end
    end
    return SparseMatrixCSC(n, n, colptr, rows, values)
end

"""
    T = ultraS_spconvert(n, lam)

Port of the private static `ultraS.spconvert`: conversion from C^(lam) to
C^(lam+1) (lam = 0: from Chebyshev T to U).
"""
ultraS_spconvert(n, lam) = _ultraS_conversion_matrix(Int(n), (lam,))

"""
    D = diff(disc::UltraS, m)

Port of ultraS/diff: the block-diagonal differentiation (from Chebyshev T to
C^(m) coefficients).
"""
function Base.diff(A::UltraS, m::Integer)
    d = A.domain
    n = A.dimension
    if m == 0
        return sparse(1.0I, sum(n), sum(n))
    end
    numIntervals = length(d) - 1
    blocks = Vector{Any}(undef, numIntervals)
    for k in 1:numIntervals
        len = d[k+1] - d[k]
        blocks[k] = ultraS_diffmat(n[k], m) * mpower(2 / len, m)
    end
    return blockdiag(map(sparse, blocks)...)
end

"""
    D = ultraS_diffmat(n, m)

Port of the static `ultraS.diffmat`: the n x n differentiation matrix of
order m from Chebyshev T to C^(m) coefficients.
"""
function ultraS_diffmat(n, m = 1)
    n = Int(n)
    m > 0 || return sparse(1.0I, n, n)
    return _ultraS_diffmat(n, length(1:m-1) + 1)
end

function _ultraS_diffmat(n::Int, order::Int)
    n >= 0 || throw(ArgumentError("matrix dimension must be nonnegative"))
    order >= n && return spzeros(n, n)
    colptr = Vector{Int}(undef, n + 1)
    colptr[1:order] .= 1
    colptr[order+1:end] .= 1:n-order+1
    rows = collect(1:n-order)
    values = Vector{Float64}(undef, n - order)
    @inbounds for row in eachindex(values)
        value = Float64(row + order - 1)
        for stage in 1:order-1
            value = (2.0 * stage) * value
        end
        values[row] = value
    end
    return SparseMatrixCSC(n, n, colptr, rows, values)
end

# MATLAB spdiags(v, 1, n, n): superdiagonal with D(j-1, j) = v(j).
function spdiagm_super(v, n)
    n <= 1 && return spzeros(n, n)
    return sparse(collect(1:n-1), collect(2:n), v[2:n], n, n)
end

"""Port of ultraS/getExpmDimAdjust."""
function getExpmDimAdjust(disc::UltraS)
    expmDimAdjust = max.(getDiffOrder(disc.source), 0)
    return vec(maximum(expmDimAdjust, dims = 1))
end

"""
    M = mult(disc::UltraS, f, lambda)

Port of ultraS/mult: the block-diagonal multiplication operator by the
CHEBFUN `f` in the C^(lambda) basis.
"""
function mult(A::UltraS, f, lambda)
    n = A.dimension
    d = A.domain
    f = f isa ChebFun ? restrict(f, d) : f
    numIntervals = length(d) - 1
    blocks = Vector{Any}(undef, numIntervals)
    for k in 1:numIntervals
        blocks[k] = ultraS_multmat(n[k], f isa ChebFun ? f.funs[k] : f, lambda)
    end
    return blockdiag(map(sparse, blocks)...)
end

_disc_coeffsof(f::ChebFun) = (c = get(f, "coeffs"); c isa AbstractArray{Any} ? c[1] : c)
_disc_coeffsof(f::Fun) = f.onefun.coeffs
_disc_coeffsof(f::Number) = f
_disc_coeffsof(f::AbstractArray{<:Number}) = f

"""
    M = ultraS_multmat(n, f, lambda)

Port of the static `ultraS.multmat`: the n x n multiplication matrix by `f`
(a CHEBFUN, BNDFUN or vector of Chebyshev coefficients) in the C^(lambda)
basis.
"""
function ultraS_multmat(n, f, lambda)
    a = f isa Union{ChebFun,Fun} ? _disc_coeffsof(f) :
        (f isa Union{Number,AbstractArray{<:Number}} ? f :
         cheb_error("ULTRAS:ARGIN:TYPE", "Unrecognised 2nd argument."))
    a = a isa Number ? [a] : vec(collect(a))
    if length(a) == 1
        return a[1] * sparse(1.0I, n, n)
    end
    if length(a) < n
        a = [a; zeros(n - length(a))]   # Prolong
    else
        a = a[1:n]                         # Truncate.
    end
    if lambda == 0          # Multiplication in Chebyshev T coefficients.
        a = a / 2  # just to make formula easier.
        M = coeffsDiscretization_sptoeplitz([2 * a[1]; a[2:end]], [2 * a[1]; a[2:end]])
        H = ultraS_sphankel(a[2:end])
        sub1 = 2:length(a)
        sub2 = 1:length(a)-1
        M[sub1, sub2] = M[sub1, sub2] + H
    elseif lambda == 1      # Multiplication in Chebyshev U coefficients.
        M = coeffsDiscretization_sptoeplitz([2 * a[1]; a[2:end]], [2 * a[1]; a[2:end]]) / 2
        sub = 1:length(a)-2
        M[sub, sub] = M[sub, sub] - ultraS_sphankel(a[3:end] / 2)
    else
        a = ultraS_convertmat(n, 0, lambda - 1) * a
        m = 2 * n
        M0 = sparse(1.0I, m, m)
        d1 = [1.0; collect(2*lambda:2*lambda+m-2)] ./ [1.0; 2 .* collect((lambda+1):(lambda+m-1))]
        d2 = collect(1:m) ./ (2 .* collect(lambda:lambda+m-1))
        # Mx = spdiags([d2' zeros(m,1) d1'], [-1 0 1], m, m)
        Mx = sparse([collect(2:m); collect(1:m-1)], [collect(1:m-1); collect(2:m)],
                    [d2[1:m-1]; d1[2:m]], m, m)
        M1 = (2 * lambda) * Mx
        M = a[1] * M0
        M = M + a[2] * M1
        for nn in 1:length(a)-2
            M2 = ((2 * (nn + lambda) / (nn + 1)) * Mx) * M1 - ((nn + 2 * lambda - 1) / (nn + 1)) * M0
            M = M + a[nn+2] * M2
            M0 = M1
            M1 = M2
            rest = a[nn+3:end]
            if !isempty(rest) && all(abs.(rest) .< eps())
                break
            end
        end
        M = M[1:n, 1:n]
    end
    return M
end

"""
    H = ultraS_sphankel(r)

Port of the private static `ultraS.sphankel`: the sparse Hankel matrix with
first column `r` (zero below the anti-diagonal).
"""
function ultraS_sphankel(r)
    r = reverse(vec(collect(r)))  # Ensure column vector.
    T = coeffsDiscretization_sptoeplitz(r, r)
    return sparse(reverse(triu(T), dims = 2))
end

"""
    L, S = quasi2diffmat(disc; nargout)

Port of ultraS/quasi2diffmat: the discretized operator from its coefficient
form (`L = sum_j convert*mult*diff`) and the conversion `S` to the output
space.
"""
function quasi2diffmat(disc::UltraS; nargout::Int = 1)
    c = fliplr(disc.coeffs)
    if disc.outputSpace === nothing || _disc_numel(disc.outputSpace) == 0
        disc = copy(disc)
        disc.outputSpace = size(c, 2) - 1
    end
    dim = disc.dimension
    L = spzeros(sum(dim), sum(dim))
    for j in 1:size(c, 2)
        L = L + (_ultraS_convert(disc, j - 1) * mult(disc, c.blocks[j], j - 1)) * diff(disc, j - 1)
    end
    if nargout > 1
        return L, _ultraS_convert(disc, 0)
    end
    return L
end

"""
    PA, P, PS = reduce(disc::UltraS, A, S)

Port of ultraS/reduce: remove the last rows (of the highest coefficients) of
each block row, to make the system square.
"""
function Base.reduce(disc::UltraS, A, S)
    r = _disc_row1(disc.projOrder)
    dim = disc.dimension
    dimAdjust = _disc_row1(disc.dimAdjust)
    if length(dimAdjust) == 1
        dimAdjust = fill(dimAdjust[1], size(A, 2))
    end
    PA = Vector{Any}(undef, size(A, 2))
    P = Vector{Any}(undef, size(A, 2))
    PS = Vector{Any}(undef, size(A, 2))
    for i in 1:size(A, 2)
        PA[i], P[i], PS[i] = _ultraS_reduceOne(disc, A[:, i], S[:, i], r[i], dim .+ dimAdjust[i])
    end
    P = blockdiag(map(sparse, P)...)
    PA = hcat(PA...)
    PS = hcat(PS...)
    return PA, P, PS
end

function _ultraS_reduceOne(disc, A, S, m, n)
    P = sparse(1.0I, sum(n), sum(n))
    v = Int[]  # Row indices which are to be removed by projection.
    nn = cumsum([0; n])
    for k in 1:disc.numIntervals
        append!(v, nn[k] + n[k] .- (0:m-1))
    end
    keep = setdiff(1:sum(n), v)
    P = P[keep, :]
    PA = Vector{Any}(undef, length(A))
    PS = Vector{Any}(undef, length(A))
    for j in eachindex(A)
        Aj = _asmat(A[j])
        Sj = _asmat(S[j])
        if size(P, 2) == size(Aj, 1)
            kj = setdiff(1:size(Aj, 1), v)
            PA[j] = Aj[kj, :]
            PS[j] = Sj[setdiff(1:size(Sj, 1), v), :]
        else
            PA[j] = Aj
            PS[j] = Sj
        end
    end
    PA = vcat(PA...)
    PS = vcat(PS...)
    if m == 0 && size(_asmat(A[1]), 2) < sum(n)
        P = eye(1)      # (MATLAB: eye(size(A, 2)) for the column of blocks)
    end
    return PA, P, PS
end

"""
    b = rhs(disc::UltraS, f)

Port of ultraS/rhs: the coefficients of the right-hand side in the output
space, with the constraint values prepended.
"""
function rhs(disc::UltraS, f)
    fDisc = ultraS(f, disc.dimension, disc.domain)
    fDisc.outputSpace = disc.outputSpace
    b = _disc_cell2mat(instantiate(fDisc)[1])
    L = disc.source
    if !isempty(L.constraint)
        b = _mvcat(_asmat(L.constraint.values), b)
    end
    if !isempty(L.continuity)
        b = _mvcat(_asmat(L.continuity.values), b)
    end
    return b
end

"""
    f = toFunctionIn(disc::UltraS, coeffs)

Port of ultraS/toFunctionIn: the CHEBFUN with these Chebyshev coefficients
(one block per subinterval).
"""
function toFunctionIn(disc::UltraS, coeffs)
    dom = disc.domain
    c = _linop_mat2cell(Matrix(_asmat(coeffs)), disc.dimension)
    funs = Any[bndfun(chebtech2(ValsCoeffs(nothing, c[k])), MStruct(domain = dom[k:k+1]))
                for k in eachindex(c)]
    return chebfun(funs)
end

"""
    f = toFunctionOut(disc::UltraS, coeffs[, cutoff])

Port of ultraS/toFunctionOut: the CHEBFUN with these Chebyshev coefficients,
truncated to `cutoff` coefficients if given.
"""
function toFunctionOut(disc::UltraS, coeffs, cutoff = nothing)
    dom = disc.domain
    c = _linop_mat2cell(Matrix(_asmat(coeffs)), disc.dimension)
    m = _linop_cutoffs(cutoff, length(c))
    funs = Vector{Any}(undef, length(c))
    for k in eachindex(c)
        ck = c[k]
        ck = ck[1:Int(min(m[k], size(ck, 1))), :]
        funs[k] = bndfun(chebtech2(ValsCoeffs(nothing, ck)), MStruct(domain = dom[k:k+1]))
    end
    return chebfun(funs)
end

"""
    fx = toValues(disc::UltraS, f[, flag])

Port of ultraS/toValues: the Chebyshev coefficients of the CHEBFUN `f` on
each subinterval, converted to the output space (unless `flag` is true).
"""
function toValues(disc::UltraS, f, flag = false)
    if f isa Number || f isa AbstractArray{<:Number}
        return f
    end
    dom = disc.domain
    numInts = disc.numIntervals
    dim = disc.dimension
    f = restrict(f, dom)
    c = Vector{Any}(undef, numInts)
    for k in 1:numInts
        c[k] = _asmat(chebcoeffs(f.funs[k], dim[k]))
    end
    c = vcat(c...)
    if !mtrue(flag)
        S = _ultraS_convert(disc, 0, disc.outputSpace)
        return S * c
    else
        return c
    end
end

# ---------------------------------------------------------------- trigspec --
function _trigspec_convertOperator(disc::TrigSpec, item)
    dim = disc.dimension
    dom = disc.domain
    tech = returnTech(disc)
    valsDisc = returnValsDisc(tech)
    valsDisc = valsDisc(item, dim, dom)
    M = Matrix(matrix(valsDisc))
    M = vals2coeffs(tech, permutedims(coeffs2vals(tech, permutedims(M))))
    M_flat = vec(M)
    tol = norm(M_flat, Inf) * 1e-10
    if norm(imag.(M_flat), Inf) < 10 * tol
        M = real.(M)
    elseif norm(real.(M_flat), Inf) < 10 * tol
        M = imag.(M)
    end
    M[abs.(M) .< tol] .= 0
    if count(!iszero, M) / length(M) < 0.1
        M = sparse(M)
    end
    return M, nothing
end
convertOperator(disc::TrigSpec, item) = _trigspec_convertOperator(disc, item)

"""Port of trigspec/diff: the Fourier differentiation (a diagonal matrix)."""
function Base.diff(disc::TrigSpec, m::Integer)
    dom = disc.domain
    N = sum(disc.dimension)
    if m == 0
        return sparse(1.0I, N, N)
    end
    rescaleFactor = dom[2] - dom[1]
    return trigspec_diffmat(N, m) * mpower(2 * pi / rescaleFactor, m)
end

"""
    D = trigspec_diffmat(N, m[, flag])

Port of the static `trigspec.diffmat`: the N x N diagonal Fourier
differentiation matrix of order m (in coefficient space).
"""
function trigspec_diffmat(N, m = 1, flag = 0)
    if m > 0
        if mod(N, 2) == 0 # N even
            if mod(m, 2) == 1 # m odd
                d = [0.0; collect(-N/2+1:1:N/2-1)]
                D = (im^m) * spdiagm(0 => mpower(d, m))
                if flag != 0
                    D[1, 1] = (-im * N / 2)^m
                end
            else # m even
                d = collect(-N/2:1:N/2-1)
                D = (im^m) * spdiagm(0 => mpower(d, m))
            end
        else # N odd
            d = collect(-(N-1)/2:1:(N-1)/2)
            D = (im^m) * spdiagm(0 => mpower(d, m))
        end
        return D
    elseif m == 0
        return sparse(1.0I, N, N)
    end
end

"""Port of trigspec/getExpmDimAdjust (zeros)."""
getExpmDimAdjust(disc::TrigSpec) = 0 .* max.(getDiffOrder(disc.source), 0)

"""Port of trigspec/mult: the multiplication matrix by `f` (made periodic)."""
function mult(disc::TrigSpec, f, varargin...)
    n = disc.dimension
    dom = disc.domain
    f = chebfun(f, dom, "periodic", length(f))
    f = simplify(f)
    return trigspec_multmat(sum(n), f)
end

"""
    M = trigspec_multmat(N, f)

Port of the static `trigspec.multmat`: the N x N multiplication matrix by
`f` (a CHEBFUN, BNDFUN or vector of Fourier coefficients) in Fourier
coefficient space.
"""
function trigspec_multmat(N, f)
    a = f isa Union{ChebFun,Fun} ? _disc_coeffsof(f) :
        (f isa Union{Number,AbstractArray{<:Number}} ? f :
         cheb_error("TRIGSPEC:ARGIN:TYPE", "Unrecognised 2nd argument."))
    a = a isa Number ? [a] : vec(collect(a))
    if length(a) == 1
        return a[1] * sparse(1.0I, N, N)
    end
    if mod(length(a), 2) == 0
        a = [a[1] / 2; a[2:end]; a[1] / 2]
    end
    Na = div(length(a), 2) + 1
    if Na < N
        col = [a[Na:end]; zeros(N - Na)]
        row = [a[Na:-1:1]; zeros(N - Na)]
    else
        col = a[Na:end-Na+N]
        row = a[Na:-1:Na-N+1]
    end
    return coeffsDiscretization_sptoeplitz(col, row)
end

"""Port of trigspec/quasi2diffmat."""
function quasi2diffmat(disc::TrigSpec; nargout::Int = 1)
    c = fliplr(disc.coeffs)
    if disc.outputSpace === nothing || _disc_numel(disc.outputSpace) == 0
        disc = copy(disc)
        disc.outputSpace = size(c, 2) - 1
    end
    dim = disc.dimension
    L = spzeros(ComplexF64, sum(dim), sum(dim))
    for j in 1:size(c, 2)
        L = L + mult(disc, c.blocks[j]) * diff(disc, j - 1)
    end
    return nargout > 1 ? (L, nothing) : L
end

"""Port of trigspec/reduce: no projection."""
function Base.reduce(disc::TrigSpec, A, S)
    PA = _disc_cell2mat(A)
    P = sparse(1.0I, maximum(size(PA)), maximum(size(PA)))
    return PA, P, P
end

"""Port of trigspec/rhs: the Fourier coefficients of the right-hand side."""
function rhs(disc::TrigSpec, f)
    fDisc = trigspec(f, disc.dimension, disc.domain)
    fDisc.outputSpace = disc.outputSpace
    return _disc_cell2mat(instantiate(fDisc)[1])
end

"""Port of trigspec/toFunctionIn: the periodic CHEBFUN with these coefficients."""
function toFunctionIn(disc::TrigSpec, coeffs)
    dom = disc.domain
    tech = trigtech(ValsCoeffs(nothing, Matrix(_asmat(coeffs))))
    return chebfun(Any[bndfun(tech, MStruct(domain = dom))])
end

"""
    f = toFunctionOut(disc::TrigSpec, coeffs[, cutoff])

Port of trigspec/toFunctionOut: the periodic CHEBFUN with these Fourier
coefficients (truncated symmetrically to `cutoff` (made odd) if given).
"""
function toFunctionOut(disc::TrigSpec, coeffs, cutoff = nothing)
    m = cutoff !== nothing ? _trig_oddcutoff(cutoff) : Inf
    coeffs = Matrix(_asmat(coeffs))
    numelc = length(coeffs)
    if length(m) != numelc
        m = fill(Float64(maximum(m)), numelc)
    else
        m = Float64.(vec(collect(m)))
    end
    for k in 1:numelc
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
    end
    dom = disc.domain
    tech = trigtech(ValsCoeffs(nothing, coeffs))
    return chebfun(Any[bndfun(tech, MStruct(domain = dom))])
end

"""Port of trigspec/toValues: the Fourier coefficients of `f`."""
function toValues(disc::TrigSpec, f, flag = false)
    if f isa Number || f isa AbstractArray{<:Number}
        return f
    end
    dim = disc.dimension
    xx = trigpts(sum(dim), f.domain)
    return vals2coeffs(TrigTech, _asmat(feval(f, xx)))
end
