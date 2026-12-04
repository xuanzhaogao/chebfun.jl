# Port of @opDiscretization: abstract class for discretizations of linear
# operators (LINOP, CHEBMATRIX, LINBLOCK).
#
# Fields `dimAdjust` and `projOrder` are either an Int or an Int matrix, as
# in MATLAB (a scalar, or a matrix of the size of the source / a row with one
# entry per variable).

# ----------------------------------------------------------- basic helpers --
function Base.getproperty(disc::OpDiscretization, s::Symbol)
    if s === :numIntervals
        return length(getfield(disc, :domain)) - 1
    else
        return getfield(disc, s)
    end
end

function Base.setproperty!(disc::OpDiscretization, s::Symbol, v)
    if s === :domain
        setfield!(disc, :domain, Float64.(vec(collect(v))))
    elseif s === :dimension
        setfield!(disc, :dimension, _disc_dimvec(v))
    else
        setfield!(disc, s, v)
    end
    return v
end

_disc_dimvec(v::Number) = [Int(v)]
_disc_dimvec(v::AbstractArray) = Int[Int(x) for x in vec(collect(v))]
_disc_dimvec(::Nothing) = Int[]

Base.copy(d::T) where {T<:OpDiscretization} =
    T((getfield(d, k) isa Array ? copy(getfield(d, k)) : getfield(d, k) for k in fieldnames(T))...)

"""`isempty(disc)`: TRUE if the discretization has no source."""
Base.isempty(disc::OpDiscretization) = disc.source === nothing || _cm_isempty(disc.source)

"""`isFactored(disc)`: is there a stored factorization? (FALSE by default.)"""
isFactored(disc::OpDiscretization) = false

"""
    x, disc = mldivide(disc, A, b)

Port of opDiscretization/mldivide: solve `A x = b` (`x = A\\b`).
"""
mldivide(disc::OpDiscretization, A, b) = (A \ b, disc)

# numel / first row of a MATLAB scalar-or-matrix value.
_disc_numel(x::Number) = 1
_disc_numel(x::AbstractArray) = length(x)
_disc_row1(x::Number) = [x]
_disc_row1(x::AbstractMatrix) = vec(x[1, :])
_disc_row1(x::AbstractVector) = vec(x)
_disc_scalar(x::Number) = x
_disc_scalar(x::AbstractArray) = length(x) == 1 ? x[1] : error("not a scalar")

# MATLAB vertical concatenation, ignoring 0x0 empties ([]).
function _mvcat(As...)
    keep = [A for A in As if !(A isa AbstractArray && size(A) == (0, 0)) && A !== nothing]
    isempty(keep) && return zeros(0, 0)
    length(keep) == 1 && return _asmat(keep[1])
    return vcat(map(_asmat, keep)...)
end
_asmat(A::AbstractMatrix) = A
_asmat(A::AbstractVector) = reshape(A, :, 1)
_asmat(A::Number) = fill(A, 1, 1)

# MATLAB blkdiag of matrices (sparse if any input is sparse).
function _blkdiag(blocks...)
    blocks = map(_asmat, blocks)
    m = sum(size(b, 1) for b in blocks)
    n = sum(size(b, 2) for b in blocks)
    if any(b -> b isa AbstractSparseMatrix, blocks)
        return blockdiag(map(b -> sparse(b), blocks)...)
    end
    T = promote_type(map(eltype, blocks)...)
    out = zeros(T, m, n)
    i = 0
    j = 0
    for b in blocks
        out[i+1:i+size(b, 1), j+1:j+size(b, 2)] = b
        i += size(b, 1)
        j += size(b, 2)
    end
    return out
end

# MATLAB cell2mat of a matrix of numeric blocks (sparse if any is sparse).
function _disc_cell2mat(C)
    C isa AbstractArray{<:Number} && return C
    rows = [_hcat_mat([_asmat(C[i, j]) for j in axes(C, 2)]) for i in axes(C, 1)]
    return length(rows) == 1 ? rows[1] : vcat(rows...)
end
_hcat_mat(v) = length(v) == 1 ? v[1] : hcat(v...)

# ------------------------------------------------------------ extractBlock --
"""
    disc = extractBlock(disc, j, k)

Port of opDiscretization/extractBlock: the discretization of the (j, k)
block of the source, with the dimension adjusted for that block.
"""
function extractBlock(disc::OpDiscretization, j, k)
    disc = copy(disc)
    if disc.source isa AbstractChebMatrix
        disc.source = disc.source.blocks[j, k]
    end
    if _disc_numel(disc.dimAdjust) > 1
        disc.dimAdjust = disc.dimAdjust[j, k]
    end
    disc.dimension = disc.dimension .+ _disc_scalar(disc.dimAdjust)
    disc.dimAdjust = 0
    if _disc_numel(disc.projOrder) > 1
        disc.projOrder = vec(disc.projOrder)[j]
    end
    return disc
end

# ---------------------------------------------------------- getConstraints --
"""
    B = getConstraints(disc)

Port of opDiscretization/getConstraints: the discretized (matrix) form of the
constraints and continuity conditions of the LINOP source of `disc`
(continuity rows first).
"""
function getConstraints(disc::OpDiscretization)
    dom = disc.domain
    dim = disc.dimension
    dimAdjust = reshape(_disc_row1(disc.dimAdjust), 1, :)
    discType = typeof(disc)
    L = disc.source
    B = zeros(0, 0)
    if !isempty(L.constraint)
        disc2 = discType(L.constraint.functional, dim, dom)
        numRows = size(disc2.source, 1)
        disc2.dimAdjust = repeat(dimAdjust, numRows, 1)
        B = matrix(disc2, dim, dom)
    end
    if !isempty(L.continuity)
        disc2 = discType(L.continuity.functional, dim, dom)
        numRows = size(disc2.source, 1)
        disc2.dimAdjust = repeat(dimAdjust, numRows, 1)
        B = _mvcat(matrix(disc2, dim, dom), B)
    end
    return B
end

# ------------------------------------------------------- static functions --
"""
    dimAdjust = opDiscretization_getDimAdjust(L)

Port of the static `opDiscretization.getDimAdjust`: the size of the input
space relative to the discretization dimension (0 for non-LINOP sources,
the maximal nonnegative differential order of each variable otherwise).
"""
function opDiscretization_getDimAdjust(L)
    if !(L isa LinOp)
        return 0
    else
        dimAdjust = maximum(getDiffOrder(L), dims = 1)
        dimAdjust = max.(dimAdjust, 0)
        return repeat(dimAdjust, size(L, 1), 1)
    end
end

"""
    projOrder = opDiscretization_getProjOrder(L)

Port of the static `opDiscretization.getProjOrder`: the projection order of a
LINOP (or of the source of a discretization); 0 otherwise.
"""
function opDiscretization_getProjOrder(L)
    if L isa OpDiscretization
        L = L.source
    end
    if L isa LinOp
        return getProjOrder(L)[1]
    else
        return 0
    end
end

# ---------------------------------------------------------------- mat2fun --
"""
    f = mat2fun(disc, values[, cutoff])

Port of opDiscretization/mat2fun: convert a matrix of values (one column per
function) of all the variables of the system to a cell (Vector) of
CHEBFUNs (function variables) and numbers (scalar variables).
"""
function mat2fun(disc::OpDiscretization, values, cutoff = nothing)
    n = disc.dimension                     # Discretization points of each function.
    isFun = isFunVariable(disc.source)     # Which variables are functions?
    numVar = length(isFun)                 # Number of functions to return.
    if values isa AbstractVector{<:Any} && !(values isa AbstractVector{<:Number})
        values = vcat(map(_asmat, values)...)
    end
    values = _asmat(values)
    componentLength = ones(Int, numVar)    # all scalars.
    componentLength[isFun] .= sum(n)       # total length of each function component.
    values = _linop_mat2cell(values, componentLength)
    f = Vector{Any}(undef, numVar)
    for j in 1:numVar
        if isFun[j] && cutoff !== nothing
            f[j] = toFunctionOut(disc, values[j], cutoff)
        elseif isFun[j]
            f[j] = toFunctionOut(disc, values[j])
        else
            f[j] = values[j]
        end
    end
    return f
end

"""
    c = mat2poly(disc, values)

Port of opDiscretization/mat2poly: Chebyshev (or Fourier) coefficients of the
functions represented by `values` (a cell of per-interval coefficient
matrices for each function variable).
"""
function mat2poly(disc::OpDiscretization, values)
    isFun = isFunVariable(disc.source)
    numVar = length(isFun)
    f = mat2fun(disc, values)
    c = Vector{Any}(undef, numVar)
    for i in 1:numVar
        if isFun[i]
            c[i] = permutedims(get(f[i], "coeffs", 1))
        else
            c[i] = f[i]
        end
    end
    return c
end

# ----------------------------------------------------------------- matrix --
"""
    M = matrix(disc[, dim[, domain]])
    M, P, B, A, PS = matrix(disc[, dim[, domain]]; nargout = 5)

Port of opDiscretization/matrix: the matrix of the discretization `disc`
(with dimension `dim` and domain `domain` if given).  For a LINOP source,
`M = [B; PA]` is the square matrix with the constraint rows `B` and the
projected operator `PA = P*A`; `P` is the projection matrix, `A` the
unprojected blocks (a matrix of blocks), `PS` the projected conversion
(identity for collocation).
"""
function matrix(disc::OpDiscretization, dim = nothing, domain = nothing; nargout::Int = 1)
    disc = copy(disc)
    if dim !== nothing
        disc.dimension = dim
    end
    if domain !== nothing
        disc.domain = domain
    end
    if length(disc.domain) - 1 != length(disc.dimension)
        # (MATLAB: if ( length(disc.dimension == 1 ) ) -- always true.)
        d = disc.dimension
        dom = disc.domain
        disc.dimension = repeat(d, length(dom) - 1)
    end
    if nargout > 1 && !(disc.source isa LinOp)
        cheb_error("CHEBFUN:OPDISCRETIZATION:matrix:matrix",
                   "MATRIX() of a $(typeof(disc.source)) can only return one output.")
    end
    if any(isinf.(disc.domain))
        cheb_error("CHEBFUN:OPDISCRETIZATION:matrix:isinf",
                   "Discretization on unbounded domains is not supported.")
    end
    A, S = instantiate(disc)
    if disc.source isa LinOp
        PA, P, PS = reduce(disc, A, S)
        B = getConstraints(disc)
        M = _mvcat(B, PA)
        return nargout <= 1 ? M : (M, P, B, A, PS)
    else
        M = A isa AbstractMatrix{Any} ? _disc_cell2mat(A) : A
        return M
    end
end

# ------------------------------------------------------------------ merge --
"""
    discs = merge(disc1, disc2, ...)

Port of opDiscretization/merge: give all discretizations the merged domain
and the maximal dimension, dimAdjust and projOrder.  Returns a tuple.
"""
function Base.merge(firstDisc::OpDiscretization, otherDiscs::OpDiscretization...)
    discs = (firstDisc, otherDiscs...)
    dom = Float64[]
    dimension = [0]
    dimAdjust = 0
    projOrder = 0
    temp = nothing
    for disc in discs
        dom = domain_merge(dom, disc.domain)
        dimAdjust = _merge_mymax(dimAdjust, disc.dimAdjust)
        projOrder = _merge_mymax(projOrder, disc.projOrder)
        numInt = length(dom) - 1
        ld1 = length(dimension)
        dimension = [dimension; fill(dimension[end], numInt - ld1)]
        ld2 = length(disc.dimension)
        if !isempty(disc.dimension)
            temp = [disc.dimension; fill(disc.dimension[end], numInt - ld2)]
        end
        dimension = max.(dimension, temp)
    end
    out = map(copy, discs)
    for d in out
        d.domain = dom
        d.dimension = dimension
        d.dimAdjust = dimAdjust
        d.projOrder = projOrder
    end
    return out
end
function _merge_mymax(a, b)
    if _disc_numel(a) == 0
        return b
    elseif _disc_numel(b) == 0
        return a
    else
        return max.(a, b)
    end
end

# -------------------------------------------------------------- partition --
"""
    u = partition(disc, values)

Port of opDiscretization/partition: split the values (or matrix of columns)
of all the variables of the system into a cell (Vector) with one entry per
variable.
"""
function partition(disc::OpDiscretization, values)
    isFun = isFunVariable(disc.source)
    m = ones(Int, length(isFun))
    m[isFun] .= sum(disc.dimension)
    return _linop_mat2cell(values, m)
end



# -------------------------------------------------------- testConvergence --
"""
    isDone, cutoff, vscale = testConvergence(disc, values[, vscale[, pref]]; nargout = 3)

Port of opDiscretization/testConvergence: check the happiness of the
functions with the discrete `values` (a cell (Vector) of the values of the
function variables), using the tech of `pref.discretization`, the tolerance
`pref.bvpTol` and the check `pref.happinessCheck`.  `isDone` has one entry
per subinterval; `cutoff` is numIntervals x numColumns.
"""
function testConvergence(disc::OpDiscretization, values, vscale = 0, pref = nothing;
                         nargout::Int = 2)
    if pref === nothing
        pref = cheboppref()
    end
    u = toFunctionOut(disc, hcat(map(_asmat, values)...))
    numCol = size(u, 2)
    coeffs = get(u, "coeffs", 1)
    d = disc.domain
    numInt = length(d) - 1
    isDone = falses(numInt)
    cutoff = zeros(Int, numInt, numCol)
    discPreference = pref.discretization()
    tech = returnTech(discPreference)
    vscale = _tc_max(rowmat(_linop_vscale(u)), vscale)
    data = MStruct(vscale = vscale)
    prefTech = techPref(tech)
    prefTech.chebfuneps = pref.bvpTol
    prefTech.happinessCheck = pref.happinessCheck
    for i in 1:numInt
        c = hcat([_asmat(coeffs[i, j]) for j in 1:size(coeffs, 2)]...)
        f = make(tech, ValsCoeffs(nothing, c))
        ok, cut = happinessCheck(f, nothing, nothing, data, prefTech)
        isDone[i] = ok
        cutoff[i, :] .= cut
    end
    # (isDone = all(isDone, 2) is a no-op for a column.)
    return nargout <= 2 ? (isDone, cutoff) : (isDone, cutoff, vscale)
end
_linop_vscale(u) = vscale(u)
_tc_max(a, b::Number) = mmax.(a, b)
_tc_max(a, b::AbstractArray) = isempty(b) ? a : mmax.(a, rowmat(b))

# ---------------------------------------------------------- whichInterval --
"""
    intNum = whichInterval(disc, location, direction)

Port of opDiscretization/whichInterval: the index of the subinterval of
`disc.domain` containing `location`; at a breakpoint `direction < 0` selects
the left subinterval.
"""
function whichInterval(disc::OpDiscretization, location, direction)
    numIntervals = length(disc.domain)
    if numIntervals == 2
        return 1
    end
    intNum = findlast(location .>= disc.domain)
    if intNum == numIntervals
        if direction > 0
            cheb_error("CHEBFUN:OPDISCRETIZATION:whichInterval:undefined",
                       "Evaluation direction is undefined at the location.")
        end
        direction = -1  # this forces the adjustment below
    end
    len = disc.domain[end] - disc.domain[1]
    if direction < 0 && abs(location - disc.domain[intNum]) < 10 * eps() * len
        intNum = intNum - 1
    end
    return intNum
end

partition(f) = cheb_error("DISKFUN:partition:unknown",
                          "Undefined function 'partition' for input argument of type $(typeof(f)).")
