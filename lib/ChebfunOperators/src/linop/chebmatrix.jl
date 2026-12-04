# Port of @chebmatrix: compound matrix of operators, functionals, CHEBFUNs
# and scalars.
#
# Indexing conventions (MATLAB -> Julia):
#   A{i,j}   (a block, native type)   ->  A[i, j]      (A[k] linear)
#   A(i,j)   (a sub-CHEBMATRIX)       ->  A(i, j)      (A(k) linear)
#   A{i,j} = B                        ->  A[i, j] = B
#   A(i,j) = B                        ->  A = subsasgn(A, "()", (i, j), B)
#   A.blocks, A.domain, A.diffOrder, A.isNotDiffOrInt, A.iszero
# MATLAB concatenation [A, B; C, D] is written [A B; C D] in Julia (a comma
# makes a Julia vector).

# ------------------------------------------------------------- constructor --
"""
    chebmatrix(data[, dom])

Port of the CHEBMATRIX constructor.  `data` may be a cell array (a
`Matrix{Any}`/`Vector{Any}`, a vector is a column) of blocks (operator and
functional blocks, CHEBFUNs, scalars), a CHEBMATRIX (its blocks are copied),
a numeric matrix or a CHEBFUN (split with `num2cell`), or a single block.
The domain is the union of the breakpoints of the blocks (and `dom`).

Examples:
    d = [-2, 2]
    I = operatorBlock_eye(d); D = operatorBlock_diff(d)
    x = chebfun(x -> x, d)
    A = [I+D abs(x); functionalBlock_sum(d) 0]
"""
function chebmatrix(data, dom = nothing)
    blocks, domain = _chebmatrix_init(data)
    A = ChebMatrix(blocks, domain)
    if dom !== nothing
        A.domain = chebmatrix_mergeDomains(A.domain, dom)
    end
    return A
end
chebmatrix() = ChebMatrix()

# The body of the MATLAB constructor (shared with the LINOP constructor).
function _chebmatrix_init(data)
    data = _chebmatrix_parseData(data)
    if _chebmatrix_isemptydata(data)
        # Return an empty CHEBMATRIX:
        return Matrix{Any}(undef, 0, 0), Float64[]
    elseif data isa AbstractArray && !(data isa AbstractArray{<:Number})
        # E.g., CHEBMATRIX({A, f ; g.' m});
        blocks = _cm_cell(data)
        return blocks, chebmatrix_mergeDomains(blocks...)
    elseif data isa AbstractChebMatrix
        # Simply return the same CHEBMATRIX:
        return copy(data.blocks), copy(data.domain)
    else
        # E.g., CHEBMATRIX(f), CHEBMATRIX(a), or CHEBMATRIX(L).
        blocks = Matrix{Any}(undef, 1, 1)
        blocks[1] = data
        dom = Float64[]
        try
            dom = Float64.(collect(_cm_domainof(data)))
        catch
            # Forgive the fact that data doesn't have a domain.
        end
        return blocks, dom
    end
end

_cm_domainof(x::Union{ChebFun,LinBlock,AbstractChebMatrix}) = x.domain
_cm_domainof(x::Quasimatrix) = x.columns[1].domain
_cm_domainof(x) = error("no domain")

_chebmatrix_isemptydata(data::AbstractChebMatrix) = false
_chebmatrix_isemptydata(data::AbstractArray) = isempty(data)
_chebmatrix_isemptydata(data::Union{ChebFun,Quasimatrix}) = isempty(data)
_chebmatrix_isemptydata(::Nothing) = true
_chebmatrix_isemptydata(data) = false

# A MATLAB cell array as a Matrix{Any} (a vector is a column).
function _cm_cell(data::AbstractArray)
    if data isa AbstractVector
        out = Matrix{Any}(undef, length(data), 1)
        for k in eachindex(data)
            out[k] = data[k]
        end
        return out
    else
        return convert(Matrix{Any}, data)
    end
end

function _chebmatrix_parseData(data)
    if data isa AbstractChebMatrix
        # Do nothing.
    elseif data isa AbstractArray{<:Number}
        data = _cm_num2cell(data)
    elseif data isa ChebFun || data isa Quasimatrix
        data = isempty(data) ? data : _cm_cell(num2cell(data))
    elseif data isa AbstractArray
        # A cell array: entries must be scalar.
        if !all(x -> _cm_numel(x) == 1, data)
            cheb_error("CHEBFUN:CHEBMATRIX:input:nonscalarcell",
                       "Entries in cell input to CHEBMATRIX constructor must be scalar.")
        end
        if any(x -> x isa ChebFun && numColumns(x) > 1, data)
            cheb_error("CHEBFUN:CHEBMATRIX:input:arraychebfun",
                       "CHEBFUN entries in cell input to CHEBMATRIX constructor must be scalar.")
        end
    else
        # You're on your own, Chuck.
    end
    return data
end

# MATLAB numel of a block.
_cm_numel(x::Number) = 1
_cm_numel(x::AbstractArray) = length(x)
_cm_numel(x::Quasimatrix) = length(x.columns)
_cm_numel(x) = 1

# MATLAB num2cell of a numeric array.
_cm_num2cell(x::Number) = (c = Matrix{Any}(undef, 1, 1); c[1] = x; c)
function _cm_num2cell(x::AbstractArray{<:Number})
    c = x isa AbstractVector ? Matrix{Any}(undef, length(x), 1) : Matrix{Any}(undef, size(x)...)
    for k in eachindex(x)
        c[k] = x[k]
    end
    return c
end

Base.copy(A::ChebMatrix) = ChebMatrix(copy(A.blocks), copy(A.domain))

# ------------------------------------------------------ dependent properties --
function Base.getproperty(A::AbstractChebMatrix, s::Symbol)
    if s === :diffOrder
        return getDiffOrder(A)
    elseif s === :isNotDiffOrInt
        return getIsNotDiffOrInt(A)
    elseif s === :iszero
        return iszero(A)
    elseif s === :isFunVariable
        return isFunVariable(A)
    else
        return getfield(A, s)
    end
end
Base.propertynames(A::ChebMatrix, private::Bool = false) =
    (:blocks, :domain, :diffOrder, :isNotDiffOrInt)

function Base.setproperty!(A::AbstractChebMatrix, s::Symbol, v)
    if s === :blocks
        setfield!(A, :blocks, v isa Matrix{Any} ? v : _cm_cell(v))
    elseif s === :domain
        setfield!(A, :domain, Float64.(vec(collect(v))))
    elseif s === :constraint || s === :continuity
        setfield!(A, s, _linopConstraint_convert(v))
    elseif s === :hasGivenJumpsAt
        setfield!(A, s, Float64.(vec(collect(v))))
    else
        setfield!(A, s, v)
    end
    return v
end

"""
    getDiffOrder(A)   /  A.diffOrder

Differential order of each CHEBMATRIX block (a matrix of the size of `A`;
blocks that are not OPERATORBLOCKs have order 0).
"""
function getDiffOrder(A::AbstractChebMatrix)
    d = zeros(Int, size(A))
    # Loop through all elements.
    for j in eachindex(A.blocks)
        if A.blocks[j] isa OperatorBlock
            d[j] = A.blocks[j].diffOrder
        end
    end
    return d
end

"""
    getIsNotDiffOrInt(A)   /  A.isNotDiffOrInt

Are the CHEBMATRIX blocks operators not involving differentiation or
integration?  (A 0/1 matrix; blocks that are not OPERATORBLOCKs give 0.)
"""
function getIsNotDiffOrInt(A::AbstractChebMatrix)
    d = zeros(Int, size(A))
    for j in eachindex(A.blocks)
        if A.blocks[j] isa OperatorBlock
            d[j] = A.blocks[j].isNotDiffOrInt
        end
    end
    return d
end

# --------------------------------------------------------------- size, end --
"""`size(A)`: number of blocks in each dimension of a CHEBMATRIX."""
Base.size(A::AbstractChebMatrix) = size(A.blocks)
Base.size(A::AbstractChebMatrix, k::Integer) = size(A.blocks, k)
"""`length(A)`: `max(size(A))` (0 for an empty CHEBMATRIX)."""
Base.length(A::AbstractChebMatrix) = isempty(A.blocks) ? 0 : maximum(size(A.blocks))
Base.isempty(A::AbstractChebMatrix) = isempty(A.blocks)
Base.lastindex(A::AbstractChebMatrix) = prod(size(A.blocks))
Base.lastindex(A::AbstractChebMatrix, k::Integer) = size(A.blocks, k)
Base.firstindex(A::AbstractChebMatrix) = 1
Base.ndims(A::AbstractChebMatrix) = 2

"""
    isFunVariable(A[, k])

Which variables (columns) of the CHEBMATRIX are functions (as opposed to
scalars)?  A logical row vector.
"""
function isFunVariable(A::AbstractChebMatrix, k = nothing)
    rowSize, colSize = blockSizes(A; nargout = 2)
    out = isempty(colSize) ? Bool[] : vec(isinf.(colSize[1, :]))
    return k === nothing ? out : out[k]
end

"""
    blockSizes(A)                  -> matrix of (rows, cols) size tuples
    m, n = blockSizes(A; nargout=2) -> matrices of row and column sizes

Port of chebmatrix/blockSizes: `(Inf, Inf)` for an operator block,
`(1, Inf)` for a functional block, `(Inf, 1)` for a CHEBFUN block and
`(1, 1)` for a scalar block.
"""
function blockSizes(A::AbstractChebMatrix; nargout::Int = 1)
    if nargout <= 1
        return map(_cm_size, A.blocks)
    else
        m = Float64[_cm_size(x)[1] for x in A.blocks]
        n = Float64[_cm_size(x)[2] for x in A.blocks]
        return reshape(m, size(A.blocks)), reshape(n, size(A.blocks))
    end
end

# MATLAB size of a block, as a tuple of Float64.
_cm_size(x::Number) = (1.0, 1.0)
_cm_size(x::AbstractMatrix) = Float64.(size(x))
_cm_size(x::AbstractVector) = (Float64(length(x)), 1.0)
function _cm_size(x::Union{ChebFun,Quasimatrix})
    s = size(x)
    return (Float64(s[1]), Float64(s[2]))
end
_cm_size(x::LinBlock) = Float64.(size(x))
_cm_size(x::AbstractChebMatrix) = Float64.(size(x))
_cm_size(::Nothing) = (0.0, 0.0)
_cm_size(x) = Float64.(size(x))

"""Port of chebmatrix/blockClasses: the type of each block."""
blockClasses(L::AbstractChebMatrix) = map(typeof, L.blocks)

# ------------------------------------------------------------- simple methods --
"""
    ctranspose(A)  /  A'

Transpose a CHEBMATRIX: transposes `A.blocks` and each of the entries (the
block entries are transposed with MATLAB's `ctranspose`).
"""
function Base.adjoint(A::AbstractChebMatrix)
    A = copy(A)
    blocks = similar(A.blocks)
    for k in eachindex(A.blocks)
        blocks[k] = _cm_ctranspose(A.blocks[k])
    end
    A.blocks = permutedims(blocks)
    return A
end
_cm_ctranspose(b::LinBlock) = b
_cm_ctranspose(b) = adjoint(b)

"""Transpose a CHEBMATRIX (`A.blocks`, but _not_ its entries)."""
function Base.transpose(A::AbstractChebMatrix)
    A = copy(A)
    A.blocks = permutedims(A.blocks)
    return A
end

"""Port of chebmatrix/num2cell: the blocks of the CHEBMATRIX."""
num2cell(A::AbstractChebMatrix) = A.blocks

"""
    simplify(A)

Simplify the CHEBFUN components of a CHEBMATRIX (other entries are not
affected).
"""
function simplify(A::AbstractChebMatrix, varargin...)
    A = copy(A)
    blocks = copy(A.blocks)
    for k in eachindex(blocks)
        if blocks[k] isa ChebFun
            blocks[k] = simplify(blocks[k], varargin...)
        end
    end
    A.blocks = blocks
    return A
end

"""
    vscale(A)

Vertical scales of the entries of a CHEBMATRIX: `vscale` for CHEBFUNs,
`abs` for scalars and NaN for operators.
"""
function vscale(A::AbstractChebMatrix)
    out = fill(NaN, size(A.blocks))
    for k in eachindex(A.blocks)
        v = A.blocks[k]
        s = _cm_size(v)
        if isfinite(max(s...))
            out[k] = abs(v)
        elseif isfinite(min(s...))
            out[k] = vscale(v)
        end
    end
    return out
end

"""
    iszero(A)

A matrix with 1 where the block of `A` is a LINBLOCK with `.iszero` set, 0
otherwise (used for linearity detection in CHEBOP).
"""
function Base.iszero(A::AbstractChebMatrix)
    fBlocks = A.blocks
    isz = zeros(Int, size(fBlocks))
    for j in eachindex(fBlocks)
        if fBlocks[j] isa LinBlock
            isz[j] = fBlocks[j].iszero
        end
    end
    return isz
end

"""Port of chebmatrix/fliplr."""
function fliplr(F::AbstractChebMatrix)
    F = copy(F)
    F.blocks = reverse(F.blocks, dims = 2)
    return F
end

"""Port of chebmatrix/flipud."""
function flipud(F::AbstractChebMatrix)
    F = copy(F)
    F.blocks = reverse(F.blocks, dims = 1)
    return F
end

# ---------------------------------------------------------------- cellfun --
"""
    B = cellfun(op, A[, A2, ...])
    C = cellfun(op, A, ..., "UniformOutput", true)

Port of chebmatrix/cellfun: apply `op` to each block of the CHEBMATRIX `A`
(and the corresponding blocks of `A2`, ...).  Returns a CHEBMATRIX, or with
`"UniformOutput", true` a matrix of the (scalar) results.  Note that in
contrast to the built-in CELLFUN, 'UniformOutput' is false by default.
"""
function cellfun(op, A::AbstractChebMatrix, varargin...)
    varargin = Any[varargin...]
    uniOut = false
    for k in length(varargin)-1:-1:1
        if (varargin[k] isa AbstractString || varargin[k] isa Symbol) &&
           lowercase(String(varargin[k])) == "uniformoutput"
            uniOut = varargin[k+1]
            deleteat!(varargin, k:k+1)
            break
        end
    end
    # Convert additional inputs to arrays of cells (i.e., just .blocks).
    others = [v.blocks for v in varargin]
    if any(o -> size(o) != size(A.blocks), others)
        cheb_error("MATLAB:cellfun:UnequalSize",
                   "All of the input arguments must be of the same size and shape.")
    end
    if !mtrue(uniOut)
        A = copy(A)
        A.blocks = _cm_cell([op(A.blocks[k], (o[k] for o in others)...) for k in CartesianIndices(A.blocks)])
        return A
    else
        return [op(A.blocks[k], (o[k] for o in others)...) for k in CartesianIndices(A.blocks)]
    end
end

const _CMNumT2 = Union{Number,AbstractArray{<:Number}}

# Elementwise functions applied to each block.
for f in (:abs, :acos, :acosd, :acosh, :acot, :acotd, :acoth, :acsc, :acscd, :acsch,
          :asec, :asecd, :asech, :asin, :asind, :asinh, :atan, :atand, :atanh,
          :cos, :cosd, :cosh, :cot, :cotd, :coth, :csc, :cscd, :csch,
          :exp, :expm1, :floor, :imag, :log, :log10, :log1p, :log2, :real,
          :sec, :secd, :sech, :sign, :sin, :sind, :sinh, :sqrt, :tan, :tand, :tanh,
          :erf, :erfc, :erfcinv, :erfcx, :erfinv)
    @eval $f(A::AbstractChebMatrix) = cellfun($f, A)
end
Base.round(A::AbstractChebMatrix) = cellfun(round, A)
fix(A::AbstractChebMatrix) = cellfun(fix, A)
reallog(A::AbstractChebMatrix) = cellfun(reallog, A)
heaviside(A::AbstractChebMatrix) = cellfun(heaviside, A)
Base.sinc(A::AbstractChebMatrix) = cellfun(sinc, A)
Base.diff(A::AbstractChebMatrix, varargin...) = cellfun(a -> diff(a, varargin...), A)
"""Port of chebmatrix/double: the numeric matrix of the (scalar) blocks."""
double(A::AbstractChebMatrix) = cellfun(x -> x, A, "UniformOutput", true)
"""Port of chebmatrix/feval: `feval` of each block (numeric output)."""
feval(A::AbstractChebMatrix, varargin...) = cellfun(a -> feval(a, varargin...), A, "UniformOutput", true)
"""Port of chebmatrix/integral: the integral of each block."""
integral(A::AbstractChebMatrix) = cellfun(integral, A, "UniformOutput", true)
"""Port of chebmatrix/max: `maximum` of each block."""
Base.maximum(A::AbstractChebMatrix) = cellfun(maximum, A, "UniformOutput", true)
"""Port of chebmatrix/min: `minimum` of each block."""
Base.minimum(A::AbstractChebMatrix) = cellfun(minimum, A, "UniformOutput", true)
"""Port of chebmatrix/sum: the sum (definite integral) of each block."""
Base.sum(A::AbstractChebMatrix) = cellfun(sum, A, "UniformOutput", true)
"""Port of chebmatrix/uminus."""
uminus(A::AbstractChebMatrix) = cellfun(_cm_uminus, A)
uplus(A::AbstractChebMatrix) = A
Base.:-(A::AbstractChebMatrix) = uminus(A)
Base.:+(A::AbstractChebMatrix) = A
Base.conj(A::AbstractChebMatrix) = cellfun(conj, A)

"""Port of chebmatrix/mrdivide: division of each block by a scalar."""
function mrdivide(A::AbstractChebMatrix, b)
    if b isa Number
        return cellfun(a -> a / b, A)
    else
        cheb_error("CHEBFUN:CHEBMATRIX:mrdivide:notScalar",
                   "CHEBMATRIX/MRDIVIDE only supports division by scalars.")
    end
end
Base.:/(A::AbstractChebMatrix, b) = mrdivide(A, b)

"""Port of chebmatrix/power."""
power(A::AbstractChebMatrix, b::Union{_CMNumT2,AbstractChebMatrix}) = _chebmatrix_power(A, b)
power(A::_CMNumT2, b::AbstractChebMatrix) = _chebmatrix_power(A, b)
function _chebmatrix_power(A, b)
    if b isa Number || b isa AbstractArray{<:Number}
        return cellfun(a -> power(a, b), A)
    elseif A isa Number || A isa AbstractArray{<:Number}
        return cellfun(bb -> power(A, bb), b)
    else
        return cellfun(power, A, b)
    end
end

"""Port of chebmatrix/rdivide."""
rdivide(A::AbstractChebMatrix, b::Union{_CMNumT2,AbstractChebMatrix}) = _chebmatrix_rdivide(A, b)
rdivide(A::_CMNumT2, b::AbstractChebMatrix) = _chebmatrix_rdivide(A, b)
function _chebmatrix_rdivide(A, b)
    if b isa Number || b isa AbstractArray{<:Number}
        if b isa Number
            return cellfun(a -> rdivide(a, b), A)
        else
            if size(A.blocks) != size(b)
                cheb_error("CHEBFUN:CHEBMATRIX:rdivide:dimensions", "Matrix dimensions must agree.")
            end
            A = copy(A)
            blocks = copy(A.blocks)
            for k in eachindex(b)
                blocks[k] = blocks[k] / b[k]
            end
            A.blocks = blocks
            return A
        end
    elseif A isa Number || A isa AbstractArray{<:Number}
        return cellfun(bb -> rdivide(A, bb), b)
    else
        return cellfun(rdivide, A, b)
    end
end

"""Port of chebmatrix/times."""
times(A::AbstractChebMatrix, b::Union{_CMNumT2,AbstractChebMatrix}) = _chebmatrix_times(A, b)
times(A::_CMNumT2, b::AbstractChebMatrix) = _chebmatrix_times(A, b)
times(A::AbstractChebMatrix, b::AbstractChebfun) = _chebmatrix_times(A, b)
times(A::AbstractChebfun, b::AbstractChebMatrix) = _chebmatrix_times(A, b)
function _chebmatrix_times(A, b)
    # Convert matrices to chebmatrices:
    if !(b isa Number)
        b = b isa AbstractChebMatrix ? b : chebmatrix(b)
    end
    if !(A isa Number)
        A = A isa AbstractChebMatrix ? A : chebmatrix(A)
    end
    if b isa Number
        return cellfun(a -> _cm_times(a, b), A)
    elseif A isa Number
        return cellfun(bb -> _cm_times(A, bb), b)
    else
        return cellfun(_cm_times, A, b)
    end
end
_cm_times(a::Number, b::Number) = a * b
_cm_times(a, b) = times(a, b)

# --------------------------------------------------------------- indexing --
"""
    A[i, j]  /  A[k]

MATLAB `A{i,j}`: the block(s) of a CHEBMATRIX in their native type.
"""
Base.getindex(A::AbstractChebMatrix, i...) = A.blocks[i...]

"""
    A[i, j] = B

MATLAB `A{i,j} = B`: replace a block.
"""
function Base.setindex!(A::AbstractChebMatrix, B, i...)
    blocks = copy(A.blocks)
    blocks[i...] = B
    A.blocks = blocks
    return A
end

"""
    A(i, j)  /  A(k)

MATLAB `A(i,j)`: the slice (sub-CHEBMATRIX) of `A`.  For a LINOP, `L(n)`
with a single numeric argument is the deprecated realization syntax
`feval(L, n)` (the n-point collocation matrix).
"""
(A::ChebMatrix)(i...) = subsref(A, "()", i...)

"""
    subsref(A, "()", idx...)  /  subsref(A, "{}", idx...)

Port of chebmatrix/subsref: `"()"` gives the slice as a CHEBMATRIX, `"{}"`
the block(s).
"""
function subsref(A::AbstractChebMatrix, typ::AbstractString, idx...)
    if typ == "()"
        return chebmatrix(_cm_slice(A.blocks, idx...))
    elseif typ == "{}"
        return A.blocks[idx...]
    else
        return getproperty(A, Symbol(idx[1]))
    end
end

# MATLAB C(idx...) for a cell array, keeping a matrix shape.
function _cm_slice(c::Matrix{Any}, idx...)
    if length(idx) == 1
        k = idx[1]
        if k isa Colon
            return reshape(c, :, 1)
        end
        v = c[k]
        if !(v isa AbstractArray)
            out = Matrix{Any}(undef, 1, 1)
            out[1] = v
            return out
        end
        # Linear indexing: a vector of a vector keeps its orientation.
        if size(c, 1) == 1
            return reshape(v, 1, :)
        else
            return reshape(v, :, 1)
        end
    else
        i, j = idx
        ii = i isa Integer ? (i:i) : i
        jj = j isa Integer ? (j:j) : j
        return c[ii, jj]
    end
end

"""
    subsasgn(A, "()", idx, B)  /  subsasgn(A, "{}", idx, B)

Port of chebmatrix/subsasgn: `A(idx...) = B` replaces the block(s) or
sub-matrix by the blocks of `B`; `A{idx...} = B` replaces a block.
"""
function subsasgn(A::AbstractChebMatrix, typ::AbstractString, idx, B)
    idx = idx isa Tuple ? idx : (idx,)
    A = copy(A)
    blocks = copy(A.blocks)
    if typ == "()" || typ == "{}"
        dest = view(blocks, idx...)
        if B isa AbstractChebMatrix
            data = B.blocks
        elseif typ == "{}" && B isa AbstractArray && !(B isa AbstractArray{<:Number})
            data = B
        else
            data = Matrix{Any}(undef, 1, 1)
            data[1] = B
        end
        if ndims(dest) == 0
            blocks[idx...] = data[1]
        elseif length(data) == 1
            fill!(dest, data[1])
        else
            dest .= reshape(data, size(dest))
        end
        A.blocks = blocks
    else
        setproperty!(A, Symbol(idx[1]), B)
    end
    return A
end

# ----------------------------------------------------------- concatenation --
"""
    horzcat(A, B, ...)  /  [A B ...]

Port of chebmatrix/horzcat: horizontally combine CHEBMATRIX objects,
operator blocks, CHEBFUNs and scalars, if their row sizes are compatible.
"""
function _chebmatrix_horzcat(varargin...)
    # Remove empty arguments.
    args = Any[v for v in varargin if !_cm_isempty(v)]
    nargs = length(args)
    # First, process the blocks of the inputs, disregarding sizes.
    blocks = Vector{Matrix{Any}}(undef, nargs)
    for n in 1:nargs
        item = args[n]
        if item isa AbstractChebMatrix          # already a cell
            blocks[n] = item.blocks
        elseif item isa LinBlock || item isa ChebFun || item isa Quasimatrix
            c = Matrix{Any}(undef, 1, 1)        # encase in a cell
            c[1] = item
            blocks[n] = c
        else
            blocks[n] = _cm_num2cell(item)      # encase in cell(s)
        end
    end
    # Now check the row sizes. Create an empty vessel if OK.
    m = [size(b, 1) for b in blocks]
    n = [size(b, 2) for b in blocks]
    if !all(m .== m[1])
        cheb_error("CHEBFUN:CHEBMATRIX:horzcat:sizeMismatch", "Incompatible row sizes.")
    end
    B = hcat(blocks...)
    # This step will perform domain compatibility checking.
    C = chebmatrix(B)
    # Finally, check block size compatibility.
    row, col = blockSizes(C; nargout = 2)
    if any(row .!= row[:, 1:1])
        cheb_error("CHEBFUN:CHEBMATRIX:horzcat:blockSizeMismatch",
                   "Block row sizes must be the same.")
    end
    return C
end

"""
    vertcat(A, B, ...)  /  [A; B; ...]

Port of chebmatrix/vertcat: vertically combine CHEBMATRIX objects, operator
blocks, CHEBFUNs and scalars, if their column sizes are compatible.
"""
function _chebmatrix_vertcat(varargin...)
    args = Any[v for v in varargin if !_cm_isempty(v)]
    nargs = length(args)
    blocks = Vector{Matrix{Any}}(undef, nargs)
    for j in 1:nargs
        item = args[j]
        if item isa AbstractChebMatrix
            blocks[j] = item.blocks
        elseif item isa LinBlock
            c = Matrix{Any}(undef, 1, 1)
            c[1] = item
            blocks[j] = c
        elseif item isa ChebFun || item isa Quasimatrix
            blocks[j] = _cm_cell(num2cell(item))
        else
            blocks[j] = _cm_num2cell(item)
        end
    end
    # Now check the column sizes. Create an empty vessel if OK.
    n = [size(b, 2) for b in blocks]
    if !all(n .== n[1])
        cheb_error("CHEBFUN:CHEBMATRIX:vertcat:sizeMismatch", "Incompatible column sizes.")
    end
    B = vcat(blocks...)
    # This step will perform domain compatibility checking.
    C = chebmatrix(B)
    # Finally, check block size compatibility.
    row, col = blockSizes(C; nargout = 2)
    if any(col .!= col[1:1, :])
        cheb_error("CHEBFUN:CHEBMATRIX:vertcat:blockSizeMismatch",
                   "Block column sizes must be the same.")
    end
    return C
end

_cm_isempty(v::Number) = false
_cm_isempty(v::LinBlock) = false
_cm_isempty(v::Nothing) = true
_cm_isempty(v) = isempty(v)

# LINOP versions: cast the result as a linop if there are any linop arguments.
function _linop_cat_result(C, varargin)
    return any(v -> v isa LinOp, varargin) ? linop(C) : C
end

horzcat(A::Union{LinBlock,AbstractChebMatrix}, varargin...) =
    _linop_cat_result(_chebmatrix_horzcat(A, varargin...), (A, varargin...))
vertcat(A::Union{LinBlock,AbstractChebMatrix}, varargin...) =
    _linop_cat_result(_chebmatrix_vertcat(A, varargin...), (A, varargin...))

# Generic concatenation dispatching like MATLAB: if an argument is a
# linop-type object, CHEBMATRIX concatenation is used.
_cm_islinoptype(x) = x isa Union{LinBlock,AbstractChebMatrix}
function _linop_hcat(xs...)
    if any(_cm_islinoptype, xs)
        return _linop_cat_result(_chebmatrix_horzcat(xs...), xs)
    elseif all(x -> x isa _CMNumT2, xs)
        return hcat(xs...)
    else
        return horzcat(xs...)
    end
end
function _linop_vcat(xs...)
    if any(_cm_islinoptype, xs)
        return _linop_cat_result(_chebmatrix_vertcat(xs...), xs)
    elseif all(x -> x isa _CMNumT2, xs)
        return vcat(xs...)
    else
        return vertcat(xs...)
    end
end
function _linop_hvcat(rows::Tuple{Vararg{Int}}, xs...)
    k = 0
    rowcats = Any[]
    for nr in rows
        r = xs[k+1:k+nr]
        if nr == 1
            push!(rowcats, r[1])
        elseif any(_cm_islinoptype, r)
            push!(rowcats, _linop_hcat(r...))
        elseif all(x -> x isa Union{Number,AbstractVecOrMat{<:Number}}, r)
            push!(rowcats, hcat(r...))
        else
            push!(rowcats, horzcat(r...))
        end
        k += nr
    end
    length(rowcats) == 1 && return rowcats[1]
    if any(_cm_islinoptype, rowcats)
        return _linop_vcat(rowcats...)
    elseif all(x -> x isa Union{Number,AbstractVecOrMat{<:Number}}, rowcats)
        return vcat(rowcats...)
    else
        return vertcat(rowcats...)
    end
end

# Julia array syntax.  Methods are generated for a linop-type argument at
# positions 1-4 (preceded by numbers/arrays or CHEBFUNs), avoiding
# ambiguities with the CHEBFUN concatenation methods.
const _CMLinT = Union{LinBlock,AbstractChebMatrix}
const _CMNumT = Union{Number,AbstractVecOrMat{<:Number}}
const _CMFunT = Union{ChebFun,Quasimatrix}
let prefixes = Any[()]
    for depth in 0:3
        for pre in (depth == 0 ? Any[()] : vec(collect(Iterators.product(ntuple(_ -> (:_CMNumT, :_CMFunT), depth)...))))
            args = [Expr(:(::), Symbol("a", i), pre[i]) for i in 1:depth]
            names = [Symbol("a", i) for i in 1:depth]
            @eval Base.hcat($(args...), L::_CMLinT, xs...) = _linop_hcat($(names...), L, xs...)
            @eval Base.vcat($(args...), L::_CMLinT, xs...) = _linop_vcat($(names...), L, xs...)
            @eval Base.hvcat(rows::Tuple{Vararg{Int}}, $(args...), L::_CMLinT, xs...) =
                _linop_hvcat(rows, $(names...), L, xs...)
        end
    end
end

"""
    cat(dim, A, B, ...)

Port of chebmatrix/cat: `cat(1, ...)` is `vertcat`, `cat(2, ...)` `horzcat`.
"""
function _chebmatrix_cat(dim, varargin...)
    if dim == 1
        return _linop_vcat(varargin...)
    elseif dim == 2
        return _linop_hcat(varargin...)
    else
        cheb_error("CHEBFUN:CHEBMATRIX:cat:dim", "Must concatenate along dimension 1 or 2.")
    end
end
Base.cat(dim::Integer, A::_CMLinT, varargin...) = _chebmatrix_cat(dim, A, varargin...)

# ------------------------------------------------------------ mergeDomains --
"""
    chebmatrix_mergeDomains(D1, D2, ...)

Port of the static `chebmatrix.mergeDomains`: merge the domains of
CHEBMATRIX blocks (union of breakpoints, while checking endpoints).  Numeric
scalars are ignored, numeric vectors are domains, CHEBFUNs and LINBLOCKs
contribute their domains.
"""
function chebmatrix_mergeDomains(varargin...)
    # Start by getting all the domains from VARARGIN:
    doms = Any[]
    for item in varargin
        if item isa AbstractArray{<:Number} && length(item) > 1
            push!(doms, Float64.(vec(collect(item))))
        elseif item isa ChebFun || item isa LinBlock || item isa AbstractChebMatrix
            push!(doms, Float64.(vec(collect(item.domain))))
        elseif item isa Quasimatrix
            push!(doms, Float64.(vec(collect(item.columns[1].domain))))
        end
    end
    # Throw away empties
    doms = Any[d for d in doms if !isempty(d)]
    # If we're left with one domain, return it!
    if length(doms) == 1
        return doms[1]
    elseif isempty(doms)
        return Float64[]
    end
    # Often in the CHEBMATRIX case we're dealing with objects that live on the
    # same domains.  The DOMAIN.MERGE() method is pretty expensive, so we
    # check whether we can get away with a cheaper version.
    domLengths = [length(d) for d in doms]
    lengthMatch = !any(domLengths .- domLengths[1] .!= 0)
    if lengthMatch
        dom1 = doms[1]
        domainMatch = all(d -> all(d .- dom1 .== 0), doms[2:end])
        if domainMatch
            return dom1
        else
            return domain_merge(doms...)
        end
    else
        return domain_merge(doms...)
    end
end

# ---------------------------------------------------------------- arithmetic --
"""
    plus(A, B)  /  A + B

Port of chebmatrix/plus: sum of CHEBMATRIX objects, or a CHEBMATRIX and
another compatible object (scalars are added to each block; a numeric matrix
of the same size elementwise).
"""
function plus(A::AbstractChebMatrix, B)
    m, n = size(A)
    # Add a CHEBMATRIX and doubles.
    if B isa Number || B isa AbstractArray{<:Number}
        C = copy(A)
        blocks = copy(C.blocks)
        mB, nB = B isa Number ? (1, 1) : (size(B, 1), size(B, 2))
        if max(mB, nB) == 1              # Scalar expansion for doubles.
            b = B isa Number ? B : B[1]
            for k in eachindex(blocks)
                blocks[k] = _cm_plus(blocks[k], b)
            end
        elseif m == mB && n == nB        # CHEBMATRIX + vector.
            for k in eachindex(blocks)
                blocks[k] = _cm_plus(blocks[k], B[k])
            end
        else
            cheb_error("CHEBFUN:CHEBMATRIX:plus:sizeMismatch1", "Operands must have the same size.")
        end
        C.blocks = blocks
        return C
    end
    # If B is not a CHEBMATRIX, wrap it in a cell.
    if !(B isa AbstractChebMatrix)
        c = Matrix{Any}(undef, 1, 1)
        c[1] = B
        B = chebmatrix(c)
    end
    mB, nB = size(B)
    if m != mB || n != nB
        cheb_error("CHEBFUN:CHEBMATRIX:plus:sizeMismatch2", "Operands must have the same size.")
    end
    C = Matrix{Any}(undef, m, n)
    for i in 1:m, j in 1:n
        C[i, j] = _cm_plus(A.blocks[i, j], B.blocks[i, j])
    end
    return chebmatrix(C)
end
plus(A, B::AbstractChebMatrix) = plus(B, A)
plus(A::AbstractChebMatrix, B::AbstractChebMatrix) = invoke(plus, Tuple{AbstractChebMatrix,Any}, A, B)
_cm_plus(a::Number, b::Number) = a + b
_cm_plus(a::_CMNumT2, b::_CMNumT2) = a .+ b   # (MATLAB + with implicit expansion)
_cm_plus(a, b) = plus(a, b)

"""Port of chebmatrix/minus: `A + (-B)`."""
minus(A::AbstractChebMatrix, B) = plus(A, _cm_uminus(B))
minus(A, B::AbstractChebMatrix) = plus(A, uminus(B))
minus(A::AbstractChebMatrix, B::AbstractChebMatrix) = plus(A, uminus(B))
_cm_uminus(B::Number) = -B
_cm_uminus(B::AbstractArray{<:Number}) = -B
_cm_uminus(B) = uminus(B)

Base.:+(A::AbstractChebMatrix, B) = plus(A, B)
Base.:+(A, B::AbstractChebMatrix) = plus(A, B)
Base.:+(A::AbstractChebMatrix, B::AbstractChebMatrix) = plus(A, B)
Base.:-(A::AbstractChebMatrix, B) = minus(A, B)
Base.:-(A, B::AbstractChebMatrix) = minus(A, B)
Base.:-(A::AbstractChebMatrix, B::AbstractChebMatrix) = minus(A, B)

"""
    mtimes(A, B)  /  A * B

Port of chebmatrix/mtimes: composition of CHEBMATRICES (blockwise products
and sums); a scalar multiplies each block; `A * matrix` combines the
columns.  If the result consists only of numbers, a numeric matrix is
returned.
"""
function mtimes(A::AbstractChebMatrix, B)
    return _chebmatrix_mtimes(A, B)
end
mtimes(A, B::AbstractChebMatrix) = _chebmatrix_mtimes(A, B)
mtimes(A::AbstractChebMatrix, B::AbstractChebMatrix) = _chebmatrix_mtimes(A, B)

function _chebmatrix_mtimes(A, B)
    # Scalar operand is scalar*identity.
    if A isa Number
        return _chebmatrix_scalarTimes(B, A)
    elseif A isa AbstractArray{<:Number} && length(A) == 1
        return _chebmatrix_scalarTimes(B, A[1])
    elseif B isa Number
        return _chebmatrix_scalarTimes(A, B)
    elseif B isa AbstractArray{<:Number} && length(B) == 1
        return _chebmatrix_scalarTimes(A, B[1])
    elseif B isa AbstractArray{<:Number}
        return _chebmatrix_matrixTimes(A, B)
    end
    # Ensure both A and B are CHEBMATRICES so that we can compare blocks:
    if !(A isa AbstractChebMatrix)
        A = chebmatrix(A)
    elseif !(B isa AbstractChebMatrix)
        B = chebmatrix(B)
    end
    # Setup before we can start composition:
    m, n = size(A)
    Adata = A.blocks
    Bdata = B.blocks
    nB, p = size(B)
    if n != nB
        cheb_error("CHEBFUN:CHEBMATRIX:mtimes:dims", "Operand inner dimensions must agree.")
    end
    C = Matrix{Any}(undef, m, p)
    # Do the composition:
    for i in 1:m, j in 1:p
        # It's tricky to just start a sum with "zero", because we don't know
        # if it's added to an operator or a functional.
        u = _cm_mtimes(Adata[i, 1], Bdata[1, j])
        for k in 2:n
            u = _cm_plus(u, _cm_mtimes(Adata[i, k], Bdata[k, j]))
        end
        C[i, j] = u
    end
    # Is the output only going to consist of doubles? In that case, return a
    # standard matrix, rather than a chebmatrix
    if all(x -> x isa Number, C)
        return _cm_cell2mat(C)
    else
        return chebmatrix(C)
    end
end
_cm_mtimes(a::_CMNumT2, b::_CMNumT2) = a * b
_cm_mtimes(a, b) = mtimes(a, b)

# MATLAB cell2mat of a cell of numbers / numeric arrays.
function _cm_cell2mat(C::AbstractMatrix)
    if all(x -> x isa Number, C)
        T = promote_type(map(typeof, C)...)
        return T[C[i, j] for i in axes(C, 1), j in axes(C, 2)]
    end
    rows = [hcat([_cm_asmat(C[i, j]) for j in axes(C, 2)]...) for i in axes(C, 1)]
    return vcat(rows...)
end
_cm_asmat(x::Number) = fill(x, 1, 1)
_cm_asmat(x::AbstractVector) = reshape(x, :, 1)
_cm_asmat(x::AbstractMatrix) = x

function _chebmatrix_scalarTimes(A, z)
    m, n = size(A)
    C = Matrix{Any}(undef, m, n)
    for i in 1:m, j in 1:n
        C[i, j] = _cm_mtimes(z, A.blocks[i, j])
    end
    return chebmatrix(C)
end

function _chebmatrix_matrixTimes(A, B)
    # All the row-entries of A must be of the same type, so we HORZCAT.
    m = size(A, 1)
    isvec = B isa AbstractVector || size(B, 1) == 1 || size(B, 2) == 1
    Bm = B isa AbstractVector ? reshape(B, :, 1) : B
    C = Matrix{Any}(undef, m, isvec ? 1 : size(Bm, 2))
    for k in 1:m
        tmp = _linop_hcat(A.blocks[k, :]...)
        if tmp isa Quasimatrix        # Use array-valued if possible
            tmp = quasi2cheb(tmp)      # Since we're adding, all breaks
        end                           # will eventually be the same.
        if isvec
            C[k, 1] = _cm_mtimes(tmp, B isa AbstractVector ? B : vec(B))   # Avoid num2cell call.
        else
            prod = _cm_mtimes(tmp, Bm)
            row = prod isa AbstractArray{<:Number} ? _cm_num2cell(prod) : _cm_cell(num2cell(prod))
            C[k, :] = row[1, :]
        end
    end
    # Convert cell to CHEBMATRIX for output:
    return chebmatrix(C)
end

Base.:*(A::AbstractChebMatrix, B) = mtimes(A, B)
Base.:*(A, B::AbstractChebMatrix) = mtimes(A, B)
Base.:*(A::AbstractChebMatrix, B::AbstractChebMatrix) = mtimes(A, B)

"""
    mpower(A, pow)  /  A^pow

Port of chebmatrix/mpower: repeated composition of a CHEBMATRIX (`pow` a
nonnegative integer).
"""
function mpower(A::AbstractChebMatrix, pow::Number)
    if pow != mround(pow) || pow < 0
        cheb_error("CHEBFUN:CHEBMATRIX:power:badPower", "Power must be a positive integer.")
    end
    # Create an "identity" CHEBMATRIX for the given variable types so we can
    # start the repeated composition.
    B = chebmatrix_identity(A)
    for i in 1:Int(pow)
        B = mtimes(B, A)
    end
    return B
end
Base.:^(A::AbstractChebMatrix, pow::Integer) = mpower(A, pow)
Base.:^(A::AbstractChebMatrix, pow::Number) = mpower(A, pow)

"""
    chebmatrix_identity(A)

Port of chebmatrix/identity (renamed: Base.identity must keep its meaning):
identity CHEBMATRIX following the variable
structure of the square CHEBMATRIX `A` (identity operator blocks or 1's on
the diagonal, zero blocks elsewhere).
"""
function chebmatrix_identity(A::AbstractChebMatrix)
    if size(A, 1) != size(A, 2)
        cheb_error("CHEBFUN:CHEBMATRIX:identity:notSquare", "Chebmatrix must be square.")
    end
    # Start with a chebmatrix of correct dimensions.
    I = chebmatrix(A.blocks)
    blocks = copy(I.blocks)
    isFun = isFunVariable(A)
    n = size(A, 1)
    d = A.domain
    for i in 1:n
        # Diagonal block maps variable type to itself--just two cases.
        if isFun[i]
            blocks[i, i] = operatorBlock_eye(d)
        else
            blocks[i, i] = 1
        end
        # Off diagonal blocks have 2x2 cases.
        for j in [1:i-1; i+1:n]
            if isFun[i]
                if isFun[j]
                    blocks[i, j] = operatorBlock_zeros(d)    # Fun -> fun.
                else
                    blocks[i, j] = chebfun(0, d)             # Scalar -> fun.
                end
            else
                if isFun[j]
                    blocks[i, j] = functionalBlock_zero(d)   # Fun -> scalar.
                else
                    blocks[i, j] = 0                         # Scalar -> scalar.
                end
            end
        end
    end
    I.blocks = blocks
    return I
end

# ------------------------------------------------------------------ matrix --
"""
    M = matrix(A, dim[, domain], prefs)
    M, P, B, A, PS = matrix(A, dim, prefs; nargout = 5)

Port of chebmatrix/matrix: discretize each block of the CHEBMATRIX `A` with
the discretization `prefs.discretization` (a CHEBOPPREF, or a discretization
constructor such as `chebcolloc2`) using the dimension vector `dim` (one
value per subinterval).  `domain` replaces the native domain of `A`.
"""
function matrix(A::AbstractChebMatrix, varargin...; nargout::Int = 1)
    # Any non-numeric argument should be an OPDISCRETIZATION constructor.
    discType = nothing
    args = Any[]
    for v in varargin
        if v isa Number || v isa AbstractArray{<:Number}
            push!(args, v)
        elseif v isa ChebopPref
            discType = v.discretization
        else
            discType = v
        end
    end
    # Get the default discretization type if needed.
    if discType === nothing
        prefs = cheboppref()
        discType = prefs.discretization
    end
    # Deal with a 'values' or 'coeffs' discType.
    discType = _linop_discFromString(discType)
    # Discretize.
    d = discType(A, args...)
    return matrix(d; nargout = nargout)
end

# 'values' -> chebcolloc2, 'coeffs' -> ultraS.
function _linop_discFromString(discType)
    if discType isa AbstractString || discType isa Symbol
        if String(discType) == "values"
            return chebcolloc2
        elseif String(discType) == "coeffs"
            return ultraS
        end
    end
    return discType
end

# -------------------------------------------------------------------- norms --
"""
    norm(A[, n])

Port of chebmatrix/norm: the Frobenius norm (default, also `2` and "fro":
square root of the sum of squares of the 2-norms of the blocks), `Inf`
(maximum of the infinity norms of the blocks) or `-Inf` (minimum).
Operator blocks are not supported.
"""
LinearAlgebra.norm(A::AbstractChebMatrix) = _chebmatrix_norm(A, "fro")
LinearAlgebra.norm(A::AbstractChebMatrix, n::Real) = _chebmatrix_norm(A, n)
LinearAlgebra.norm(A::AbstractChebMatrix, n::Union{AbstractString,Symbol}) = _chebmatrix_norm(A, String(n))
function _chebmatrix_norm(A::AbstractChebMatrix, n)
    # Empty CHEBMATRIX has norm 0.
    if isempty(A)
        return 0.0
    end
    # MATLAB also accepts CHEBFUN2 and CHEBFUN3 blocks, whose sizes are infinite.
    if !all(b -> isfinite(min(_cm_size(b)...)), A.blocks) &&
       !any(_chebmatrix_is_multivariate, A.blocks)
        cheb_error("CHEBFUN:CHEBMATRIX:norm:notSupported",
                   "Norm of a chebmatrix with operator block(s) is not supported.")
    end
    if (n isa AbstractString && n == "fro") || (n isa Number && n == 2)
        normA = [_cm_norm(v, 2) for v in A.blocks]
        return sqrt(sum(vec(normA) .^ 2))
    elseif (n isa Number && n == Inf) || (n isa AbstractString && n == "inf")
        normA = [_cm_norm(v, Inf) for v in A.blocks]
        return maximum(vec(normA))
    elseif (n isa Number && n == -Inf) || (n isa AbstractString && n == "-inf")
        normA = [_cm_norm(v, -Inf) for v in A.blocks]
        return minimum(vec(normA))
    else
        cheb_error("CHEBFUN:CHEBMATRIX:norm:unknown", "unsupported norm type '$(n)'")
    end
end
_chebmatrix_is_multivariate(::Any) = false
_cm_norm(v::Number, p) = abs(v)
_cm_norm(v, p) = norm(v, p)

"""
    norms(A[, n])

Port of chebmatrix/norms: the norm of each element of the CHEBMATRIX.
"""
function norms(A::AbstractChebMatrix, n = "fro")
    isempty(A) && return 0.0
    if !all(b -> isfinite(min(_cm_size(b)...)), A.blocks)
        cheb_error("CHEBFUN:CHEBMATRIX:norms:notSupported",
                   "Norms of a chebmatrix with inf x inf block(s) is not supported.")
    end
    return [_cm_norm(v, n) for v in A.blocks]
end

# ------------------------------------------------------------ other methods --
"""
    atPoint(A, x[, direction])

Port of chebmatrix/atPoint: left-multiply the function rows of the
CHEBMATRIX `A` by a point evaluation at `x` (rows with scalar outputs are
not affected).  Returns a matrix if all results are numbers.
"""
function atPoint(A::AbstractChebMatrix, x, varargin...)
    out = copy(A.blocks)
    m, n = blockSizes(A; nargout = 2)
    for i in findall(isinf.(m[:, 1]))
        for j in 1:size(A, 2)
            item = out[i, j]
            if item isa ChebFun
                out[i, j] = item(x)
            elseif item isa LinBlock
                out[i, j] = mtimes(linBlock_feval(x, item.domain, varargin...), item)
            end
        end
    end
    # Return a matrix if it's all scalar values.
    if all(v -> v isa Number, out)
        return _cm_cell2mat(out)
    else
        return chebmatrix(out)
    end
end

"""
    addbc(A::ChebMatrix, varargin...)

Port of chebmatrix/addbc: recast the CHEBMATRIX as a LINOP, then apply the
constraint (see `addConstraint`).
"""
addbc(A::ChebMatrix, varargin...) = addbc(linop(A), varargin...)

"""
    changeTech(A, newtech)

Port of chebmatrix/changeTech: convert the CHEBFUN entries of a CHEBMATRIX to
another tech (scalars are left alone).
"""
function changeTech(A::AbstractChebMatrix, newtech)
    isempty(A) && return A
    if !all(b -> isfinite(min(_cm_size(b)...)), A.blocks)
        cheb_error("CHEBFUN:CHEBMATRIX:changeTech:notSupported",
                   "CHANGETECH of a CHEBMATRIX with inf x inf block(s) is not supported.")
    end
    A = copy(A)
    A.blocks = map(v -> v isa ChebFun ? changeTech(v, newtech) : v, A.blocks)
    return A
end

"""
    chebfun(A::ChebMatrix)

Port of chebmatrix/chebfun: convert a row or column CHEBMATRIX of CHEBFUNs
and scalars to an array-valued CHEBFUN.
"""
function chebfun(A::AbstractChebMatrix)
    if !any(size(A) .== 1)
        cheb_error("CHEBFUN:CHEBMATRIX:chebfun:badInput",
                   "Only a row or column CHEBMATRIX can be converted to CHEBFUN.")
    end
    # Step through the blocks and concatenate horizontally.
    f = nothing
    for n in 1:length(A.blocks)
        b = A.blocks[n]
        if b isa ChebFun
            g = b
        elseif b isa Number
            g = chebfun(b, A.domain)
        else
            cheb_error("CHEBFUN:CHEBMATRIX:chebfun:cannotConvert",
                       "Cannot convert element $(n) to a CHEBFUN.")
        end
        f = f === nothing ? g : horzcat(f, g)
    end
    return f
end

"""
    a, b, ... = deal(X[, simplifyFlag]; nargout)

Port of chebmatrix/deal: the entries of the CHEBMATRIX `X` in row-major
ordering (`a = X{1,1}, b = X{1,2}, ...`), simplified unless `simplifyFlag`
is false.  Returns a tuple of `nargout` entries (default: all of them; a
single entry is returned as itself).
"""
function deal(X::AbstractChebMatrix, simplifyFlag::Bool = true; nargout::Int = -1)
    nX = prod(size(X))
    nargout < 0 && (nargout = nX)
    if nargout > nX
        cheb_error("CHEBFUN:CHEBMATRIX:deal:tooManyOutputs",
                   "Number of outputs should be less than or equal to the number of elements in input chebmatrix.")
    end
    blocks = vec(permutedims(X.blocks))
    if simplifyFlag
        blocks = Any[b isa ChebFun ? simplify(b) : b for b in blocks]
    end
    return nargout == 1 ? blocks[1] : Tuple(blocks[1:nargout])
end

function Base.show(io::IO, A::ChebMatrix)
    m, n = size(A)
    print(io, "$(m)x$(n) chebmatrix of block types:")
    for i in 1:m
        print(io, "\n   ")
        for j in 1:n
            print(io, rpad(String(nameof(typeof(A.blocks[i, j]))), 18))
        end
    end
end

"""Port of chebmatrix/disp."""
disp(A::ChebMatrix) = (show(stdout, A); println())

"""
    pde15s(pdefun, tt, u0::ChebMatrix, varargin...)

Port of chebmatrix/pde15s: the CHEBMATRIX initial condition is converted to
an array-valued CHEBFUN and CHEBFUN/PDE15S is called.
"""
pde15s(pdefun, tt, u0::AbstractChebMatrix, varargin...; kw...) =
    pde15s(pdefun, tt, chebfun(u0), varargin...; kw...)

"""
    pde23t(pdefun, tt, u0::ChebMatrix, varargin...)

Port of chebmatrix/pde23t (see `pde15s`).
"""
pde23t(pdefun, tt, u0::AbstractChebMatrix, varargin...; kw...) =
    pde23t(pdefun, tt, chebfun(u0), varargin...; kw...)

"""
    out = deflationFun(Nu, u, r, p, alp[, type])

Port of chebmatrix/deflationFun: the deflated residual
`Nu*(1/prod(norm(u - r_k)^p) + alp)` for the deflation of the solutions in
the CHEBMATRIX `r` (`type` "L2" (default) or "H1").
"""
function deflationFun(Nu::Union{AbstractChebfun,AbstractChebMatrix}, u,
                      r::AbstractChebMatrix, p, alp, type = "L2")
    rBlocks = r.blocks
    normFun = 1.0
    if type == "L2"
        for rCounter in 1:length(r)
            normFun = normFun * norm(minus(u, rBlocks[rCounter]), "fro")^2
        end
    else
        for rCounter in 1:length(r)
            ur = minus(u, rBlocks[rCounter])
            normFun = normFun * (norm(ur, "fro")^2 + norm(diff(ur), "fro")^2)
        end
    end
    normFun = mpower(normFun, p / 2)
    return mtimes(Nu, 1 / normFun + alp)
end

# (chebmatrix/spy is ported in the plotting component: ext/ChebfunMakieExt/classes.jl.)

# Broadcasting: dotted operations with CHEBMATRIX objects are evaluated
# eagerly with the MATLAB-named methods (see src/compat/broadcast.jl).
chebbroadcastable(::Type{<:AbstractChebMatrix}) = true
Base.BroadcastStyle(::Type{<:AbstractChebMatrix}) = ChebStyle()
Base.broadcastable(A::AbstractChebMatrix) = A
