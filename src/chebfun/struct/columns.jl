# Column handling of array-valued CHEBFUNs and quasimatrices: extractColumns,
# assignColumns, mat2cell, num2cell, cheb2cell, cell2quasi, cheb2quasi,
# quasi2cheb, repmat.
#
# MATLAB cell arrays returned by these methods are Julia matrices (1xK for a
# column CHEBFUN, Kx1 for a row CHEBFUN) whose entries are ChebFuns (or
# Quasimatrices).

# MATLAB `colIdx` may be ':' (char) or a vector of indices.
_columns_iscolon(colIdx) = colIdx isa Colon || (colIdx isa AbstractString && colIdx == ":")
_columns_idx(colIdx::Real) = [Int(colIdx)]
_columns_idx(colIdx) = Int.(vec(collect(colIdx)))

"""
    extractColumns(F, colIdx)

Port of @chebfun/extractColumns.m: extract the columns `colIdx` of the
array-valued CHEBFUN or quasimatrix `F` (`G = F(:, colIdx)`; the rows if `F`
is a row CHEBFUN).  `colIdx` need not be increasing or unique, but its
entries must be in `1:numColumns(F)`; `colIdx = ":"` (or `:`) returns `F`.
"""
function extractColumns(F::AbstractChebfun, colIdx)
    # Number of columns (or rows if f.isTransposed) of f:
    numCols = numColumns(F)
    # Trivial cases:
    if isempty(F)
        return F
    elseif _columns_iscolon(colIdx)
        return F
    end
    idx = _columns_idx(colIdx)
    # (MATLAB compares numel(colIdx) with numel(numCols), i.e., with 1.)
    if length(idx) == 1 && all(idx .== (1:numCols))
        return F
    elseif !isempty(idx) && maximum(idx) > numCols   # (MATLAB: max([]) > n is empty, i.e. false)
        cheb_error("CHEBFUN:CHEBFUN:extractColumns:dimensions",
                   "Index exceeds CHEBFUN dimensions.")
    end
    if numel(F) > 1
        # Quasimatrix case:
        return _quasimatrix_new(F.columns[idx])
    end
    # Array-valued CHEBFUN case:
    F = copy(F)
    # Extract the columns of the FUNs:
    F.funs = Fun[extractColumns(g, idx) for g in F.funs]
    # Extract the columns from the impulses:
    F.pointValues = F.pointValues[:, idx]
    return F
end

"""
    assignColumns(f, colIdx, g)

Port of @chebfun/assignColumns.m: `f(:, colIdx) = g` for a column CHEBFUN `f`
(`f(colIdx, :) = g` for a row CHEBFUN).  `g` is a CHEBFUN (or quasimatrix)
with `length(colIdx)` columns of the same orientation as `f`, or a numeric
vector of that orientation (treated as a constant array-valued CHEBFUN).
`colIdx = ":"` means `1:numColumns(f)`.  If `g` is empty (`nothing`, `[]` or
an empty CHEBFUN) the columns `colIdx` are removed.  Indices beyond
`numColumns(f)` pad `f` with zero columns.
"""
function assignColumns(f::AbstractChebfun, colIdx, g)
    # Number of columns (or rows if f.isTransposed) of f:
    numColsF = numColumns(f)
    # Expand ':' to 1:end:
    if _columns_iscolon(colIdx)
        colIdx = collect(1:numColsF)
    end
    colIdx = _columns_idx(colIdx)

    # g is empty - Remove columns!
    if g === nothing || isempty(g)
        if numel(f) > 1
            keep = setdiff(1:numel(f), colIdx)
            f = _quasimatrix_new(f.columns[keep])
        else
            f = copy(f)
            f.funs = Fun[assignColumns(h, colIdx, nothing) for h in f.funs]
            keep = setdiff(1:size(f.pointValues, 2), colIdx)
            f.pointValues = f.pointValues[:, keep]
        end
        # (MATLAB returns chebfun() if numel(f) == 0, i.e., if all columns of a
        # quasimatrix were removed; _quasimatrix_new already does this.)
        return f
    end

    # Allow scalar expansion:
    if g isa Union{Number,AbstractArray{<:Number}}
        if _quasimatrix_col(f, 1).isTransposed
            g = _columns_numtranspose(g)
            g = transpose(chebfun(g, domain(f, "ends")))
        else
            g = chebfun(g, domain(f, "ends"))
        end
    end

    # Check dimensions of g:
    if xor(_quasimatrix_col(f, 1).isTransposed, _quasimatrix_col(g, 1).isTransposed) ||
       length(colIdx) != numColumns(g)
        cheb_error("CHEBFUN:CHEBFUN:assignColumns:numCols",
                   "Subscripted assignment dimension mismatch.")
    end

    # Trivial case:
    if length(colIdx) == numColsF && colIdx == collect(1:numColsF)
        # Verify domain:
        if !domainCheck(f, g)
            cheb_error("CHEBFUN:CHEBFUN:assignColumns:domain",
                       "Inconsistent domains; domain(f) ~= domain(g).")
        end
        return g
    end

    # Check dimensions of f:
    if !isempty(colIdx) && maximum(colIdx) > numColsF
        if isempty(f)
            dom = _quasimatrix_col(g, 1).domain
        else
            dom = _quasimatrix_col(f, 1).domain
        end
        # Pad with zeros so that f has sufficiently many columns:
        z = chebfun(zeros(1, maximum(colIdx) - numColsF), dom)
        f = hcat(f, z)
    end

    if numel(f) == 1 && numel(g) == 1
        # Array-valued CHEBFUN case:
        # Make sure f and g have the same breakpoints:
        f, g = overlap(f, g)
        f = copy(f)
        # Assign the columns of the FUNs:
        f.funs = Fun[assignColumns(f.funs[k], colIdx, g.funs[k]) for k in eachindex(f.funs)]
        # Assign the columns to the impulses:
        T = promote_type(eltype(f.pointValues), eltype(g.pointValues))
        pv = Matrix{T}(f.pointValues)
        pv[:, colIdx] = g.pointValues
        f.pointValues = pv
        return f
    end

    # Quasimatrix case:
    # Ensure f is a quasimatrix:
    f = cheb2quasi(f)
    gc = cheb2cell(g)
    cols = copy(_quasimatrix_cols(f))
    for k in eachindex(colIdx)
        cols[colIdx[k]] = gc[k]
    end
    return _quasimatrix_new(cols)
end

# MATLAB `g.'` for numeric g (a Julia vector is a MATLAB column).
_columns_numtranspose(g::Number) = g
_columns_numtranspose(g::AbstractVector) = reshape(g, 1, :)
_columns_numtranspose(g::AbstractMatrix) = permutedims(g)

"""
    G = mat2cell(F)
    G = mat2cell(F, C)
    G = mat2cell(F, M, N)

Port of @chebfun/mat2cell.m: break up the array-valued CHEBFUN (or
quasimatrix) `F` into a cell array of CHEBFUN objects.  `C` is a vector of
sizes summing to `numColumns(F)`; entry `I` of `G` has `C[I]` columns (rows,
for a row CHEBFUN).  The three-argument form is consistent with the built-in
MAT2CELL: for a column CHEBFUN `M` must be 1 and `N` plays the role of `C`;
for a row CHEBFUN `N` must be 1 and `M` plays the role of `C`.
`mat2cell(F)` uses `C = ones(1, numColumns(F))`.

The result is a 1xK matrix of CHEBFUNs (Kx1 for a row CHEBFUN).

Example:

    f = chebfun(x -> [sin(x), cos(x), exp(x), x], [0, pi])
    g = mat2cell(f, 1, [1, 2, 1])
"""
function mat2cell(F::AbstractChebfun, M = nothing, N = nothing)
    # Return an empty result for empty inputs:
    if isempty(F)
        return _columns_cellmat(Any[F], 1, 1)
    end
    # Get the size of the CHEBFUN array:
    numCols = numColumns(F)
    isTransposed = _quasimatrix_col(F, 1).isTransposed
    # Parse the inputs:
    if M === nothing && N === nothing
        if isTransposed
            M = ones(Int, numCols)
            N = 1
        else
            M = 1
            N = ones(Int, numCols)
        end
    elseif N === nothing
        if isTransposed
            N = 1
        else
            N = M
            M = 1
        end
    end

    # Handle row CHEBFUNs by transposing first.
    if isTransposed
        G = permutedims(mat2cell(transpose(F), N, M))  # Note that M and N get reversed.
        for k in eachindex(G)
            G[k] = transpose(G[k])
        end
        return G
    end

    # From this point on, f will be a column CHEBFUN.
    # Check dimensions:
    if !(M isa Number) || M != 1 || !(N isa Union{Number,AbstractArray{<:Number}}) ||
       sum(N) != numCols
        cheb_error("CHEBFUN:CHEBFUN:mat2cell:size",
                   "Input arguments, M and N, must sum to each dimension of the" *
                   " input size, [1,$(numCols)].")
    end

    if numel(F) > 1
        return _mat2cell_quasiMat2cell(F, M, N)
    else
        return _mat2cell_columnMat2cell(F, M, N)
    end
end

# A K-entry MATLAB cell array of shape (m, n) with the most specific eltype.
function _columns_cellmat(entries, m, n)
    G = Matrix{Any}(undef, m, n)
    for k in eachindex(entries)
        G[k] = entries[k]
    end
    return map(identity, G)
end

# The index groups of the built-in MAT2CELL(1:n, 1, N).
function _mat2cell_groups(N)
    N = Int.(vec(collect(N)))
    groups = Vector{Vector{Int}}(undef, length(N))
    j0 = 0
    for k in eachindex(N)
        groups[k] = collect(j0+1:j0+N[k])
        j0 += N[k]
    end
    return groups
end

# MAT2CELL for an array-valued CHEBFUN.
function _mat2cell_columnMat2cell(f::ChebFun, M, N)
    Nv = Int.(vec(collect(N)))
    # Call MAT2CELL of the FUNs:
    numFuns = length(f.funs)
    cellFuns = Matrix{Any}(undef, numFuns, length(Nv))
    for k in 1:numFuns
        cellFuns[k, :] = collect(mat2cell(f.funs[k], M, Nv))
    end
    # Create a cell which tells us which components are grouped together:
    index = _mat2cell_groups(Nv)
    # Create a new CHEBFUN from each column (or row) of FUNs and store it:
    g = Vector{Any}(undef, length(Nv))
    for k in length(Nv):-1:1
        # Make the CHEBFUN.
        gk = chebfun(Fun[cellFuns[j, k] for j in 1:numFuns])
        # Copy over pointValues.
        gk.pointValues = f.pointValues[:, index[k]]
        g[k] = gk
    end
    return _columns_cellmat(g, 1, length(Nv))
end

# MAT2CELL for a CHEBFUN array.
function _mat2cell_quasiMat2cell(f::Quasimatrix, M, N)
    # Get the correct indices from the built-in MAT2CELL():
    idx = _mat2cell_groups(N)
    # Store these columns in a cell array:
    g = Vector{Any}(undef, length(idx))
    for k in length(idx):-1:1
        g[k] = _quasimatrix_new(f.columns[idx[k]])
    end
    return _columns_cellmat(g, 1, length(idx))
end

"""
    C = num2cell(F)

Port of @chebfun/num2cell.m: convert an Inf x M array-valued CHEBFUN or
quasimatrix `F` into a 1xM cell array `C` (a matrix of ChebFuns) with one
column of `F` in each cell; Mx1 for an M x Inf row CHEBFUN.
"""
function num2cell(f::AbstractChebfun)
    if isempty(f)
        return _columns_cellmat(Any[f], 1, 1)
    end
    numCols = numColumns(f)
    if _quasimatrix_col(f, 1).isTransposed
        return mat2cell(f, ones(Int, numCols), 1)
    else
        return mat2cell(f, 1, ones(Int, numCols))
    end
end

"""
    C = cheb2cell(F)

Port of @chebfun/cheb2cell.m: convert the columns of a quasimatrix or
array-valued CHEBFUN to a cell array (a wrapper for `num2cell`).
"""
cheb2cell(f::AbstractChebfun) = num2cell(f)

"""
    G = cell2quasi(F)
    G = chebfun_cell2quasi(F)

Port of the static method CHEBFUN.CELL2QUASI (@chebfun/cell2quasi.m):
convert the cell array `F` (a vector, matrix or tuple) of scalar CHEBFUN
objects (and numbers, which are cast to constant CHEBFUNs) into a
quasimatrix.  All CHEBFUNs must live on the same domain.
"""
function cell2quasi(F)
    if !(F isa AbstractArray || F isa Tuple)
        cheb_error("CHEBFUN:CHEBFUN:cell2quasi:notacell",
                   "Input must be a cell array of scalar CHEBFUN objects.")
    end
    F = Any[f for f in F]
    # Ensure that we have a scalar Chebfun:
    chebIdx = findall(f -> f isa AbstractChebfun, F)
    if isempty(chebIdx)
        cheb_error("CHEBFUN:CHEBFUN:cell2quasi:notacheb",
                   "Input must be a cell array of scalar CHEBFUN objects.")
    end
    minSizeF = [_cell2quasi_minsize(f) for f in F]
    if maximum(minSizeF) > 1
        cheb_error("CHEBFUN:CHEBFUN:cell2quasi:notascalar",
                   "Input must be a cell array of scalar CHEBFUN objects.")
    end
    # Initialise G and make sure it's a CHEBFUN:
    G = F[chebIdx[1]]
    # Check the domains:
    dom = G.domain
    for k in chebIdx
        pass = domainCheck(dom, F[k])
        if !pass
            cheb_error("CHEBFUN:CHEBFUN:cell2quasi:domaion", "Inconsistent domains.")
        end
    end
    # A zero chebfun of the correct 'type' on the correct domain.
    zFun = 0 * F[chebIdx[1]]
    # Assign entries of F to columns of G:
    cols = Vector{ChebFun}(undef, length(F))
    for k in length(F):-1:1
        if F[k] isa Union{Number,AbstractArray{<:Number}}
            F[k] = zFun + F[k]  # Cast double to a chebfun.
        end
        cols[k] = F[k]
    end
    return _quasimatrix_new(cols)
end
const chebfun_cell2quasi = cell2quasi

# MATLAB min(size(f)) for the entries of a cell.
_cell2quasi_minsize(f::AbstractChebfun) = min(size(f)...)
_cell2quasi_minsize(f::Number) = 1
_cell2quasi_minsize(f::AbstractVector) = min(length(f), 1)
_cell2quasi_minsize(f::AbstractMatrix) = minimum(size(f))

"""
    G = cheb2quasi(F)

Port of @chebfun/cheb2quasi.m: convert the array-valued CHEBFUN `F` to a
quasimatrix by extracting each of its columns (a `Quasimatrix`, or a ChebFun
if `F` has a single column).  A quasimatrix is returned unchanged.
"""
function cheb2quasi(F::AbstractChebfun)
    if numel(F) > 1
        # F is already a quasimatrix!
        return F
    end
    # Collect each column in a cell:
    C = num2cell(F)
    # Assign each column to an element of G:
    return _quasimatrix_new(ChebFun[C[k] for k in eachindex(C)])
end

"""
    F = quasi2cheb(F)
    F, isArrayValued = quasi2cheb(F; nargout=2)

Port of @chebfun/quasi2cheb.m: convert the quasimatrix `F` to an
array-valued CHEBFUN by taking the union of the breakpoints of its columns.
The second output is true if the result is a single (array-valued) CHEBFUN.
"""
function quasi2cheb(F::AbstractChebfun; nargout::Int = 1)
    if numel(F) < 2
        # F is already an array-valued CHEBFUN!
        return nargout > 1 ? (F, true) : F
    end
    # Unify the breakpoints:
    F = restrict(F, get(F, "domain"))
    # Collect each column in a cell:
    C = cheb2cell(F)
    # Call CAT to collate the columns:  (MATLAB cat(2 - isTransposed, ...),
    # i.e., HORZCAT for column and VERTCAT for row CHEBFUNs.)
    F = C[1].isTransposed ? vcat(C...) : hcat(C...)
    isArrayValued = numel(F) == 1
    return nargout > 1 ? (F, isArrayValued) : F
end

"""
    G = repmat(f, M, N)
    G = repmat(f, [M, N])

Port of @chebfun/repmat.m: replicate and tile a CHEBFUN.  For a column
CHEBFUN `repmat(f, 1, N)` is the array-valued CHEBFUN `[f f ... f]`; for a
row CHEBFUN `repmat(f, M, 1)` stacks `M` copies.
"""
function repmat(f::AbstractChebfun, M, N = nothing)
    # Parse inputs:
    if N === nothing
        if length(M) != 2
            cheb_error("CHEBFUN:CHEBFUN:repmat:notEnoughInputs",
                       "Requires REPMAT(F, M, N) or REPMAT(F, [M, N]).")
        end
        N = M[2]
        M = M[1]
    end
    if _quasimatrix_col(f, 1).isTransposed
        # REPMAT a row CHEBFUN:
        if N != 1
            cheb_error("CHEBFUN:CHEBFUN:repmat:row",
                       "Use REPMAT(F, M, 1) to replicate and tile row CHEBFUN objects.")
        end
        return vcat(fill(f, Int(M))...)
    else
        # REPMAT a column CHEBFUN:
        if M != 1
            cheb_error("CHEBFUN:CHEBFUN:repmat:col",
                       "Use REPMAT(F, 1, N) to replicate and tile column CHEBFUN objects.")
        end
        return hcat(fill(f, Int(N))...)
    end
end
