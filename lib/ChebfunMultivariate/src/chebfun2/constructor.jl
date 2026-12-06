# Port of @chebfun2/chebfun2.m and @chebfun2/constructor.m (the CHEBFUN2
# constructor and its private helpers).

"""
    chebfun2(op)
    chebfun2(op, [a, b, c, d])
    chebfun2(op, [a, b], [c, d])
    chebfun2(op, ..., "vectorize")
    chebfun2(op, k)                  (fixed rank k)
    chebfun2(op, [m, n])             (fixed lengths m (in x), n (in y))
    chebfun2(A)                      (A: matrix of values on a Chebyshev grid)
    chebfun2(A, "coeffs")            (A: matrix of bivariate coefficients)
    chebfun2(A, "equi")              (values on an equispaced grid; also "equix"/"equiy")
    chebfun2(op, "trig")             (periodic; also "periodic", "trigx", "trigy", ...)
    chebfun2(op, "eps", tol)
    chebfun2(op, ..., pref)          (a ChebfunPref, or a tuple `(prefx, prefy)`)

Construct a CHEBFUN2 (port of the MATLAB `chebfun2` constructor): a low rank
approximation of a function f(x, y) on the rectangle [a, b] x [c, d]
(default [-1, 1] x [-1, 1]), computed by Gaussian elimination with complete
pivoting on a tensor grid followed by the resolution of the column and row
slices (Townsend & Trefethen, SISC 2013).

`op` may be a Julia function of two variables (evaluated pointwise), a
function of one complex variable `z -> ...` (then f(x, y) = op(x + im*y)),
a `VecOp` (called on whole matrices of points), a number, a matrix of
samples, a string (`"cos(x) + sin(x.*y)"`, simple MATLAB expressions) or a
CHEBFUN2.  `chebfun2()` is the empty CHEBFUN2.
"""
Base.@nospecializeinfer function chebfun2(@nospecialize(args...); kw...)
    if !isempty(kw)
        extra = Any[]
        for (k, v) in kw
            s = String(k)
            if v === true
                push!(extra, s)
            elseif v === false
            else
                push!(extra, s, v)
            end
        end
        args = (args..., extra...)
    end
    if isempty(args) || _chebfun2_isemptyop(args[1])
        return ChebFun2()
    end
    return _chebfun2_constructor(ChebFun2(), args[1], args[2:end]...)
end

ChebFun2(op::Union{Function,AbstractString}, args...; kw...) = chebfun2(op, args...; kw...)

_chebfun2_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
    (op isa AbstractString && isempty(op)) || (op isa SeparableApprox && isempty(op))

# ------------------------------------------------------------- constructor ---
Base.@nospecializeinfer function _chebfun2_constructor(g::ChebFun2, @nospecialize(op), @nospecialize(varargin...))
    # Parse the inputs:
    op, dom, prefx, prefy, isEqui, isTrig, fixedRank, vectorize =
        _chebfun2_parseInputs(op, varargin...)

    # Preferences:
    techx = prefx.tech
    techy = prefy.tech
    tprefx = techPref(techx, prefx)
    tprefy = techPref(techy, prefy)
    minSample = [Int(tprefx.minSamples), Int(tprefy.minSamples)]
    maxSample = [tprefx.maxLength, tprefy.maxLength]
    doSampleTest = prefx.cheb2Prefs.sampleTest | prefy.cheb2Prefs.sampleTest
    maxRank = [prefx.cheb2Prefs.maxRank, prefy.cheb2Prefs.maxRank]
    pseudoLevel = min(prefx.cheb2Prefs.chebfun2eps, prefy.cheb2Prefs.chebfun2eps)

    # minSample needs to be a power of 2 when building periodic CHEBFUN2 objects
    # or a ones plus power of 2 otherwise.  See #1771.
    for k in 1:2
        if isTrig[k]
            minSample[k] = 2^(floor(Int, log2(minSample[k])))
        else
            minSample[k] = 2^(floor(Int, log2(minSample[k] - 1))) + 1
        end
    end

    factor = 4       # Ratio between size of matrix and no. pivots.
    isHappy = false  # If we are currently unresolved.
    failure = false  # Reached max discretization size without being happy.

    if op isa ChebFun2   # CHEBFUN2( CHEBFUN2 )
        return _chebfun2_fixTheRank(op, fixedRank)
    end

    # The 'equi' flag can be used only with numeric data:
    if any(isEqui) && !_chebfun2_isdouble(op)
        cheb_error("CHEBFUN:CHEBFUN2:constructor:equi",
                   "The EQUI flag is valid only when constructing from numeric data")
    end
    # Deal with constructions from numeric data:
    if _chebfun2_isdouble(op)   # CHEBFUN2( DOUBLE )
        g = _chebfun2_constructFromDouble(op, dom, prefx, prefy, isEqui, isTrig)
        # Fix the rank:
        g = _chebfun2_fixTheRank(g, fixedRank)
        return g
    end

    absTol = 0.0
    local pivotVal, pivotPos, rowVals, colVals, pivPos
    local PP::Matrix{Int}
    while !isHappy && !failure
        grid = copy(minSample)

        # Sample function on a Chebyshev tensor grid:
        xx, yy = _chebfun2_points2D(grid[1], grid[2], dom, prefx, prefy)
        vals = _chebfun2_evaluate(op, xx, yy, vectorize)

        # Does the function blow up or evaluate to NaN?:
        vscale = maximum(abs, vals)
        if isinf(vscale)
            cheb_error("CHEBFUN:CHEBFUN2:constructor:inf", "Function returned INF when evaluated")
        elseif any(isnan, vals)
            cheb_error("CHEBFUN:CHEBFUN2:constructor:nan", "Function returned NaN when evaluated")
        end

        # Two-dimensional version of CHEBFUN's tolerance:
        relTol, absTol = _chebfun2_getTol(xx, yy, vals, dom, pseudoLevel)
        prefx.chebfuneps = relTol
        prefy.chebfuneps = relTol

        ## %%% PHASE 1: %%%
        # Do GE with complete pivoting:
        pivotVal, pivotPos, rowVals, colVals, iFail = _chebfun2_completeACA(vals, absTol, factor)

        strike = 1
        # grid <= 4*(maxRank-1)+1, see Chebfun2 paper.
        while iFail && all(grid .<= factor .* (maxRank .- 1) .+ 1) && strike < 3
            # Refine sampling on tensor grid:
            grid[1] = _chebfun2_gridRefine(grid[1], prefx)[1]
            grid[2] = _chebfun2_gridRefine(grid[2], prefy)[1]
            xx, yy = _chebfun2_points2D(grid[1], grid[2], dom, prefx, prefy)
            vals = _chebfun2_evaluate(op, xx, yy, vectorize) # resample
            vscale = maximum(abs, vals)
            # New tolerance:
            relTol, absTol = _chebfun2_getTol(xx, yy, vals, dom, pseudoLevel)
            prefx.chebfuneps = relTol
            prefy.chebfuneps = relTol
            # New GE:
            pivotVal, pivotPos, rowVals, colVals, iFail =
                _chebfun2_completeACA(vals, absTol, factor)
            # If the function is 0+noise then stop after three strikes.
            if abs(pivotVal[1]) < 1e4 * vscale * relTol
                strike = strike + 1
            end
        end

        # If the rank of the function is above maxRank then stop.
        if any(grid .> factor .* (maxRank .- 1) .+ 1)
            cheb_warn("CHEBFUN:CHEBFUN2:constructor:rank", "Not a low-rank function.")
            failure = true
        end

        # Check if the column and row slices are resolved.
        colData = MStruct(hscale = norm(dom[3:4], Inf), vscale = vscale)
        colTech = make(techy, msum(colVals, 2), colData)
        resolvedCols = happinessCheck(colTech, nothing, msum(colVals, 2), colData, prefy)[1]
        rowData = MStruct(hscale = norm(dom[1:2], Inf), vscale = vscale)
        rowTech = make(techx, msum(transpose(rowVals), 2), rowData)
        resolvedRows = happinessCheck(rowTech, nothing, msum(transpose(rowVals), 2), rowData, prefx)[1]
        isHappy = resolvedRows & resolvedCols

        # If the function is zero, set midpoint of domain as pivot location.
        if length(pivotVal) == 1 && pivotVal[1] == 0
            pivPos = [0.0 0.0]
            isHappy = true
        else
            pivPos = hcat(xx[1, pivotPos[:, 2]], yy[pivotPos[:, 1], 1])
            PP = copy(pivotPos)
        end

        ## %%% PHASE 2: %%%
        # Now resolve along the column and row slices:
        n = grid[2]
        m = grid[1]
        while !isHappy && !failure
            if !resolvedCols
                # Double sampling along columns
                n, nesting = _chebfun2_gridRefine(n, prefy)
                xx, yy = _sa_meshgrid(pivPos[:, 1], _chebfun2_myPoints(n, dom[3:4], prefy))
                colVals = _chebfun2_evaluate(op, xx, yy, vectorize)
                # Find location of pivots on new grid (using nesting property).
                PP[:, 1] = (nesting::Vector{Int})[PP[:, 1]]
            else
                xx, yy = _sa_meshgrid(pivPos[:, 1], _chebfun2_myPoints(n, dom[3:4], prefy))
                colVals = _chebfun2_evaluate(op, xx, yy, vectorize)
            end
            if !resolvedRows
                m, nesting = _chebfun2_gridRefine(m, prefx)
                xx, yy = _sa_meshgrid(_chebfun2_myPoints(m, dom[1:2], prefx), pivPos[:, 2])
                rowVals = _chebfun2_evaluate(op, xx, yy, vectorize)
                # find location of pivots on new grid  (using nesting property).
                PP[:, 2] = (nesting::Vector{Int})[PP[:, 2]]
            else
                xx, yy = _sa_meshgrid(_chebfun2_myPoints(m, dom[1:2], prefx), pivPos[:, 2])
                rowVals = _chebfun2_evaluate(op, xx, yy, vectorize)
            end

            # Do GE on the skeleton to update slices:
            colVals = _sa_promote(colVals, rowVals)
            rowVals = _sa_promote(rowVals, colVals)
            _chebfun2_eliminate_slices!(colVals, rowVals, pivotVal, PP)

            # Are the columns and rows resolved now?
            # Use the default data explicitly so both phases share a constructor.
            if !resolvedCols
                colTech = make(techy, msum(colVals, 2), MStruct())
                resolvedCols = happinessCheck(colTech, nothing, msum(colVals, 2), colData, prefy)[1]
            end
            if !resolvedRows
                rowTech = make(techx, msum(transpose(rowVals), 2), MStruct())
                resolvedRows = happinessCheck(rowTech, nothing, msum(transpose(rowVals), 2),
                                              rowData, prefx)[1]
            end
            isHappy = resolvedRows & resolvedCols

            # STOP if degree is over maxLength:
            sampleCheck = (m < maxSample[1], n < maxSample[2])
            k = findfirst(!, sampleCheck)
            if k !== nothing
                cheb_warn("CHEBFUN:CHEBFUN2:constructor:notResolved",
                          @sprintf("Unresolved with maximum CHEBFUN length: %u.",
                                   Int(maxSample[k])))
                failure = true
            end
        end

        # For some reason, on some computers simplify is giving back a scalar
        # zero.  In which case the function is numerically zero.  Artificially
        # set the columns and rows to zero.
        cv = colVals
        rv = rowVals
        if all(iszero, colVals) || all(iszero, rowVals)
            cv = 0.0
            rv = 0.0
            pivotVal = [Inf]
            pivPos = [0.0 0.0]
            isHappy = true
        end

        # Construct a CHEBFUN2:
        g = copy(g)
        g.pivotValues = pivotVal
        g.cols = chebfun(cv, dom[3:4], prefy)
        g.rows = chebfun(cv isa Number ? rv : transpose(rv), dom[1:2], prefx)
        g.pivotLocations = pivPos
        g.domain = dom

        # Sample Test:
        if doSampleTest
            # wrap the op with evaluate in case the 'vectorize' flag is on:
            sampleOP = VecOp((x, y) -> _chebfun2_evaluate(op, x, y, vectorize))

            # Evaluate at points in the domain:
            pass = sampleTest(g, sampleOP, absTol, vectorize)
            if !pass
                # Increase minSamples and try again.
                minSample = [_chebfun2_gridRefine(minSample[1], prefx)[1],
                             _chebfun2_gridRefine(minSample[2], prefy)[1]]
                isHappy = false
            end
        end
    end

    # Simplifying rows and columns after they are happy.
    mineps = min(prefx.chebfuneps, prefy.chebfuneps)
    g = simplify(g, mineps)

    # Fix the rank, if in nonadaptive mode.
    g = _chebfun2_fixTheRank(g, fixedRank)
    return g
end

# Numeric data (MATLAB isa(op, 'double')).
_chebfun2_isdouble(op) = op isa Number || op isa AbstractArray{<:Number}

# Make two sample matrices of a common element type (real or complex).
@noinline function _chebfun2_eliminate_slices!(colVals, rowVals, pivotVal, PP)
    nn = length(pivotVal)
    for kk in 1:nn-1
        colVals[:, kk+1:end] = colVals[:, kk+1:end] .-
            colVals[:, kk] .* transpose(rowVals[kk, PP[kk+1:nn, 2]] ./ pivotVal[kk])
        rowVals[kk+1:end, :] = rowVals[kk+1:end, :] .-
            colVals[PP[kk+1:nn, 1], kk] .* transpose(rowVals[kk, :] ./ pivotVal[kk])
    end
    return nothing
end

_sa_promote(A::Matrix{Float64}, B::Matrix{ComplexF64}) = ComplexF64.(A)
_sa_promote(A::AbstractMatrix, B) = A

"""
    xx, yy = _sa_meshgrid(x, y)

MATLAB `[xx, yy] = meshgrid(x, y)`: `length(y) x length(x)` matrices.
"""
function _sa_meshgrid(x, y)
    xv = vec(collect(x))
    yv = vec(collect(y))
    xx = repeat(reshape(xv, 1, :), length(yv), 1)
    yy = repeat(reshape(yv, :, 1), 1, length(xv))
    return xx, yy
end
_sa_meshgrid(x) = _sa_meshgrid(x, x)

# ------------------------------------------------------- constructFromDouble -
function _chebfun2_constructFromDouble(op, dom, prefx, prefy, isEqui, isTrig)
    g = ChebFun2()

    if !any(isEqui) && length(op) == 1
        # LNT wants this:
        c = op isa Number ? op : first(op)
        return _chebfun2_constructor(g, (x, y) -> c + 0 * x, dom)
    end
    op = op isa AbstractVector ? reshape(op, :, 1) : op
    op = floatmat(op)

    # Calculate a tolerance and find numerical rank to this tolerance:
    # The tolerance assumes the samples are from a function. It depends
    # on the size of the sample matrix, hscale of domain, vscale of
    # the samples, condition number of the function, and the accuracy
    # target in chebfun2 preferences.
    if !isEqui[1] || isTrig[1]
        x = _chebfun2_myPoints(size(op, 2), dom[1:2], prefx)
    else
        x = linspace(dom[1], dom[2], size(op, 2))
    end
    if !isEqui[2] || isTrig[2]
        y = _chebfun2_myPoints(size(op, 1), dom[3:4], prefy)
    else
        y = linspace(dom[3], dom[4], size(op, 1))
    end
    xx, yy = _sa_meshgrid(x, y)

    mineps = min(prefx.cheb2Prefs.chebfun2eps, prefy.cheb2Prefs.chebfun2eps)
    relTol, absTol = _chebfun2_getTol(xx, yy, op, dom, mineps)
    prefx.chebfuneps = relTol
    prefy.chebfuneps = relTol

    # Perform GE with complete pivoting:
    pivotValue, _, rowValues, colValues = _chebfun2_completeACA(op, absTol, 0)

    # Construct a CHEBFUN2:
    g.pivotValues = pivotValue
    if !isEqui[1] || isTrig[1]
        g.rows = chebfun(transpose(rowValues), dom[1:2], prefx)
    else
        g.rows = chebfun(transpose(rowValues), dom[1:2], "equi", prefx)
    end
    if !isEqui[2] || isTrig[2]
        g.cols = chebfun(colValues, dom[3:4], prefy)
    else
        g.cols = chebfun(colValues, dom[3:4], "equi", prefy)
    end

    g.domain = dom
    return g
end

# ------------------------------------------------------------- completeACA ---
"""
    pivotValue, pivotElement, rows, cols, ifail = _chebfun2_completeACA(A, absTol, factor)

Adaptive Cross Approximation with complete pivoting.  This command is the
continuous analogue of Gaussian elimination with complete pivoting.  Here,
we attempt to adaptively find the numerical rank of the function.
"""
function _chebfun2_completeACA(A::AbstractMatrix, absTol, factor)
    A = Matrix(floatmat(A))
    # Set up output variables.
    nx, ny = size(A)
    width = min(nx, ny)         # Use to tell us how many pivots we can take.
    pivotValue = zeros(eltype(A), 1)   # Store an unknown number of Pivot values.
    pivotElement = zeros(Int, 1, 2)    # Store (j,k) entries of pivot location.
    ifail = true                # Assume we fail.

    # Main algorithm
    zRows = 0                   # count number of zero cols/rows.
    infNorm, ind = _sa_maxabs(vec(A))
    row, col = _chebfun2_myind2sub(size(A), ind)

    # Bias toward diagonal for square matrices (see reasoning below):
    if nx == ny && (maximum(abs, diag(A)) - infNorm) > -absTol
        infNorm, ind = _sa_maxabs(diag(A))
        row = ind
        col = ind
    end

    scl = infNorm

    rowsList = Vector{Vector{eltype(A)}}()
    colsList = Vector{Vector{eltype(A)}}()
    pivVals = eltype(A)[]
    pivEls = Vector{Vector{Int}}()

    # The function is the zero function.
    if scl == 0
        # Let's pass back the zero matrix that is the same size as A.
        # This ensures that chebfun2( zeros(5) ) has a 5x5 (zero) coefficient
        # matrix.
        return [0.0], zeros(Int, 1, 2), zeros(1, size(A, 2)), zeros(size(A, 1), 1), false
    end

    while (infNorm > absTol) && (zRows < width / factor) && (zRows < min(nx, ny))
        r = A[row, :]
        c = A[:, col]               # Extract the columns.
        PivVal = A[row, col]
        push!(rowsList, r)
        push!(colsList, c)
        A = A .- c .* transpose(r ./ PivVal)   # One step of GE.

        # Keep track of progress.
        zRows = zRows + 1                      # One more row is zero.
        push!(pivVals, PivVal)                 # Store pivot value.
        push!(pivEls, [row, col])              # Store pivot location.

        # Next pivot.
        infNorm, ind = _sa_maxabs(vec(A))  # Slightly faster.
        row, col = _chebfun2_myind2sub(size(A), ind)

        # Have a bias towards the diagonal of A, so that it can be used as a
        # test for nonnegative definite functions. (Complete GE and Cholesky are
        # the same as nonnegative definite functions have an absolute maximum
        # on the diagonal, except there is the possibility of a tie with an
        # off-diagonal absolute maximum. Bias toward diagonal maxima to prevent
        # this.)
        if nx == ny && (maximum(abs, diag(A)) - infNorm) > -absTol
            infNorm, ind = _sa_maxabs(diag(A))
            row = ind
            col = ind
        end
    end

    if infNorm <= absTol
        ifail = false                          # We didn't fail.
    end
    if zRows >= (width / factor)
        ifail = true                           # We did fail.
    end

    T = eltype(A)
    if zRows == 0
        rows = zeros(T, 1, size(A, 2))
        cols = zeros(T, size(A, 1), 1)
        return zeros(T, 1), zeros(Int, 1, 2), rows, cols, ifail
    end
    rows = permutedims(reduce(hcat, rowsList))
    cols = reduce(hcat, colsList)
    pivotElement = permutedims(reduce(hcat, pivEls))
    return pivVals, pivotElement, rows, cols, ifail
end

# MATLAB [m, i] = max(abs(v)): first index of the maximum absolute value.
function _sa_maxabs(v::AbstractVector)
    best = -Inf
    idx = 1
    @inbounds for i in eachindex(v)
        a = abs(v[i])
        if a > best || (isnan(best) && !isnan(a))
            best = a
            idx = i
        end
    end
    return best, idx
end

# My version of ind2sub (MATLAB-style column-major).
function _chebfun2_myind2sub(siz, ndx)
    vi = rem(ndx - 1, siz[1]) + 1
    col = div(ndx - vi, siz[1]) + 1
    row = (vi - 1) + 1
    return row, col
end

# ---------------------------------------------------------------- evaluate ---
"""
    vals = _chebfun2_evaluate(op, xx, yy, flag)

Evaluate `op` on the matrices `xx`, `yy`.  A Julia function is evaluated
pointwise (MATLAB's 'vectorize' loop); a `VecOp` is called on the whole
matrices unless `flag` is set; a CHEBFUN2 is evaluated with FEVAL.
"""
Base.@nospecializeinfer function _chebfun2_evaluate(@nospecialize(op), xx, yy, flag)
    if flag
        return _sa_tonummat(_chebfun2_samplegrid(op, xx, yy))
    end
    return _sa_evalarrays(op, xx, yy)
end

# Keep the pointwise loop specialized on the callback, including in vectorize mode.
@noinline function _chebfun2_samplegrid(op::F, xx, yy) where {F}
    # MATLAB loops over xx(1, kk) and yy(jj, 1).
    vals = Matrix{Any}(undef, size(yy, 1), size(xx, 2))
    for jj in 1:size(yy, 1)
        for kk in 1:size(xx, 2)
            vals[jj, kk] = _sa_evalscalar(op, xx[1, kk], yy[jj, 1])
        end
    end
    return vals
end

_sa_evalscalar(op, x, y) = (v = op(x, y); v isa AbstractArray ? first(v) : v)
_sa_evalscalar(op::VecOp, x, y) = (v = op.f(x, y); v isa AbstractArray ? first(v) : v)
_sa_evalscalar(op::SeparableApprox, x, y) = feval(op, x, y)
_sa_evalscalar(op::Number, x, y) = op

# Evaluate op at the arrays x, y (of equal size), MATLAB `op(x, y)`.
Base.@nospecializeinfer function _sa_evalarrays(@nospecialize(op), x::AbstractArray, y::AbstractArray)
    # Dense tensor grids and Halton vectors share one column-major sampler.
    if x isa Array{Float64} && y isa Array{Float64} && size(x) == size(y)
        return _sa_tonummat(_chebfun2_sampledense(op, vec(x), vec(y)), size(x))
    end
    return _sa_tonummat(_chebfun2_samplearrays(op, x, y), size(x))
end

@noinline function _chebfun2_sampledense(op::F, x::Vector{Float64}, y::Vector{Float64}) where {F}
    n = length(x)
    n == 0 && return Float64[]
    v = op(x[1], y[1])
    T = typeof(v)
    vals = Vector{T}(undef, n)
    @inbounds vals[1] = v
    for i in 2:n
        xi, yi = @inbounds x[i], y[i]
        v = op(xi, yi)
        v isa T || return _chebfun2_samplemixed(op, x, y, vals, v, i)
        @inbounds vals[i] = v
    end
    return vals
end

Base.@nospecializeinfer @noinline function _chebfun2_samplemixed(
    @nospecialize(op), x::Vector{Float64}, y::Vector{Float64}, @nospecialize(prefix),
    @nospecialize(v), i::Int)
    vals = Vector{Any}(undef, length(x))
    copyto!(vals, 1, prefix, 1, i - 1)
    vals[i] = v
    for j in (i + 1):length(x)
        xj, yj = @inbounds x[j], y[j]
        v = op(xj, yj)
        @inbounds vals[j] = v
    end
    return vals
end

@noinline _chebfun2_samplearrays(op::F, x, y) where {F} = map((a, b) -> op(a, b), x, y)

Base.@nospecializeinfer function _sa_evalarrays(@nospecialize(op::VecOp), x::AbstractArray, y::AbstractArray)
    v = op.f(x, y)
    v isa Number && return _sa_tonummat(fill(v, size(x)), size(x))
    return _sa_tonummat(v, length(v) == length(x) ? size(x) : size(v))
end
_sa_evalarrays(op::SeparableApprox, x::AbstractArray, y::AbstractArray) = _sa_tonummat(feval(op, x, y), size(x))
_sa_evalarrays(op::Number, x::AbstractArray, y::AbstractArray) = _sa_tonummat(fill(op, size(x)), size(x))
_sa_evalarrays(op, x::Number, y::Number) = _sa_evalscalar(op, x, y)

function _sa_tonummat(v, sz = size(v))
    v isa Number && return v
    if size(v) != sz && length(v) == prod(sz)
        v = reshape(v, sz)
    end
    if eltype(v) <: Real
        return Array{Float64}(v)
    elseif eltype(v) <: Complex
        return narrowreal(Array{ComplexF64}(v))
    else
        anyc = any(z -> z isa Complex, v)
        return anyc ? narrowreal(Array{ComplexF64}(v)) : Array{Float64}(v)
    end
end

# MATLAB feval(op, x, y) for a function handle op used in sampling routines.
_sa_fevalop(op, x, y) = _sa_evalarrays(op, x, y)

# ----------------------------------------------------------------- str2op ----
"""
    op = _chebfun2_str2op(str)

Port of the subfunction STR2OP of the CHEBFUN2 constructor: finds the
dependent variables in a string and returns an op that can be evaluated.
"""
function _chebfun2_str2op(op::AbstractString)
    expr = _str2op_parse(op)
    vars = String[]
    _str2op_symvar!(vars, expr, false)
    depvar = sort(unique(vars))
    if length(depvar) > 2
        cheb_error("CHEBFUN:CHEBFUN2:constructor:str2op:depvars",
                   "Too many dependent variables in string input.")
    elseif length(depvar) == 1
        # Treat as a complex variable:
        v = Symbol(depvar[1])
        fn = Core.eval(_ChebfunStrOps, :($v -> $expr))
        return z -> Base.invokelatest(fn, z)
    elseif length(depvar) == 2
        v1 = Symbol(depvar[1])
        v2 = Symbol(depvar[2])
        fn = Core.eval(_ChebfunStrOps, :(($v1, $v2) -> $expr))
        return (x, y) -> Base.invokelatest(fn, x, y)
    else
        c = Core.eval(_ChebfunStrOps, expr)
        return (x, y) -> c + 0 * x
    end
end

# ------------------------------------------------------------- fixTheRank ----
# Fix the rank of a CHEBFUN2. Used for nonadaptive calls to the constructor.
function _chebfun2_fixTheRank(g, fixedRank)
    if fixedRank < 0
        cheb_error("CHEBFUN:CHEBFUN2:constructor:fixTheRank:negative",
                   "Nonadaptive rank should be positive.")
    elseif fixedRank != 0
        fixedRank = Int(fixedRank)
        g = copy(g)
        if length(g.pivotValues) > fixedRank
            # Truncate things:
            g.cols = g.cols[:, 1:fixedRank]
            g.rows = g.rows[:, 1:fixedRank]
            g.pivotValues = g.pivotValues[1:fixedRank]
        elseif length(g.pivotValues) < fixedRank
            # Pad things with zero columns:
            zcols = chebfun(0, g.cols.domain)
            zrows = chebfun(0, g.rows.domain)
            for jj in length(g.pivotValues):fixedRank-1
                g.cols = horzcat(g.cols, zcols)
                g.rows = horzcat(g.rows, zrows)
                g.pivotValues = vcat(g.pivotValues, 0)
            end
        end
    end
    return g
end

# --------------------------------------------------------------- points ------
# Get the sample points that correspond to the right grid for a particular
# technology.
function _chebfun2_points2D(m, n, dom, prefx, prefy = prefx)
    x = _chebfun2_myPoints(m, dom[1:2], prefx)
    y = _chebfun2_myPoints(n, dom[3:4], prefy)
    return _sa_meshgrid(x, y)
end

function _chebfun2_myPoints(n, dom, pref)
    tech = pref isa ChebfunPref ? pref.tech : pref
    if tech <: ChebTech2
        return chebpts(n, dom, 2)
    elseif tech <: ChebTech1
        return chebpts(n, dom, 1)
    elseif tech <: TrigTech
        return trigpts(n, dom)
    else
        cheb_error("CHEBFUN:CHEBFUN2:constructor:mypoints:techType", "Unrecognized technology")
    end
end

# Hard code grid refinement strategy for tech.
function _chebfun2_gridRefine(grid, pref)
    tech = pref isa ChebfunPref ? pref.tech : pref
    if tech <: ChebTech2
        # Double sampling on tensor grid:
        grid = 2^(floor(Int, log2(grid)) + 1) + 1
        nesting = collect(1:2:grid)
    elseif tech <: TrigTech
        # Double sampling on tensor grid:
        grid = 2^(floor(Int, log2(grid) + 1))
        nesting = collect(1:2:grid)
    elseif tech <: ChebTech1
        grid = 3 * grid
        nesting = collect(2:3:grid)
    else
        cheb_error("CHEBFUN:CHEBFUN2:constructor:gridRefine:techType",
                   "Technology is unrecognized.")
    end
    return grid, nesting
end

# ------------------------------------------------------------------ getTol ---
"""
    relTol, absTol = _chebfun2_getTol(xx, yy, vals, dom, pseudoLevel)

Calculate a tolerance for the Chebfun2 constructor.  This is the 2D
analogue of the tolerance employed in the chebtech constructors.  It is
based on a finite difference approximation to the gradient, the size of the
approximation domain, the internal working tolerance, and an arbitrary (2/3)
exponent.
"""
function _chebfun2_getTol(xx, yy, vals, dom, pseudoLevel)
    m, n = size(vals)
    grid = max(m, n)
    dfdx = 0.0
    dfdy = 0.0
    if m > 1 && n > 1
        # Remove some edge values so that df_dx and df_dy have the same size.
        dfdx = diff(vals[1:m-1, :], dims = 2) ./ diff(xx[1:m-1, :], dims = 2) # xx diffs column-wise.
        dfdy = diff(vals[:, 1:n-1], dims = 1) ./ diff(yy[:, 1:n-1], dims = 1) # yy diffs row-wise.
    elseif m > 1 && n == 1
        # Constant in x-direction
        dfdy = diff(vals, dims = 1) ./ diff(yy, dims = 1)
    elseif m == 1 && n > 1
        # Constant in y-direction
        dfdx = diff(vals, dims = 2) ./ diff(xx, dims = 2)
    end
    # An approximation for the norm of the gradient over the whole domain.
    Jac_norm = _sa_jacnorm(dfdx, dfdy)
    vscale = maximum(abs, vals)
    relTol = mpower(float(grid), 2 / 3) * pseudoLevel # this should be vscale and hscale invariant
    absTol = maximum(abs, dom) * max(Jac_norm, vscale) * relTol
    return relTol, absTol
end

# max( max( abs(dfdx(:)), abs(dfdy(:)) ) ) with MATLAB implicit expansion of
# scalars.
function _sa_jacnorm(dfdx, dfdy)
    a = abs.(vec([dfdx;]))
    b = abs.(vec([dfdy;]))
    if length(a) == 1
        c = mmax.(a[1], b)
    elseif length(b) == 1
        c = mmax.(a, b[1])
    else
        c = mmax.(a, b)
    end
    return isempty(c) ? -Inf : mmaximum(c)
end

# ------------------------------------------------------------- parseInputs ---
_sa_isnumericarg(x) = x isa Number || (x isa AbstractArray{<:Number})
_sa_isstr(x) = x isa AbstractString || x isa Symbol
_sa_streq(x, s) = _sa_isstr(x) && lowercase(String(x)) == lowercase(s)
_sa_streq(x, ss::Tuple) = _sa_isstr(x) && lowercase(String(x)) in map(lowercase, ss)
_sa_ispref(p) = p isa ChebfunPref ||
    ((p isa Tuple || p isa AbstractVector) && !(p isa AbstractArray{<:Number}) &&
     length(p) < 3 && any(q -> q isa ChebfunPref, p))

# Does op take one argument only (MATLAB nargin(op) == 1)?
Base.@nospecializeinfer function _sa_nargin1(@nospecialize(op))
    op isa Function || return false
    op isa VecOp && return _sa_nargin1(op.f)
    ms = methods(op)
    has1 = any(m -> m.nargs - 1 == 1 && !m.isva, ms)
    has2 = any(m -> m.nargs - 1 == 2 || m.isva, ms)
    return has1 && !has2
end

Base.@nospecializeinfer function _chebfun2_parseInputs(@nospecialize(op), @nospecialize(varargin...))
    varargin = Any[varargin...]

    if op isa AbstractString     # CHEBFUN2( CHAR )
        op = _chebfun2_str2op(op)
    end

    # If the operator has one argument, then make it complex.
    if _sa_nargin1(op)
        op1 = op
        op = op1 isa VecOp ? VecOp((x, y) -> op1.f(x .+ im .* y)) : ((x, y) -> op1(x + im * y))
    end

    # Determine the domain, fixed rank, and fixed length
    dom = [-1.0, 1.0, -1.0, 1.0]
    fixedRank = 0
    fixedLength = false
    m = n = 0
    while !isempty(varargin) && _sa_isnumericarg(varargin[1])
        d = varargin[1]
        deleteat!(varargin, 1)

        if length(d) == 4                    # CHEBFUN2(OP, [A B C D])
            dom = Float64.(vec(collect(d)))

        elseif length(d) == 2
            if !isempty(varargin) && _sa_isnumericarg(varargin[1])
                ends = varargin[1]
                if length(ends) == 2         # CHEBFUN2(OP, [A B], [C D])
                    dom = Float64.(vcat(vec(collect(d)), vec(collect(ends))))
                    deleteat!(varargin, 1)
                elseif length(ends) == 1 || length(ends) == 4
                    # CHEBFUN2(OP, [M N], K) or CHEBFUN2(OP, [M N], [A B C D])
                    # Just get fixed length [M N].
                    fixedLength = true
                    m = d[1]
                    n = d[2]
                else
                    cheb_error("CHEBFUN:CHEBFUN2:constructor:parseInputs:domain",
                               "Domain not valid or fully determined.")
                end
            else                             # CHEBFUN2(OP, [M N])
                # Just get fixed length [M N].
                fixedLength = true
                m = d[1]
                n = d[2]
            end
        elseif length(d) == 1                # CHEBFUN2(OP, K)
            fixedRank = d isa Number ? d : d[1]
        else
            cheb_error("CHEBFUN:CHEBFUN2:constructor:parseInputs:unknown",
                       "Unknown optional arguments for constructor.")
        end
    end

    if fixedLength  # Check that m and n are positive integers
        if (m <= 0) || (n <= 0) || (abs(mround(m)) - m > eps()) || (abs(mround(n)) - n > eps())
            cheb_error("CHEBFUN:CHEBFUN2:constructor:parseInputs:domain2",
                       "When constructing with fixed lengths, the values " *
                       "for the lengths must be positive integers.")
        end
        m = Int(m)
        n = Int(n)
    end

    if (fixedRank < 0) || (abs(mround(fixedRank)) - fixedRank > eps())
        cheb_error("CHEBFUN:CHEBFUN2:constructor:parseInputs:domain3",
                   "When constructing with a fixed rank, the value must " *
                   "be a positive integer.")
    end

    # Check for infinite domains:
    if any(isinf, dom)
        cheb_error("CHEBFUN:CHEBFUN2:constructor:parseInputs:infDomain",
                   "Chebfun2 cannot approximation functions on infinite domains.")
    end

    # Preferences structure given?
    isPref = [_sa_ispref(p) for p in varargin]
    prefx = chebfunpref()
    prefy = chebfunpref()
    if any(isPref)
        args = varargin[isPref]
        varargin = varargin[.!isPref]
        a = args[end]
        if a isa ChebfunPref
            prefx = copy(a)
            prefy = copy(a)
        else
            if a[1] isa ChebfunPref
                prefx = copy(a[1])
            end
            if a[2] isa ChebfunPref
                prefy = copy(a[2])
            end
        end
    end

    isEqui = [false, false]
    match = [_sa_streq(p, ("equi", "equix", "equiy")) for p in varargin]
    if any(match)
        args = varargin[match]
        varargin = varargin[.!match]
        if _sa_streq(args[end], "equix")
            isEqui = [true, false]
        elseif _sa_streq(args[end], "equiy")
            isEqui = [false, true]
        else
            isEqui = [true, true]
        end
    end

    match = [_sa_streq(p, ("trig", "trigx", "trigy", "periodic", "periodicx", "periodicy"))
             for p in varargin]
    if any(match)
        args = varargin[match]
        varargin = varargin[.!match]
        if _sa_streq(args[end], ("trigx", "periodicx"))
            isTrig = [true, false]
        elseif _sa_streq(args[end], ("trigy", "periodicy"))
            isTrig = [false, true]
        else
            isTrig = [true, true]
        end
        if isTrig[1]
            prefx.tech = TrigTech
        end
        if isTrig[2]
            prefy.tech = TrigTech
        end
    else
        # Even if the user didn't supply the 'trig' flag, we could still be
        # doing a periodic construction if the tech preference is 'trigtech'.
        isTrig = [prefx.tech <: TrigTech, prefy.tech <: TrigTech]
    end

    isEpsGiven = findfirst(p -> _sa_streq(p, "eps"), varargin)
    if isEpsGiven !== nothing
        pseudoLevel = varargin[isEpsGiven+1]
        deleteat!(varargin, isEpsGiven:isEpsGiven+1)
    else
        pseudoLevel = 0
    end
    prefx.cheb2Prefs.chebfun2eps = max(prefx.cheb2Prefs.chebfun2eps, pseudoLevel)
    prefy.cheb2Prefs.chebfun2eps = max(prefy.cheb2Prefs.chebfun2eps, pseudoLevel)

    # Look for vectorize flag:
    vidx = findall(p -> _sa_isstr(p) && length(String(p)) >= 7 &&
                        lowercase(String(p)[1:7]) == "vectori", varargin)
    if !isempty(vidx)
        deleteat!(varargin, vidx)
        vectorize = true
    else
        vectorize = false
    end

    # If the vectorize flag is off, do we need to give user a warning?
    if !vectorize && !_chebfun2_isdouble(op)  # another check
        mineps = min(prefx.chebfuneps, prefy.chebfuneps)
        vectorize, op = _chebfun2_vectorCheck(op, dom, mineps)
    end

    # Deal with fixed length construction CHEBFUN(OP,[M N])
    if fixedLength && !_chebfun2_isdouble(op)
        x = _chebfun2_myPoints(m, dom[1:2], prefx)
        y = _chebfun2_myPoints(n, dom[3:4], prefy)
        xx, yy = _sa_meshgrid(x, y)
        # Handle the special case of the input being a chebfun2.  We can't call
        # evaluate here because, we have to use feval(op,xx,yy).
        if op isa ChebFun2
            op = feval(op, xx, yy)
        else
            op = _chebfun2_evaluate(op, xx, yy, vectorize)
        end
    end

    isPadua = findall(p -> _sa_streq(p, "padua"), varargin)
    if !isempty(isPadua)
        deleteat!(varargin, isPadua)
        op = chebfun2_paduaVals2coeffs(op)
        op = chebfun2_coeffs2vals(op)
    end

    match = [_sa_streq(p, ("coeffs", "coeffsx", "coeffsy")) for p in varargin]
    if any(match)
        args = varargin[match]
        varargin = varargin[.!match]
        if _sa_streq(args[end], "coeffsx")
            isCoeffs = [true, false]
        elseif _sa_streq(args[end], "coeffsy")
            isCoeffs = [false, true]
        else
            isCoeffs = [true, true]
        end

        # Get the coeffs2vals transform corresponding to each tech
        okx = prefx.tech <: Union{ChebTech2,ChebTech1,TrigTech}
        oky = prefy.tech <: Union{ChebTech2,ChebTech1,TrigTech}
        if !(okx || oky)
            cheb_error("CHEBFUN:CHEBFUN2:constructor:parseInputs:techType",
                       "Unrecognized technology")
        end
        techx = prefx.tech
        techy = prefy.tech
        transformX = isCoeffs[1] ? (c -> _sa_coeffs2vals(techx, c)) : identity
        transformY = isCoeffs[2] ? (c -> _sa_coeffs2vals(techy, c)) : identity
        op = op isa AbstractVector ? reshape(op, :, 1) : op
        if op isa Number
            op = transformX(transformY(op))
        else
            op = permutedims(_sa_asmat(transformX(permutedims(_sa_asmat(transformY(op))))))
        end
    end

    return op, dom, prefx, prefy, isEqui, isTrig, fixedRank, vectorize
end

# TECH.coeffs2vals on a matrix (or a scalar), returning a matrix.
_sa_coeffs2vals(T, c::Number) = coeffs2vals(T, c)
_sa_coeffs2vals(T, c::AbstractVector) = coeffs2vals(T, reshape(collect(c), :, 1))
_sa_coeffs2vals(T, c::AbstractMatrix) = coeffs2vals(T, Matrix(c))

# ------------------------------------------------------------- vectorCheck ---
# Check for cases: @(x,y) x*y, and @(x,y) x*y'.  Julia functions are
# evaluated pointwise, so only vectorised ops (VecOp) can fail this check.
Base.@nospecializeinfer function _chebfun2_vectorCheck(@nospecialize(op), dom, pseudoLevel)
    vectorize = false
    if op isa ChebFun2 || !(op isa VecOp)
        return vectorize, op
    end
    xx, yy = _sa_meshgrid(dom[1:2], dom[3:4])

    A = try
        op.f(xx, yy)
    catch
        _chebfun2_throwVectorWarning()
        return true, op
    end
    if A isa Number
        op0 = op
        op = VecOp((x, y) -> op0.f(x, y) .+ 0 .* x .+ 0 .* y)
        A = op.f(xx, yy)
    end
    B = zeros(eltype(A) <: Complex ? ComplexF64 : Float64, 2, 2)
    for j in 1:2
        for k in 1:2
            B[j, k] = _sa_evalscalar(op, dom[j], dom[2+k])
        end
    end
    if size(A) != (2, 2) || any(abs.(A .- transpose(B)) .> min(1000 * pseudoLevel, 1e-4))
        # Function handle probably needs vectorizing.
        # Give user a warning and then vectorize.
        _chebfun2_throwVectorWarning()
        vectorize = true
    end
    return vectorize, op
end

_chebfun2_throwVectorWarning() =
    cheb_warn("CHEBFUN:CHEBFUN2:constructor:vectorize",
              "Function did not correctly evaluate on an array.\n" *
              "Turning on the 'vectorize' flag. Did you intend this?\n" *
              "Use the 'vectorize' flag in the CHEBFUN2 constructor\n" *
              "call to avoid this warning message.")
