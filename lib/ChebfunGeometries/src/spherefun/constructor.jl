# Port of @spherefun/spherefun.m and @spherefun/constructor.m (the SPHEREFUN
# constructor and its private helpers).

"""
    spherefun(f)                     f(x,y,z) (3 arguments) or f(lambda,theta) (2 arguments)
    spherefun(f, k)                  rank k approximation
    spherefun(f, [m, n])             degree (m, n) trigonometric approximation
    spherefun(F)                     F: matrix of values on the tensor grid
    spherefun(C, "coeffs")           C: matrix of 2D Fourier coefficients
    spherefun(f, "eps", tol)
    spherefun(f, ..., "vectorize")
    spherefun(f, ..., pref)

SPHEREFUN class for representing functions on the unit sphere (port of
@spherefun/spherefun.m).  F can have the following form:

1. A function in (x, y, z), e.g., `(x, y, z) -> x*y*z + cos(x)`.
2. A function in spherical coordinates (lambda, theta), where lambda is the
   azimuthal variable, -pi <= lambda <= pi, and theta the polar angle
   (co-latitude), 0 <= theta <= pi, e.g., `(l, t) -> cos(cos(l)*sin(t))`.
3. A matrix of numbers: the values at tensor equally-spaced points in the
   intrinsic spherical coordinate system, i.e., [-pi, pi) x [0, pi].

Julia functions are evaluated pointwise; a `VecOp` is evaluated on whole
matrices.  `spherefun(F, k)` returns a rank k approximation;
`spherefun(F, [m, n])` uses a degree m trigonometric approximation in theta
and n in lambda (the rank is still determined adaptively).

The SPHEREFUN software system is based on: A. Townsend, H. Wilber, and G.
Wright, Computing with functions in spherical and polar geometries I: The
sphere, SIAM J. Sci. Comput., 38-4 (2016), C403-C425.
"""
Base.@nospecializeinfer function spherefun(@nospecialize(args...))
    # Return an empty SPHEREFUN:
    if isempty(args) || _spherefun_isemptyop(args[1])
        return SphereFun()
    end
    return _spherefun_constructor(SphereFun(), args[1], args[2:end]...)
end

SphereFun(op::Union{Function,AbstractString}, args...) = spherefun(op, args...)

_spherefun_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
    (op isa AbstractString && isempty(op)) || (op isa SeparableApprox && isempty(op))

# ------------------------------------------------------------- constructor ---
"""
    g = _spherefun_constructor(g, op, varargin...)

The main SPHEREFUN constructor (port of @spherefun/constructor.m).

The algorithm for constructing a SPHEREFUN comes in two phases:

PHASE 1: The first phase attempts to determine the numerical rank of the
function by performing Gaussian elimination with special 2x2 pivoting
matrices on a tensor grid of sample values. GE is performed until the
sample matrix is approximated. At the end of this stage we have candidate
pivot locations and pivot elements.

PHASE 2: The second phase attempts to resolve the corresponding column and
row slices by sampling along the slices and performing GE (pivoting at 2x2
matrices) on the skeleton. Sampling along each slice is increased until the
Fourier coefficients of the slice fall below machine precision.
"""
Base.@nospecializeinfer function _spherefun_constructor(g::SphereFun, @nospecialize(op), @nospecialize(varargin...))
    # Parse the inputs:
    op, dom, pref, fixedRank, vectorize = _spherefun_parseInputs(op, varargin...)

    # Return op if construction is from coefficients which is handled in
    # parseInputs.
    if op isa SphereFun
        g = op
        # Fix the rank:
        return _spherefun_fixTheRank(g, fixedRank)
    end

    # Preferences:
    tpref = techPref(TrigTech)
    minSample = 4
    maxSample = tpref.maxLength
    cheb2Prefs = pref.cheb2Prefs
    doSampleTest = cheb2Prefs.sampleTest
    maxRank = cheb2Prefs.maxRank
    pseudoLevel = cheb2Prefs.chebfun2eps

    alpha = 100 # Default value for coupling parameter

    if op isa AbstractString     # SPHEREFUN( CHAR )
        op = _spherefun_str2op(op)
    end

    # Deal with constructions from numeric data:
    if _chebfun2_isdouble(op)    # SPHEREFUN( DOUBLE )
        g = _spherefun_constructFromDouble(op, dom, alpha, pref)
        # Fix the rank:
        return _spherefun_fixTheRank(g, fixedRank)
    end

    #
    # Construction is from a function handle.
    #

    # Check for op = @(lam,th) constant function (Julia functions are
    # evaluated pointwise, so only a VecOp can return a scalar here).
    if !vectorize && op isa VecOp
        ll, tt = _sa_meshgrid(dom[1:2], dom[3:4])
        if length(op.f(ll, tt)) == 1
            op1 = op
            op = VecOp((ll, tt) -> op1.f(ll, tt) .+ 0 .* ll)
        end
    end

    factor = 8         # Ratio between size of matrix and no. pivots.
    isHappy = false    # If we are currently unresolved.
    failure = false    # Reached max discretization size without being happy.
    tol = 0.0
    local grid, pivotIndices, pivotArray, removePoles, vscale_

    while !isHappy && !failure
        #
        # Setup Phase I: GE with block 2-by-2 pivoting to determine the
        # numerical rank and pivot locations.  Sampling is done at equally
        # spaced square grids.
        #
        grid = minSample
        happyRank = false          # Happy with phase one?
        strike = 1
        while !happyRank && !failure && strike < 3
            grid = 2 * grid

            # Sample function on a tensor product grid.
            x, y = _spherefun_getPoints(grid, grid, dom)
            xx, yy = _sa_meshgrid(x, y)
            F = _spherefun_evaluate(op, xx, yy, vectorize)

            if !isreal(F)
                cheb_warn("SPHEREFUN:CONSTRUCTOR:COMPLEX",
                          "Only real-valued spherefuns are supported. The " *
                          "imaginary part is being set to zero now.")
                F = real(F)
            end

            tol, vscale_ = _spherefun_getTol(F, pi / grid, pi / grid, dom, pseudoLevel)
            pref.chebfuneps = tol

            # Does the function blow up or evaluate to NaN?:
            if isinf(vscale_)
                cheb_error("CHEBFUN:SPHEREFUN:constructor:inf",
                           "Function returned INF when evaluated")
            elseif any(isnan, F)
                cheb_error("CHEBFUN:SPHEREFUN:constructor:nan",
                           "Function returned NaN when evaluated")
            end

            # Do GE
            pivotIndices, pivotArray, removePoles, happyRank =
                _spherefun_PhaseOne(F, tol, alpha, factor)

            if grid > factor * (maxRank - 1)
                cheb_warn("SPHEREFUN:CONSTRUCTOR:MAXRANK", "Unresolved with maximum rank.")
                failure = true
            end

            # If the function is 0+noise then stop after three strikes.
            if maximum(abs, pivotArray[1, :]) < 1e4 * tol
                strike = strike + 1
            end
        end

        # Do Phase 2: resolve along the column and row slices.
        cols, pivots, rows, pivotLocations, idxPlus, idxMinus, isHappy, failure =
            _spherefun_PhaseTwo(op, pivotIndices, pivotArray, grid, dom, vscale_,
                                maxSample, removePoles, vectorize, pref)

        g = copy(g)
        g.cols = chebfun(cols, dom[3:4] .- [pi, 0], "trig", pref)
        g.rows = chebfun(rows, dom[1:2], "trig", pref)
        if !all(!=(0), pivots)    # MATLAB: all(pivots) == 0
            pivots = Inf
        end
        g.pivotValues = pivots
        g.domain = dom
        g.idxPlus = idxPlus
        g.idxMinus = idxMinus
        g.nonZeroPoles = removePoles
        g.pivotLocations = _spherefun_adjustPivotLocations(pivotLocations, pivotArray)

        # Sample Test:
        if doSampleTest
            # wrap the op with evaluate in case the 'vectorize' flag is on:
            op0 = op
            vec0 = vectorize
            sampleOP = VecOp((lam, th) -> _spherefun_evaluate(op0, lam, th, vec0))

            # Evaluate at points in the domain:
            pass = sampleTest(g, sampleOP, tol, vectorize)
            if !pass
                # Increase minSamples and try again.
                minSample = 2 * minSample
                isHappy = false
            end
        end
    end

    # Simplifying rows and columns after they are happy.
    g = simplify(g, pref.chebfuneps)

    # Fix the rank, if in nonadaptive mode.
    g = _spherefun_fixTheRank(g, fixedRank)

    # Project onto BMC-I symmetry so the function is smooth on the sphere.
    g = projectOntoBMCI(g)
    return g
end

# ----------------------------------------------------- constructFromDouble ---
function _spherefun_constructFromDouble(op, dom, alpha, pref)
    g = SphereFun()

    if !isreal(op)
        cheb_warn("SPHEREFUN:CONSTRUCTOR:COMPLEX",
                  "Only real-valued spherefuns are supported. The " *
                  "imaginary part is being set to zero now.")
        op = real(op)
    end

    # If single numerical value given
    if length(op) == 1
        c = op isa Number ? float(op) : float(first(op))
        return _spherefun_constructor(g, VecOp((lam, th) -> c .+ 0 .* lam), dom)
    end

    # Only do Phase I on the values.
    F = Matrix{Float64}(op isa AbstractVector ? reshape(op, :, 1) : op)
    n, m = size(F)

    if mod(m, 2) != 0
        cheb_error("SPHEREFUN:CONSTRUCTOR:VALUES",
                   "When constructing from values the number of columns must be even.")
    end

    # TODO: Add a way to loosen tolerances for this type of construction.
    tol = _spherefun_getTol(F, 2 * pi / m, pi / (n - 1), dom, pref.cheb2Prefs.chebfun2eps)[1]
    pref.chebfuneps = tol

    # Perform GE with complete pivoting
    pivotIndices, pivotArray, removePoles, _, cols, pivots, rows, idxPlus, idxMinus =
        _spherefun_PhaseOne(F, tol, alpha, 0; factors = true)

    x, y = _spherefun_getPoints(n, m, dom)
    pivotLocations = hcat(x[pivotIndices[:, 2]], y[pivotIndices[:, 1]])

    g.cols = chebfun(cols, dom[3:4] .- [pi, 0], "trig", pref)
    g.rows = chebfun(rows, dom[1:2], "trig", pref)
    if !all(!=(0), pivots)    # MATLAB: all(pivots) == 0
        pivots = Inf
    end
    g.pivotValues = pivots
    g.domain = dom
    g.idxPlus = idxPlus
    g.idxMinus = idxMinus
    g.nonZeroPoles = removePoles
    g.pivotLocations = _spherefun_adjustPivotLocations(pivotLocations, pivotArray)

    g = projectOntoBMCI(g)
    return g
end

# ---------------------------------------------------------------- PhaseOne ---
# Phase 1: Go find rank and pivot locations.  With `factors = true` also
# returns the columns, pivots and rows (MATLAB nargout > 4).
function _spherefun_PhaseOne(F::AbstractMatrix, tol, alpha, factor; factors::Bool = false)
    # Setup
    m, n = size(F)
    # Since we are psychologically operating on a doubled up function the
    # maximum rank is not just min(m,n), but min(2*m-2,n).  The -2 here comes
    # from the fact that the poles of F are sampled and the doubled up grid
    # does not include -pi (because of periodicity).
    minSize = min(2 * m - 2, n)
    width = minSize / factor
    pivotIndices = zeros(Int, 0, 2)
    pivotArray = zeros(0, 2)
    isHappy = false  # Assume we are not happy

    # If given a 1xn matrix, then this only gives us a function samples at the
    # two poles, which is simple to deal with.
    if m <= 1
        cheb_error("CHEBFUN:SPHEREFUN:constructor:poleSamples",
                   "Matrix of function samples contains < 2 rows. " *
                   "This is not enough information to reconstruct the function. " *
                   "Please increase samples in the latitudinal direction.")
    end

    # Only information at the poles is given.
    if m == 2
        cols = F[:, 1:1]
        rows = ones(n, 1)
        idxPlus = [1]
        idxMinus = Int[]
        pivotArray = [1.0 0.0]
        pivotIndices = [1 1]
        removePole = true
        pivots = [1.0]
        isHappy = true
        factors || return pivotIndices, pivotArray, removePole, isHappy
        return pivotIndices, pivotArray, removePole, isHappy, cols, pivots, rows, idxPlus, idxMinus
    end

    nh = div(n, 2)
    C = F[:, 1:nh]        # (2,2) Block of F.
    B = F[:, nh+1:n]      # (1,2) block of F.
    Fp = 0.5 .* (B .+ C)
    Fm = 0.5 .* (B .- C)

    #
    # Deal with the poles by removing them from Fp.
    #

    # Check if the poles are numerically constant and get the value.
    pole1 = _spherefun_checkPole(Fp[1, :], tol)
    pole2 = _spherefun_checkPole(Fp[m, :], tol)

    colsPlus = Vector{Float64}[]
    rowsPlus = Vector{Float64}[]
    kplus = 0
    idxPlus = Int[]
    colsMinus = Vector{Float64}[]
    rowsMinus = Vector{Float64}[]
    kminus = 0
    idxMinus = Int[]
    rankCount = 0    # keep track of the rank of the approximation.

    # If the the values at both poles are not zero then we need to add zero
    # them out before removing these entries from F.
    removePole = false
    local rowVal, poleCol, rowPole, colPole
    if (abs(pole1) > tol) || (abs(pole2) > tol)
        # Determine the column with maximum inf-norm
        rowVal, poleCol = _sa_maxabs(vec(mmaximum(abs.(Fp); dims = 1)))

        # Zero out the pole using the poleCol.
        rowPole = rowVal .* ones(nh)
        colPole = Fp[:, poleCol]
        Fp = Fp .- colPole .* transpose(rowPole ./ rowVal)

        # Do we need to keep track of the pivot locations?
        removePole = true

        # Update the rank count
        rankCount = rankCount + 1
    end

    # Remove the rows corresponding to the poles before determining the
    # rank.  We do this because then F is an even BMC matrix, which is what the
    # code below requires.
    Fp = Fp[2:m-1, :]
    Fm = Fm[2:m-1, :]

    maxp, idxp = _spherefun_maxabs(Fp)
    maxm, idxm = _spherefun_maxabs(Fm)

    # Zero function
    if (maxp == 0) && (maxm == 0) && !removePole
        # Pass back a zero matrix that is the same size as F.
        # This ensures that spherefun( zeros(5) ) has a 5x5 (zero) coefficient
        # matrix.
        cols = zeros(m, 1)
        rows = zeros(n, 1)
        idxPlus = [1]
        idxMinus = Int[]
        pivotArray = [0.0 0.0]
        pivotIndices = [1 1]
        pivots = [Inf]
        isHappy = true
        factors || return pivotIndices, pivotArray, removePole, isHappy
        return pivotIndices, pivotArray, removePole, isHappy, cols, pivots, rows, idxPlus, idxMinus
    end

    pivList = Vector{Int}[]
    pivArr = Vector{Float64}[]
    while (max(maxp, maxm) > tol) && (rankCount < width) && (rankCount < minSize)
        # Find pivots:
        if maxp >= maxm
            idx = idxp
        else
            idx = idxm
        end
        j, k = _chebfun2_myind2sub((m - 2, nh), idx)

        # Use maximum of the Fp and Fm matrices for pivots
        evp = Fp[j, k]
        absevp = abs(evp)
        evm = Fm[j, k]
        absevm = abs(evm)
        push!(pivList, [j, k])

        # Smallest pivots is within an acceptable multiple of larger pivot so
        # do a rank 2 update.
        if max(absevp, absevm) <= alpha * min(absevp, absevm)
            kplus = kplus + 1
            push!(colsPlus, Fp[:, k])
            push!(rowsPlus, Fp[j, :])
            Fp = Fp .- colsPlus[kplus] .* transpose(rowsPlus[kplus] .* (1 / evp))

            kminus = kminus + 1
            push!(colsMinus, Fm[:, k])
            push!(rowsMinus, Fm[j, :])
            Fm = Fm .- colsMinus[kminus] .* transpose(rowsMinus[kminus] .* (1 / evm))

            rankCount = rankCount + 1
            if absevp >= absevm
                _spherefun_setidx!(idxPlus, kplus, rankCount)
                rankCount = rankCount + 1
                _spherefun_setidx!(idxMinus, kminus, rankCount)
            else
                _spherefun_setidx!(idxMinus, kminus, rankCount)
                rankCount = rankCount + 1
                _spherefun_setidx!(idxPlus, kplus, rankCount)
            end
            push!(pivArr, [evp, evm])
            maxp, idxp = _spherefun_maxabs(Fp)
            maxm, idxm = _spherefun_maxabs(Fm)
        else
            # Positive pivot dominates
            if absevp > absevm
                kplus = kplus + 1
                rankCount = rankCount + 1

                push!(colsPlus, Fp[:, k])
                push!(rowsPlus, Fp[j, :])
                Fp = Fp .- colsPlus[kplus] .* transpose(rowsPlus[kplus] .* (1 / evp))
                _spherefun_setidx!(idxPlus, kplus, rankCount)

                # Minus pivot is zero
                evm = 0.0
                maxp, idxp = _spherefun_maxabs(Fp)

            # Negative pivot dominates
            else
                kminus = kminus + 1
                rankCount = rankCount + 1

                push!(colsMinus, Fm[:, k])
                push!(rowsMinus, Fm[j, :])
                Fm = Fm .- colsMinus[kminus] .* transpose(rowsMinus[kminus] .* (1 / evm))
                _spherefun_setidx!(idxMinus, kminus, rankCount)

                # Plus pivot is zero
                evp = 0.0
                maxm, idxm = _spherefun_maxabs(Fm)
            end
            push!(pivArr, [evp, evm])
        end
    end
    if !isempty(pivList)
        pivotIndices = permutedims(reduce(hcat, pivList))
        pivotArray = permutedims(reduce(hcat, pivArr))
    end

    if max(maxp, maxm) <= tol
        isHappy = true                               # We are happy
    end

    if rankCount >= width
        isHappy = false                              # We are not happy
    end

    # No sense in giving row and column values if they are not wanted.
    local cols, rows, pivots
    if factors
        # Combine the types of pivots and set-up indices to track them
        cols = zeros(2 * m - 2, rankCount)
        rows = zeros(n, rankCount)
        pivots = zeros(rankCount)
        if kplus != 0
            CP = reduce(hcat, colsPlus)
            RP = permutedims(reduce(hcat, rowsPlus))
            cols[m+1:2*m-2, idxPlus] = CP
            cols[2:m-1, idxPlus] = CP[end:-1:1, :]
            rows[:, idxPlus] = transpose([RP RP])
            pivotPlus = pivotArray[pivotArray[:, 1] .!= 0, 1]
            pivots[idxPlus] = pivotPlus
        end

        if kminus != 0
            CM = reduce(hcat, colsMinus)
            RM = permutedims(reduce(hcat, rowsMinus))
            cols[m+1:2*m-2, idxMinus] = CM
            cols[2:m-1, idxMinus] = .-CM[end:-1:1, :]
            rows[:, idxMinus] = transpose(hcat(.-RM, RM))
            pivotMinus = pivotArray[pivotArray[:, 2] .!= 0, 2]
            pivots[idxMinus] = pivotMinus
        end

        if removePole
            cols[:, 1] = [colPole[end:-1:1]; colPole[2:m-1]]
            rows[:, 1] = [rowPole; rowPole]
            pivots[1] = rowVal
        end
    end

    # Adjust the pivot locations so that they now correspond to F having the
    # poles.
    if !isempty(pivotIndices)
        pivotIndices[:, 1] = pivotIndices[:, 1] .+ 1
    end

    # Put the poles at the beginning of the pivot locations array and also
    # include the pivot matrix.
    if removePole
        pivotIndices = [1 poleCol; pivotIndices]
        pivotArray = [[rowVal 0.0]; pivotArray]
        idxPlus = [1; idxPlus]
    end

    factors || return pivotIndices, pivotArray, removePole, isHappy
    return pivotIndices, pivotArray, removePole, isHappy, cols, pivots, rows, idxPlus, idxMinus
end

# MATLAB [mx, idx] = max(abs(A(:))) (first index; empty -> (-Inf, 1)).
_spherefun_maxabs(A::AbstractMatrix) = _sa_maxabs(vec(A))

# MATLAB v(i) = val (grows the vector when i > length(v)).
function _spherefun_setidx!(v::AbstractVector, i::Integer, val)
    if i > length(v)
        append!(v, zeros(eltype(v), i - length(v)))
    end
    v[i] = val
    return v
end

# MATLAB A(:, j) = v (grows the matrix when j > size(A, 2)).
function _spherefun_setcol(A::AbstractMatrix, j::Integer, v)
    if j > size(A, 2)
        A = hcat(A, zeros(eltype(A), size(A, 1), j - size(A, 2)))
    end
    A[:, j] = v
    return A
end

# MATLAB A(i, :) = v (grows the matrix when i > size(A, 1)).
function _spherefun_setrow(A::AbstractMatrix, i::Integer, v)
    if i > size(A, 1)
        A = vcat(A, zeros(eltype(A), i - size(A, 1), size(A, 2)))
    end
    A[i, :] = v
    return A
end

# ---------------------------------------------------------------- PhaseTwo ---
Base.@nospecializeinfer function _spherefun_PhaseTwo(@nospecialize(h), pivotIndices, pivotArray, n, dom, vscale_, maxSample,
                             removePoles, vectorize, pref)
    happy_columns = false   # Not happy, until proven otherwise.
    happy_rows = false
    m = n

    # Set up the structs for the column and row trigtechs.
    colData = MStruct(hscale = norm(dom[3:4], Inf), vscale = vscale_)
    rowData = MStruct(hscale = norm(dom[1:2], Inf), vscale = vscale_)

    x, y = _spherefun_getPoints(m, n, dom)

    rk = size(pivotIndices, 1)
    id_rows = pivotIndices[:, 1]
    id_cols = pivotIndices[:, 2]

    row_pivots = y[id_rows]
    col_pivots = x[id_cols]

    numPosPivots = count(abs.(pivotArray[:, 1]) .> 0)
    numMinusPivots = count(abs.(pivotArray[:, 2]) .> 0)
    totalPivots = numPosPivots + numMinusPivots

    pivotPlus = zeros(numPosPivots)
    pivotMinus = zeros(numMinusPivots)
    pivots = zeros(totalPivots)
    idxPlus = zeros(Int, numPosPivots)
    idxMinus = zeros(Int, numMinusPivots)

    colsPlus = zeros(m + 1, numPosPivots)
    colsMinus = zeros(m + 1, numMinusPivots)
    rowsPlus = zeros(numPosPivots, n)
    rowsMinus = zeros(numMinusPivots, n)

    # Phase 2: Calculate decomposition on sphere.
    failure = false
    while !(happy_columns && happy_rows) && !failure

        x, y = _spherefun_getPoints(m, n, dom)
        xx, yy = _sa_meshgrid(col_pivots, y)
        newCols = real(_spherefun_evaluate(h, xx .+ pi, yy, vectorize))
        temp = real(_spherefun_evaluate(h, xx, yy, vectorize))
        newColsPlus = 0.5 .* (newCols .+ temp)
        newColsMinus = 0.5 .* (newCols .- temp)

        xx, yy = _sa_meshgrid(x, row_pivots)
        newRows = real(_spherefun_evaluate(h, xx, yy, vectorize))

        # This code will be unnecessary once ticket #1532 is addressed on the
        # chebfun tracker.  Don't forget to remove it.
        if length(row_pivots) == 1
            newRows = reshape(vec(newRows), 1, :)
        end

        newRowsPlus = 0.5 .* (newRows[:, n+1:2*n] .+ newRows[:, 1:n])
        newRowsMinus = 0.5 .* (newRows[:, n+1:2*n] .- newRows[:, 1:n])

        colsPlus = zeros(m + 1, numPosPivots)
        colsMinus = zeros(m + 1, numMinusPivots)
        rowsPlus = zeros(numPosPivots, n)
        rowsMinus = zeros(numMinusPivots, n)
        plusCount = 1
        minusCount = 1
        pivotCount = 1

        # Need to remove pole, which means we use the column with the largest
        # max norm (repeated) with rows of all ones in the elimination
        # algorithm.
        if removePoles
            newRowsPlus[1, :] .= pivotArray[1, 1]
        end

        for ii in 1:rk

            # Get the pivots
            evp = pivotArray[ii, 1]
            evm = pivotArray[ii, 2]

            # Do GE step on both matrices
            if (evp != 0) && (evm != 0)
                colPlus = newColsPlus[:, ii]
                rowPlus = newRowsPlus[ii, :]

                colMinus = newColsMinus[:, ii]
                rowMinus = newRowsMinus[ii, :]

                # Store the columns and rows
                colsPlus = _spherefun_setcol(colsPlus, plusCount, colPlus)
                rowsPlus = _spherefun_setrow(rowsPlus, plusCount, rowPlus)
                _spherefun_setidx!(pivotPlus, plusCount, evp)

                colsMinus = _spherefun_setcol(colsMinus, minusCount, colMinus)
                rowsMinus = _spherefun_setrow(rowsMinus, minusCount, rowMinus)
                _spherefun_setidx!(pivotMinus, minusCount, evm)

                newColsPlus = newColsPlus .- colPlus .* transpose(rowPlus[id_cols] .* (1 / evp))
                newRowsPlus = newRowsPlus .- ((1 / evp) .* colPlus[id_rows]) .* transpose(rowPlus)
                newColsMinus = newColsMinus .- colMinus .* transpose(rowMinus[id_cols] .* (1 / evm))
                newRowsMinus = newRowsMinus .- ((1 / evm) .* colMinus[id_rows]) .* transpose(rowMinus)

                if abs(evp) >= abs(evm)
                    _spherefun_setidx!(idxPlus, plusCount, pivotCount)
                    _spherefun_setidx!(idxMinus, minusCount, pivotCount + 1)
                    _spherefun_setidx!(pivots, pivotCount, evp)
                    _spherefun_setidx!(pivots, pivotCount + 1, evm)
                else
                    _spherefun_setidx!(idxMinus, minusCount, pivotCount)
                    _spherefun_setidx!(idxPlus, plusCount, pivotCount + 1)
                    _spherefun_setidx!(pivots, pivotCount, evm)
                    _spherefun_setidx!(pivots, pivotCount + 1, evp)
                end
                plusCount = plusCount + 1
                minusCount = minusCount + 1
                pivotCount = pivotCount + 2
            else
                if evp != 0
                    colPlus = newColsPlus[:, ii]
                    rowPlus = newRowsPlus[ii, :]

                    # Store the columns and rows
                    colsPlus = _spherefun_setcol(colsPlus, plusCount, colPlus)
                    rowsPlus = _spherefun_setrow(rowsPlus, plusCount, rowPlus)
                    _spherefun_setidx!(pivotPlus, plusCount, evp)
                    _spherefun_setidx!(idxPlus, plusCount, pivotCount)
                    _spherefun_setidx!(pivots, pivotCount, evp)

                    plusCount = plusCount + 1
                    pivotCount = pivotCount + 1

                    newColsPlus = newColsPlus .- colPlus .* transpose(rowPlus[id_cols] .* (1 / evp))
                    newRowsPlus = newRowsPlus .- ((1 / evp) .* colPlus[id_rows]) .* transpose(rowPlus)
                else
                    colMinus = newColsMinus[:, ii]
                    rowMinus = newRowsMinus[ii, :]

                    # Store the columns and rows
                    colsMinus = _spherefun_setcol(colsMinus, minusCount, colMinus)
                    rowsMinus = _spherefun_setrow(rowsMinus, minusCount, rowMinus)
                    _spherefun_setidx!(pivotMinus, minusCount, evm)
                    _spherefun_setidx!(idxMinus, minusCount, pivotCount)
                    _spherefun_setidx!(pivots, pivotCount, evm)

                    minusCount = minusCount + 1
                    pivotCount = pivotCount + 1

                    newColsMinus = newColsMinus .- colMinus .* transpose(rowMinus[id_cols] .* (1 / evm))
                    newRowsMinus = newRowsMinus .- ((1 / evm) .* colMinus[id_rows]) .* transpose(rowMinus)
                end
            end
        end

        if removePoles
            colsPlus[1, 2:end] .= 0
            colsPlus[end, 2:end] .= 0
        elseif !isempty(colsPlus)
            colsPlus[1, :] .= 0
            colsPlus[end, :] .= 0
        end

        if !isempty(colsMinus)
            colsMinus[1, :] .= 0
            colsMinus[end, :] .= 0
        end

        # Happiness check for columns:
        # Double up the columns
        temp1 = vec(msum([colsPlus colsMinus], 2))
        temp2 = vec(msum(hcat(colsPlus, .-colsMinus), 2))

        colValues = [temp2[end:-1:1]; temp1[2:m]]
        colTrigtech = make(TrigTech, colValues, colData)
        happy_columns = happinessCheck(colTrigtech, nothing, reshape(colValues, :, 1), colData, pref)[1]

        # Happiness check for rows:
        # Double up the rows
        temp1 = vec(msum([rowsPlus; rowsMinus], 1))
        temp2 = vec(msum(vcat(rowsPlus, .-rowsMinus), 1))

        rowValues = [temp1; temp2]
        rowTrigtech = make(TrigTech, rowValues, rowData)
        happy_rows = happinessCheck(rowTrigtech, nothing, reshape(rowValues, :, 1), rowData, pref)[1]

        # Adaptive:
        if !happy_columns
            m = 2 * m
            ii = [collect(1:2:m-1); collect(m+2:2:2*m)]
            id_rows = ii[id_rows]
        end

        if !happy_rows
            n = 2 * n
            id_cols = 2 .* id_cols .- 1
        end

        if max(m, n) >= maxSample
            cheb_warn("SPHEREFUN:constructor:notResolved",
                      @sprintf("Unresolved with maximum length: %u.",
                               Int(maxSample + mod(maxSample + 1, 2))))
            # Note the reason for adding one to maxSample when it's even: Since
            # we call simplify after construction the columns will always be an
            # odd length, but maxSample should always be even since we resample
            # in powers of 2. The warning message needs to have the right value
            # in the case that maxSample is even.
            failure = true
        end
    end

    # Combine the types of pivots and set-up indices to track them
    cols = zeros(2 * size(colsPlus, 1) - 2, totalPivots)
    cols = _spherefun_setcols(cols, idxPlus, [colsPlus[end:-1:1, :]; colsPlus[2:end-1, :]])
    cols = _spherefun_setcols(cols, idxMinus, vcat(.-colsMinus[end:-1:1, :], colsMinus[2:end-1, :]))

    rows = zeros(2 * size(rowsPlus, 2), totalPivots)
    rows = _spherefun_setcols(rows, idxPlus, transpose([rowsPlus rowsPlus]))
    rows = _spherefun_setcols(rows, idxMinus, transpose(hcat(.-rowsMinus, rowsMinus)))

    pivotLocations = hcat(col_pivots, row_pivots)

    isHappy = happy_rows & happy_columns

    return cols, pivots, rows, pivotLocations, idxPlus, idxMinus, isHappy, failure
end

# MATLAB A(:, idx) = B (grows A when max(idx) > size(A, 2)).
function _spherefun_setcols(A::AbstractMatrix, idx::AbstractVector, B)
    isempty(idx) && return A
    j = maximum(idx)
    if j > size(A, 2)
        A = hcat(A, zeros(eltype(A), size(A, 1), j - size(A, 2)))
    end
    A[:, idx] = B
    return A
end

# ---------------------------------------------------------------- evaluate ---
"""
    vals = _spherefun_evaluate(h, xx, yy, vectorize)

Evaluate h on an m-by-n tensor product grid (port of the subfunction
EVALUATE of the SPHEREFUN constructor).  Julia functions are evaluated
pointwise; a `VecOp` on the whole matrices (unless `vectorize` is set); a
SPHEREFUN with FEVAL.
"""
_spherefun_evaluate(@nospecialize(h), xx, yy, vectorize) = _chebfun2_evaluate(h, xx, yy, vectorize)

# --------------------------------------------------------------- getPoints ---
function _spherefun_getPoints(m, n, dom)
    colat = [-pi, pi, 0, pi]          # Colatitude (doubled up)
    lat = [-pi, pi, -pi / 2, pi / 2]  # Latitude (doubled up)

    # Sample at an even number of points so that the poles are included.
    if all(dom .- colat .== 0)
        x = trigpts(2 * n, [-pi, pi])      # azimuthal angle, lambda
        y = linspace(0, pi, m + 1)         # elevation angle, theta
    elseif all(dom .- lat .== 0)
        x = trigpts(2 * n, [-pi, pi])      # azimuthal angle, lambda
        y = linspace(-pi / 2, pi / 2, m + 1)
    else
        cheb_error("SPHEREFUN:constructor:points2D:unkownDomain", "Unrecognized domain.")
    end
    return x, vec(y)
end

# ------------------------------------------------------------------ getTol ---
"""
    tol, vscale = _spherefun_getTol(F, hx, hy, dom, pseudoLevel)

Calculate a tolerance for the spherefun constructor.  This is the 2D
analogue of the tolerance employed in the trigtech constructors. It is based
on a finite difference approximation to the gradient, the size of the
approximation domain, the internal working tolerance, and an arbitrary (2/3)
exponent.
"""
function _spherefun_getTol(F, hx, hy, dom, pseudoLevel)
    m, n = size(F)
    grid = max(m, n)

    # Remove some edge values so that df_dx and df_dy have the same size.
    dfdx = diff(F[1:m-1, :], dims = 2) ./ hx   # xx diffs column-wise.
    dfdy = diff(F[:, 1:n-1], dims = 1) ./ hy   # yy diffs row-wise.

    # An approximation for the norm of the gradient over the whole domain.
    Jac_norm = _sa_jacnorm(dfdx, dfdy)
    vscale_ = maximum(abs, F)
    tol = mpower(float(grid), 2 / 3) * maximum(abs, dom) * max(Jac_norm, vscale_) * pseudoLevel
    return tol, vscale_
end

# --------------------------------------------------- adjustPivotLocations ---
function _spherefun_adjustPivotLocations(pivLoc, pivArray)
    # We will store the pivotLocations for both the plus and minus pieces,
    # which could result in duplicate values being stored.  This happens
    # whenever a rank-2 deflation step occurs. Really only one set of
    # pivotLocations need to be stored in this case, but we will double up the
    # information as it makes the combine and partition methods much easier to
    # write. If this is changed then look the combine and partition methods
    # need to also be changed.
    pivLocNew = zeros(count(!=(0), pivArray), 2)
    cnt = 1
    for j in 1:size(pivLoc, 1)
        if (pivArray[j, 1] != 0) && (pivArray[j, 2] != 0)
            pivLocNew = _spherefun_setrow(pivLocNew, cnt, pivLoc[j, :])
            pivLocNew = _spherefun_setrow(pivLocNew, cnt + 1, pivLoc[j, :])
            cnt = cnt + 2
        else
            # (MATLAB grows the matrix here for the zero function.)
            pivLocNew = _spherefun_setrow(pivLocNew, cnt, pivLoc[j, :])
            cnt = cnt + 1
        end
    end
    return pivLocNew
end

# --------------------------------------------------------------- checkPole ---
# Check that the values at the pole are constant.  (Only the mean is used by
# the constructor; MATLAB's second output, the constancy flag, is unused.)
function _spherefun_checkPole(val, tol)
    # Take the mean of the values that are at the pole.
    return mmean(val)
end

# ------------------------------------------------------------- parseInputs ---
# MATLAB nargin(op) of a function.
function _spherefun_nargin(@nospecialize(op))
    op isa VecOp && return _spherefun_nargin(op.f)
    op isa Function || return -1
    ms = methods(op)
    counts = [m.nargs - 1 for m in ms if !m.isva]
    length(ms) == 1 && !first(ms).isva && return first(counts)
    (2 in counts) && return 2
    (3 in counts) && return 3
    (1 in counts) && return 1
    return isempty(counts) ? -1 : maximum(counts)
end

Base.@nospecializeinfer function _spherefun_parseInputs(@nospecialize(op), @nospecialize(varargin...))
    varargin = Any[varargin...]

    if op isa AbstractString     # SPHEREFUN( CHAR )
        op = _spherefun_str2op(op)
    end

    # If the operator has one argument, then throw an error
    if op isa Function
        nargs = _spherefun_nargin(op)
        if nargs <= 1
            cheb_error("CHEBFUN:SPHEREFUN:CONSTRUCTOR:toFewInputArgs",
                       "The function $(op) must accept 2 or 3 input arguments.")
        # If f is defined in terms of x,y,z; then convert it to
        # (longitude,latitude).
        elseif nargs == 3
            # Wrap op so it can be evaluated in spherical coordinates
            op3 = op
            if op3 isa VecOp
                op = VecOp((lam, th) -> spherefun_sphf2cartf(op3, lam, th, 0))
            else
                op = (lam, th) -> spherefun_sphf2cartf(op3, lam, th, 0)
            end
        end
    end

    # Get the domain: (Always first if given)
    # The only domain presently supported is [-pi pi 0 pi], which corresponds
    # to co-latitude in spherical coordinates.
    # If domain is empty take it to be co-latitude.
    dom = [-pi, pi, 0.0, pi]
    fixedRank = NaN
    fixedLength = false
    m = n = 0

    while !isempty(varargin) && _sa_isnumericarg(varargin[1])
        d = varargin[1]
        deleteat!(varargin, 1)

        if length(d) == 4                 # SPHEREFUN(OP, [A B C D])
            dom = Float64.(vec(collect(d)))
            if norm(dom .- [-pi, pi, 0, pi]) > 0
                cheb_error("CHEBFUN:SPHEREFUN:CONSTRUCTOR:domain",
                           "The only domain presently supported in spherefun is [-pi pi]x[0 pi] in " *
                           "intrinstic (spherical) coordinates, which corresponds to colatitude.")
            end
        elseif length(d) == 2             # SPHEREFUN(OP, [M N])
            # Interpret this as the user wants a degree (M,N)
            # spherefun
            fixedLength = true
            m = d[1]
            n = d[2]
        elseif length(d) == 1             # SPHEREFUN(OP, K)
            fixedRank = d isa Number ? d : d[1]
        else
            cheb_error("CHEBFUN:SPHEREFUN:CONSTRUCTOR:domain",
                       "A domain is rarely given for spherefun, " *
                       "but it needs to be given by four corner values" *
                       "in intrinstic coordinates.")
        end
    end

    if fixedLength  # Check that m and n are positive integers
        if (m <= 0) || (n <= 0) || (abs(mround(m) - m) > eps()) || (abs(mround(n) - n) > eps())
            cheb_error("CHEBFUN:SPHEREFUN:constructor:parseInputs:domain2",
                       "When constructing with fixed lengths, the values " *
                       "for the lengths must be positive integers.")
        end
        m = Int(m)
        n = Int(n)
    end

    if (fixedRank < 0) || (abs(mround(fixedRank) - fixedRank) > eps())
        cheb_error("CHEBFUN:SPHEREFUN:constructor:parseInputs:domain3",
                   "When constructing with a fixed rank, the value must " *
                   "be a positive integer.")
    end

    # Preferences structure given?
    isPref = findall(p -> p isa ChebfunPref, varargin)
    if !isempty(isPref)
        pref = copy(varargin[isPref[1]])
        deleteat!(varargin, isPref)
    else
        pref = chebfunpref()
    end

    isEpsGiven = findfirst(p -> _sa_streq(p, "eps"), varargin)
    if isEpsGiven !== nothing
        pseudoLevel = varargin[isEpsGiven+1]
        deleteat!(varargin, isEpsGiven:isEpsGiven+1)
    else
        pseudoLevel = 0
    end
    pref.cheb2Prefs.chebfun2eps = max(pref.cheb2Prefs.chebfun2eps, pseudoLevel)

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
    if !vectorize && !_chebfun2_isdouble(op) # another check
        vectorize, op = _spherefun_vectorCheck(op, dom, pref.chebfuneps)
    end

    isCoeffs = findall(p -> _sa_streq(p, "coeffs"), varargin)
    if !isempty(isCoeffs)
        deleteat!(varargin, isCoeffs)
        op = spherefun_coeffs2spherefun(op)
    end

    # Deal with SPHEREFUN(OP, [M N]) now that all the other things are set.
    if fixedLength
        x, y = _spherefun_getPoints(m, n, dom)
        xx, yy = _sa_meshgrid(x, y)
        # Handle the special case of the input being a spherefun.  We can't call
        # evaluate here because, we have to use feval(op,xx,yy).
        if op isa SphereFun
            op = feval(op, xx, yy)
        else
            op = _spherefun_evaluate(op, xx, yy, vectorize)
        end
    end

    return op, dom, pref, fixedRank, vectorize
end

# ------------------------------------------------------------- fixTheRank ----
# Fix the rank of a SPHEREFUN. Used for nonadaptive calls to the constructor.
function _spherefun_fixTheRank(g::SphereFun, fixedRank)
    if fixedRank < 0
        cheb_error("CHEBFUN:SPHEREFUN:constructor:fixTheRank:negative",
                   "Nonadaptive rank should be positive.")
    elseif fixedRank > 0
        fixedRank = Int(fixedRank)
        g = copy(g)
        if length(g.pivotValues) > fixedRank
            # Truncate things:
            g.cols = g.cols[:, 1:fixedRank]
            g.rows = g.rows[:, 1:fixedRank]
            g.pivotValues = g.pivotValues[1:fixedRank]
            g.idxPlus = g.idxPlus[g.idxPlus .<= fixedRank]
            g.idxMinus = g.idxMinus[g.idxMinus .<= fixedRank]
        elseif length(g.pivotValues) < fixedRank
            # Pad things with zero columns:
            zcols = chebfun(0, g.cols.domain, "trig")
            zrows = chebfun(0, g.rows.domain, "trig")
            for jj in length(g.pivotValues):fixedRank-1
                g.cols = horzcat(g.cols, zcols)
                g.rows = horzcat(g.rows, zrows)
                g.pivotValues = vcat(g.pivotValues, 0)
            end
        end
    elseif fixedRank == 0
        g = copy(g)
        g.cols = chebfun(0, g.cols.domain, "trig")
        g.rows = chebfun(0, g.rows.domain, "trig")
        g.pivotValues = Inf
        g.idxPlus = Int[]
        g.idxMinus = [1]
    end
    return g
end

# ------------------------------------------------------------- vectorCheck ---
# Check for cases: @(x,y) x*y, and @(x,y) x*y'.  Julia functions are
# evaluated pointwise, so only vectorised ops (VecOp) can fail this check.
function _spherefun_vectorCheck(@nospecialize(op), dom, pseudoLevel)
    vectorize = false
    if op isa SphereFun || !(op isa VecOp)
        return vectorize, op
    end

    # Evaluate at a 2-by-2 grid on the interior of the domain.
    xx, yy = _sa_meshgrid(dom[1:2] ./ 3 .+ (dom[2] - dom[1]) / 3,
                          dom[3:4] ./ 2 .+ (dom[4] - dom[3]) / 3)
    A = try
        op.f(xx, yy)
    catch
        _spherefun_throwVectorWarning()
        return true, op
    end
    if A isa Number || length(A) == 1
        op0 = op
        op = VecOp((x, y) -> op0.f(x, y) .+ 0 .* x .+ 0 .* y)
        A = op.f(xx, yy)
    end
    B = zeros(eltype(A) <: Complex ? ComplexF64 : Float64, 2, 2)
    for j in 1:2
        for k in 1:2
            B[j, k] = _sa_evalscalar(op, xx[j, k], yy[j, k])
        end
    end
    if size(A) != (2, 2) || any(abs.(A .- B) .> min(1000 * pseudoLevel, 1e-4))
        # Function handle probably needs vectorizing.
        # Give user a warning and then vectorize.
        _spherefun_throwVectorWarning()
        vectorize = true
    end
    return vectorize, op
end

_spherefun_throwVectorWarning() =
    cheb_warn("CHEBFUN:SPHEREFUN:constructor:vectorize",
              "Function did not correctly evaluate on an array.\n" *
              "Turning on the 'vectorize' flag. Did you intend this?\n" *
              "Use the 'vectorize' flag in the SPHEREFUN constructor\n" *
              "call to avoid this warning message.")

# ----------------------------------------------------------------- str2op ----
"""
    op = _spherefun_str2op(str)

Port of the subfunction STR2OP of the SPHEREFUN constructor: finds the
dependent variables in a string and returns an op that can be evaluated
(variables in alphabetical order, as MATLAB's symvar).
"""
function _spherefun_str2op(op::AbstractString)
    expr = _str2op_parse(op)
    vars = String[]
    _str2op_symvar!(vars, expr, false)
    depvar = sort(unique(vars))
    if length(depvar) > 3
        cheb_error("CHEBFUN:SPHEREFUN:constructor:str2op:depvars",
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
        v1 = Symbol(depvar[1])
        v2 = Symbol(depvar[2])
        v3 = Symbol(depvar[3])
        fn = Core.eval(_ChebfunStrOps, :(($v1, $v2, $v3) -> $expr))
        return (x, y, z) -> Base.invokelatest(fn, x, y, z)
    end
end
