# Port of @diskfun/diskfun.m and @diskfun/constructor.m (the DISKFUN
# constructor and its private helpers).

"""
    diskfun(f)                    f(x, y) in Cartesian coordinates
    diskfun(f, "polar")           f(theta, r) in polar coordinates
    diskfun(F)                    F a matrix of values on the Fourier-Chebyshev grid
    diskfun(f, k)                 rank k approximation
    diskfun(f, [m, n])            degree m in r, degree n in theta (rank adaptive)
    diskfun(C, "coeffs")          C a matrix of Chebyshev-Fourier coefficients
    diskfun(f, ..., "vectorize")
    diskfun(f, ..., "eps", tol)
    diskfun(f, ..., pref)

DISKFUN class for representing functions on the unit disk (port of the
MATLAB `diskfun` constructor).  The function should be smooth.

1. `diskfun(f)`, where `f` is a function of the Cartesian coordinates
   (x, y), e.g. `(x, y) -> x*y + cos(x)`.
2. `diskfun(f, "polar")`, where `f` is a function of the polar coordinates
   (theta, r), -pi <= theta <= pi, 0 <= r <= 1, e.g.
   `(theta, r) -> cos(r*sin(theta))`.
3. `diskfun(F)`, where `F` is a matrix of numbers: the values `F[i, j]` are
   used as function values at the tensor Fourier-Chebyshev points on the
   rectangle [-pi, pi] x [0, 1] (the number of columns must be even).

Julia functions are evaluated pointwise; a `VecOp` is evaluated on whole
matrices.  `diskfun(F, k)` returns a rank k approximation;
`diskfun(F, [m n])` uses a degree m Chebyshev approximation in the radial
direction and a degree n trigonometric approximation in the angular
direction (the rank is still determined adaptively, k <= min(m, n) + 1).

The DISKFUN software system is based on: H. Wilber, A. Townsend, and
G. Wright, Computing with functions in spherical and polar geometries II:
The disk, SIAM J. Sci. Comput., 39-4 (2017), C238-C262.
"""
function diskfun(@nospecialize(args...))
    # Return an empty DISKFUN:
    if isempty(args) || _diskfun_isemptyop(args[1])
        f = DiskFun()
        f.domain = [-pi, pi, 0, 1]
        return f
    end
    # Call the constructor, all the work is done here:
    return _diskfun_constructor(DiskFun(), args[1], args[2:end]...)
end

DiskFun(op::Union{Function,AbstractString}, args...) = diskfun(op, args...)

_diskfun_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
    (op isa AbstractString && isempty(op)) || (op isa SeparableApprox && isempty(op))

# Numeric data (MATLAB isa(op, 'double')).
_diskfun_isdouble(op) = op isa Number || op isa AbstractArray{<:Number}

# ------------------------------------------------------------- constructor ---
"""
    g = _diskfun_constructor(g, op, varargin...)

The main DISKFUN constructor (port of @diskfun/constructor.m).  A DISKFUN is
represented as a sum of rank 1 outer products of univariate functions in
`doubled-up' polar coordinates.  The algorithm comes in two phases:

PHASE 1: determine the numerical rank of the function by Gaussian
elimination with special 2x2 pivoting matrices on a tensor grid of sample
values, until the sample matrix is approximated.  This gives candidate pivot
locations and pivot elements.

PHASE 2: resolve the corresponding column and row slices by sampling along
the slices and performing GE (pivoting at 2x2 matrices) on the skeleton.
Sampling along each slice is increased until the Fourier/Chebyshev
coefficients of the slice fall below machine precision.

The algorithm is fully described in: A. Townsend, H. Wilber, and G. Wright,
Computing with function on spherical and polar geometries II: The disk,
SIAM J. Sci. Comput., 2017.
"""
function _diskfun_constructor(g::DiskFun, @nospecialize(op), @nospecialize(varargin...))
    # Parse the inputs:
    op, dom, pref, fixedRank, vectorize = _diskfun_parseInputs(op, varargin...)

    # Return op if construction is from coefficients which is handled in
    # parseInputs.
    if op isa DiskFun
        g = op
        # Fix the rank:
        g = _diskfun_fixTheRank(g, fixedRank)
        return g
    end

    # Preferences:
    tpref = techPref(ChebTech2)
    minSample = 4
    maxSample = tpref.maxLength
    cheb2Prefs = pref.cheb2Prefs
    doSampleTest = cheb2Prefs.sampleTest
    maxRank = cheb2Prefs.maxRank
    pseudoLevel = cheb2Prefs.chebfun2eps

    alpha = 100 # Default value for coupling parameter

    if op isa AbstractString     # DISKFUN( CHAR )
        op = _diskfun_str2op(op)
    end

    # Deal with constructions from numeric data:
    if _diskfun_isdouble(op)    # DISKFUN( DOUBLE )
        g = _diskfun_constructFromDouble(op, dom, alpha, pref)
        # Fix the rank:
        g = _diskfun_fixTheRank(g, fixedRank)
        return g
    end

    #
    # Construction is from a function handle.
    #
    # (A constant function op = @(lam,th) c is handled by the pointwise
    # evaluation of Julia functions; constant VecOps are expanded by
    # _sa_evalarrays.)

    factor = 8       # Ratio between size of matrix and no. pivots.
    isHappy = false  # If we are currently unresolved.
    failure = false  # Reached max discretization size without being happy.

    local pivotIndices, pivotArray, removePoles, vscale, tol, grid
    while !isHappy && !failure
        #
        # Setup Phase I: GE with block 2-by-2 pivoting to determine the
        # numerical rank and pivot locations.  Sampling is done on
        # Fourier-Chebyshev grid.

        grid = minSample
        happyRank = false            # Happy with phase one?
        strike = 1
        while !happyRank && !failure && strike < 3
            grid = 2 * grid

            # Sample function on a tensor product grid.
            x, y = _diskfun_getPoints(grid, grid)
            xx, yy = _sa_meshgrid(x, y)
            F = _diskfun_evaluate(op, xx, yy, vectorize)

            if !isreal(F)
                cheb_warn("DISKFUN:CONSTRUCTOR:COMPLEX",
                          "Only real-valued diskfuns are currently supported. The " *
                          "imaginary part is being set to zero now.")
                F = real(F)
            end
            F = real(F)

            tol, vscale = _diskfun_getTol(F, 2 * pi / grid, 1 / grid, dom, pseudoLevel)
            pref.chebfuneps = tol

            # Does the function blow up or evaluate to NaN?:
            if isinf(vscale)
                cheb_error("CHEBFUN:DISKFUN:constructor:inf",
                           "Function returned INF when evaluated")
            elseif any(isnan, F)
                cheb_error("CHEBFUN:DISKFUN:constructor:nan",
                           "Function returned NaN when evaluated")
            end

            # Do GE
            pivotIndices, pivotArray, removePoles, happyRank =
                _diskfun_PhaseOne(F, tol, alpha, factor)

            if grid > factor * (maxRank - 1)
                cheb_warn("DISKFUN:CONSTRUCTOR:MAXRANK", "Unresolved with maximum rank.")
                failure = true
            end

            # If the function is 0+noise then stop after three strikes.
            if mmaximum(abs.(pivotArray[1, :])) < 1e4 * tol
                strike = strike + 1
            end
        end

        # Do Phase 2: resolve along the column and row slices.
        cols, pivots, rows, pivotLocations, idxPlus, idxMinus, isHappy, failure =
            _diskfun_PhaseTwo(op, pivotIndices, pivotArray, grid, dom, vscale,
                              maxSample, removePoles, vectorize, pref)

        g = copy(g)
        g.cols = chebfun(cols, dom[3:4] .- [1, 0], pref)
        g.rows = chebfun(rows, dom[1:2], "trig", pref)
        if !all(!=(0), pivots)   # (MATLAB: all(pivots) == 0)
            pivots = Inf
        end
        g.pivotValues = pivots
        g.domain = dom
        g.idxPlus = idxPlus
        g.idxMinus = idxMinus
        g.nonZeroPoles = removePoles
        g.pivotLocations = _diskfun_adjustPivotLocations(pivotLocations, pivotArray)

        # Sample Test:
        if doSampleTest
            # Wrap the op with evaluate in case the 'vectorize' flag is on:
            op0 = op
            vec0 = vectorize
            sampleOP = VecOp((th, r) -> _diskfun_evaluate(op0, th, r, vec0))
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
    g = simplify(g, pseudoLevel)

    # Fix the rank, if in nonadaptive mode.
    g = _diskfun_fixTheRank(g, fixedRank)

    # Project onto BMC-II symmetry so the function is smooth on the disk.
    g = projectOntoBMCII(g)

    return g
end

# ------------------------------------------------------- constructFromDouble -
function _diskfun_constructFromDouble(op, dom, alpha, pref)
    g = diskfun()

    if !isreal(op)
        cheb_warn("DISKFUN:CONSTRUCTOR:COMPLEX",
                  "Only real-valued diskfuns are currently supported. The " *
                  "imaginary part is being set to zero now.")
        op = real(op)
    end

    # If single numerical value given
    if length(op) == 1
        c = real(op isa Number ? op : first(op))
        return _diskfun_constructor(g, (th, r) -> c + 0 * th, dom)
    end

    # Only do Phase I on the values.
    F = Matrix{Float64}(real(op isa AbstractVector ? reshape(op, :, 1) : op))
    n, m = size(F)

    if mod(m, 2) != 0
        cheb_error("DISKFUN:CONSTRUCTOR:VALUES",
                   "When constructing from values the number of columns must be even.")
    end

    # TODO: Add a way to loosen tolerances for this type of construction.
    tol = _diskfun_getTol(F, 2 * pi / m, pi / (n - 1), dom, pref.cheb2Prefs.chebfun2eps)[1]
    pref.chebfuneps = tol

    # Perform GE with complete pivoting
    pivotIndices, pivotArray, removePoles, _, cols, pivots, rows, idxPlus, idxMinus =
        _diskfun_PhaseOne(F, tol, alpha, 0; full = true)

    # (MATLAB calls getPoints(n, m) here, i.e. with the number of rows and
    # columns of F swapped; this only affects the stored pivot locations.)
    x, y = _diskfun_getPoints(n, m)
    pivotLocations = hcat(x[pivotIndices[:, 2]], y[pivotIndices[:, 1]])

    g.cols = chebfun(cols, dom[3:4] .- [1, 0], pref)
    g.rows = chebfun(rows, dom[1:2], "trig", pref)
    if !all(!=(0), pivots)   # (MATLAB: all(pivots) == 0)
        pivots = Inf
    end
    g.pivotValues = pivots
    g.domain = dom
    g.idxPlus = idxPlus
    g.idxMinus = idxMinus
    g.nonZeroPoles = removePoles
    g.pivotLocations = _diskfun_adjustPivotLocations(pivotLocations, pivotArray)
    g = projectOntoBMCII(g)
    return g
end

# ---------------------------------------------------------------- PhaseOne ---
# MATLAB A(:, k) = v for a matrix that grows when k exceeds its size.
function _diskfun_setcol(A::Matrix{Float64}, k::Int, v)
    if k > size(A, 2)
        A = hcat(A, zeros(size(A, 1), k - size(A, 2)))
    end
    A[:, k] = v
    return A
end
function _diskfun_setrow(A::Matrix{Float64}, k::Int, v)
    if k > size(A, 1)
        A = vcat(A, zeros(k - size(A, 1), size(A, 2)))
    end
    A[k, :] = v
    return A
end
function _diskfun_setel(a::Vector, k::Int, v)
    if k > length(a)
        a = vcat(a, zeros(eltype(a), k - length(a)))
    end
    a[k] = v
    return a
end

"""
    pivotIndices, pivotArray, removePoles, isHappy[, cols, pivots, rows, idxPlus, idxMinus] =
        _diskfun_PhaseOne(F, tol, alpha, factor; full = false)

Phase 1 of the DISKFUN constructor: find the rank and pivot locations by GE
with 2x2 pivoting on the even/pi-periodic (Fp) and odd/pi-antiperiodic (Fm)
parts of the sample matrix F.  With `full = true` (MATLAB nargout > 4) also
the doubled-up columns, pivots and rows.
"""
function _diskfun_PhaseOne(F::AbstractMatrix, tol, alpha, factor; full::Bool = false)
    # Setup
    m, n = size(F)
    minSize = min(m, n)
    width = minSize / factor
    pivotIndices = zeros(Int, 0, 2)
    pivotArray = zeros(0, 2)
    isHappy = false  # Assume we are not happy

    # Only information at the origin is given.
    if m == 1
        cols = F[:, 1:1]
        rows = ones(n, 1)
        idxPlus = [1]
        idxMinus = Int[]
        pivotArray = [1.0 0.0]
        pivotIndices = [1 1]
        removePoles = true
        pivots = [1.0]
        isHappy = true
        return full ? (pivotIndices, pivotArray, removePoles, isHappy, cols, pivots, rows,
                       idxPlus, idxMinus) : (pivotIndices, pivotArray, removePoles, isHappy)
    end

    h = div(n, 2)
    C = F[:, 1:h]       # (2,2) block of F.
    B = F[:, h+1:n]     # (1,2) Block of F.
    Fp = 0.5 .* (B .+ C)
    Fm = 0.5 .* (B .- C)

    #
    # Deal with the poles by removing them from Fp.
    #

    # Check if the poles are numerically constant and get the value.
    pole1 = _diskfun_checkPole(Fp[1, :], tol)[1]

    colsPlus = zeros(m - 1, 0)
    rowsPlus = zeros(0, h)
    kplus = 0
    idxPlus = Int[]
    colsMinus = zeros(m - 1, 0)
    rowsMinus = zeros(0, h)
    kminus = 0
    idxMinus = Int[]
    rankCount = 0    # keep track of the rank of the approximation.

    # If the the value at the pole (origin) is not zero, then we need to zero
    # it out before removing these entries from F.
    removePoles = false
    local rowVal, poleCol, rowPole, colPole
    if abs(pole1) > tol
        # Determine the column with maximum inf-norm
        rowVal, poleCol = _sa_maxabs(vec(mmaximum(abs.(Fp); dims = 1)))
        # Zero out the pole using the poleCol.
        rowPole = rowVal .* ones(1, h)
        colPole = Fp[:, poleCol]
        Fp = Fp .- colPole .* (rowPole ./ rowVal)
        # Do we need to keep track of the pivot locations?
        removePoles = true
        # Update the rank count
        rankCount = rankCount + 1
    end

    # Remove the row corresponding to the origin before determining the
    # rank. We do this because then F is an even BMC matrix, which is what the
    # code below requires.
    Fp = Fp[2:m, :]
    Fm = Fm[2:m, :]

    maxp, idxp = _sa_maxabs(vec(Fp))
    maxm, idxm = _sa_maxabs(vec(Fm))

    # Zero function
    if maxp == 0 && maxm == 0 && !removePoles
        # Pass back a zero matrix that is the same size as F.
        # This ensures that DISKFUN( zeros(5) ) has a 5x5 (zero) coefficient
        # matrix.
        cols = zeros(m, 1)
        rows = zeros(n, 1)
        idxPlus = [1]
        idxMinus = Int[]
        pivotArray = [0.0 0.0]
        pivotIndices = [1 1]
        pivots = [Inf]
        isHappy = true
        return full ? (pivotIndices, pivotArray, removePoles, isHappy, cols, pivots, rows,
                       idxPlus, idxMinus) : (pivotIndices, pivotArray, removePoles, isHappy)
    end

    while mmax(maxp, maxm) > tol && rankCount < width && rankCount < minSize
        # Find pivots:
        if maxp >= maxm
            idx = idxp
        else
            idx = idxm
        end
        j, k = _diskfun_myind2sub((m - 1, h), idx)

        # Use maximum of the Fp and Fm matrices for pivots
        evp = Fp[j, k]
        absevp = abs(evp)
        evm = Fm[j, k]
        absevm = abs(evm)
        pivotIndices = vcat(pivotIndices, [j k])

        # Smallest pivots is within an acceptable multiple of larger pivot so
        # do a rank 2 update.
        if max(absevp, absevm) <= alpha * min(absevp, absevm)
            kplus = kplus + 1
            colsPlus = _diskfun_setcol(colsPlus, kplus, Fp[:, k])
            rowsPlus = _diskfun_setrow(rowsPlus, kplus, Fp[j, :])
            Fp = Fp .- colsPlus[:, kplus] .* transpose(rowsPlus[kplus, :] .* (1 / evp))

            kminus = kminus + 1
            colsMinus = _diskfun_setcol(colsMinus, kminus, Fm[:, k])
            rowsMinus = _diskfun_setrow(rowsMinus, kminus, Fm[j, :])
            Fm = Fm .- colsMinus[:, kminus] .* transpose(rowsMinus[kminus, :] .* (1 / evm))

            rankCount = rankCount + 1
            if absevp >= absevm
                idxPlus = _diskfun_setel(idxPlus, kplus, rankCount)
                rankCount = rankCount + 1
                idxMinus = _diskfun_setel(idxMinus, kminus, rankCount)
            else
                idxMinus = _diskfun_setel(idxMinus, kminus, rankCount)
                rankCount = rankCount + 1
                idxPlus = _diskfun_setel(idxPlus, kplus, rankCount)
            end
            pivotArray = vcat(pivotArray, [evp evm])
            maxp, idxp = _sa_maxabs(vec(Fp))
            maxm, idxm = _sa_maxabs(vec(Fm))
        else
            # Positive pivot dominates
            if absevp > absevm
                kplus = kplus + 1
                rankCount = rankCount + 1

                colsPlus = _diskfun_setcol(colsPlus, kplus, Fp[:, k])
                rowsPlus = _diskfun_setrow(rowsPlus, kplus, Fp[j, :])
                Fp = Fp .- colsPlus[:, kplus] .* transpose(rowsPlus[kplus, :] .* (1 / evp))
                idxPlus = _diskfun_setel(idxPlus, kplus, rankCount)

                # Minus pivot is zero
                evm = 0.0
                maxp, idxp = _sa_maxabs(vec(Fp))

            # Negative pivot dominates
            else
                kminus = kminus + 1
                rankCount = rankCount + 1

                colsMinus = _diskfun_setcol(colsMinus, kminus, Fm[:, k])
                rowsMinus = _diskfun_setrow(rowsMinus, kminus, Fm[j, :])
                Fm = Fm .- colsMinus[:, kminus] .* transpose(rowsMinus[kminus, :] .* (1 / evm))
                idxMinus = _diskfun_setel(idxMinus, kminus, rankCount)

                # Plus pivot is zero
                evp = 0.0
                maxm, idxm = _sa_maxabs(vec(Fm))
            end
            pivotArray = vcat(pivotArray, [evp evm])
        end
    end

    if mmax(maxp, maxm) <= tol
        isHappy = true                               # We are happy
    end

    if rankCount >= width
        isHappy = false                              # We are not happy
    end

    # No sense in giving row and column values if they are not wanted.
    local cols, rows, pivots
    if full
        # Combine the types of pivots and set-up indices to track them
        cols = zeros(2 * m - 1, rankCount)
        rows = zeros(n, rankCount)
        pivots = zeros(rankCount)
        if kplus != 0
            cols[m+1:2*m-1, idxPlus] = colsPlus
            cols[1:m-1, idxPlus] = reverse(colsPlus, dims = 1)
            rows[:, idxPlus] = transpose(hcat(rowsPlus, rowsPlus))
            pivotPlus = pivotArray[pivotArray[:, 1] .!= 0, 1]
            pivots[idxPlus] = pivotPlus
        end

        if kminus != 0
            cols[m+1:2*m-1, idxMinus] = colsMinus
            cols[1:m-1, idxMinus] = -reverse(colsMinus, dims = 1)
            rows[:, idxMinus] = transpose(hcat(-rowsMinus, rowsMinus))
            pivotMinus = pivotArray[pivotArray[:, 2] .!= 0, 2]
            pivots[idxMinus] = pivotMinus
        end

        if removePoles
            cols[:, 1] = vcat(reverse(colPole), colPole[2:m])
            rows[:, 1] = hcat(rowPole, rowPole)
            pivots[1] = rowVal
        end
    end

    # Adjust the pivot locations so that they now correspond to F having the
    # pole.
    if !isempty(pivotIndices)
        pivotIndices[:, 1] = pivotIndices[:, 1] .+ 1
    end

    # Put the pole/origin at the beginning of the pivot locations array and also
    # include the pivot matrix.
    if removePoles
        pivotIndices = vcat([1 poleCol], pivotIndices)
        pivotArray = vcat([rowVal 0.0], pivotArray)
        idxPlus = vcat(1, idxPlus)
    end

    return full ? (pivotIndices, pivotArray, removePoles, isHappy, cols, pivots, rows,
                   idxPlus, idxMinus) : (pivotIndices, pivotArray, removePoles, isHappy)
end

# ---------------------------------------------------------------- PhaseTwo ---
function _diskfun_PhaseTwo(h, pivotIndices, pivotArray, n, dom, vscale, maxSample,
                           removePoles, vectorize, pref)
    happy_columns = false   # Not happy, until proven otherwise.
    happy_rows = false
    m = n

    # Set up the structs for the column and row trigtechs.
    colData = MStruct(hscale = norm(dom[3:4], Inf), vscale = vscale)
    rowData = MStruct(hscale = norm(dom[1:2], Inf), vscale = vscale)

    x, y = _diskfun_getPoints(m, n)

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

    # Phase 2: Calculate decomposition on disk.
    failure = false
    while !(happy_columns && happy_rows) && !failure
        x, y = _diskfun_getPoints(m, n)
        xx, yy = _sa_meshgrid(col_pivots, y)
        newCols = real(_diskfun_evaluate(h, xx .+ pi, yy, vectorize))
        temp = real(_diskfun_evaluate(h, xx, yy, vectorize))
        newColsPlus = 0.5 .* (newCols .+ temp)
        newColsMinus = 0.5 .* (newCols .- temp)

        xx, yy = _sa_meshgrid(x, row_pivots)
        newRows = real(_diskfun_evaluate(h, xx, yy, vectorize))

        newRowsPlus = 0.5 .* (newRows[:, 1:n] .+ newRows[:, n+1:2*n])
        newRowsMinus = 0.5 .* (.-newRows[:, 1:n] .+ newRows[:, n+1:2*n])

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
            if evp != 0 && evm != 0
                colPlus = newColsPlus[:, ii]
                rowPlus = newRowsPlus[ii, :]

                colMinus = newColsMinus[:, ii]
                rowMinus = newRowsMinus[ii, :]

                # Store the columns and rows
                colsPlus = _diskfun_setcol(colsPlus, plusCount, colPlus)
                rowsPlus = _diskfun_setrow(rowsPlus, plusCount, rowPlus)
                pivotPlus = _diskfun_setel(pivotPlus, plusCount, evp)

                colsMinus = _diskfun_setcol(colsMinus, minusCount, colMinus)
                rowsMinus = _diskfun_setrow(rowsMinus, minusCount, rowMinus)
                pivotMinus = _diskfun_setel(pivotMinus, minusCount, evm)

                newColsPlus = newColsPlus .- colPlus .* transpose(rowPlus[id_cols] .* (1 / evp))
                newRowsPlus = newRowsPlus .- ((1 / evp) .* colPlus[id_rows]) .* transpose(rowPlus)
                newColsMinus = newColsMinus .- colMinus .* transpose(rowMinus[id_cols] .* (1 / evm))
                newRowsMinus = newRowsMinus .- ((1 / evm) .* colMinus[id_rows]) .* transpose(rowMinus)

                if abs(evp) >= abs(evm)
                    idxPlus = _diskfun_setel(idxPlus, plusCount, pivotCount)
                    idxMinus = _diskfun_setel(idxMinus, minusCount, pivotCount + 1)
                    pivots = _diskfun_setel(pivots, pivotCount, evp)
                    pivots = _diskfun_setel(pivots, pivotCount + 1, evm)
                else
                    idxMinus = _diskfun_setel(idxMinus, minusCount, pivotCount)
                    idxPlus = _diskfun_setel(idxPlus, plusCount, pivotCount + 1)
                    pivots = _diskfun_setel(pivots, pivotCount, evm)
                    pivots = _diskfun_setel(pivots, pivotCount + 1, evp)
                end
                plusCount = plusCount + 1
                minusCount = minusCount + 1
                pivotCount = pivotCount + 2
            else
                if evp != 0
                    colPlus = newColsPlus[:, ii]
                    rowPlus = newRowsPlus[ii, :]

                    # Store the columns and rows
                    colsPlus = _diskfun_setcol(colsPlus, plusCount, colPlus)
                    rowsPlus = _diskfun_setrow(rowsPlus, plusCount, rowPlus)
                    pivotPlus = _diskfun_setel(pivotPlus, plusCount, evp)
                    idxPlus = _diskfun_setel(idxPlus, plusCount, pivotCount)
                    pivots = _diskfun_setel(pivots, pivotCount, evp)

                    plusCount = plusCount + 1
                    pivotCount = pivotCount + 1

                    newColsPlus = newColsPlus .- colPlus .* transpose(rowPlus[id_cols] .* (1 / evp))
                    newRowsPlus = newRowsPlus .- ((1 / evp) .* colPlus[id_rows]) .* transpose(rowPlus)
                else
                    colMinus = newColsMinus[:, ii]
                    rowMinus = newRowsMinus[ii, :]

                    # Store the columns and rows
                    colsMinus = _diskfun_setcol(colsMinus, minusCount, colMinus)
                    rowsMinus = _diskfun_setrow(rowsMinus, minusCount, rowMinus)
                    pivotMinus = _diskfun_setel(pivotMinus, minusCount, evm)
                    idxMinus = _diskfun_setel(idxMinus, minusCount, pivotCount)
                    pivots = _diskfun_setel(pivots, pivotCount, evm)

                    minusCount = minusCount + 1
                    pivotCount = pivotCount + 1

                    newColsMinus = newColsMinus .- colMinus .* transpose(rowMinus[id_cols] .* (1 / evm))
                    newRowsMinus = newRowsMinus .- ((1 / evm) .* colMinus[id_rows]) .* transpose(rowMinus)
                end
            end
        end

        if removePoles
            if size(colsPlus, 2) >= 2
                colsPlus[1, 2:end] .= 0
            end
        elseif !isempty(colsPlus)
            colsPlus[1, :] .= 0
        end

        if !isempty(colsMinus)
            colsMinus[1, :] .= 0
        end

        #
        # Happiness check for columns:
        #

        # Double up the columns.
        temp1 = msum(hcat(colsPlus, colsMinus), 2)
        temp2 = msum(hcat(colsPlus, -colsMinus), 2)

        colValues = vcat(reverse(temp2), temp1[2:end])
        colData.hscale = norm(dom[3:4], Inf)
        colData.vscale = vscale
        colChebtech1 = make(ChebTech2, colValues, colData)
        happy_columns = happinessCheck(colChebtech1, nothing, colValues, colData, pref)[1]

        #
        # Happiness check for rows:
        #

        # Double up the rows.
        temp1 = msum(vcat(rowsPlus, rowsMinus), 1)
        temp2 = msum(vcat(rowsPlus, -rowsMinus), 1)

        rowValues = vec(hcat(temp1, temp2))
        rowData.hscale = norm(dom[1:2], Inf)
        rowData.vscale = vscale
        rowTrigtech = make(TrigTech, rowValues, rowData)
        happy_rows = happinessCheck(rowTrigtech, nothing, rowValues, rowData, pref)[1]

        # Adaptive:
        if !happy_columns
            m = 2 * m
            ii = collect(1:2:m+1)
            id_rows = ii[id_rows]
        end

        if !happy_rows
            n = 2 * n
            id_cols = 2 .* id_cols .- 1
        end

        if max(m, n) >= maxSample
            cheb_warn("DISKFUN:constructor:notResolved",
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
    cols = zeros(2 * size(colsPlus, 1) - 1, totalPivots)
    cols = _diskfun_assigncols(cols, idxPlus, vcat(reverse(colsPlus, dims = 1), colsPlus[2:end, :]))
    cols = _diskfun_assigncols(cols, idxMinus, vcat(-reverse(colsMinus, dims = 1), colsMinus[2:end, :]))

    rows = zeros(2 * size(rowsPlus, 2), totalPivots)
    rows = _diskfun_assigncols(rows, idxPlus, transpose(hcat(rowsPlus, rowsPlus)))
    rows = _diskfun_assigncols(rows, idxMinus, transpose(hcat(-rowsMinus, rowsMinus)))

    pivotLocations = hcat(col_pivots, row_pivots)

    isHappy = happy_rows & happy_columns

    return cols, pivots, rows, pivotLocations, idxPlus, idxMinus, isHappy, failure
end

# MATLAB A(:, idx) = B (A grows if max(idx) exceeds its number of columns).
function _diskfun_assigncols(A::Matrix{Float64}, idx, B)
    isempty(idx) && return A
    mx = maximum(idx)
    if mx > size(A, 2)
        A = hcat(A, zeros(size(A, 1), mx - size(A, 2)))
    end
    A[:, idx] = B
    return A
end

# ---------------------------------------------------------------- evaluate ---
"""
    vals = _diskfun_evaluate(h, xx, yy, vectorize)

Evaluate h on an m-by-n tensor product grid.  With `vectorize` the op is
evaluated at the points (xx[1, kk], yy[jj, 1]) one by one; otherwise
`feval(h, xx, yy)` (Julia functions are evaluated pointwise, `VecOp`s on the
whole matrices).
"""
function _diskfun_evaluate(@nospecialize(h), xx, yy, vectorize)
    # Evaluate h on the non-doubled up grid
    if vectorize
        vals = Matrix{Any}(undef, size(yy, 1), size(xx, 2))
        for jj in 1:size(yy, 1)
            for kk in 1:size(xx, 2)
                vals[jj, kk] = _sa_evalscalar(h, xx[1, kk], yy[jj, 1])
            end
        end
        return _sa_tonummat(vals)
    end
    return _sa_evalarrays(h, xx, yy)
end

# --------------------------------------------------------------- getPoints ---
"""
    x, y = _diskfun_getPoints(m, n)

The Fourier-Chebyshev sample points: `x` = 2n trigpts on [-pi, pi], `y` the
m + 1 Chebyshev points of the doubled-up grid (2m + 1 points on [-1, 1])
that lie in [0, 1], including the pole r = 0.
"""
function _diskfun_getPoints(m, n)
    x = trigpts(2 * n, [-pi, pi])
    y = chebpts(2 * m + 1, [-1, 1])  # Doubled

    # Need to include the pole (r=0).
    # Orientation: currently gives [0, 1] with 0 at start.
    y = y[div(2 * m, 2)+1:end]
    return x, y
end

# Alex's version of ind2sub (MATLAB-style column-major).
function _diskfun_myind2sub(siz, ndx)
    vi = rem(ndx - 1, siz[1]) + 1
    col = div(ndx - vi, siz[1]) + 1
    row = (vi - 1) + 1
    return row, col
end

# ------------------------------------------------------------------ getTol ---
"""
    tol, vscale = _diskfun_getTol(F, hx, hy, dom, pseudoLevel)

Calculate a tolerance for the DISKFUN constructor.  This is the 2D analogue
of the tolerance employed in the trigtech constructors.  It is based on a
finite difference approximation to the gradient, the size of the
approximation domain, the internal working tolerance, and an arbitrary (2/3)
exponent.
"""
function _diskfun_getTol(F, hx, hy, dom, pseudoLevel)
    m, n = size(F)
    grid = max(m, n)

    # Remove some edge values so that df_dx and df_dy have the same size.
    dfdx = diff(F[1:m-1, :], dims = 2) ./ hx   # xx diffs column-wise.
    dfdy = diff(F[:, 1:n-1], dims = 1) ./ hy   # yy diffs row-wise.

    # An approximation for the norm of the gradient over the whole domain.
    Jac_norm = _sa_jacnorm(dfdx, dfdy)
    vscale = mmaximum(abs.(vec(F)))
    tol = mpower(float(grid), 2 / 3) * mmaximum(abs.(vec(dom))) * mmax(Jac_norm, vscale) * pseudoLevel
    return tol, vscale
end

# ------------------------------------------------------ adjustPivotLocations -
# We will store the pivotLocations for both the plus and minus pieces, which
# could result in duplicate values being stored.  This happens whenever a
# rank-2 deflation step occurs. Really only one set of pivotLocations need to
# be stored in this case, but we will double up the information as it makes
# the combine and partition methods much easier to write. If this is changed
# then look the combine and partition methods need to also be changed.
function _diskfun_adjustPivotLocations(pivLoc, pivArray)
    pivLocNew = zeros(count(!=(0), pivArray), 2)
    count_ = 1
    for j in 1:size(pivLoc, 1)
        if pivArray[j, 1] != 0 && pivArray[j, 2] != 0
            pivLocNew = _diskfun_setrow(pivLocNew, count_, pivLoc[j, :])
            pivLocNew = _diskfun_setrow(pivLocNew, count_ + 1, pivLoc[j, :])
            count_ = count_ + 2
        else
            pivLocNew = _diskfun_setrow(pivLocNew, count_, pivLoc[j, :])
            count_ = count_ + 1
        end
    end
    return pivLocNew
end

# --------------------------------------------------------------- checkPole ---
# Check that the values at the pole are constant.
function _diskfun_checkPole(val, tol)
    # Take the mean of the values that are at the pole.
    pole = mmean(vec(val))

    # Compute their standard deviation
    stddev = length(val) > 1 ? std(vec(val)) : 0.0

    # If the standard deviation does not exceed the 1e8*tolerance then the pole
    # is "constant".
    constVal = (stddev <= 1e8 * tol) || (stddev < eps())
    return pole, constVal
end

# ------------------------------------------------------------- parseInputs ---
function _diskfun_parseInputs(@nospecialize(op), @nospecialize(varargin...))
    varargin = Any[varargin...]

    if op isa AbstractString     # DISKFUN( CHAR )
        op = _diskfun_str2op(op)
    end

    # If the operator has one argument, then throw an error
    if op isa Function
        # If the operator has one argument, then throw an error
        if _sa_nargin1(op)
            cheb_error("CHEBFUN:DISKFUN:CONSTRUCTOR:toFewInputArgs",
                       "The function $(op) must accept 2 input arguments.")
        end

        # Check for polar coords
        ispolar = any(p -> p isa AbstractString && p == "polar", varargin)
        if !ispolar
            op = _diskfun_wrappolar(op)   # wrap for polar eval
        end
    end

    # Get the domain: (Always first if given)
    # The only domain presently supported is [-pi pi 0 1].
    dom = [-pi, pi, 0.0, 1.0]
    fixedRank = NaN
    fixedLength = false
    m = n = 0

    while !isempty(varargin) && _sa_isnumericarg(varargin[1])
        d = varargin[1]
        deleteat!(varargin, 1)

        if length(d) == 4                    # DISKFUN(OP, [A B C D])
            dom = Float64.(vec(collect(d)))
            if norm(dom .- [-pi, pi, 0, 1]) > 0
                cheb_error("CHEBFUN:DISKFUN:CONSTRUCTOR:domain",
                           "The only domain presently supported in diskfun is [-pi pi]x[0 1] in " *
                           "polar coordinates.")
            end
        elseif length(d) == 2                # DISKFUN(OP, [M N])
            # Interpret this as the user wants a degree (M,N)
            # diskfun
            fixedLength = true
            m = d[1]
            n = d[2]
        elseif length(d) == 1                # DISKFUN(OP, K)
            fixedRank = d isa Number ? d : d[1]
        else
            cheb_error("CHEBFUN:DISKFUN:CONSTRUCTOR:domain",
                       "A domain is rarely given for diskfun, " *
                       "but it needs to be given by four corner values" *
                       "in polar coordinates.")
        end
    end

    if fixedLength  # Check that m and n are positive integers
        if (m <= 0) || (n <= 0) || (abs(mround(m) - m) > eps()) || (abs(mround(n) - n) > eps())
            cheb_error("CHEBFUN:DISKFUN:constructor:parseInputs:domain2",
                       "When constructing with fixed lengths, the values " *
                       "for the lengths must be positive integers.")
        end
        m = Int(m)
        n = Int(n)
    end

    if (fixedRank < 0) || (abs(mround(fixedRank) - fixedRank) > eps())
        cheb_error("CHEBFUN:DISKFUN:constructor:parseInputs:domain3",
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
    if !vectorize && !_diskfun_isdouble(op) # another check
        vectorize, op = _diskfun_vectorCheck(op, dom, pref.chebfuneps)
    end

    isCoeffs = findall(p -> _sa_streq(p, "coeffs"), varargin)
    if !isempty(isCoeffs)
        deleteat!(varargin, isCoeffs)
        op = diskfun_coeffs2diskfun(op)
    end

    # Deal with DISKFUN(OP, [M N]) now that all the other things are set.
    if fixedLength
        # m is interpreted to mean the degree of the polynomial in r over the
        # entire domain [-1,1] hence we get ceil(m/2) values in y over [0,1].
        x, y = _diskfun_getPoints(ceil(Int, m / 2), n)
        xx, yy = _sa_meshgrid(x, y)
        # Handle the special case of the input being a DISKFUN.  We can't call
        # evaluate here because, we have to use feval(op,xx,yy).
        if op isa DiskFun
            op = feval(op, xx, yy)
        else
            op = _diskfun_evaluate(op, xx, yy, vectorize)
        end
    end

    return op, dom, pref, fixedRank, vectorize
end

# op(th, r) = f(r cos(th), r sin(th)) (MATLAB @(th, r) diskfun.pol2cartf(op, th, r)).
function _diskfun_wrappolar(@nospecialize(op))
    op0 = op
    if op0 isa VecOp
        return VecOp((th, r) -> op0.f(r .* cos.(th), r .* sin.(th)))
    end
    return (th, r) -> op0(r * cos(th), r * sin(th))
end

# ------------------------------------------------------------- fixTheRank ----
# Fix the rank of a DISKFUN. Used for nonadaptive calls to the constructor.
function _diskfun_fixTheRank(g, fixedRank)
    if fixedRank < 0
        cheb_error("CHEBFUN:DISKFUN:constructor:fixTheRank:negative",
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
            zcols = chebfun(0, g.cols.domain)
            zrows = chebfun(0, g.rows.domain, "trig")
            for jj in length(g.pivotValues):fixedRank-1
                g.cols = horzcat(g.cols, zcols)
                g.rows = horzcat(g.rows, zrows)
                g.pivotValues = vcat(g.pivotValues, 0)
            end
        end
    elseif fixedRank == 0
        g = copy(g)
        g.cols = chebfun(0, g.cols.domain)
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
function _diskfun_vectorCheck(@nospecialize(op), dom, pseudoLevel)
    vectorize = false
    if op isa DiskFun || !(op isa VecOp)
        return vectorize, op
    end

    # Evaluate at a 2-by-2 grid on the interior of the domain.
    xx, yy = _sa_meshgrid(dom[1:2] ./ 3 .+ (dom[2] - dom[1]) / 3,
                          dom[3:4] ./ 2 .+ (dom[4] - dom[3]) / 3)
    A = try
        op.f(xx, yy)
    catch
        _diskfun_throwVectorWarning()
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
            B[j, k] = _sa_evalscalar(op, xx[j, k], yy[j, k])
        end
    end
    if size(A) != (2, 2) || any(abs.(A .- B) .> min(1000 * pseudoLevel, 1e-4))
        # Function handle probably needs vectorizing.
        # Give user a warning and then vectorize.
        _diskfun_throwVectorWarning()
        vectorize = true
    end
    return vectorize, op
end

_diskfun_throwVectorWarning() =
    cheb_warn("CHEBFUN:DISKFUN:constructor:vectorize",
              "Function did not correctly evaluate on an array.\n" *
              "Turning on the 'vectorize' flag. Did you intend this?\n" *
              "Use the 'vectorize' flag in the DISKFUN constructor\n" *
              "call to avoid this warning message.")

# ----------------------------------------------------------------- str2op ----
"""
    op = _diskfun_str2op(str)

Port of the subfunction STR2OP of the DISKFUN constructor: finds the
dependent variables in a string and returns an op that can be evaluated
(variables in alphabetical order).
"""
function _diskfun_str2op(op::AbstractString)
    expr = _str2op_parse(op)
    vars = String[]
    _str2op_symvar!(vars, expr, false)
    depvar = sort(unique(vars))
    if length(depvar) > 2
        cheb_error("CHEBFUN:DISKFUN:constructor:str2op:depvars",
                   "Too many dependent variables in string input.")
    elseif length(depvar) == 1
        # Treat as a complex variable (MATLAB then rejects the handle because
        # it has one input argument):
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
