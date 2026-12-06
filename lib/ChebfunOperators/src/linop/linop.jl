# Port of @linop: a CHEBMATRIX plus side constraints (boundary conditions,
# continuity conditions).  Methods common with @chebmatrix are defined on
# AbstractChebMatrix in chebmatrix.jl.

"""
    linop(M)
    linop()

Port of the LINOP constructor: convert the CHEBMATRIX (or block, CHEBFUN,
scalar, cell array) `M` to a LINOP with no constraints.  Use `addbc` /
`addConstraint` to attach boundary and side conditions.

Example:
    d = [-2, 2]
    I = operatorBlock_eye(d); D = operatorBlock_diff(d)
    x = chebfun(x -> x, d)
    M = operatorBlock_mult(x.^2)
    S = functionalBlock_sum(d); E = functionalBlock_eval(d)
    A = linop([I+D abs(x) M; S 0 E(2); I x.^2 D])
    z = functionalBlock_zero(d)
    A = addbc(A, [E(-2) 0 z], 0)
    A = addbc(A, [E(2)*D 0 E(2)], 0)
    u = A \\ [x; 1; 0*x]
"""
function linop(M = 0)
    blocks, dom = _chebmatrix_init(M)
    return LinOp(blocks, dom, LinopConstraint(), LinopConstraint(), Float64[])
end

Base.copy(L::LinOp) = LinOp(copy(L.blocks), copy(L.domain), L.constraint, L.continuity,
                            copy(L.hasGivenJumpsAt))

"""Port of linop/addGivenJumpAt: record that a jump is given at `location`."""
function addGivenJumpAt(L::LinOp, location)
    L = copy(L)
    L.hasGivenJumpsAt = munique([L.hasGivenJumpsAt; vec(collect(location))])
    return L
end

# ------------------------------------------------------------ static methods --
"""
    Z, I, D, C, M = linop_primitiveOperators([domain])

Port of `linop.primitiveOperators`: the zero operator `Z`, the identity `I`,
differentiation `D`, indefinite integration `C` and `M(f)` = the operator of
pointwise multiplication by `f`, on `domain` (default [-1, 1]).  (The
outputs are operator blocks, not linops.)
"""
function linop_primitiveOperators(domain = [-1.0, 1.0])
    Z = operatorBlock_zeros(domain)
    I = operatorBlock_eye(domain)
    D = operatorBlock_diff(domain, 1)
    C = operatorBlock_cumsum(domain, 1)
    M = f -> operatorBlock_mult(f)
    return Z, I, D, C, M
end

"""
    z, E, S, d = linop_primitiveFunctionals([domain])

Port of `linop.primitiveFunctionals`: the zero functional `z`, the
evaluation functional generator `E` (`E(x)`, `E(x, dir)`), definite
integration `S` and `d(f)` = the inner product with `f`, on `domain`
(default [-1, 1]).
"""
function linop_primitiveFunctionals(domain = [-1.0, 1.0])
    zr = functionalBlock_zero(domain)
    ev = functionalBlock_eval(domain)
    su = functionalBlock_sum(domain)
    dt = f -> functionalBlock_inner(f)
    return zr, ev, su, dt
end

# ------------------------------------------------------------- constraints --
"""
    L = addbc(L, FUN, VAL)
    L = addbc(L, "periodic")

Port of linop/addbc (synonym for `addConstraint`).
"""
addbc(L::LinOp, varargin...) = addConstraint(L, varargin...)

"""
    L = addConstraint(L, FUN, VAL)
    L = addConstraint(L, "periodic")

Port of linop/addConstraint: add the constraint `FUN*u = VAL` (`FUN` a
functional block or a row CHEBMATRIX of functional blocks / scalars; `VAL`
defaults to 0).  With "periodic", replace all side conditions with
continuity conditions that ensure periodicity.
"""
function addConstraint(L::LinOp, varargin...)
    L = copy(L)
    if length(varargin) >= 1 && (varargin[1] isa AbstractString || varargin[1] isa Symbol) &&
       String(varargin[1]) == "periodic"
        if !isempty(L.constraint)
            cheb_warn("CHEBFUN:LINOP:addConstraint:overwrite",
                      "Clearing existing constraints to replace with periodicity.")
        end
        L = deriveContinuity(L, L.domain, true)  # modifies continuity property
        # We're going to move the periodic continuity to the constraints, so
        # that we're not fooled into thinking that the interior breakpoints
        # have been done.
        L.constraint = L.continuity
        L.continuity = linopConstraint()
    else
        # Append the input constraint to the LINOPCONSTRAINT currently stored
        # in the input linop.
        L.constraint = append(L.constraint, varargin...)
    end
    return L
end
addConstraint(A::ChebMatrix, varargin...) = addConstraint(linop(A), varargin...)

"""
    L = addContinuity(L, FUN, VAL)

Port of linop/addContinuity: append to the continuity conditions of `L` (so
that automatically derived continuity conditions are not applied).
"""
function addContinuity(L::LinOp, varargin...)
    L = copy(L)
    # Append the input constraint to the LINOPCONSTRAINT currently stored in
    # the input linop.
    L.continuity = append(L.continuity, varargin...)
    # We may have to update the domain, if a new breakpoint was introduced.
    n1 = length(L.domain)
    F = L.continuity.functional
    n2 = length(F.domain)
    if n1 != n2
        L.domain = domain_merge(L.domain, F.domain)
    end
    return L
end

"""
    L = deriveContinuity(L[, dom[, makePeriodic]])

Port of linop/deriveContinuity: deduce the continuity conditions for each
variable at every breakpoint of the domain (merged with `dom`), from the
differential orders of the variables; the results are appended to
`L.continuity`.  Breakpoints in `L.hasGivenJumpsAt` are skipped.  With
`makePeriodic = true`, conditions of periodicity at the endpoints are
created instead.
"""
function deriveContinuity(L::LinOp, dom = nothing, makePeriodic = false)
    nargs = dom === nothing ? 1 : 2
    L = copy(L)
    dom = domain_merge(dom === nothing ? Float64[] : Float64.(vec(collect(dom))), L.domain)
    diffOrd = getDiffOrder(L)                     # order of each block
    diffOrd = vec(maximum(diffOrd, dims = 1))     # max order per variable
    cont = L.continuity                           # append, don't overwrite

    if nargs < 2 || !makePeriodic
        # Use the interior breakpoints for continuity.
        left = dom[2:end-1]
        # Remove any where jumps were given explicitly.
        left = setdiff(left, L.hasGivenJumpsAt)
        # Points are the same from both directions.
        right = left
    else
        # Create periodic conditions, using only endpoints.
        left = [dom[end]]
        right = [dom[1]]
    end

    if !isempty(diffOrd) && maximum(diffOrd) > 0 && !isempty(left)
        # These give all possible continuity statements up to the maximum
        # order.
        C = _deriveContinuity_domainContinuity(dom, maximum(diffOrd) - 1, left, right)
        # Each function variable gets a zero functional block; each scalar
        # variable gets a scalar zero.
        z = functionalBlock_zero(dom)
        Z = Any[]
        for var in eachindex(diffOrd)
            if diffOrd[var] == 0     # scalar variable
                push!(Z, 0)
            else                     # function variable
                push!(Z, z)
            end
        end
        for var in eachindex(diffOrd)
            # Skip if this is a scalar variable; it plays no role in
            # continuity.
            if diffOrd[var] == 0
                continue
            end
            B = copy(Z)
            for m in 0:diffOrd[var]-1      # up to this variable's diff. order
                for k in eachindex(left)   # for each point
                    B[var] = C[m+1, k]     # right/left difference in mth deriv.
                    cont = append(cont, _chebmatrix_horzcat(B...), 0)
                end
            end
        end
    end
    L.continuity = cont
    return L
end

# Expressions of continuity at the breakpoints: C[m, k] is the (m-1)th-order
# derivative jump at breakpoint k.
function _deriveContinuity_domainContinuity(dom, maxorder, left, right)
    numIntervals = length(left)
    C = Matrix{Any}(undef, maxorder + 1, numIntervals)
    # Construct all evaluation difference functionals:
    for k in 1:numIntervals
        C[1, k] = minus(functionalBlock_feval(left[k], dom, -1),
                        functionalBlock_feval(right[k], dom, +1))
    end
    # Now multiply the top row of C by increasingly high differentation
    # operators:
    for m in 1:maxorder
        Dm = operatorBlock_diff(dom, m)
        for k in 1:numIntervals
            C[m+1, k] = mtimes(C[1, k], Dm)
        end
    end
    return C
end

"""
    projOrder, d, dRow, dVar = getProjOrder(L)

Port of linop/getProjOrder: the order by which each column (variable) of the
system should be down-projected (`max(dVar, 0)`, `dVar` the maximal
differential order per variable).
"""
function getProjOrder(L::LinOp)
    d = getDiffOrder(L)
    dRow = maximum(d, dims = 2)
    dVar = maximum(d, dims = 1)
    projOrder = max.(dVar, 0)
    return projOrder, d, dRow, dVar
end

# ------------------------------------------------------------------ arith --
"""Port of linop/mpower: `linop(A^pow)` (boundary conditions are dropped)."""
mpower(A::LinOp, pow::Number) = linop(invoke(mpower, Tuple{AbstractChebMatrix,Number}, A, pow))
Base.:^(A::LinOp, pow::Integer) = mpower(A, pow)
Base.:^(A::LinOp, pow::Number) = mpower(A, pow)

"""
    L(n)

The deprecated realization syntax of linop/subsref: `L(n)` is `feval(L, n)`;
`L(i, j)` is the CHEBMATRIX slice.
"""
function (A::LinOp)(i...)
    if length(i) == 1 && i[1] isa Number
        return feval(A, i[1])
    end
    return subsref(A, "()", i...)
end

"""
    M = feval(L, n[, flag])

Port of linop/feval (deprecated, for backward compatibility; use `matrix`):
the `n`-point CHEBCOLLOC2 realization of the single-variable LINOP `L`.
`flag` is "bc" (default: constraint rows prepended), "nobc" (no
constraints) or "oldschool" (row replacement).  With a CHEBFUN `n`, `L*n`.
"""
function feval(L::LinOp, n, flag = "bc")
    cheb_warn("CHEBFUN:LINOP:feval:deprecated",
              "This function is provided only for limited backward compatibility. Use MATRIX instead.")
    warning_off("CHEBFUN:LINOP:feval:deprecated")
    if prod(size(L)) > 1
        cheb_error("CHEBFUN:LINOP:feval:multivariable",
                   "This syntax is not available for multivariable systems.")
    end
    discType = chebcolloc2
    if n isa ChebFun
        return mtimes(L, n)   # application to a function
    end
    disc = discType(L)
    disc.dimension = _linop_dimvec(n)
    if flag == "oldschool"
        disc.dimAdjust = 0
    end
    PA, ignored, B, A = matrix(disc; nargout = 4)
    if flag == "nobc"
        return A
    elseif flag == "bc"
        return _mvcat(B, PA)
    else  # oldschool
        k = size(B, 1)         # number of rows to drop
        k2 = cld(k, 2)         # about half for top
        A = try
            _cm_cell2mat(A)
        catch
            cheb_error("CHEBFUN:LINOP:feval:oldschool", "oldschool does not support this problem")
        end
        A = copy(A)
        if k2 > 0
            A[1:k2, :] = B[1:k2, :]
            krem = k - k2       # number remaining
            A[end-krem+1:end, :] = B[k2+1:end, :]
        end
        return A
    end
end

# ---------------------------------------------------------------- display --
function Base.show(io::IO, L::LinOp)
    m, n = size(L)
    print(io, "   $(m)x$(n) linear operator")
    nc = _lc_isemptyfunc(L.constraint.functional) ? 0 : size(L.constraint.functional, 1)
    if nc == 1
        print(io, "\n   with 1 constraint/boundary condition.")
    elseif nc > 0
        print(io, "\n   with $(nc) constraints/boundary conditions.")
    end
end

"""Port of linop/disp."""
disp(L::LinOp) = (show(stdout, L); println())



# ---------------------------------------------------------------- fitBCs --
"""
    u0 = fitBCs(L, prefs)

Port of linop/fitBCs: a CHEBMATRIX of low-degree polynomials which satisfy
the constraints (BCs and continuity conditions) of the LINOP `L` (used as
initial guess for Newton iterations).  The discretization is always
CHEBCOLLOC2.
"""
function fitBCs(L::LinOp, prefs)
    # Fix the discretization to @chebcolloc2, so that we can be sure we
    # always get the same initial guesses for Newton iteration.
    prefs = copy(prefs)
    prefs.discretization = chebcolloc2

    # Store the total number of interior breakpoints
    dom = L.domain
    numInts = length(dom) - 1

    # If we have subintervals, but no continuity conditions were passed, we
    # need to create them.
    if numInts > 1 && isempty(L.continuity)
        L = deriveContinuity(L, dom)
    end

    # Number of variables appearing in the problem
    numVar = size(L, 2)
    isFun = isFunVariable(L)

    # If we have a problem where there is no integration or differentiation,
    # we construct a 0 CHEBMATRIX of correct size to use as an initial guess:
    if all(L.isNotDiffOrInt .!= 0)
        zeroFun = chebfun(x -> 0 * x, dom)
        return chebmatrix(Any[zeroFun for _ in 1:numVar])
    end

    # The degree of the polynomial for each unknown function depends on the
    # number of conditions that the unknown function appears in:
    polyDegree = zeros(Int, numVar)
    if !_lc_isemptyfunc(L.constraint.functional)
        polyDegree = polyDegree .+ vec(sum(iszero(L.constraint.functional) .== 0, dims = 1))
    end

    # If continuity conditions are to be enforced, we need the polynomials to
    # be at least the difforder of the variable it represents:
    if !_lc_isemptyfunc(L.continuity.functional)
        polyDegree = max.(polyDegree, vec(maximum(getDiffOrder(L), dims = 1)) .- 1)
    end

    # Ensure that scalars only have length 1:
    polyDegree[.!isFun] .= 1
    # And that each variable has degree at least 1:
    polyDegree = max.(polyDegree, 1)

    # Create a discretization of the linear BCs:
    discType = prefs.discretization

    # Set a size zero discretization. Actual size is controlled by dimAdjust.
    dim = zeros(Int, numInts)

    # Initialize the discretization
    B = zeros(1, 1)
    b = Float64[]
    disc = nothing

    # As a safeguard, we try finer discretizations until we have a discretized
    # operator of a sufficient rank.
    dimCounter = 0
    dimCounterMax = 5
    while _linop_rank(B) < size(B, 1) && dimCounter < dimCounterMax
        # Create a discretization:
        disc = discType(L, dim)
        # Set its dimAdjust to required degree:
        disc.dimAdjust = reshape(polyDegree, 1, :)
        # Obtain constraints and create the discrete (matrix) version of the
        # BCs and rhs values:
        B = getConstraints(disc)
        b = Any[]
        if !isempty(L.constraint)
            b = [L.constraint.values; b]
        end
        if !isempty(L.continuity)
            b = [L.continuity.values; b]
        end
        b = _linop_numvec(b)
        # Remove trivial rows:
        idx = vec(.!any(B .!= 0, dims = 2))
        B = B[.!idx, :]
        b = b[.!idx]
        # Try increasing the discretization if we were not successful in
        # getting a full-rank B.
        dim = dim .+ 1
        dimCounter += 1
    end

    if dimCounter == dimCounterMax
        # We failed. Return a zero initial guess.
        zeroFun = chebfun(0, dom)
        u0 = Any[isFun[k] ? zeroFun : 0 for k in 1:numVar]
        cheb_warn("CHEBFUN:LINOP:fitBCs:failure",
                  "Unable to construct a suitable initial guess. Using a zero guess.")
        return chebmatrix(u0)
    end

    # Solve for the discrete values of the initial guess:
    u0disc = _linop_mldivide(Matrix(B), -b)

    # Chop u0disc into pieces.
    u0disc = _fitBCs_mypartition(disc, u0disc, polyDegree)

    # Convert to a cell-array of CHEBFUN objects:
    u0 = Vector{Any}(undef, length(u0disc))
    for k in eachindex(u0)
        tmpDisc = copy(disc)
        if isFun[k]
            tmpDisc.dimension = tmpDisc.dimension .+ polyDegree[k]
        end
        u0[k] = toFunctionIn(tmpDisc, u0disc[k])
    end

    # Convert the cell-array of CHEBFUN objects to a CHEBMATRIX
    return chebmatrix(u0)
end

# Partition values to the variables, with dimAdjust (port of the
# subfunction mypartition of fitBCs).
function _fitBCs_mypartition(disc, values, dimAdjust = nothing)
    if isempty(values)
        return values
    end
    isFun = isFunVariable(disc.source)
    if dimAdjust === nothing
        dimAdjust = zeros(Int, length(isFun))
    end
    m = ones(Int, length(isFun))
    m[isFun] = sum(disc.dimension) .+ dimAdjust[isFun] .* disc.numIntervals
    return _linop_mat2cell(values, m)
end

# MATLAB A\b for a dense matrix: square systems as Julia's `\`; for a
# rectangular A the basic least-squares solution of MATLAB (QR with column
# pivoting, at most rank(A) nonzero entries; Julia's `\` returns the
# minimum-norm solution instead).
function _linop_mldivide(A::AbstractMatrix, b)
    m, n = size(A)
    m == n && return A \ b
    F = qr(A, ColumnNorm())
    R = F.R
    k = min(m, n)
    tol = isempty(R) ? 0.0 : max(m, n) * eps(abs(R[1, 1]))
    r = count(i -> abs(R[i, i]) > tol, 1:k)
    if r < k
        cheb_warn("MATLAB:rankDeficientMatrix",
                  "Rank deficient, rank = $(r), tol = $(tol).")
    end
    qtb = F.Q' * (b isa AbstractVector ? reshape(b, :, 1) : b)
    y = zeros(promote_type(eltype(R), eltype(qtb)), n, size(qtb, 2))
    y[1:r, :] = UpperTriangular(R[1:r, 1:r]) \ qtb[1:r, :]
    x = similar(y)
    x[F.p, :] = y
    return b isa AbstractVector ? vec(x) : x
end

# MATLAB rank of a matrix (0 for an all-zero 1x1 placeholder).
_linop_rank(B::Number) = B == 0 ? 0 : 1
_linop_rank(B::AbstractMatrix) = isempty(B) ? 0 : rank(Matrix(B))

# A numeric column vector from a (possibly empty / Any) vector.
function _linop_numvec(b)
    isempty(b) && return Float64[]
    v = [x for x in b]
    return v isa AbstractVector{<:Real} ? Float64.(v) : ComplexF64.(v)
end

# The dimension vector (one value per subinterval) from a number / vector.
_linop_dimvec(n::Number) = [Int(n)]
_linop_dimvec(n::AbstractArray) = Int.(vec(collect(n)))

# MATLAB mat2cell(values, m, size(values, 2)) along the rows: a Vector of
# row blocks (each a Vector if values is a vector, else a Matrix).
function _linop_mat2cell(values::AbstractVecOrMat, m)
    out = Vector{Any}(undef, length(m))
    off = 0
    for k in eachindex(m)
        if values isa AbstractVector
            out[k] = values[off+1:off+m[k]]
        else
            out[k] = values[off+1:off+m[k], :]
        end
        off += m[k]
    end
    return out
end

# ---------------------------------------------------------------- linsolve --
"""
    u = linsolve(L, f, prefs)
    u, disc, converged = linsolve(L, f, [disc,] prefs; nargout = 3)

Port of linop/linsolve: solve the linear differential/integral equation
`L*u = f` for the LINOP `L` and CHEBMATRIX (or CHEBFUN, or number) `f`.  A
CHEBOPPREF `prefs` (whose `discretization` must be a discretization
constructor such as `chebcolloc2` or `ultraS`) controls the method; an
OPDISCRETIZATION `disc` (e.g. from a previous call, with stored LU factors)
may be given; a numeric argument gives the vertical scales.  The solution is
a CHEBMATRIX.  `L \\ f` is the same (with default preferences).
"""
function linsolve(L::LinOp, f, varargin...; nargout::Int = 1)
    # Parse input
    prefs = nothing     # no prefs given
    disc = nothing      # no discretization given
    vscale = zeros(1, size(L, 2))
    for (j, item) in enumerate(varargin)
        if item isa ChebopPref
            prefs = item
        elseif item isa OpDiscretization
            disc = item
        elseif item isa Number || item isa AbstractArray{<:Number}
            vscale = reshape(collect(Float64, vec(item isa Number ? [item] : item)), 1, :)
        else
            cheb_error("CHEBFUN:LINOP:linsolve:badInput",
                       "Could not parse argument number $(j+2).")
        end
    end
    if prefs === nothing
        # (MATLAB requires PREFS; the defaults with the discretization
        # resolved as CHEBOP/MLDIVIDE does are used here.)
        prefs = _linop_defaultPrefs(L)
    end

    # Check for unbounded domains:
    if !all(isfinite.(L.domain))
        cheb_error("CHEBFUN:LINOP:linsolve:infDom", "Unbounded domains are not supported.")
    end

    # If RHS is a CHEBFUN or a DOUBLE, we need to convert it to CHEBMATRIX in
    # order for the method to be able to work with it.
    if f isa ChebFun || f isa Quasimatrix
        f = chebmatrix(f)
    elseif f isa Number || f isa AbstractArray{<:Number}
        f = chebmatrix(_cm_num2cell(f isa Number ? f : reshape(f, :, 1)))
    end

    return _linop_solve(L, f, prefs, disc, vscale, nargout)
end

# The adaptive solve shares compiled code after normalizing the right-hand
# side and parsing the options.
@noinline function _linop_solve(L::LinOp, f, prefs::ChebopPref, disc, vscale, nargout::Int)
    # Use a given discretization, or create one?
    if disc === nothing
        # Construct the current globally set discretization:
        disc = prefs.discretization(L)
        # What values for the discretization do we want to consider?
        dimVals = dimensionValues(disc, prefs)
        # Update the domain if new breakpoints are needed:
        disc.domain = domain_merge(disc.domain, f.domain)
        # Update the dimensions to work with the correct number of
        # breakpoints
        disc.dimension = fill(dimVals[1], length(disc.domain) - 1)
        dimVals = dimVals[2:end]
    else
        # We have to assume that the given L matches the discretization.
        # Caller beware!
        disc = copy(disc)
        dimVals = dimensionValues(disc, prefs)
        dim1 = maximum(disc.dimension)
        dimVals = [dim1; dimVals[dimVals .> dim1]]
    end

    # Derive automatic continuity conditions if none were given.
    if isempty(L.continuity)
        L = deriveContinuity(L, disc.domain)
        disc.source = L
    end

    # Initialise happiness:
    numInt = disc.numIntervals
    isDone = falses(numInt)
    cutoff = nothing
    u = nothing

    # We need to know which solution components to check for happiness:
    isFun = isFunVariable(L)

    # Loop over a finer and finer grid until happy.
    for dim in [Float64.(dimVals); Inf]
        # Discretize the operator (incl. constraints/continuity), unless there
        # is a currently valid factorization at hand.
        if isFactored(disc)
            A = nothing
            P = sparse(1.0I, sum(disc.dimension) * sum(isFun) + sum(.!isFun),
                       sum(disc.dimension) * sum(isFun) + sum(.!isFun))
        else
            A, P = matrix(disc; nargout = 2)
            if size(A, 1) != size(A, 2)
                cheb_warn("CHEBFUN:LINOP:linsolve:notSquare",
                          "Operator may not have the correct number of boundary conditions.\n" *
                          "Matrix is not square. Problem may be ill-posed.")
            end
        end

        # Discretize the RHS (incl. constraints/continuity):
        b = rhs(disc, f)

        # Solve the linear system:
        v, disc = mldivide(disc, A, b)

        # Project the solution:
        v = P * v

        # Convert the different components into cells:
        u = partition(disc, v)

        # Need a vector of vscales.
        if length(vscale) == 1
            vscale = fill(vscale[1], 1, length(isFun))
        end

        # Test the happiness of the function pieces:
        isDone, cutoff, vscaleFun = testConvergence(disc, u[isFun], vscale[:, isFun], prefs;
                                                    nargout = 3)
        vscale = copy(vscale)
        vscale[:, isFun] .= vscaleFun

        if all(isDone) || isinf(dim)
            break
        else
            # Update the discretization dimension on unhappy pieces:
            dimension = copy(disc.dimension)
            dimension[.!isDone] .= Int(dim)
            disc.dimension = dimension
        end
    end

    converged = true
    if !all(isDone)
        cheb_warn("CHEBFUN:LINOP:linsolve:noConverge",
                  "Linear system solution may not have converged.")
        converged = false
    end

    # Tidy the solution for output.
    values = hcat([_linop_colmat(x) for x in u[isFun]]...)
    uOut = Vector{Any}(undef, size(values, 2))
    for k in 1:size(values, 2)
        uOut[k] = toFunctionOut(disc, values[:, k], cutoff)
    end
    u = Vector{Any}(u)
    u[isFun] = uOut
    # Scalars come out as numbers:
    for k in findall(.!isFun)
        u[k] = u[k] isa AbstractArray && length(u[k]) == 1 ? u[k][1] : u[k]
    end

    # Convert to chebmatrix
    u = chebmatrix(u)
    return nargout <= 1 ? u : (u, disc, converged)
end
linsolve(A::ChebMatrix, f, varargin...; kw...) = linsolve(linop(A), f, varargin...; kw...)

_linop_colmat(x::AbstractVector) = reshape(x, :, 1)
_linop_colmat(x::AbstractMatrix) = x
_linop_colmat(x::Number) = fill(x, 1, 1)

# Default preferences for linop solvers called without a CHEBOPPREF: the
# 'values'/'coeffs' discretizations are resolved (trigcolloc/trigspec for
# periodic problems), as CHEBOP/MLDIVIDE does.
function _linop_defaultPrefs(L)
    prefs = copy(cheboppref())
    disc = prefs.discretization
    if disc isa AbstractString || disc isa Symbol
        if String(disc) == "values"
            prefs.discretization = chebcolloc2
        elseif String(disc) == "coeffs"
            prefs.discretization = ultraS
        end
    end
    return prefs
end

"""
    u = mldivide(L, f[, prefs])   /  L \\ f

Port of linop/mldivide: solve a linear system (same as `linsolve`).
"""
mldivide(L::LinOp, f, varargin...; kw...) = linsolve(L, f, varargin...; kw...)
Base.:\(L::LinOp, f) = mldivide(L, f)
