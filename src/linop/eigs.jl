# Ports of linop/eigs, linop/expm, linop/null, linop/svds, linop/polyeigs,
# linop/wronskian, linop/gmres.

"""
    D = eigs(A, [B,] [k,] [sigma,] prefs[, "rayleigh"])
    V, D = eigs(A, ...; nargout = 2)

Port of linop/eigs: eigenvalues (and eigenfunctions) of the LINOP `A` (or of
the generalized problem `A*V = B*V*D` with the LINOP `B`).  `k` (default 6)
eigenvalues are computed; without `sigma` the most easily resolved ones are
returned, otherwise the ones closest to the number `sigma` or selected by
"LM", "SM", "LR", "SR", "LI", "SI".  A CHEBOPPREF `prefs` (whose
`discretization` is a discretization constructor) must be given.  The
eigenvalues are sorted; `D` is a vector with `nargout = 1`, a diagonal
matrix with `nargout = 2` (then `V` is a CHEBMATRIX: `V[i, j]` is the j-th
eigenfunction in variable i).  "rayleigh" performs one step of Rayleigh
quotient iteration on the computed eigenpairs.

Matrices of increasing size are used (the built-in dense `eigen` on the
generalized discrete problem), until the eigenfunctions are resolved.
"""
function eigs(A::LinOp, varargin...; nargout::Int = 1)
    # Parsing inputs.
    B = nothing         # no generalized operator
    k = nothing         # will be made default value below
    sigma = nothing     # default 'auto' mode
    prefs = nothing
    rayleigh = false    # do not perform rayleigh quotient iteration by default
    gotk = false        # until we detect a value of k in inputs
    for (j, item) in enumerate(varargin)
        if item isa LinOp
            # Generalized operator term
            B = item
        elseif item isa ChebopPref
            prefs = item
        elseif !gotk && item isa Real && item > 0 && item == mround(item)
            # k should be given before sigma (which might also be integer)
            k = Int(item)
            gotk = true
        elseif (item isa AbstractString || item isa Symbol) && lowercase(String(item)) == "rayleigh"
            rayleigh = true
        elseif item isa AbstractString || item isa Symbol || item isa Number
            sigma = item isa Symbol ? String(item) : item
        else
            cheb_error("CHEBFUN:LINOP:eigs:badInput", "Could not parse argument number $(j+1).")
        end
    end
    if prefs === nothing
        prefs = _linop_defaultPrefs(A)
    end

    # Check for unbounded domains:
    if !all(isfinite.(A.domain))
        cheb_error("CHEBFUN:LINOP:eigs:infDom", "Unbounded domains are not supported.")
    end

    # Discretization type:
    discType = prefs.discretization
    if discType isa AbstractString
        cheb_error("CHEBFUN:LINOP:expm:discretization",
                   "pref.discretization must be a function handle, not a string.")
    end

    # Assign default to k if needed.
    if k === nothing || isnan(k)
        k = 6
    end

    # Check for square operator. (This is not strict enough, technically.)
    m = size(A, 2)
    if m != size(A, 1)
        cheb_error("CHEBFUN:LINOP:eigs:notSquare", "Block size must be square.")
    end

    # If there is a generalized eigenproblem, the domains must be merged
    # before deriving the continuity equations for A:
    if B !== nothing
        dom = domain_merge(A.domain, B.domain)
        A = copy(A)
        B = copy(B)
        A.domain = dom
        B.domain = dom
    end

    # Set up the discretization of A:
    if !(discType isa OpDiscretization)
        # Create a discretization object
        discA = discType(A)
        # Set the allowed discretisation lengths:
        dimVals = dimensionValues(discA, prefs)
        # Update the discretization dimension on unhappy pieces:
        discA.dimension = fill(dimVals[1], length(discA.domain) - 1)
    else
        # A discretization is given:
        discA = copy(discType)
        # Initialise dimVals;
        dimVals = [maximum(discA.dimension)]
    end

    # Construct a discretization for B:
    if B !== nothing
        constructor = typeof(discA)   # constructor handle.
        discB = constructor(B)
        # We can ignore constraints and continuity--enforced on the left side.
        if !isempty(discB.source.constraint)
            src = copy(discB.source)
            src.constraint = linopConstraint()
            discB.source = src
            cheb_warn("CHEBFUN:LINOP:eigs:constraints", "Constraints on B are ignored.")
        end
        if !isempty(discB.source.continuity)
            src = copy(discB.source)
            src.continuity = linopConstraint()
            discB.source = src
            cheb_warn("CHEBFUN:LINOP:eigs:continuity", "Continuity conditions on B are ignored.")
        end
        # Merge the two discretizations:
        discA, discB = merge(discA, discB)
    else
        discB = nothing
    end

    if isempty(A.continuity)
        # Apply continuity conditions:
        discA.source = deriveContinuity(discA.source)
    end

    # 'SM' is equivalent to eigenvalues nearest zero.
    if sigma isa AbstractString && lowercase(sigma) == "sm"
        sigma = 0
    end

    # Information required for finding the eigenvalues and functions.
    numInts = discA.numIntervals
    isFun = isFunVariable(A)

    # Automatic mode: find the best sigma by going where the convergence
    # appears to be fastest.
    if sigma === nothing
        # Try to determine where the 'most interesting' eigenvalue is.
        discA.dimension = fill(33, numInts)
        V1, D1 = _eigs_getEigenvalues(discA, discB, 33, 0)
        discA.dimension = fill(65, numInts)
        V2, D2, P = _eigs_getEigenvalues(discA, discB, 33, 0)
        lam1 = diag(D1)
        lam2 = diag(D2)
        dif = permutedims(lam1) .- lam2
        delta = vec(minimum(abs.(dif), dims = 1))   # diffs from 33->65
        # These are the significantly large differences from 33->65.
        bigDel = delta .> 1e-12 * norm(lam1, Inf)
        # Trim off things that are still changing a lot (relative to new
        # size).
        lam1b = copy(lam1)
        lam1b[bigDel] .= 0
        bigDel = (delta .> 1e-3 * norm(lam1b, Inf)) .| bigDel
        if all(bigDel)
            # All values changed somewhat-- choose the one changing the least.
            idx = mfindmin(delta)[2]
            sigma = lam1[idx]
        else
            # One by one, convert the eigenvectors to functions and check
            # their cheb expansion coefficients.
            U = partition(discA, Matrix(P) * V2)  # each cell is array valued, for one variable
            # Combine the different variable components into a single
            # variable for coefficient conversion.
            Z = 0
            for j in findall(isFun)
                Z = Z .+ U[j]
            end
            # Convert the discrete Z values to CHEBFUN
            z = toFunctionOut(discA, Z)
            # Obtain all coefficients to use below
            coeffs = get(z, "coeffs", 1)
            # Compute the 1-norm of the polynomial expansions, summing over
            # smooth pieces, for all columns.
            onenorm = 0
            for j in 1:discA.numIntervals
                onenorm = onenorm .+ vec(sum(abs.(_asmat(coeffs[j, 1])), dims = 1))
            end
            index = mfindmin(onenorm)[2]
            sigma = lam2[index]
        end
    end

    # Linear combination coefficients for convergence test. The convergence
    # of the combination is the same as the worst constituent function. The
    # nontrivial coefficients are to make accidental cancellations extremely
    # unlikely.
    coeff = 1 ./ (2 .* collect(1:k))

    V = nothing
    D = nothing
    P = nothing
    isDone = falses(numInts)
    cutoff = nothing
    for dim in [Float64.(dimVals); NaN]
        V, D, P = _eigs_getEigenvalues(discA, discB, k, sigma)
        # Combine the eigenfunctions into a composite.
        v = V * coeff[1:size(V, 2)]
        # Convert the different components into cells
        u = partition(discA, Matrix(P) * v)
        # Test the happiness of the function pieces:
        vscale = zeros(1, sum(isFun))   # intrinsic scaling only
        isDone, cutoff = testConvergence(discA, u[isFun], vscale, prefs)
        if all(isDone)
            break
        elseif !isnan(dim)
            # Update the discretization dimension on unhappy pieces:
            dimension = copy(discA.dimension)
            dimension[.!isDone] .= Int(dim)
            discA.dimension = dimension
        end
    end

    if !all(isDone)
        cheb_warn("LINOP:EIGS:convergence",
                  "Maximimum dimension reached. Solution may not have converged.\n" *
                  "Please see help cheboppref.maxDimension for more details.")
    end

    # Detect finite rank operators.
    if size(D, 1) < k
        if gotk
            cheb_warn("CHEBFUN:LINOP:eigs:rank",
                      "Input has finite rank, only $(size(D, 1)) eigenvalues returned.")
        end
        k = size(D, 1)
    end

    # Sort eigenvalues:
    d = diag(D)
    idx = msortperm(d)
    d = d[idx]
    V = V[:, idx]
    D = diagm(0 => d)

    if nargout < 2  # Return the eigenvalues only
        return d
    end

    # Unwrap the eigenvectors for output
    u = mat2fun(discA, Matrix(P) * V, cutoff)

    # For normalizing eigenfunctions, so that they always have the same sign:
    signMat = nothing
    # Find the norm in each eigenfunction (aggregated over variables).
    nrmsq = zeros(1, k)
    for j in eachindex(u)
        if isFun[j]
            # Compress the representation.
            u[j] = simplify(u[j])
            if signMat === nothing
                # Find what domain we are working on:
                dom = domain(u[j])
                # Arbitrary point just to the right of the middle of the
                # domain:
                fevalPoint = dom[1] + (dom[end] - dom[1]) * 0.500023981
                # Find out what sign the real part of the function have there:
                fevalSigns = sign.(real.(vec(_asmat(feval(u[j], fevalPoint)))))
                # Diagonal matrix with elements equal to the sign at our
                # arbitrary point. Add 0.1 and take signs again to ensure we
                # don't end up with any zeros.
                signMat = diagm(0 => sign.(fevalSigns .+ 0.1))
            end
        end
        nrmsq = nrmsq .+ rowmat(_eigs_sumsq(u[j]))
    end

    # Normalize each eigenfunction.
    scale = diagm(0 => vec(1 ./ sqrt.(nrmsq)))
    for j in eachindex(u)
        u[j] = _eigs_mtimes(_eigs_mtimes(u[j], scale), signMat)
    end

    # The block entries of a CHEBMATRIX should only contain scalar objects:
    # unwrap everything so that each component of each eigenfunction is a
    # single entry in a cell array.
    rows = Matrix{Any}[]
    for j in eachindex(u)
        if u[j] isa ChebFun || u[j] isa Quasimatrix
            push!(rows, _cm_cell(num2cell(u[j])))
        else
            push!(rows, _cm_num2cell(rowmat(u[j])))
        end
    end
    uu = chebmatrix(vcat(rows...))

    # do one step of Rayleigh quotient iteration to improve accuracy
    if rayleigh
        uu, D = _eigs_rayleighQI(A, B, uu, D, prefs)
    end

    return uu, D
end

# sum(u .* conj(u), 1) of a (possibly array-valued) CHEBFUN or matrix.
_eigs_sumsq(u::Union{ChebFun,Quasimatrix}) = sum(times(u, conj(u)))
_eigs_sumsq(u::AbstractArray) = sum(u .* conj.(u), dims = 1)
_eigs_mtimes(u::Union{ChebFun,Quasimatrix}, M) = mtimes(u, M)
_eigs_mtimes(u::AbstractArray, M) = _asmat(u) * M

# Formulate the discrete problem and solve for the eigenvalues.
function _eigs_getEigenvalues(discA, discB, k, sigma)
    # Discretize the LHS operator (incl. constraints/continuity):
    PA, P, C, _, PS = matrix(discA; nargout = 5)
    # Discretize the RHS operator, or use identity.
    if discB !== nothing
        discB = copy(discB)
        discB.dimension = discA.dimension
        PB = matrix(discB)
        # Project RHS matrix and prepend rows for the LHS constraints.
        PB = _mvcat(zeros(size(C)), Matrix(PB))
    else
        PB = _mvcat(zeros(size(C)), Matrix(PS))
    end

    # Compute eigenvalues.
    if maximum(size(PA)) <= 2000
        values, V = _eigs_eig(Matrix(PA), Matrix(PB))
        lam = complex.(values)
        # Find the ones we're looking for.
        lam = _eigs_deflate(lam, size(C, 1))
        idx = _eigs_nearest(lam, sigma)
        idx = _eigs_filter(idx, Matrix(P) * V, k, discA)
        # MATLAB indexing drops complex storage when the slice is all real.
        # Keep real eigenvectors on the real ChebTech1 transform path.
        V = narrowreal(V[:, idx])
        D = diagm(0 => narrowreal(values[idx]))
    else
        cheb_error("CHEBFUN:LINOP:eigs:tooLarge",
                   "Discretizations larger than 2000 (MATLAB's sparse EIGS branch) are not supported.")
    end
    return V, D, P
end

# MATLAB [V, D] = eig(A, B) for dense A, B (QZ, LAPACK xGGEV; eigenvalues in
# LAPACK order, eigenvectors not normalized).  For real A and B, complex
# eigenvalues are returned as exact conjugate pairs (as MATLAB does).
function _eigs_eig(A::Matrix{Float64}, B::Matrix{Float64})
    ar, ai, be, _, vr = LinearAlgebra.LAPACK.ggev!('N', 'V', copy(A), copy(B))
    n = length(ar)
    vals = Vector{ComplexF64}(undef, n)
    V = Matrix{ComplexF64}(undef, n, n)
    j = 1
    while j <= n
        if ai[j] == 0 || j == n
            vals[j] = ar[j] / be[j]
            V[:, j] = vr[:, j]
            j += 1
        else
            lam = complex(ar[j], ai[j]) / be[j]
            vals[j] = lam
            vals[j+1] = conj(lam)
            V[:, j] = complex.(vr[:, j], vr[:, j+1])
            V[:, j+1] = conj.(V[:, j])
            j += 2
        end
    end
    return vals, V
end
function _eigs_eig(A::AbstractMatrix, B::AbstractMatrix)
    F = eigen(ComplexF64.(A), ComplexF64.(B); sortby = nothing)
    return F.values, F.vectors
end

# DEFLATE(LAM, M) forces that the M largest eigenvalues are deflated to INF.
function _eigs_deflate(lam, m)
    idx = msortperm(abs.(lam); rev = true)
    lam = copy(lam)
    lam[idx[1:m]] .= Inf
    return lam
end

# Returns index vector that sorts eigenvalues by the given criterion.
function _eigs_nearest(lam, sigma)
    if sigma isa Number
        if isinf(sigma)
            idx = msortperm(abs.(lam); rev = true)
        else
            idx = msortperm(abs.(lam .- sigma))
        end
    else
        s = uppercase(String(sigma))
        if s == "LR"
            idx = msortperm(real.(lam); rev = true)
        elseif s == "SR"
            idx = msortperm(real.(lam))
        elseif s == "LI"
            idx = msortperm(imag.(lam); rev = true)
        elseif s == "SI"
            idx = msortperm(imag.(lam))
        elseif s == "LM"
            idx = msortperm(abs.(lam); rev = true)
        elseif s == "SM"
            idx = msortperm(abs.(lam))
        else
            cheb_error("CHEBFUN:LINOP:eigs:sigma", "Unidentified input 'sigma'.")
        end
    end
    # Delete infinite values. These can arise from rank deficiencies in the
    # RHS matrix of the generalized eigenproblem.
    return idx[isfinite.(lam[idx])]
end

# Screen out spurious modes. These are dominated by high frequency for all
# values of N.
function _eigs_filter(idx, V, k, disc)
    N = minimum(disc.dimension)
    k = min(k, N)
    # Propose to keep these modes.
    queue = collect(1:min(k, length(idx)))
    keeper = falses(length(idx))
    keeper[queue] .= true
    # Grab some indices
    tenPercent = cld(N, 10)       # We are the 10%
    iif10 = 1:tenPercent          # Indices of first 10%
    ii90 = tenPercent:N           # Indices of last 90%
    ii10 = (N - tenPercent):N     # Indices of last 10%
    # Check for high frequency energy (indicative of spurious eigenvalues) in
    # each of the remaining valid eigenfunctions.
    isFun = isFunVariable(disc.source)
    while !isempty(queue)
        j = queue[1]
        vcoeff = mat2poly(disc, narrowreal(V[:, idx[j]]))
        vcoeff = vcoeff[isFun]
        vcoeffsq = zeros(0)
        for i in eachindex(vcoeff)
            for q in eachindex(vcoeff[i])
                # The flipud is required to make sure that the algorithm,
                # designed for the old ordering of cheb-coeffs, continues to
                # work.
                vq = reverse(vec(_asmat(vcoeff[i][q])))
                newcoeff2 = vq .* conj.(vq)
                lnc2 = length(newcoeff2)
                lvcs = length(vcoeffsq)
                if lnc2 > lvcs
                    # Pad with leading zeros
                    vcoeffsq = [zeros(lnc2 - lvcs); vcoeffsq]
                    lvcs = length(vcoeffsq)
                end
                # Only the most significant rows affected
                rows = (lvcs - lnc2 + 1):lvcs
                vcoeffsq[rows] = vcoeffsq[rows] .+ newcoeff2
            end
        end
        vc = sqrt.(reverse(real.(vcoeffsq)))
        # Recipe: More than half of the energy in the last 90% of the
        # Chebyshev modes is in the highest 10% modes, and the energy of the
        # last 90% is not really small (1e-8) compared to the first 10% (i.e.
        # is not noise).
        norm90 = norm(vc[ii90])          # Norm of last 90%
        norm10 = norm(vc[ii10])          # Norm of last 10%
        normFirst10 = norm(vc[iif10])    # Norm of first 10%
        if norm10 > 0.5 * norm90 && norm90 > 1e-8 * normFirst10
            keeper[j] = false
            if queue[end] < length(idx)
                m = queue[end] + 1
                keeper[m] = true
                push!(queue, m)
            end
        end
        popfirst!(queue)
    end
    # Return the keepers.
    return idx[keeper]
end

# Function to perform one step of Rayleigh quotient iteration.
function _eigs_rayleighQI(A, B, u, D, prefs)
    # If B isempty set to identity
    if B === nothing
        B = mtimes(0, A)
        I = operatorBlock_eye(A.domain)
        blocks = copy(B.blocks)
        for ii in 1:size(B, 1)
            blocks[ii, ii] = I
        end
        B.blocks = blocks
    end
    B = linop(B)
    # Compute current Rayleigh quotients
    d = diag(D)
    # Loop through d
    for ii in eachindex(d)
        lam = d[ii]
        L = linop(minus(A, mtimes(lam, B)))
        L.constraint = A.constraint
        rhsv = mtimes(B, u(:, ii))
        v = linsolve(L, rhsv, prefs)
        u = subsasgn(u, "()", (:, ii), mrdivide(v, norm(v)))
    end
    # Update D
    d = diag(mtimes(adjoint(u), mtimes(A, u))) ./ diag(mtimes(adjoint(u), mtimes(B, u)))
    return u, diagm(0 => d)
end

# --------------------------------------------------------------------- expm --
"""
    u = expm(L, t, u0, prefs)

Port of linop/expm: `u = exp(t*L) u0`, the solution at time `t` of
`u_t = L u` with initial condition `u0` (a CHEBFUN or CHEBMATRIX), with the
constraints of `L` imposed.  For a vector `t`, a CHEBMATRIX of the
solutions at each time is returned.  A CHEBOPPREF `prefs` must be given.
"""
function expm(L::LinOp, t, u0, prefs)
    discType = prefs.discretization
    isFun = isFunVariable(L)

    if !(discType isa OpDiscretization)
        # Construct a discretization:
        disc = discType(L)
        # Update the domain if new breakpoints are needed:
        disc.domain = domain_merge(disc.domain, u0.domain)
        # Set the allowed discretisation lengths:
        dimVals = dimensionValues(disc, prefs)
        dimVals = dimVals[.!(dimVals .< _expm_length(u0))]
        disc.dimension = fill(dimVals[1], length(disc.domain) - 1)
    else
        disc = copy(discType)
        dimVals = [maximum(disc.dimension)]
    end

    # Apply continuity conditions:
    if isempty(L.continuity)
        disc.source = deriveContinuity(disc.source, disc.domain)
    end

    # Initialise happiness:
    numInt = disc.numIntervals
    isDone = falses(numInt)

    if u0 isa ChebFun
        u0 = chebmatrix(Any[u0])
    elseif !(u0 isa AbstractChebMatrix)
        cheb_error("CHEBFUN:LINOP:expm:unknown", "No support for inputs of type $(typeof(u0)).")
    end

    # Check for unbounded domains:
    if !all(isfinite.(L.domain))
        cheb_error("CHEBFUN:LINOP:expm:infDom", "Unbounded domains are not supported.")
    end

    allU = ChebMatrix()
    tt = t isa Number ? [t] : vec(collect(t))
    u = nothing
    cutoff = nothing
    for i in eachindex(tt)
        if mtrue(t .== 0)
            allU = _chebmatrix_horzcat(allU, u0)
            continue
        end

        for dim in dimVals
            dimension = copy(disc.dimension)
            dimension[.!isDone] .= dim
            disc.dimension = dimension
            E, P = expm(disc, tt[i])
            discu = copy(disc)
            dO = getExpmDimAdjust(disc)
            fblocks = Vector{Any}(undef, length(u0.blocks))
            for k in eachindex(u0.blocks)
                discu.dimension = disc.dimension .+ dO[k]
                fblocks[k] = _asmat(toValues(discu, u0.blocks[k], 1))
            end
            v0 = vcat(fblocks...)
            v = Matrix(P) * (E * v0)
            u = partition(disc, v)
            uFun = u[isFun]
            vscale = scale(discu, uFun)
            isDone, cutoff = testConvergence(disc, uFun, vscale, prefs)
            if all(isDone)
                break
            end
        end

        if !all(isDone)
            cheb_warn("CHEBFUN:LINOP:expm:noConverge", "Matrix exponential may not have converged.")
        end

        ucell = mat2fun(disc, u, cutoff)
        if numInt > 1
            ucell = Any[merge(f) for f in ucell]
        end
        allU = _chebmatrix_horzcat(allU, chebmatrix(ucell))
    end
    u = allU

    if size(u) == (1, 1)
        u = u.blocks[1]
    end
    return u
end
_expm_length(u0::ChebFun) = length(u0)
_expm_length(u0::AbstractChebMatrix) = maximum([b isa ChebFun ? length(b) : 1 for b in u0.blocks])

# --------------------------------------------------------------------- null --
"""
    v = null(A, prefs[, nullity])

Port of linop/null: an orthonormal basis (a CHEBMATRIX) for the null space
of the LINOP `A` (whose boundary conditions are imposed).  `nullity` is the
expected number of null vectors (default: computed from the differential
order and the number of constraints).
"""
function null(A::LinOp, prefs, nullity = nothing; nargout::Int = 1)
    discType = prefs.discretization
    tol = prefs.bvpTol
    if nullity !== nothing && nullity == 0
        nullity = nothing
    end

    # Check for square operator.
    m = size(A, 2)
    if m != size(A, 1)
        cheb_error("CHEBFUN:LINOP:eigs:notSquare", "Block size must be square.")
    end

    # Set up the discretization:
    if !(discType isa OpDiscretization)
        discA = discType(A)
        dimVals = dimensionValues(discA, prefs)
        discA.dimension = fill(dimVals[1], length(discA.domain) - 1)
    else
        discA = copy(discType)
        dimVals = [maximum(discA.dimension)]
    end

    # Apply continuity conditions:
    if isempty(A.continuity)
        discA.source = deriveContinuity(discA.source)
    end

    # Determine the nullity:
    if nullity === nothing
        nullity = sum(_disc_row1(discA.projOrder)) -
                  (length(discA.source.continuity.values) + length(discA.source.constraint.values))
    end

    # No reduction/projection:
    discA.dimAdjust = 0 .* discA.dimAdjust
    discA.projOrder = 0 .* discA.projOrder

    isFun = isFunVariable(A)
    coeff = n -> 1 ./ (2 .* collect(1:n))

    V = nothing
    P = nothing
    S = nothing
    for dim in dimVals
        V, P, S = _null_getNullVectors(discA, tol, nullity)
        v = V * coeff(size(V, 2))
        v = partition(discA, Matrix(P) * v)
        vscale = zeros(1, sum(isFun))  # intrinsic scaling only.
        isDone = testConvergence(discA, v[isFun], vscale, prefs)[1]
        if all(isDone)
            break
        else
            dimension = copy(discA.dimension)
            dimension[.!isDone] .= dim
            discA.dimension = dimension
        end
    end

    if nullity !== nothing && !isempty(S) && maximum(S) > tol
        cheb_warn("CHEBFUN:linop:null:nullity",
                  "Number of requested null-vectors exceeds computed nullity of the operator.\n" *
                  "(Relative) singular value of $(norm(S, Inf)) encountered.")
        V = V[:, 1:(sum(S .< tol) - 1)]
    end

    if isempty(V)
        return nargout <= 1 ? Any[] : (Any[], S)
    end

    v = mat2fun(discA, Matrix(P) * V)
    if m == 1
        v[1] = qr(v[1])
        v[1] = simplify(v[1])
    else # system of eqns
        _, R = qr(join(v...); nargout = 2)
        for j in eachindex(v)
            v[j] = mrdivide(v[j], R, "least-squares")
            v[j] = simplify(v[j])
        end
    end
    rows = [_cm_cell(num2cell(v[j])) for j in eachindex(v)]
    out = chebmatrix(vcat(rows...))
    return nargout <= 1 ? out : (out, S)
end

function _null_getNullVectors(discA, tol, nullity)
    _, P, B, A = matrix(discA; nargout = 4)
    A = Matrix(_disc_cell2mat(A))
    F = svd(A; full = false)
    S = F.S ./ F.S[1]
    V = F.V
    if nullity === nothing
        idx = sum(S .< tol)
        S = S[end-idx+1:end]
    else
        idx = nullity + size(B, 1)
        S = S[end-idx+1:end]
    end
    if idx != 0
        V = V[:, end+1-idx:end]        # Numerical null vectors.
        if !isempty(B)
            V = V * nullspace(Matrix(B) * V)
        end
    else
        V = V[:, end:end] # Check for convergence in smallest singular value.
    end
    return V, P, S
end

# --------------------------------------------------------------------- svds --
"""
    S = svds(A, k, bcType, prefs)
    U, S, V = svds(A, k, bcType, prefs; nargout = 3)

Port of linop/svds: the `k` (default 6) largest singular values (and the
singular functions) of the LINOP `A` with boundary conditions of type
`bcType` ("bvp", "ivp", "fvp" or "periodic"), computed as eigenvalues of
the block operator [0 A*; A 0] (with `linopAdjoint`).
"""
function svds(A::LinOp, varargin...; nargout::Int = 1)
    k = nothing
    prefs = nothing
    bcType = nothing
    gotk = false
    for (j, item) in enumerate(varargin)
        if item isa ChebopPref
            prefs = item
        elseif !gotk && item isa Real && item > 0 && item == mround(item)
            k = Int(item)
            gotk = true
        elseif item isa AbstractString || item isa Symbol
            bcType = String(item)
        else
            cheb_error("CHEBFUN:LINOP:svds:badInput", "Could not parse argument number $(j+1).")
        end
    end
    if prefs === nothing
        cheb_error("CHEBFUN:LINOP:svds:prefs", "A preference object is required.")
    end
    if bcType === nothing
        cheb_error("CHEBFUN:LINOP:svds:bcType", "A bcType is required.")
    end
    if !all(isfinite.(A.domain))
        cheb_error("CHEBFUN:LINOP:eigs:infDom", "Unbounded domains are not supported.")
    end
    if k === nothing
        k = 6
    end

    # Compute the adjoint:
    Astar = linopAdjoint(A, bcType)[1]

    # Construct the superoperator [0 A*; A 0]:
    m, n = size(A)
    dom = A.domain
    nm = n + m
    z = chebfun(0, dom)
    blocks = Matrix{Any}(undef, nm, nm)
    for ii in 1:nm, jj in 1:nm
        blocks[ii, jj] = operatorBlock_mult(z, z.domain)
    end
    for ii in 1:m, jj in 1:n
        blocks[n+ii, jj] = A.blocks[ii, jj]
    end
    for ii in 1:n, jj in 1:m
        blocks[ii, n+jj] = Astar.blocks[ii, jj]
    end
    superA = linop(blocks)
    superA.domain = A.domain

    # The constraints:
    C = A.constraint
    Cstar = Astar.constraint
    Cfuns = C.functional
    nc = _lc_isemptyfunc(Cfuns) ? 0 : size(Cfuns, 1)
    Csfuns = Cstar.functional
    ncs = _lc_isemptyfunc(Csfuns) ? 0 : size(Csfuns, 1)
    dor = maximum(getDiffOrder(A))
    zf = functionalBlock_zero(dom)
    superCfunctional = ChebMatrix()
    for ii in 1:nc
        row = Any[]
        for jj in 1:n
            push!(row, Cfuns.blocks[ii, jj])
        end
        for jj in 1:m
            push!(row, zf)
        end
        superCfunctional = _chebmatrix_vertcat(superCfunctional, _chebmatrix_horzcat(row...))
    end
    for ii in 1:ncs
        row = Any[]
        for jj in 1:n
            push!(row, zf)
        end
        for jj in 1:m
            push!(row, Csfuns.blocks[ii, jj])
        end
        superCfunctional = _chebmatrix_vertcat(superCfunctional, _chebmatrix_horzcat(row...))
    end
    superA.constraint = LinopConstraint(superCfunctional, zeros(dor * nm))

    # Compute the number of singular values:
    nulA = dor * n - nc
    nsvals = 2 + 2 * k - abs(nulA)

    # Discretization:
    prefs = copy(prefs)
    if bcType == "periodic"
        prefs.discretization = trigcolloc
    else
        prefs.discretization = chebcolloc2
    end

    # Compute the eigenvalues:
    Q, D = eigs(superA, nsvals, 0, prefs, "rayleigh"; nargout = 2)
    if any(imag.(diag(D)) .!= 0)
        cheb_error("CHEBFUN:LINOP:svds:real", "Computed singular values are not strictly real.")
    end
    D = real.(diag(D))
    D[abs.(D) .< prefs.bvpTol * maximum(abs.(D))] .= 0
    invD = 1 ./ D
    id = msortperm(invD; rev = true)
    D = invD[id]
    Q = Q(:, id)
    S = diagm(0 => 1 ./ D[k:-1:1])
    Q = Q(:, collect(k:-1:1))
    V = Q(1:n, :)
    nrmV = sqrt.(real.(diag(_svds_gram(V))))
    nrmV[nrmV .< prefs.bvpTol] .= 1
    V = mtimes(V, diagm(0 => 1 ./ nrmV))
    U = Q(n+1:size(Q, 1), :)
    nrmU = sqrt.(real.(diag(_svds_gram(U))))
    nrmU[nrmU .< prefs.bvpTol] .= 1
    nrmU = 1 ./ nrmU
    U = mtimes(U, diagm(0 => nrmU))

    if nargout <= 1
        return diag(S)
    elseif nargout == 3
        return U, S, V
    else
        cheb_error("CHEBFUN:LINOP:svds:outputs", "SVDS requires one or three outputs.")
    end
end
_svds_gram(V) = (G = mtimes(adjoint(V), V); G isa Number ? fill(G, 1, 1) : G)

# ----------------------------------------------------------------- polyeigs --
"""
    polyeigs(A, B, ...)

Port of linop/polyeigs: only the linear case (calls `eigs`).
"""
function polyeigs(varargin...; kw...)
    isLinop = [v isa LinOp for v in varargin]
    if length(varargin) > 2 && any(isLinop[3:end])
        cheb_error("CHEBFUN:LINOP:polyeigs:noSupport", "CHEBOP/POLYEIGS() is not currently supported.")
    else
        return eigs(varargin...; kw...)
    end
end

# ---------------------------------------------------------------- wronskian --
"""
    w = wronskian(L, f1, f2, ...)

Port of linop/wronskian: the Wronskian of the functions `f1, f2, ...` (or
the quasimatrix `F`), solutions of the scalar linear ODE `L`, computed by
Abel's formula.
"""
function wronskian(L::LinOp, varargin...)
    if minimum(size(L.blocks)) > 1
        cheb_error("CHEBFUN:LINOP:wronskian:system", "ODE systems not supported.")
    end
    if length(varargin) > 1
        F = horzcat(varargin...)
    else
        F = varargin[1]
    end
    c = toCoeff(L.blocks[1])
    p = rdivide(c.blocks[2], c.blocks[1])
    dom = L.domain
    a = dom[1]
    n = size(c, 2) - 1
    nFuns = size(F, 2)
    if nFuns != n
        cheb_error("CHEBFUN:LINOP:wronskian:nFuns",
                   "Number of functions is not the same as the order of the operator.")
    end
    W = zeros(n, n)
    for i in 1:n
        W[i, :] = vec(_asmat(feval(F, a)))
        F = diff(F)
    end
    A = det(W)
    w = mtimes(A, exp(uminus(cumsum(p))))
    w = plus(minus(w, feval(w, a)), A)
    return w
end

# -------------------------------------------------------------------- gmres --
"""
    gmres(A::LinOp, varargin...)

Port of linop/gmres: GMRES for the LINOP `A` via the CHEBFUN GMRES with the
function `u -> A*u`.
"""
gmres(A::LinOp, varargin...; kw...) = gmres(u -> _gmres_apply(A, u), varargin...; kw...)
function _gmres_apply(A, u)
    r = mtimes(A, u)
    return r isa AbstractChebMatrix && length(r.blocks) == 1 ? r.blocks[1] : r
end
