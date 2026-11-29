# Port of linop/linopAdjoint (adjoint of a linear differential operator with
# boundary conditions).  MATLAB builds the operator handle `op` and the BC
# handles with strings and EVAL; here they are Julia closures with the same
# terms evaluated in the same order.  MATLAB obtains the adjoint constraints
# by linearizing a CHEBOP with these BC handles; here the constraint
# functionals are built directly from the same coefficients (the result of
# the linearization).

"""
    Lstar, op, bcOpL, bcOpR, bcOpM = linopAdjoint(L, bcType)

Port of linop/linopAdjoint: the adjoint `Lstar` (a LINOP, with the adjoint
boundary conditions as constraints) of the LINOP `L` with respect to the L2
inner product, for boundary conditions of type `bcType` ("bvp", "ivp",
"fvp" or "periodic").  `op(x, v1, ..., vn)` applies the formal adjoint;
`bcOpL(v...)`, `bcOpR(v...)` give the left/right adjoint boundary conditions
(CHEBFUNs to be evaluated at the left/right endpoint), `bcOpM(x, v...)` the
mixed ones (or "periodic"); `nothing` where there are none.

Integral operators, piecewise domains, nonsquare systems and systems with
different orders in each variable are not supported.
"""
function linopAdjoint(L::LinOp, bcType = nothing)
    if bcType === nothing
        cheb_error("CHEBFUN:LINOP:linopAdjoint:inputs", "LINOPADJOINT requires two inputs.")
    end
    bcType = String(bcType)

    # Check the inputs:
    _linopAdjoint_parseInputs(L, bcType)

    # Set the tech:
    pref = chebfunpref()
    if lowercase(bcType) == "periodic"
        pref.tech = TrigTech
    end

    # Formal adjoint:
    Lstar, op = _linopAdjoint_adjointFormal(L, pref)

    # Return if the operator has no derivatives:
    if maximum(getDiffOrder(L)) == 0
        return Lstar, op, nothing, nothing, nothing
    end

    # Adjoint boundary conditions:
    Cstar, bcOpL, bcOpR, bcOpM = _linopAdjoint_adjointBCs(L, bcType)
    Lstar.constraint = Cstar
    return Lstar, op, bcOpL, bcOpR, bcOpM
end

function _linopAdjoint_parseInputs(L, bcType)
    m, n = size(L)
    dO = getDiffOrder(L)
    if minimum(dO) < 0
        cheb_error("CHEBFUN:LINOP:adjoint:difforder",
                   "LINOPADJOINT doesn't support integral operators for the moment.")
    elseif length(L.domain) > 2
        cheb_error("CHEBFUN:LINOP:adjoint:domain",
                   "LINOPADJOINT doesn't support piecewise domains for the moment.")
    elseif !(bcType in ("periodic", "bvp", "ivp", "fvp"))
        cheb_error("CHEBFUN:LINOP:adjoint:boundaryconditions",
                   "LINOPADJOINT doesn't support this type of boundary conditionsfor the moment.")
    elseif m != n
        cheb_error("CHEBFUN:LINOP:adjoint:systems",
                   "LINOPADJOINT doesn't support nonsquare systems at the moment.")
    elseif n > 1 && any(Base.diff(vec(maximum(dO, dims = 1))) .!= 0)
        cheb_error("CHEBFUN:LINOP:adjoint:systems",
                   "LINOPADJOINT doesn't support systems with arbitrary differential order in each variable at the moment.")
    end
end

# Formal adjoint (port of the subfunction adjointFormal).
function _linopAdjoint_adjointFormal(L, pref)
    nrows, ncols = size(L)
    blocks = Matrix{Any}(undef, ncols, nrows)
    fill!(blocks, 0.0)
    Lstar = linop(blocks)

    # Convert chebfun blocks to multiplication operators:
    Lb = copy(L.blocks)
    for ii in 1:nrows, jj in 1:ncols
        if Lb[ii, jj] isa ChebFun
            b = Lb[ii, jj]
            Lb[ii, jj] = operatorBlock_mult(b, b.domain)
        end
    end

    dom = L.domain
    Lstar.domain = dom
    sblocks = copy(Lstar.blocks)

    # The terms of the formal adjoint operator handle: terms[ii] is a list of
    # (jj, k, coefficient-kind, a) to be summed in this order, with kind
    # :zero ('+0*'), :plus ('+'), :minus ('-'), :times ('+a.*').
    terms = [Tuple{Int,Int,Symbol,Any}[] for _ in 1:ncols]

    for ii in 1:ncols
        for jj in 1:nrows
            B = Lb[jj, ii]
            coeffs = toCoeff(B, pref)
            dor = length(coeffs.blocks) - 1
            adjCoeffs = Any[mtimes(0, c) for c in coeffs.blocks]
            for k in 0:dor
                for l in 0:k
                    adjCoeffs[dor+1-l] = plus(adjCoeffs[dor+1-l],
                        mtimes((-1)^k * binomial(k, l), conj(diff(coeffs.blocks[dor+1-k], k - l))))
                end
            end

            # Create the adjoint block:
            blk = 0
            M = f -> operatorBlock_mult(f, dom)
            D = k -> operatorBlock_diff(dom, k)
            for k in 0:dor
                blk = plus(blk, mtimes(M(adjCoeffs[dor+1-k]), D(k)))
            end
            sblocks[ii, jj] = blk

            # The terms of the operator handle (highest derivative first):
            rowTerms = Tuple{Int,Int,Symbol,Any}[]
            for k in 0:dor
                acheb = adjCoeffs[dor+1-k]
                if norm(acheb) == 0 && dor == 0
                    kind = :zero
                elseif norm(acheb) == 0 && dor > 0
                    kind = :none
                elseif length(acheb) == 1 && feval(acheb, 0) == 1
                    kind = :plus
                elseif length(acheb) == 1 && feval(acheb, 0) == -1
                    kind = :minus
                else
                    kind = :times
                end
                if kind != :none
                    pushfirst!(rowTerms, (jj, k, kind, acheb))
                end
            end
            append!(terms[ii], rowTerms)
        end
    end
    Lstar.blocks = sblocks

    # The operator handle op(x, v1, ..., vn):
    function op(x, v...)
        rows = Any[]
        for ii in 1:ncols
            res = nothing
            for (jj, k, kind, acheb) in terms[ii]
                vj = v[jj]
                dv = k == 0 ? vj : diff(vj, k)
                if kind == :zero
                    t = mtimes(0, dv)
                    res = res === nothing ? t : plus(res, t)
                elseif kind == :plus
                    res = res === nothing ? dv : plus(res, dv)
                elseif kind == :minus
                    res = res === nothing ? uminus(dv) : minus(res, dv)
                else
                    t = times(acheb, dv)
                    res = res === nothing ? t : plus(res, t)
                end
            end
            push!(rows, res)
        end
        return ncols > 1 ? _linop_vcat(rows...) : rows[1]
    end
    return Lstar, op
end

# Adjoint boundary conditions (port of the subfunction adjointBCs).
function _linopAdjoint_adjointBCs(L, bcType)
    dom = L.domain
    DOR = getDiffOrder(L)
    dor = vec(maximum(DOR, dims = 1))
    nout, nin = size(L)
    Cstar = L.constraint
    bcOpL = nothing
    bcOpR = nothing
    bcOpM = nothing
    funs = Cstar.functional
    nbcs = _lc_isemptyfunc(funs) ? 0 : size(funs, 1)
    nadjbcs = 2 * sum(dor) - nbcs

    if bcType == "periodic"
        bcOpM = "periodic"
        return Cstar, bcOpL, bcOpR, bcOpM
    end

    # Compute the boundary conditions as a matrix acting on the end values:
    fU = nothing
    endValsL = zeros(0, 0)
    endValsR = zeros(0, 0)
    E = eye(nin)
    # (MATLAB: warning('off', 'all') around this loop.)
    with_warnings_off("all") do
        for ii in 1:nin
            U = chebpoly(collect(0:2*dor[ii]-1), dom)
            bRows = Any[]
            for jj in 1:nin
                push!(bRows, mtimes(E[jj, ii], U))
            end
            bCol = _linop_vcat(bRows...)
            if nbcs == 0
                newCols = 0 .* _asmat(feval(bCol, dom[1]))
            else
                newCols = _asmat(mtimes(funs, bCol))
            end
            fU = fU === nothing ? newCols : [fU newCols]
            Ul = rowmat(feval(U, dom[1]))
            Ur = rowmat(feval(U, dom[2]))
            for jj in 1:dor[ii]-1
                U = diff(U)
                Ul = [Ul; rowmat(feval(U, dom[1]))]
                Ur = [Ur; rowmat(feval(U, dom[2]))]
            end
            endValsL = _blkdiag(endValsL, Ul)
            endValsR = _blkdiag(endValsR, Ur)
        end
    end
    endVals = [endValsL; endValsR]
    B = permutedims(permutedims(endVals) \ permutedims(fU))

    # Check the BCs are linearly independent:
    if rank(B) != nbcs
        cheb_error("CHEBFUN:LINOP:adjoint:boundaryconditions",
                   "Boundary conditions of L are not linearly independent.")
    end

    # Determine the BC types (0 left, 1 right, 2 mixed):
    B = _linop_rref(B)
    B[abs.(B .- 1) .< 10 * eps()] .= 1
    B[abs.(B) .< 10 * eps()] .= 0
    sd = sum(dor)

    # Null space of B:
    F = qr(Matrix(permutedims(B)))
    qB = F.Q * Matrix{Float64}(I, size(B, 2), size(B, 2))
    nulB = permutedims(qB[:, nbcs+1:end])
    nulB = _linop_rref(nulB)

    # Compute the boundary matrices of the operator (the concomitant):
    compML = Matrix{Any}(undef, nout, nin)
    compMR = Matrix{Any}(undef, nout, nin)
    for ii in 1:nout, jj in 1:nin
        b = L.blocks[ii, jj]
        compML[ii, jj] = _linopAdjoint_compmat(dom[1], toCoeff(b))
        compMR[ii, jj] = _linopAdjoint_compmat(dom[2], toCoeff(b))
    end
    compM = _blkdiag(-_disc_cell2mat(compML), _disc_cell2mat(compMR))

    # Adjoint boundary conditions:
    Bstar = nulB * compM
    Bstar = _linop_rref(Bstar)
    Bstar[abs.(Bstar .- 1) .< 10 * eps()] .= 1
    Bstar[abs.(Bstar) .< 10 * eps()] .= 0
    starTypes = 2 .* ones(Int, nadjbcs)
    for ii in 1:nadjbcs
        if maximum(abs.(Bstar[ii, 1:sd])) == 0
            starTypes[ii] = 1
        elseif maximum(abs.(Bstar[ii, sd+1:end])) == 0
            starTypes[ii] = 0
        end
    end
    ind = sortperm(starTypes; alg = MergeSort)
    starTypes = starTypes[ind]
    Bstar = Bstar[ind, :]

    # The BC handles:
    bcOpL, bcOpR, bcOpM, rowsL, rowsR, rowsM = _linopAdjoint_bcHandles(Bstar, starTypes, dor, dom)

    # The constraints of the adjoint (the linearization of the BCs: left
    # conditions, right conditions, then mixed conditions):
    Cstar = linopConstraint()
    for row in (rowsL..., rowsR..., rowsM...)
        Cstar = append(Cstar, _linopAdjoint_bcFunctional(row, nin, dom), 0)
    end
    return Cstar, bcOpL, bcOpR, bcOpM
end

# The functional of one adjoint boundary condition: `row` is a list of
# (variable, derivative order, coefficient, point) terms.
function _linopAdjoint_bcFunctional(row, nin, dom)
    blocks = Any[functionalBlock_zero(dom) for _ in 1:nin]
    started = falses(nin)
    for (jj, k, b, pt) in row
        term = mtimes(functionalBlock_feval(pt, dom), operatorBlock_diff(dom, k))
        term = b == 1 ? term : mtimes(b, term)
        blocks[jj] = started[jj] ? plus(blocks[jj], term) : term
        started[jj] = true
    end
    return _chebmatrix_horzcat(blocks...)
end

# Port of the subfunction bcHandles: closures for the adjoint BCs.  Also
# returns the terms of each condition (for the constraint functionals).
function _linopAdjoint_bcHandles(Bstar, starTypes, diffOrders, dom)
    lpt = dom[1]
    rpt = dom[2]
    nvars = length(diffOrders)
    nbcs = size(Bstar, 1)
    nin = div(size(Bstar, 2), 2)

    # The terms of each condition: (variable, derivative order, coefficient,
    # evaluation point or nothing).
    Bstg = [Tuple{Int,Int,Float64,Any}[] for _ in 1:nbcs]
    rowsFun = [Tuple{Int,Int,Float64,Float64}[] for _ in 1:nbcs]
    for ii in 1:nbcs
        for (half, off, pt) in ((:left, 0, lpt), (:right, nin, rpt))
            evalPt = starTypes[ii] == 2 ? pt : nothing
            for jj in 1:nvars
                stride = off + (jj - 1) * diffOrders[max(jj - 1, 1)]
                for kk in 1:diffOrders[jj]
                    b = Bstar[ii, stride+kk]
                    if b != 0
                        push!(Bstg[ii], (jj, kk - 1, b, evalPt))
                        # (The point at which a left/right condition is
                        # evaluated by the linearization.)
                        fpt = starTypes[ii] == 2 ? pt : (starTypes[ii] == 0 ? lpt : rpt)
                        push!(rowsFun[ii], (jj, kk - 1, b, fpt))
                    end
                end
            end
        end
    end

    function evalRow(terms, v)
        res = nothing
        for (jj, k, b, pt) in terms
            dv = k == 0 ? v[jj] : diff(v[jj], k)
            if pt !== nothing
                dv = feval(dv, pt)
            end
            t = b == 1 ? dv : (dv isa Number ? b * dv : mtimes(b, dv))
            res = res === nothing ? t : (res isa Number && t isa Number ? res + t : plus(res, t))
        end
        return res
    end

    inds = collect(1:nbcs)
    indsL = inds[starTypes .== 0]
    indsR = inds[starTypes .== 1]
    indsM = inds[starTypes .== 2]

    makeOp(idx) = function (v...)
        vals = Any[evalRow(Bstg[i], v) for i in idx]
        return length(vals) > 1 ? _linop_vcat(vals...) : vals[1]
    end
    bcOpL = isempty(indsL) ? nothing : makeOp(indsL)
    bcOpR = isempty(indsR) ? nothing : makeOp(indsR)
    bcOpM = nothing
    if !isempty(indsM)
        opM = makeOp(indsM)
        bcOpM = (x, v...) -> opM(v...)
    end
    return bcOpL, bcOpR, bcOpM, rowsFun[indsL], rowsFun[indsR], rowsFun[indsM]
end

# Port of the subfunction compmat: the matrix of the boundary terms of the
# operator with coefficients `coeffs` at the point x.
function _linopAdjoint_compmat(x, coeffs)
    cf_all = coeffs isa AbstractChebMatrix ? coeffs.blocks : coeffs
    n = length(cf_all) - 1
    if n == 0
        return fill(0.0, 1, 1)
    end
    A = zeros(n, n)
    for kk in n:-1:1
        cf = cf_all[n-kk+1]
        for ii in 0:kk-1
            for jj in 0:kk-1-ii
                if ii + jj <= kk - 1
                    A[ii+1, jj+1] = A[ii+1, jj+1] +
                        (-1)^(kk - ii - 1) * binomial(kk - ii - 1, jj) *
                        feval(diff(cf, kk - ii - jj - 1), x)
                end
            end
        end
    end
    return A
end

"""
    R = _linop_rref(A)

Reduced row echelon form by Gauss-Jordan elimination with partial pivoting
and the tolerance `max(size(A))*eps*norm(A, Inf)` (the textbook algorithm
of MATLAB's RREF).
"""
function _linop_rref(A::AbstractMatrix)
    A = Matrix{Float64}(A)
    m, n = size(A)
    tol = max(m, n) * eps() * opnorm(A, Inf)
    i = 1
    j = 1
    while i <= m && j <= n
        # Find value and index of largest element in the remainder of column j.
        p = argmax(abs.(A[i:m, j]))
        pval = abs(A[i+p-1, j])
        k = p + i - 1
        if pval <= tol
            # The column is negligible, zero it out.
            A[i:m, j] .= 0
            j += 1
        else
            # Swap i-th and k-th rows.
            A[[i, k], j:n] = A[[k, i], j:n]
            # Divide the pivot row by the pivot element.
            A[i, j:n] = A[i, j:n] ./ A[i, j]
            # Subtract multiples of the pivot row from all the other rows.
            for r in [1:i-1; i+1:m]
                A[r, j:n] = A[r, j:n] .- A[r, j] .* A[i, j:n]
            end
            i += 1
            j += 1
        end
    end
    return A
end
