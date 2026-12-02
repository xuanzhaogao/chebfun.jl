# Boundary conditions of @chebop2: createBC.m, constructBC.m, checkBC.m,
# recoverCoeffs.m (static methods).

"""
    bc = chebop2_createBC(bcArg, ends)

Convert the boundary condition syntax to CHEBFUNs so that
`chebop2_constructBC` can deal with them (port of the static method
chebop2.createBC): numbers and functions of one variable become CHEBFUNs on
`ends`; CHEBFUNs, functions `(x, u) -> ...` and "periodic" are passed on to
the solver.
"""
function chebop2_createBC(bcArg, ends)
    if bcArg isa Function
        nargs = _chebop2_nargin(bcArg)
        if nargs <= 1
            # Convert to a CHEBFUN.
            return chebfun(bcArg, ends)
        elseif nargs == 2
            # This allows for N.lbc = @(x,u) diff(u) - x + 1.
            # We cannot convert this to a CHEBFUN so pass it on to the SOLVER.
            return bcArg
        end
        cheb_error("MATLAB:unassignedOutputs", "Output argument \"bc\" (and possibly others) not assigned a value.")
    elseif bcArg isa Union{Number,AbstractArray{<:Number}}
        # This allows for N.lbc = DOUBLE.
        return chebfun(bcArg, ends)
    elseif bcArg isa ChebFun
        # This allows for N.lbc = CHEBFUN.
        return bcArg
    elseif bcArg isa AbstractString || bcArg isa Symbol
        if lowercase(String(bcArg)) == "periodic"
            # Pass on to SOLVER.
            return "periodic"
        else
            cheb_error("CHEBFUN:CHEBOP2:createBC:word", "Unrecognised boundary condition string.")
        end
    else
        cheb_error("CHEBFUN:CHEBOP2:createBC:type", "Unrecognised boundary condition syntax.")
    end
end

"""
    bcrow, bcvalue = chebop2_constructBC(bcArg, bcpos, een, bcn, dom, scl, order)

Discretize the boundary conditions (port of the static method
chebop2.constructBC).

Inputs: `bcArg` = linear constraint, `bcpos` = position of constraint in the
other variable, `een` = discretization size for bcvalue, `bcn` =
discretization size for bcrow, `dom` = domain of functions that bcArg acts
on, `scl` = length of domain in other variable, `order` = for periodic
constraints only.

Outputs: `bcrow` = discretized constraint, `bcvalue` = matrix of discretized
nonhomogeneous parts of the constraint (satisfying `bcrow.' * X = bcvalue.'`
or `X * bcrow = bcvalue`).
"""
function chebop2_constructBC(bcArg, bcpos, een, bcn, dom, scl, order)
    local bcrow, bcvalue
    if bcArg isa ChebFun
        # Dirichlet conditions are sorted out here:
        if bcpos == -1
            # Dirichlet conditions at x = -1 (or y = -1):
            bcrow = reshape(Float64[(-1.0)^k for k in 0:bcn-1], :, 1)
        elseif bcpos == 1
            # Dirichlet conditions at x = 1 (or y = 1):
            bcrow = ones(bcn, 1)
        else
            # Dirichlet conditions at x = bcpos (or y = bcpos):
            # (a row vector in MATLAB)
            bcrow = reshape(cos.(collect(0:bcn-1) .* acos(bcpos)), 1, :)
        end
        bcvalue = reshape(_chebop2_resize(vec(_chebop2_coeffs(bcArg)), een), :, 1)

    elseif bcArg isa Function
        # More general conditions are sorted out here:
        if _chebop2_nargin(bcArg) == 1
            # This allows the user to do N.lbc = @(u) u - 1, for example.
            bcArg1 = bcArg
            bcArg = (x, u) -> u - bcArg1(x)
        end
        if _chebop2_nargin(bcArg) == 2
            # Assume we have a boundary condition is of the form
            # @(x,u) a*u +b*diff(u) + c*diff(u,2) + ...  + f(x),
            # where a, b, c, ... are constants.

            # Evaluate at a chebfun:
            x = chebfun(t -> t, dom)
            f = bcArg(x, 0 * x)

            # Get sizes, depending how the user creates the bc:
            local fs
            if f isa AbstractChebMatrix
                fs = Any[f.blocks[k] for k in 1:size(f.blocks, 1)]
            elseif f isa AbstractChebfun
                fs = Any[extractColumns(f, k) for k in 1:numColumns(f)]
            else
                fs = Any[f]
            end
            nf = length(fs)

            # Construct f(x):
            vals = Any[]
            for jj in 1:nf
                g = fs[jj]
                # bcvalue = -f as it's going in the RHS:
                cg = vec(_chebop2_coeffs(g))
                push!(vals, -_chebop2_resize(cg, een))
            end
            bcvalue = floatmat(hcat(vals...))

            # Now go find the constants in the boundary conditions:
            L = linearize(chebop(bcArg, dom), nothing, nothing, 0, 0)
            p = chebop2_recoverCoeffs(L)

            # Set up the boundary rows that will impose the linear
            # constraints:
            if p isa AbstractArray && !(p isa AbstractArray{<:Number})
                cols = Any[]
                for jj in 1:length(p)
                    pp = p[jj]
                    col = zeros(bcn)
                    for kk in 1:_chebop2_ncols(pp)
                        c = _chebop2_scalar(feval(extractColumns(pp, kk), bcpos))
                        if abs(c) > 0
                            # Each derivative must be scaled by a factor
                            # depends on the other variable's domain.
                            dx_scaling = mpower(abs(2 / (scl[2] - scl[1])), kk - 1)
                            val = dx_scaling * _chebop2_chebValues(kk - 1, bcn, bcpos)
                            col = col + c * val
                        end
                    end
                    push!(cols, col)
                end
                bcrow = floatmat(hcat(cols...))
            else
                # If it's simple like Dirichlet, quickly set things up:
                bcrow = zeros(bcn, 1)
                c = _chebop2_scalar(feval(p, bcpos))
                if abs(c) > 0
                    val = _chebop2_chebValues(0, bcn, bcpos)
                    bcrow = floatmat(bcrow + c * val)
                end
            end
        else
            cheb_error("MATLAB:unassignedOutputs",
                       "Output argument \"bcrow\" (and possibly others) not assigned a value.")
        end

    elseif bcArg isa AbstractString || bcArg isa Symbol
        # If the boundary conditions are 'periodic' then try and setup the
        # right bcrows.
        if lowercase(String(bcArg)) == "periodic"
            bcrow = zeros(bcn, order)
            bcvalue = zeros(een, order)
            for jj in 1:order
                bcrow[:, jj] = _chebop2_chebValues(jj - 1, bcn, 1) - _chebop2_chebValues(jj - 1, bcn, -1)
            end
        else
            cheb_error("CHEBFUN:CHEBOP2:constructBC:word", "Unrecognised boundary condition string.")
        end
    else
        cheb_error("CHEBFUN:CHEBOP2:constructBC:type", "Unrecognised boundary condition syntax.")
    end
    return bcrow, bcvalue
end

# The Chebyshev coefficients of a CHEBFUN (MATLAB f.coeffs).
function _chebop2_coeffs(f)
    f isa Number && return [f]
    c = get(f, "coeffs")
    if c isa AbstractArray && !(c isa AbstractArray{<:Number})
        c = c[1]
    end
    return c
end

# Number of columns of a CHEBFUN / quasimatrix (MATLAB size(f, 2)).
_chebop2_ncols(f::AbstractChebfun) = numColumns(f)

# A scalar from a 1 x 1 array.
_chebop2_scalar(x::Number) = x
_chebop2_scalar(x::AbstractArray) = x[1]

# Make v of length exact n, by either adding trailing zeros or truncating
# the vector. Return as a column.
function _chebop2_resize(v::AbstractVector, n)
    if length(v) < n
        return [v; zeros(eltype(v), n - length(v))]
    else
        return v[1:n]
    end
end

# CHEBVALUES   Return the values of Chebyshev {T0^(k)(x),..Tn^(k)(x)}, x
# being 1 or -1.
function _chebop2_chebValues(k, n, x)
    x = float(x)
    if k == 0
        return [mpower(x, Float64(j)) for j in 0:n-1]
    else
        # [ll, kk] = meshgrid((0:n-1), (0:k-1));
        ll = repeat(reshape(collect(0.0:n-1), 1, :), k, 1)
        kk = repeat(reshape(collect(0.0:k-1), :, 1), 1, n)
        pr = vec(prod((ll .^ 2 .- kk .^ 2) ./ (2 .* kk .+ 1), dims = 1))
        return [mpower(x, Float64(j)) for j in 1:n] .* pr
    end
end

"""
    bctype, g = chebop2_checkBC(N, m, n)

Check the type of the boundary conditions of the CHEBOP2 `N` (port of the
static method chebop2.checkBC): `bctype = 0` for general boundary
conditions, `bctype = 1` for Dirichlet boundary conditions, in which case
`g` is a CHEBFUN2 (of m x n coefficients) that interpolates the Dirichlet
data.
"""
function chebop2_checkBC(N::ChebOp2, m, n)
    bctype = 0
    g = chebfun2()
    dom = getfield(N, :domain)

    ltype, lbc = _chebop2_getBC(getfield(N, :lbc), dom[3:4])
    rtype, rbc = _chebop2_getBC(getfield(N, :rbc), dom[3:4])
    dtype, dbc = _chebop2_getBC(getfield(N, :dbc), dom[1:2])
    utype, ubc = _chebop2_getBC(getfield(N, :ubc), dom[1:2])

    if all([ltype, rtype, dtype, utype] .== 1) &&
       _chebop2_checkCorners(lbc, rbc, dbc, ubc, dom)
        bctype = 1
        g = _chebop2_interpBC(lbc, rbc, dbc, ubc, m, n, dom)
    end
    return bctype, g
end

# GETBC   Get the type of the boundary condition and it's Dirichlet data (if
# it exists).
function _chebop2_getBC(bc, dom)
    bctype = 0
    bcfun = 0
    if !_chebop2_isempty(bc)
        if bc isa ChebFun
            # Scalars, chebfuns, and single-argument function handles are
            # converted to chebfuns before this stage and are always
            # Dirichlet.
            bctype = 1
            bcfun = bc
        elseif bc isa Function
            # The form is @(x,u) = a*u + b*diff(u) + c*diff(u,2) + ... + f(x)
            if _chebop2_nargin(bc) == 2
                # Determine f(x)
                x = chebfun(t -> t, dom)
                f = bc(x, 0 * x)
                # If f(x) is a chebmatrix, then this cannot be Dirichlet
                if f isa ChebFun
                    # Check that the linear operator is Dirichlet
                    L = linearize(chebop(bc, dom), nothing, nothing, 0, 0)
                    if mtrue(L.diffOrder .== 0)
                        # Find the constants in the operator
                        p = chebop2_recoverCoeffs(L)
                        if size(p, 1) == 1 && size(p, 2) == 1
                            # The boundary condition is Dirichlet
                            # Move the constants to the right-hand side
                            bctype = 1
                            bcfun = rdivide(uminus(f), p[1])
                        end
                    end
                end
            end
        end
    end
    return bctype, bcfun
end

# CHECKCORNERS   Check that the Dirichlet data match at the corners.
function _chebop2_checkCorners(lbc, rbc, dbc, ubc, dom)
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps
    ev(f, x) = _chebop2_scalar(feval(f, x))
    match = abs(ev(lbc, dom[3]) - ev(dbc, dom[1])) +
            abs(ev(lbc, dom[4]) - ev(ubc, dom[1])) +
            abs(ev(rbc, dom[3]) - ev(dbc, dom[2])) +
            abs(ev(rbc, dom[4]) - ev(ubc, dom[2]))
    return match < 100 * msqrt(tol)
end

# INTERPBC   Compute a chebfun2 that interpolates the boundary data.
function _chebop2_interpBC(lbc, rbc, dbc, ubc, m, n, dom)
    lbc_cfs = vec(chebcoeffs(lbc, m))
    rbc_cfs = vec(chebcoeffs(rbc, m))
    dbc_cfs = vec(chebcoeffs(dbc, n))
    ubc_cfs = vec(chebcoeffs(ubc, n))

    T = promote_type(Float64, eltype(lbc_cfs), eltype(rbc_cfs), eltype(dbc_cfs), eltype(ubc_cfs))
    G = zeros(T, m, n)
    G[1, :] = (ubc_cfs + dbc_cfs) / 2
    G[2, :] = (ubc_cfs - dbc_cfs) / 2
    G[1:2, 1] = (rbc_cfs[1:2] + lbc_cfs[1:2]) / 2 - vec(msum(G[1:2, 3:2:end], 2))
    G[1:2, 2] = (rbc_cfs[1:2] - lbc_cfs[1:2]) / 2 - vec(msum(G[1:2, 4:2:end], 2))
    G[3:end, 1] = (rbc_cfs[3:end] + lbc_cfs[3:end]) / 2
    G[3:end, 2] = (rbc_cfs[3:end] - lbc_cfs[3:end]) / 2

    return chebfun2(G, dom, "coeffs")
end

"""
    p = chebop2_recoverCoeffs(L)

Recover coefficient functions of a linear operator (port of the static
method chebop2.recoverCoeffs).  For a LINOP `L` (or a linear CHEBOP),
returns the matrix (MATLAB cell array) `p` such that `p[j, k]` is the
CHEBFUN (with one column per derivative order) of coefficients of the
block L_{j,k}:

    L_{j,k} u = p[j,k](:,1)*u + p[j,k](:,2)*u' + ... + p[j,k](:,M+1)*u^(M).
"""
function chebop2_recoverCoeffs(L)
    # Convert to linop if input is a chebop. (But don't overwrite input as
    # it's more efficient to evaluate the chebop .op than the linearised
    # .oparray!)
    L2 = (L isa AbstractChebMatrix) ? L : linop(L)

    # Initialize:
    s = size(L2)                       # Determine the size of the system,
    m = L2.diffOrder                   # and the difforder.
    m = m isa Number ? fill(m, 1, 1) : m
    dom = L2.domain
    x = chebfun(t -> t, dom, 2)        # Construct linear function on the domain,
    x0 = chebfun(0, dom)               # and the zero function.
    p = Matrix{Any}(nothing, s[1], s[2])  # Initialise output.
    applyL(args) = _chebop2_blocks(mtimes(L, _chebop2_vars(args)), s[1])
    p0 = applyL([x0 for k in 1:s[2]])     # Compute non-autonomous component.

    # The main routine:
    for hh in 1:s[2]                  # Loop over each of the dependent variables.
        x0l = [x0 for k in 1:hh-1]    # Set dep vars to the left to zero.
        x0r = [x0 for k in 1:s[2]-hh] # Set dep vars to the right to zero.
        p1 = applyL([x0l; 1 + 0 * x; x0r])  # Evaluate all equations for [0 ... 1 ... 0]
        p1 = [p1[ll] - p0[ll] for ll in 1:s[1]]  # Subtract non-autonomous component.
        cols = [Any[p1[ll]] for ll in 1:s[1]]     # Loop over equations and assign.
        xk = Any[x]                               # Update indep var to x.
        for kk in 1:maximum(m[:, hh])             # Loop over each x^k.
            tmp = applyL([x0l; xk[kk]; x0r])      # Evaluate for u = [0 ... x^k ... 0].
            tmp = [tmp[ll] - p0[ll] for ll in 1:s[1]]
            for ll in 1:s[1]                      # Loop over each equation.
                if kk > m[ll, hh]                 # No coeffs of this order here.
                    continue
                end
                col = tmp[ll]                     # Assign the ll-th equation.
                for jj in 1:kk                    # Extract the lower-order terms.
                    col = col - times(cols[ll][kk+1-jj], xk[jj])
                    col = simplify(col)           # Simplify.
                end
                push!(cols[ll], col)
            end
            push!(xk, rdivide(times(x, xk[end]), kk + 1))  # Update indep var to x^k/k!
        end
        for ll in 1:s[1]
            p[ll, hh] = length(cols[ll]) == 1 ? cols[ll][1] : hcat(cols[ll]...)
        end
    end
    return p
end

# The argument of L*[u1 u2 ...]: one CHEBFUN or a CHEBMATRIX of variables.
_chebop2_vars(args) = length(args) == 1 ? args[1] : chebmatrix(reshape(Any[args...], :, 1))

# The rows of the result of L*u (a CHEBMATRIX, a CHEBFUN or numbers).
function _chebop2_blocks(r, n)
    if r isa AbstractChebMatrix
        return Any[r.blocks[k] for k in 1:n]
    elseif r isa AbstractArray
        return Any[r[k] for k in 1:n]
    end
    return Any[r]
end
