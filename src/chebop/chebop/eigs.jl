# Port of @chebop/eigs.m, eig.m, expm.m, matrix.m, null.m, svds.m,
# polyeigs.m and wronskian.m.

# Replace (or append) the CHEBOPPREF in an argument list.
function _chebop_setPrefArg(args::Vector{Any}, isPrefGiven::Bool, prefs)
    args = copy(args)
    if isPrefGiven
        args[end] = prefs
    else
        push!(args, prefs)
    end
    return args
end

_chebop_prefArg(varargin) =
    (!isempty(varargin) && varargin[end] isa ChebopPref) ? (varargin[end], true) :
    (cheboppref(), false)

"""
    D = eigs(N[, B][, k][, sigma][, prefs])
    V, D = eigs(N, ...; nargout = 2)

Port of CHEBOP/EIGS: selected eigenvalues (and eigenfunctions) of a linear
CHEBOP `N` with homogeneous boundary conditions; `B` is an optional second
CHEBOP for the generalized problem `N*u = lambda*B*u`, `k` the number of
eigenvalues (default 6), `sigma` a target ("LM", "SM", "LR", "SR", "LI",
"SI" or a number).  The LINOP problem is solved by LINOP/EIGS.  For scalar
problems the eigenfunctions are an array-valued CHEBFUN.
"""
function eigs(N::ChebOp, varargin...; nargout::Int = 1)
    # Did the user give a CHEBOPPREF?
    prefs, isPrefGiven = _chebop_prefArg(varargin)

    # Linearize and check whether the chebop is linear:
    linCheck = true
    L, _, isLinear, u0 = linearize(N, N.init, nothing, linCheck; nargout = 4)
    if !all(isLinear)
        cheb_error("CHEBFUN:CHEBOP:eigs:nonlinear",
                   "The input operator appears to be nonlinear.\n" *
                   "EIGS() supports only linear CHEBOP instances.")
    end

    args = collect(Any, varargin)

    # Support for generalised problems:
    if !isempty(args) && args[1] isa ChebOp
        paramReshape = false
        B, _, isLinearB = linearize(args[1], u0, nothing, linCheck, paramReshape; nargout = 3)
        if !all(isLinearB)
            cheb_error("CHEBFUN:CHEBOP:eigs:nonlinear",
                       "The second input operator appears to be nonlinear.\n" *
                       "EIGS() supports only linear CHEBOP instances.")
        end
        args[1] = B
    end

    # Determine the discretization:
    prefs = determineDiscretization(N, length(L.domain), prefs)

    # Clear boundary conditions if the discretization uses periodic
    # functions (since if we're using periodic basis functions, the boundary
    # conditions will be satisfied by construction).
    tech = returnTech(prefs.discretization)
    if isPeriodicTech(tech())
        _, L = clearPeriodicBCs(N, L)
    end

    # Add the preferences to the arguments:
    args = _chebop_setPrefArg(args, isPrefGiven, prefs)

    # Call LINOP/EIGS.
    out = eigs(L, args...; nargout = nargout)

    # Return a CHEBFUN rather than a CHEBMATRIX for scalar problems:
    if nargout > 1 && out[1] isa AbstractChebMatrix
        u = out[1]
        if size(u) == (1, 1)
            u = u.blocks[1]
        end
        out = (u, out[2:end]...)
    end
    return out
end

"""
    eig(N::ChebOp)

Port of CHEBOP/EIG: not supported; use EIGS.
"""
eig(N::ChebOp, varargin...) =
    cheb_error("CHEBFUN:CHEBOP:eig:useEIGS",
               "Use EIGS to find selected eigenvalues of a linear operator.")

"""
    u = expm(N, t, u0[, prefs])

Port of CHEBOP/EXPM: the solution of `u_t = N(u)` at time(s) `t` with
initial condition `u0` (the boundary conditions of the linear CHEBOP `N`
are imposed), computed by LINOP/EXPM.  `expm(N)` (deprecated) returns a
CHEBOP mapping `u0` to the solution at time 1.
"""
function expm(N::ChebOp, t = nothing, u0 = nothing, prefs = cheboppref())
    nargin = 1 + (t !== nothing) + (u0 !== nothing)
    prefs === nothing && (prefs = cheboppref())

    # Check whether the chebop is linear:
    L, _, fail = linop(N; nargout = 3)
    if fail
        cheb_error("CHEBFUN:CHEBOP:expm:nonlin",
                   "The operator appears to be nonlinear.\n" *
                   "EXPM() supports only linear CHEBOP instances.")
    end

    # Determine the discretization.
    prefs = determineDiscretization(N, length(L.domain), prefs)

    # Clear boundary conditions if the discretization uses periodic functions:
    tech = returnTech(prefs.discretization)
    if isPeriodicTech(tech())
        N, L = clearPeriodicBCs(N, L)
    end

    if nargin >= 3
        # Call LINOP/EXPM:
        return expm(L, t, u0, prefs)
    else
        cheb_warn("CHEBFUN:CHEBOP:expm:deprecated",
                  "The E = expm(L) syntax is deprecated and may not behave as expected.\n" *
                  "Please review EXPM documentation for details.")
        return chebop(u -> expm(L, 1, u, prefs), N.domain)
    end
end

"""
    A = matrix(N, n[, prefs])
    A = matrix(N, n, "oldschool")

Port of CHEBOP/MATRIX: the discretization matrix of a linear CHEBOP (with
boundary and continuity conditions) of size `n` on each subinterval (see
LINOP/MATRIX).
"""
function matrix(N::ChebOp, varargin...; nargout::Int = 1)
    # Did the user give a CHEBOPPREF?
    prefs = nothing
    isPrefGiven = false
    for item in varargin
        if item isa ChebopPref
            prefs = item
            isPrefGiven = true
        end
    end
    if !isPrefGiven
        prefs = cheboppref()
    end

    # Convert the chebop to a linop:
    L_linop, _, fail = linop(N; nargout = 3)
    if fail
        cheb_error("CHEBFUN:CHEBOP:matrix:nonlinear",
                   "Matrix expansion is only allowed for linear CHEBOP objects.")
    end

    # Determine the discretization:
    prefs = determineDiscretization(N, L_linop, prefs)

    # Derive the continuity conditions:
    L_linop = deriveContinuity(L_linop)

    if length(varargin) > 1 && (varargin[2] isa AbstractString || varargin[2] isa Symbol) &&
            lowercase(String(varargin[2])) == "oldschool"
        return with_warnings_off("CHEBFUN:LINOP:feval:deprecated") do
            feval(L_linop, varargin...)
        end
    else
        args = collect(Any, varargin)
        if isPrefGiven
            idx = findlast(v -> v isa ChebopPref, args)
            args[idx] = prefs
        else
            push!(args, prefs)
        end
        return matrix(L_linop, args...; nargout = nargout)
    end
end

"""
    v = null(N[, prefs][, nullity])

Port of CHEBOP/NULL: an orthonormal basis of the null space of the linear
CHEBOP `N` (with its boundary conditions), computed by LINOP/NULL.
"""
function null(N::ChebOp, prefs = nothing, nullity = nothing)
    if prefs === nothing
        prefs = cheboppref()
    elseif !(prefs isa ChebopPref)
        nullity = prefs
        prefs = cheboppref()
    end

    # Convert to a linop:
    L, _, fail = linop(N; nargout = 3)
    if fail
        cheb_error("CHEBFUN:CHEBOP:null:nonlinear",
                   "The operator appears to be nonlinear.\n" *
                   "NULL() supports only linear CHEBOP instances.")
    end

    # Determine the discretization:
    prefs = determineDiscretization(N, L, prefs)

    # Call LINOP/NULL:
    v = null(L, prefs, nullity)

    # Return a CHEBFUN for scalar problems:
    if v isa AbstractChebMatrix && size(v, 1) == 1
        v = chebfun(v)
    end
    return v
end

"""
    S = svds(N[, k][, sigma][, prefs])
    U, S, V = svds(N, ...; nargout = 3)

Port of CHEBOP/SVDS: selected singular values (and singular functions) of a
linear CHEBOP with endpoint or periodic boundary conditions, computed by
LINOP/SVDS.
"""
function svds(N::ChebOp, varargin...; nargout::Int = 1)
    # Did the user give a CHEBOPPREF?
    prefs, isPrefGiven = _chebop_prefArg(varargin)

    # Check the type of the boundary conditions:
    bcType = getBCType(N)
    if bcType != "bvp" && bcType != "periodic"
        cheb_error("CHEBFUN:CHEBOP:svds:bcs",
                   "SVDS only supports periodic or endpoint boundary conditions.")
    end

    # Linearize and check whether the chebop is linear:
    linCheck = true
    L, _, isLinear, u0 = linearize(N, N.init, nothing, linCheck; nargout = 4)
    if !all(isLinear)
        cheb_error("CHEBFUN:CHEBOP:svds:nonlinear",
                   "The input operator appears to be nonlinear.\n" *
                   "SVDS() supports only linear CHEBOP instances.")
    end

    # Determine the discretization:
    prefs = determineDiscretization(N, length(L.domain), prefs)

    # Clear boundary conditions if the discretization uses periodic functions:
    tech = returnTech(prefs.discretization)
    if isPeriodicTech(tech())
        _, L = clearPeriodicBCs(N, L)
    end

    # Add the BC type and the preferences to the arguments:
    args = collect(Any, varargin)
    if isPrefGiven
        args[end] = bcType
        push!(args, prefs)
    else
        push!(args, bcType)
        push!(args, prefs)
    end

    # Call LINOP/SVDS:
    return svds(L, args...; nargout = nargout)
end

"""
    polyeigs(A, B, ..., k)

Port of CHEBOP/POLYEIGS: polynomial eigenvalue problems are not supported
for CHEBOPs (only `polyeigs(A, B)`, which is EIGS).
"""
function polyeigs(A::ChebOp, varargin...; nargout::Int = 1)
    varargin = (A, varargin...)
    isChebop = Bool[v isa ChebOp for v in varargin]
    if length(varargin) > 2 && any(isChebop[3:end])
        cheb_error("CHEBFUN:CHEBOP:polyeigs:notSupported",
                   "CHEBOP/POLYEIGS() is not currently supported.")
    else
        return eigs(varargin...; nargout = nargout)
    end
end

"""
    w = wronskian(N, f1, f2, ...)

Port of CHEBOP/WRONSKIAN: the Wronskian of the CHEBFUNs `f1, f2, ...` with
respect to the linear CHEBOP `N` (see LINOP/WRONSKIAN).
"""
function wronskian(N::ChebOp, varargin...)
    L, _, fail = linop(N; nargout = 3)
    if fail # Throw an error if the operator is not linear.
        cheb_error("CHEBFUN:CHEBOP:wronskian:nonlinear",
                   "WRONSKIAN() only support linear operators.")
    end
    return wronskian(L, varargin...)
end
