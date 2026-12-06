# Port of @chebop2/mldivide.m, solvepde.m and denseSolve.m.

"""
    u = mldivide(N::ChebOp2, f, args...)      (u = N \\ f)

Solve CHEBOP2 partial differential equations (port of @chebop2/mldivide.m,
a wrapper for `solvepde`).  See `solvepde`.
"""
const _Chebop2Rhs = Union{Number,SeparableApprox,ChebFun,Function}

mldivide(N::ChebOp2, @nospecialize(f::_Chebop2Rhs), varargin...) = solvepde(N, f, varargin...)

Base.:\(N::ChebOp2, f::_Chebop2Rhs) = mldivide(N, f)

"""
    u = solvepde(N::ChebOp2, f)
    u = solvepde(N, f, m, n)
    u = solvepde(N, f, m)
    u = solvepde(N, f, m, Inf)
    u = solvepde(N, f, Inf, n)

Solve the linear partial differential equation N(u) = f (port of
@chebop2/solvepde.m); `solvepde(N, f)` is equivalent to `N \\ f`.  `f` may be
a CHEBFUN2, a number, a function of (x, y) or a CHEBFUN (a univariate
righthand side, with a warning).

`solvepde(N, f, m, n)` solves the PDE with a discretization size of m x n;
`solvepde(N, f, m)` uses m x m.  `solvepde(N, f, m, Inf)` solves the PDE
adaptively in the 2nd variable and with a discretization size of m in the
1st; `solvepde(N, f, Inf, n)` adaptively in the 1st variable and with size
n in the 2nd; `solvepde(N, f, Inf, Inf)` is `solvepde(N, f)`.

For further details about the PDE solver, see: A. Townsend and S. Olver,
The automatic solution of partial differential equations using a global
spectral method, J. Comput. Phys., 299 (2015), pp. 106-123.
"""
Base.@nospecializeinfer function solvepde(N::ChebOp2, @nospecialize(f), varargin...)
    nargin = 2 + length(varargin)

    # Try and make a CHEBFUN2 out of right hand side.
    if f isa ChebFun
        f1 = f
        f = (x, y) -> _chebop2_scalar(feval(f1, x)) + 0 * y
        cheb_warn("CHEBFUN:CHEBOP2:solvepde:rhs", "Univariate righthand side.")
    end
    if f isa Number
        f1 = f
        f = (x, y) -> f1 + 0 * x
    end

    # Go get stuff we will need:
    rect = getfield(N, :domain)
    f = chebfun2(f, rect)
    pref = chebfunpref()
    tol = max(pref.cheb2Prefs.chebfun2eps, 1e-14) # Be gentle!
    maxDiscretise_x = 2 * pref.cheb2Prefs.maxRank # Use maxRank to get maxDisc.
    maxDiscretise_y = maxDiscretise_x
    minsample = 9

    isdbl(v) = v isa Real
    # Find out what grid to start on, and which directions to do adaptivity.
    local m, n, adaptive_x, adaptive_y
    if nargin == 3 && isdbl(varargin[1])
        # Nonadaptive solve with an m-by-m discretization.
        m = varargin[1]
        n = m
        adaptive_x = 0
        adaptive_y = 0
        maxDiscretise_x = n + 1
        maxDiscretise_y = m + 1
    elseif nargin == 4 && isdbl(varargin[1]) && !isinf(varargin[1]) &&
           isdbl(varargin[2]) && !isinf(varargin[2])
        # Nonadaptive solve with an m-by-n discretization.
        m = varargin[1]
        n = varargin[2]
        adaptive_x = 0
        adaptive_y = 0
        maxDiscretise_x = n + 1
        maxDiscretise_y = m + 1
    elseif nargin == 4 && isdbl(varargin[1]) && !isinf(varargin[1]) && isinf(varargin[2])
        # Adaptive solve in the horizontal variable, nonadaptive in the
        # other.  (An m-by-inf discretization.)
        m = varargin[1]
        n = minsample
        adaptive_x = 1
        adaptive_y = 0
        maxDiscretise_y = m + 1
    elseif nargin == 4 && isdbl(varargin[2]) && !isinf(varargin[2]) && isinf(varargin[1])
        # Adaptive solve in the vertical variable, nonadaptive in the other.
        # (An inf-by-n discretization.)
        n = varargin[2]
        m = minsample
        adaptive_x = 0
        adaptive_y = 1
        maxDiscretise_x = n + 1
    elseif nargin == 2 || (nargin == 4 && isinf(varargin[2]) && isinf(varargin[1]))
        # This code does the solver with adaptive calls in both the x- and
        # y-direction.
        n = minsample
        m = minsample
        adaptive_x = 1
        adaptive_y = 1
    else
        cheb_error("CHEBFUN:CHEBOP2:solvepde:syntax", "Unrecognized input syntax.")
    end

    # Check if the discreizations make sense:
    if abs(mround(n) - n) > 0 || abs(mround(m) - m) > 0
        cheb_error("CHEBFUN:CHEBOP2:solvepde:discSize", "Discretization size should be an integer.")
    end
    m = Int(m)
    n = Int(n)

    # Adaptive solver.
    Resolved_x = false
    Resolved_y = false
    Resolved = Resolved_x & Resolved_y

    # Should we check the resolution of the BCs?
    bctype, _ = chebop2_checkBC(N, 2, 2)

    local X
    while !Resolved && m < maxDiscretise_y && n < maxDiscretise_x
        # Solve PDE, return an m x n matrix of coefficients:
        X = chebop2_denseSolve(N, f, m, n)
        old_m = m
        old_n = n

        if mtrue(adaptive_y)
            # Resolved in y-direction?
            Resolved_y, m = _chebop2_resolveCheck(permutedims(X), old_m, old_n, tol,
                                                  getfield(N, :lbc), getfield(N, :rbc), bctype)
        else
            Resolved_y = true
        end

        if mtrue(adaptive_x)
            # Resolved in x-direction?
            Resolved_x, n = _chebop2_resolveCheck(X, old_n, old_m, tol,
                                                  getfield(N, :dbc), getfield(N, :ubc), bctype)
        else
            Resolved_x = true
        end

        # Update tolerances:
        tol = _chebop2_updateTolerance(tol, m, n)

        # Resolved in both directions:
        Resolved = Resolved_x & Resolved_y

        # Check we do not have NANs/INFs:
        if any(v -> isnan(v) || isinf(v), X)
            cheb_error("CHEBFUN:CHEBOP2:solvepde:nanInf", "Nonunique solution to PDE.")
        end
    end

    # Did we stop without resolving:
    if m >= maxDiscretise_y || n >= maxDiscretise_x
        cheb_warn("CHEBFUN:CHEBOP2:solvepde:maxDisc",
                  "Maximum discretization reached. Solution may not be accurate.")
    end

    # Truncate at the end:
    X = _chebop2_cutTrailingCoefficients(X)

    # Form a CHEBFUN2 object to represent the solution:
    return chebfun2(X, rect, "coeffs")
end

# Basic Resolution check:
function _chebop2_resolveCheck(coeffs, m, n, tol, lbc, rbc, bctype)
    tail = mmax(abs.(coeffs[:, end-8:end]))
    Resolved = mtrue(tail .< 20 * m * tol)

    # Check resolution of the Dirichlet BCs
    if bctype == 1
        lval = transpose([(-1.0)^k for k in 0:n-1]) * coeffs
        lbc_cfs = vec(chebcoeffs(lbc, m))
        rval = ones(1, n) * coeffs
        rbc_cfs = vec(chebcoeffs(rbc, m))
        Resolved = Resolved & (norm(vec(lval') - lbc_cfs) < tol) & (norm(vec(rval') - rbc_cfs) < tol)
    end

    # If unresolved, then increase the grid:
    if !Resolved
        newDisc = 2^(floor(Int, log2(m)) + 1) + 1
    else
        newDisc = m
    end
    return Resolved, newDisc
end

# Increase tolerance so that weak corner singularities cause less of a
# problem.
function _chebop2_updateTolerance(tol, m, n)
    # Increase tolerance on large grids:
    if max(m, n) > 250
        tol = max(tol, 1e-11)
    end
    return tol
end

# [TODO]: Do we want to do this? Bad effects for hyperbolic/parabolic PDEs.
# (The truncation is commented out in MATLAB.)
_chebop2_cutTrailingCoefficients(X) = X

"""
    X = chebop2_denseSolve(N, f, m, n)

Given a fixed discretisation size, solve the differential equation using a
dense solver (port of the static method chebop2.denseSolve): returns the
m x n matrix of Chebyshev coefficients of the solution.  Uses the fast
Poisson solver for the Laplace operator with Dirichlet conditions, a direct
solve for rank-1 operators, a generalized Sylvester solver (Bartels-Stewart,
or MATLAB's LYAP) for rank-2 operators, and a dense Kronecker product system
otherwise.
"""
function chebop2_denseSolve(N::ChebOp2, f, m, n)
    # Check if we can use the fast Poisson solver:
    bctype, g = chebop2_checkBC(N, m, n)
    local X
    if _chebop2_isPoisson(N) && bctype == 1
        u = chebfun2_poisson(f + getfield(N, :rhs), g, m, n)
        X = coeffs2(u, m, n)
    else
        # Use the general PDE solver

        # Construct discretisation for PDE:
        CC, RHS, bb, gg, Px, Py, xsplit, ysplit = chebop2_discretize(N, f, m, n)

        # Rank-1 PDE operator.
        if size(CC, 1) == 1
            # We can do this one in our sleep:
            A = CC[1, 1]
            B = CC[1, 2]
            Y = A \ RHS
            X = permutedims(B \ permutedims(Y))
            X = _chebop2_imposeBoundaryConditions(X, bb, gg, Px, Py, m, n)

        # Rank-2 PDE operator.
        elseif size(CC, 1) == 2
            # Extract out generalized matrix equation:
            A = CC[1, 1]
            B = CC[1, 2]
            C = CC[2, 1]
            D = CC[2, 2]

            # Don't solve for subproblems if we have lots of bcs on one edge:
            if any(b -> minimum(size(_chebop2_emptymat(b))) > 1, bb)
                xsplit = 0
                ysplit = 0
            end

            # xsplit and ysplit tell the solver if it is possible to solve
            # subproblems. Wrap in a try-catch statement in case LYAP is not
            # on the MATLAB path.
            try
                if mtrue(xsplit) || mtrue(ysplit)
                    # Solve AXB^T + CXD^T = RHS, by doing subproblems:
                    X = chebop2_bartelsStewart(A, B, C, D, RHS, xsplit, ysplit)
                else
                    # Solve AXB^T + CXD^T = RHS with MATLAB LYAP command:
                    Cd = Matrix(C)
                    Bd = Matrix(B)
                    X = lyap(Cd \ Matrix(A), transpose(Bd \ Matrix(D)),
                             -permutedims(Bd \ permutedims(Cd \ RHS)))
                end
            catch err
                err isa InterruptException && rethrow()
                # Solve AXB^T + CXD^T = RHS:
                X = chebop2_bartelsStewart(A, B, C, D, RHS, xsplit, ysplit)
            end

            # QZ in bartelsStewart solver can return small complex part.
            # Make it real.
            if norm(vec(imag(X)), Inf) < msqrt(eps())
                X = real(X)
            end

            # Impose the boundary conditions:
            X = _chebop2_imposeBoundaryConditions(X, bb, gg, Px, Py, m, n)

            # Quick check that nothing was singular:
            if any(v -> isnan(v) || isinf(v), X)
                cheb_error("CHEBFUN:CHEBOP2:denseSolve:nanInf", "Nonunique solution to PDE.")
            end

        # Rank-k > 2 PDE operator.
        else
            # Do full n^2 by n^2 matrix kronecker product.
            # Make massive mn by mn matrix.
            sz = size(CC[1, 1], 1) * size(CC[1, 2], 2)
            if sz > 65^2
                cheb_error("CHEBFUN:CHEBOP2:denseSolve:unresolved1",
                           "Solution was unresolved on a 65 by 65 grid.")
            end

            # Form the massive mn by mn matrix.
            T = promote_type(Float64, map(eltype, CC)...)
            A = spzeros(T, sz, sz)
            for jj in 1:size(CC, 1)
                A = A + kron(sparse(CC[jj, 2]), sparse(CC[jj, 1]))
            end

            # Vectorize the rhs.
            b = vec(RHS)

            # Solve linear system:
            X = A \ b

            # Avoid filling the memory:
            if maximum(size(X)) > 4000
                cheb_error("CHEBFUN:CHEBOP2:denseSolve:unresolved2", "Unresolved for n > 4000.")
            end

            # Unvectorize.
            X = reshape(X, size(CC[1, 1], 1), size(CC[1, 2], 2))

            # Impose linear constraints:
            X = _chebop2_imposeBoundaryConditions(X, bb, gg, Px, Py, m, n)
        end
    end
    return X
end

_chebop2_emptymat(::Nothing) = zeros(0, 0)
_chebop2_emptymat(A) = A

# IMPOSEBOUNDARYCONDITIONS imposes the boundary condition on the solution
#
# X = solution with conditions,
# bb = cell array of linear constraints,
# gg = cell array of data,
# Px = permutation matrix, identifying the nonsingular block in left/right bcs,
# Py = permutation matrix, identifying the nonsingular block in top/bottom bcs,
# m = discretization size in 2nd variable,
# n = discretization size in 1st variable.
function _chebop2_imposeBoundaryConditions(X, bb, gg, Px, Py, m, n)
    X = Matrix(X)
    sz2(b) = b === nothing ? 0 : size(b, 2)
    # Recombine in the boundary conditions.
    cs = sz2(bb[3]) + sz2(bb[4])
    rs = sz2(bb[1]) + sz2(bb[2])
    By = _chebop2_tr(_chebop2_vcat(_chebop2_tr(bb[3]), _chebop2_tr(bb[4])))
    Gy = _chebop2_tr(_chebop2_vcat(_chebop2_tr(gg[3]), _chebop2_tr(gg[4])))

    if !isempty(By)
        By = transpose(Py) * By # Gy = Gy * Py;
        X12 = transpose(By[1:cs, :]) \ (transpose(Gy[rs+1:size(X, 2)+rs, :]) -
                                        transpose(By[cs+1:size(X, 1)+cs, :]) * X)
        X = [X12; X]
    end

    Bx = _chebop2_tr(_chebop2_vcat(_chebop2_tr(bb[1]), _chebop2_tr(bb[2])))
    Gx = _chebop2_tr(_chebop2_vcat(_chebop2_tr(gg[1]), _chebop2_tr(gg[2])))

    if !isempty(Bx)
        Bx = transpose(Px) * Bx # Gx = Px.' * Gx;
        X2 = permutedims(transpose(Bx[1:rs, :]) \ (transpose(Gx[1:size(X, 1), :]) -
                                                   transpose(Bx[rs+1:size(X, 2)+rs, :]) * transpose(X)))
        X = [X2 X]
    end

    # Pad with zeros coefficients:
    if size(X, 1) < m
        X = [X; zeros(eltype(X), m - size(X, 1), size(X, 2))]
    end
    if size(X, 2) < n
        X = [X zeros(eltype(X), size(X, 1), n - size(X, 2))]
    end

    # Permute back to original solution:
    if !isempty(Px)
        X = X * transpose(Px)
    end
    if !isempty(Py)
        X = Py * X
    end
    return Matrix(X)
end

# ISPOISSON   Determine if the PDO represents Poisson's equation.
function _chebop2_isPoisson(N::ChebOp2)
    op = getfield(N, :coeffs)
    op === nothing && return false     # (MATLAB [] has size 0 x 0)
    if _chebop2_iscell(op)
        op = _chebop2_cell2mat(op)
        if op === nothing
            return false
        end
    end

    # TODO: For now, this only allows N = a*u_{xx} + b*u_{yy} with a = b = 1.
    #       The fast Poisson solver can probably handle any constants a, b,
    #       though.
    m, n = size(op, 1), size(op, 2)
    return m >= 3 && n >= 3 && count(!iszero, op) == 2 && op[3, 1] == 1 && op[1, 3] == 1
end
