# Port of @chebop2/chebop2.m (constructor), set.m, get.m, subsasgn.m,
# subsref.m, display.m, laplace.m and setupLaplace.m.

"""
    N = chebop2(op)
    N = chebop2(op, [a, b, c, d])
    N = chebop2([a, b, c, d])

CHEBOP2 class for representing linear partial differential operators (port
of @chebop2/chebop2.m).  Class used to solve linear PDEs defined on
rectangular domains that have unique and globally smooth solutions.

`chebop2(u -> op(u))` constructs an operator N representing the operator
given in `op` acting on functions of two variables on [-1,1] x [-1,1].
`chebop2(u -> op(u), [a, b, c, d])` constructs an operator N acting on
functions of two variables defined on [a,b] x [c,d].
`chebop2((x, y, u) -> op(x, y, u), ...)` constructs a variable coefficient
PDE operator.  If a partial differential operator is constant coefficient,
the `u -> ...` notation is recommended as it is more efficient.
`chebop2(dom)` is the identity operator on the domain `dom`.

Boundary conditions are imposed via the syntax `N.lbc`, `N.rbc`, `N.ubc`
and `N.dbc` (or `N.bc` for all four).

Example 1 (Poisson with zero Dirichlet conditions):

    N = chebop2(u -> diff(u, 2, 1) + diff(u, 2, 2))
    N.bc = 0
    u = N \\ 1

Example 2 (Helmholtz equation with gravity):

    N = chebop2((x, y, u) -> laplacian(u) - 10 * y .^ 2 .* u, [-1, 1, -3, 0])
    N.bc = 1
    u = N \\ 0

Example 3 (Klein-Gordon equation):

    N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2) + 5 * u, [-1, 1, 0, 3])
    N.lbc = 0; N.rbc = 0
    N.dbc = (x, u) -> [u - exp(-30 * x^2); diff(u)]
    u = N \\ 0

For further details about the PDE solver, see: A. Townsend and S. Olver,
The automatic solution of partial differential equations using a global
spectral method, J. Comput. Phys., 299 (2015), pp. 106-123.

Warning: This PDE solver is an experimental feature.  CHEBOP2 cannot do
nonlinear problems.
"""
Base.@nospecializeinfer function chebop2(@nospecialize(varargin...))
    N = ChebOp2()

    # Get CHEBFUN2 preferences.
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps

    # If empty input arguments then return an empty CHEBOP2 object.
    if isempty(varargin)
        return N
    end

    # What domain is the operator defined on?
    local dom
    if length(varargin) > 1
        ends = varargin[2]   # Second argument should be a domain.
        if length(ends) == 4
            ends = Float64.(vec(collect(ends)))
            # Valid domain?
            if ends[2] - ends[1] > 0 && ends[4] - ends[3] > 0
                dom = ends
            else
                cheb_error("CHEBFUN:CHEBOP2:chebop2:emptyDomain", "Empty domain.")
            end
        else
            cheb_error("CHEBFUN:CHEBOP2:chebop2:badDomain",
                       "Argument should be a domain given by four doubles.")
        end
    else
        if varargin[1] isa Function
            # Pick the default domain.
            rect1 = [-1.0, 1.0]
            rect2 = [-1.0, 1.0]
            dom = [rect1; rect2]
        elseif varargin[1] isa Union{Number,AbstractArray{<:Number}}
            # Set up identity operator on the domain.
            return chebop2(u -> u, varargin[1])
        else
            cheb_error("CHEBFUN:CHEBOP2:chebop2:badArg",
                       "First argument is not an operator or domain.")
        end
    end

    # First argument in the constructor is the operator. If the operator is
    # univariate then it's a constant coefficient PDE, otherwise assume it is
    # a variable coefficient.
    local A, fh
    if varargin[1] isa Function
        fh = varargin[1]
        nargs = _chebop2_nargin(fh)

        if nargs == 1   # The PDE has constant coefficients.
            # Trust that the user has formed the CHEBFUN2 objects outside of
            # CHEBOP2.

            # Extract out rhs:
            x = chebfun2((x, y) -> x, dom)
            RHS = fh(0 * x)
            # In this case, the RHS must be a constant chebfun2.
            if norm(RHS) > 0
                fh0 = fh
                fh = u -> fh0(u) - RHS
                setfield!(N, :rhs, -RHS)             # store for later.
            else
                setfield!(N, :rhs, 0)
            end

            u = adchebfun2(chebfun2((x, y) -> x * y, dom))
            v = fh(u)
            # If the PDO has constant coefficients then convert to double:
            A = _chebop2_cell2mat(v.jacobian)
            if A === nothing
                # PDO has variable coefficients, keep them in a cell array:
                A = v.jacobian
            else
                A = permutedims(A)   # (MATLAB .')
            end

        elseif nargs == 2
            cheb_error("CHEBFUN:CHEBOP2:chebop2:badOp1", "Did you intend to have @(x,y,u)?")
        elseif nargs == 3
            # The coefficients of the PDE are now variable coefficient.

            # Setup a chebfun2 on the right domain
            u = adchebfun2(chebfun2((x, y) -> x * y, dom))
            x = chebfun2((x, y) -> x, dom)
            y = chebfun2((x, y) -> y, dom)

            # Extract out rhs:
            RHS = fh(x, y, 0 * x)
            # The RHS is a chebfun2. Check if it is the zero. Do not change
            # function handle unless we have to because we want the user to
            # be able to see the PDO untouched if possible.
            if norm(RHS) > 0
                fh0 = fh
                fh = (x, y, u) -> fh0(x, y, u) - RHS
                setfield!(N, :rhs, -RHS)             # store for later.
            else
                setfield!(N, :rhs, 0)
            end

            # Apply it to the operator.
            v = fh(x, y, u)
            A = v.jacobian  # Cell array of variable coefficients.

            # If we have a variable coefficient PDO, then compute the
            # separable representation immediately. We need it now.
            cellU, matS, cellV = chebop2_separableFormat(A, size(A, 2), size(A, 1), dom)
            setfield!(N, :U, cellU)
            setfield!(N, :S, matS)
            setfield!(N, :V, cellV)
        else
            cheb_error("CHEBFUN:CHEBOP2:chebop2:badOp2", "Operator should be @(u) or @(x,y,u).")
        end
    else
        cheb_error("CHEBFUN:CHEBOP2:chebop2:badOp3", "First argument should be an operator")
    end

    # Often the coefficients are obtained with small rounding errors and it
    # is important to remove the very small non-zero ones to have rank(A)
    # correct.
    if _chebop2_iscell(A)
        A = copy(A)
        # (MATLAB loops over jj = size(A, 1), kk = size(A, 2) only, i.e.,
        # the last entry.)
        for jj in size(A, 1)
            for kk in size(A, 2)
                if A[jj, kk] isa Number && abs(A[jj, kk]) < 10 * tol
                    A[jj, kk] = 0
                end
            end
        end
    else
        A = Matrix(A)
        A[abs.(A) .< 10 * tol] .= 0
    end

    # Construct CHEBOP2 object. The boundary conditions will be given later.
    setfield!(N, :domain, dom)
    setfield!(N, :op, fh)
    setfield!(N, :coeffs, A)

    # Calculate xorder and yorder of PDE.
    # Find the differential order of the PDE operator.
    local xdifforder, ydifforder
    if _chebop2_iscell(A)
        xdifforder = size(A, 2) - 1
        ydifforder = size(A, 1) - 1
    elseif minimum(size(A)) > 1
        xdifforder = _chebop2_findlast1(vec(sum(abs.(A), dims = 2)) .> 100 * tol)
        ydifforder = _chebop2_findlast1(vec(sum(abs.(A), dims = 1)) .> 100 * tol)
    else
        if size(A, 1) == 1
            ydifforder = length(A) - 1
            xdifforder = 0
        else
            xdifforder = length(A) - 1
            ydifforder = 0
        end
    end
    setfield!(N, :xorder, xdifforder)
    setfield!(N, :yorder, ydifforder)

    # Issue a warning to the user for the first CHEBOP2:
    cheb_warn("CHEBFUN:CHEBOP2:chebop2:experimental",
              "CHEBOP2 is a new experimental feature.\n" *
              "It has not been tested to the same extent as other" *
              "parts of the software.")
    # Turn it off:
    warning_off("CHEBFUN:CHEBOP2:chebop2:experimental")

    return N
end

# MATLAB find(v, 1, 'last') - 1 (with [] - 1 = [] for no match).
function _chebop2_findlast1(v)
    k = findlast(v)
    return k === nothing ? nothing : k - 1
end

# MATLAB iscell for the coefficient/representation fields: a Matrix{Any}
# (cell array) as opposed to a numeric array.
_chebop2_iscell(A) = A isa AbstractArray && !(eltype(A) <: Number)

# MATLAB cell2mat for a cell array of numbers: the numeric matrix, or
# `nothing` if some entry is not a number (MATLAB throws an error there).
function _chebop2_cell2mat(C)
    C isa AbstractArray{<:Number} && return C
    all(x -> x isa Number, C) || return nothing
    T = promote_type(Float64, map(typeof, C)...)
    return T[C[i, j] for i in axes(C, 1), j in axes(C, 2)]
end

# MATLAB nargin(fh) for a function handle: the number of arguments of a
# Julia function (the largest fixed count if it has several methods; -1 for
# varargs functions).
Base.@nospecializeinfer function _chebop2_nargin(@nospecialize(f))
    f isa VecOp && return _chebop2_nargin(f.f)
    ms = try
        collect(methods(f))
    catch
        return 0
    end
    isempty(ms) && return 0
    counts = Int[]
    for m in ms
        push!(counts, m.isva ? -1 : m.nargs - 1)
    end
    all(==(counts[1]), counts) && return counts[1]
    fixed = filter(>=(0), counts)
    return isempty(fixed) ? -1 : maximum(fixed)
end

# MATLAB isempty for the values stored in CHEBOP2 fields.
_chebop2_isempty(x) = _isemptyval(x) || (x isa ChebFun && isempty(x)) ||
                      (x isa SeparableApprox && isempty(x))

# ------------------------------------------------------------------- set ---
"""
    N = set(N::ChebOp2, prop, val, ...)

Set CHEBOP2 properties (port of @chebop2/set.m).  `N.lbc = F` sets left
boundary conditions: if F is a number or a CHEBFUN, then left Dirichlet
conditions with boundary data F are set; if `F = (x, u) -> f(x, u)`, then
the conditions f(x, u) = 0 are set along the left edge.  `N.rbc`, `N.ubc`,
`N.dbc` are the same for the right, top and bottom boundary conditions, and
`N.bc` sets all four.  `N.domain` sets the domain (a vector of length 4),
`N.xorder`, `N.yorder` the differential orders, `N.op` the operator,
`N.U`, `N.S`, `N.V` the low rank representation of the operator.

`set` returns a modified copy; the property syntax `N.lbc = F` modifies `N`.
"""
function set(N::ChebOp2, varargin...)
    N = copy(N)
    propertyArgIn = collect(Any, varargin)
    while length(propertyArgIn) >= 2
        prop = propertyArgIn[1]
        val = propertyArgIn[2]
        propertyArgIn = propertyArgIn[3:end]
        _chebop2_set!(N, prop, val)
    end
    return N
end

function _chebop2_set!(N::ChebOp2, prop, val)
    rect = getfield(N, :domain)
    p = String(prop)
    if p == "dom" || p == "domain"
        if val isa Union{Number,AbstractArray{<:Number}}
            setfield!(N, :domain, Float64.(vec(collect(val))))
        end
    elseif p == "bc"
        setfield!(N, :lbc, chebop2_createBC(val, rect[3:4]))
        setfield!(N, :rbc, getfield(N, :lbc))
        setfield!(N, :ubc, chebop2_createBC(val, rect[1:2]))
        setfield!(N, :dbc, getfield(N, :ubc))
    elseif p == "lbc"
        setfield!(N, :lbc, chebop2_createBC(val, rect[3:4]))
    elseif p == "rbc"
        setfield!(N, :rbc, chebop2_createBC(val, rect[3:4]))
    elseif p == "ubc"
        setfield!(N, :ubc, chebop2_createBC(val, rect[1:2]))
    elseif p == "dbc"
        setfield!(N, :dbc, chebop2_createBC(val, rect[1:2]))
    elseif p == "op"
        if !(val isa Function)
            cheb_error("CHEBFUN:CHEBOP2:set:opType", "Operator must be a function handle.")
        end
        setfield!(N, :op, val)
    elseif p == "xorder"
        setfield!(N, :xorder, val)
    elseif p == "yorder"
        setfield!(N, :yorder, val)
    elseif p == "coeffs"
        setfield!(N, :coeffs, val)
    elseif p == "U"
        setfield!(N, :U, val)
    elseif p == "S"
        setfield!(N, :S, val)
    elseif p == "V"
        setfield!(N, :V, val)
    elseif p == "rhs"
        setfield!(N, :rhs, val)
    else
        cheb_error("CHEBFUN:CHEBOP2:set:unknownProp", "Unknown CHEBOP2 property.")
    end
    return N
end

# SUBSASGN: N.prop = val is a call to SET (boundary conditions are converted
# to CHEBFUNs before a call to MLDIVIDE).
function Base.setproperty!(N::ChebOp2, s::Symbol, val)
    _chebop2_set!(N, s, val)
    return val
end

Base.propertynames(N::ChebOp2, private::Bool = false) = fieldnames(ChebOp2)

# ------------------------------------------------------------------- get ---
"""
    out = get(N::ChebOp2, prop)

GET method for the CHEBOP2 class (port of @chebop2/get.m): returns the
property `prop` ("domain", "op", "lbc", "rbc", "ubc", "dbc", "dim", "scale",
"coeffs", "xorder", "yorder", "U", "S", "V", "rhs") of N.
"""
function get(N::ChebOp2, propName::Union{AbstractString,Symbol})
    s = Symbol(propName)
    if s in fieldnames(ChebOp2)
        # Allow access to any of the properties of F via GET:
        return getfield(N, s)
    end
    cheb_error("CHEBFUN:CHEBOP2:get:propName", "$(propName) is not a valid chebop2 property.")
end

"""isempty(N::ChebOp2): false (a CHEBOP2 object is a 1 x 1 MATLAB object)."""
Base.isempty(N::ChebOp2) = false

# ---------------------------------------------------------------- subsref ---
"""
    A = N(m, n)
    A = N(n)
    v = N(f)

SUBSREF for CHEBOP2 objects (port of @chebop2/subsref.m).  `N(m, n)`
returns an mn x mn matrix representing a discretization of N (sparse if
larger than 100 x 100); `N(n)` is `N(n, n)`.  `N(f)` with a CHEBFUN2 `f`
returns the forward application of N to f (= `N * f`).  `N.prop` returns
the property `prop`.
"""
function (N::ChebOp2)(indx...)
    if length(indx) == 2
        # Return discretisation of size indx{1} x indx{2}.
        n = Int(indx[1])
        m = Int(indx[2])
        CC = chebop2_discretize(N, chebfun2(0), m + 2, n + 2)[1]
        sz = size(CC[1, 1], 1) * size(CC[1, 2], 2)

        # Return as a matrix:
        A = spzeros(promote_type(Float64, map(eltype, CC)...), sz, sz)
        for jj in 1:size(CC, 1)
            A = A + kron(sparse(CC[jj, 1]), sparse(CC[jj, 2]))
        end

        # If the matrix is not too large, convert to full:
        if maximum(size(A)) > 100
            return A
        else
            return Matrix(A)
        end
    elseif length(indx) == 1 && indx[1] isa Number
        # Return a square discretization:
        return N(indx[1], indx[1])
    elseif length(indx) == 1 && indx[1] isa ChebFun2
        # Forward application of a CHEBOP2 to a CHEBFUN2.
        op = getfield(N, :op)
        nargs = _chebop2_nargin(op)
        if nargs == 1
            return op(indx[1])
        elseif nargs == 3
            x = chebfun2((x, y) -> x, getfield(N, :domain))
            y = chebfun2((x, y) -> y, getfield(N, :domain))
            return op(x, y, indx[1])
        else
            cheb_error("CHEBFUN:CHEBOP2:subsref:oparguments",
                       "Unknown number of arguments to differential operator.")
        end
    else
        cheb_error("CHEBFUN:CHEBOP2:subsref:nonnumeric",
                   "Only numeric values and chebfun2 are recognised.")
    end
end

# ---------------------------------------------------------------- display ---
"""
    show(io, N::ChebOp2)

DISPLAY for CHEBOP2 (port of @chebop2/display.m): the rank, domain and
operator, and the boundary conditions.  (Julia cannot print the source of
an anonymous function as MATLAB's func2str does; the function is printed
with `string`.)
"""
function Base.show(io::IO, ::MIME"text/plain", N::ChebOp2)
    dom = getfield(N, :domain)
    op = getfield(N, :op)
    if dom === nothing || op === nothing
        print(io, "    empty chebop2\n")
        return
    end
    # Display the information.
    @printf(io, "chebop2 of rank %u: (linear bivariate operator)\n", rank(N))
    print(io, "         domain               operator  \n")
    @printf(io, "[%3.2g,%3.2g] x [%3.2g,%3.2g]  %s\n", dom[1], dom[2], dom[3], dom[4], string(op))
    _chebop2_printBoundaryConditions(io, getfield(N, :lbc), "left")
    _chebop2_printBoundaryConditions(io, getfield(N, :rbc), "right")
    _chebop2_printBoundaryConditions(io, getfield(N, :ubc), "top")
    _chebop2_printBoundaryConditions(io, getfield(N, :dbc), "bottom")
end
Base.show(io::IO, N::ChebOp2) = print(io, "chebop2")

# Display the boundary conditions.
function _chebop2_printBoundaryConditions(io, BC, string_)
    exists = !_chebop2_isempty(BC)
    if exists
        if BC isa Number
            print(io, string_, " boundary = ", BC)
        elseif BC isa ChebFun
            # Try to convert to a double:
            n = length(BC)
            if n == 1
                val = get(BC, "values")
                val = val isa AbstractArray && !(val isa AbstractArray{<:Number}) ? val[1] : val
                _chebop2_printBoundaryConditions(io, val isa AbstractArray ? val[1] : val, string_)
                return
            end
            print(io, string_, " boundary = function")
        elseif BC isa Function
            print(io, string_, " boundary = ", string(BC))
        elseif BC isa AbstractString
            print(io, string_, " boundary = ", BC)
        end
        print(io, "\n")
    end
end

# ------------------------------------------------------- laplace operators ---
"""
    N = chebop2_setupLaplace(dom)

Construct a CHEBOP2 object for the Laplace operator on the domain `dom`
(port of the static method chebop2.setupLaplace; faster than calling the
CHEBOP2 constructor).
"""
function chebop2_setupLaplace(dom)
    N = chebop2()
    setfield!(N, :domain, Float64.(vec(collect(dom))))
    setfield!(N, :op, u -> lap(u))
    setfield!(N, :coeffs, [0.0 0.0 1.0; 0.0 0.0 0.0; 1.0 0.0 0.0])
    setfield!(N, :xorder, 2)
    setfield!(N, :yorder, 2)
    setfield!(N, :rhs, 0)
    return N
end

"""
    N = chebop2_laplace(dom = [-1, 1, -1, 1])

Construct a CHEBOP2 object for the Laplace operator on DOM (port of
@chebop2/laplace.m).
"""
function chebop2_laplace(dom = nothing)
    N = chebop2()
    if dom !== nothing
        setfield!(N, :domain, Float64.(vec(collect(dom))))
    else
        setfield!(N, :domain, [-1.0, 1.0, -1.0, 1.0])
    end
    setfield!(N, :op, u -> lap(u))
    setfield!(N, :coeffs, [0.0 0.0 1.0; 0.0 0.0 0.0; 1.0 0.0 0.0])
    setfield!(N, :xorder, 2)
    setfield!(N, :yorder, 2)
    setfield!(N, :rhs, 0)
    return N
end
