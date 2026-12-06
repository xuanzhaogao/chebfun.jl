# Port of @chebop/chebop.m: the CHEBOP constructor, the property set methods
# (set.domain, set.lbc, set.rbc, set.bc, set.op, set.init), isempty, hasbc and
# the private getFunArgs.

"""
    N = chebop()
    N = chebop(op)
    N = chebop(op, dom)
    N = chebop(a, b)                 # empty operator on [a, b]
    N = chebop(dom)                  # empty operator on the domain dom
    N = chebop(op, dom, bc)
    N = chebop(op, dom, lbc, rbc)
    N = chebop(op, dom, bc, init)
    N = chebop(op, dom, lbc, rbc, init)

Port of the MATLAB CHEBOP constructor.  `op` is a function of the
independent variable and the unknown(s), e.g. `(x, u) -> diff(u, 2) + x.*u`,
`u -> diff(u, 2) - exp(u)`, `(x, u, v) -> [diff(u) - v; diff(v) + u]`, or
`(x, u) -> [diff(u[1]) - u[2]; diff(u[2]) + u[1]]` (CHEBMATRIX syntax: MATLAB
`u{k}` is `u[k]`).  The default domain is `cheboppref().domain` ([-1, 1]).

Boundary conditions (as in MATLAB):

* `N.lbc` / `N.rbc`: a number or vector (values of `u, u', u'', ...` at the
  endpoint for scalar problems; values of the unknowns for first-order
  systems), `"dirichlet"`, `"neumann"`, or a function of the unknowns, e.g.
  `u -> diff(u) - 2`, `(u, v) -> [u - 1; v]`, whose values at the endpoint
  are set to zero.
* `N.bc`: a number/vector or `"dirichlet"`/`"neumann"` (applied at both
  ends), `"periodic"`, or a function of `(x, u, ...)` returning conditions
  that evaluate to scalars, e.g. `(x, u) -> [u(0) - 1; sum(u)]`.

Solve with `N \\ rhs` (see [`mldivide`](@ref), [`solvebvp`](@ref),
[`solveivp`](@ref)); apply with `N(u)`.

Anonymous operators and boundary conditions use elementwise `*`, `/`, and
`^` by default (see `chebop_vectorizeOp`). Set `N.vectorize = false` before
assigning a function to keep its original operators.
"""
Base.@nospecializeinfer function chebop(@nospecialize(varargin...))
    nargin = length(varargin)
    # Get current CHEBOPPREF settings
    p = cheboppref()

    N = ChebOp(Float64[], nothing, nothing, nothing, nothing, nothing, nothing,
               nothing, nothing, nothing, nothing, true, nothing)
    # Should anonymous functions automatically be vectorized?
    setfield!(N, :vectorize, Bool(p.vectorize))

    if nargin == 0
        return N
    end

    op = varargin[1]
    dom = nargin >= 2 ? varargin[2] : nothing

    # No domain passed:
    if nargin < 2
        if !isnumeric_op(op)
            # Get default domain from CHEBOPPREF():
            dom = p.domain
        else
            # DOM was passed, but no OP.
            dom = op
            op = nothing
        end
    elseif nargin == 2
        if isnumeric_op(op)
            dom = [vec(collect(op)); vec(collect(dom))]
            op = nothing
        elseif length(dom) < 2
            cheb_error("CHEBFUN:CHEBOP:setDomain:length",
                       "Domain input argument only contains one element.")
        end
    end

    # String parsing of op
    if op isa AbstractString
        op = _chebop_str2op(op)
    end

    # Assign operator and domain:
    N.op = op

    # Ensure that the domain is a row vector, not a column vector:
    if !_chebop_isrowdomain(dom)
        cheb_error("CHEBOP:CHEBOP:domain",
                   "The vector specifying the domain of a CHEBOP\n" *
                   "should be a row vector of length greater than 1.")
    end

    # Assign the domain:
    N.domain = dom

    # Assign BCs and INIT if they were passed:
    if nargin == 3
        # CHEBOP(OP, DOM, BC):
        N.bc = varargin[3]
    elseif nargin == 4
        rbcIn = varargin[4]
        if rbcIn isa Function || rbcIn isa AbstractString || rbcIn isa Symbol ||
                isnumeric_op(rbcIn) || rbcIn === nothing
            # CHEBOP(OP, DOM, LBC, RBC):
            N.lbc = varargin[3]
            N.rbc = rbcIn
        else
            # CHEBOP(OP, DOM, BC, INIT):
            N.bc = varargin[3]
            N.init = rbcIn
        end
    elseif nargin >= 4
        # CHEBOP(OP, DOM, LBC, RBC, INIT):
        N.lbc = varargin[3]
        N.rbc = varargin[4]
        N.init = varargin[5]
    end

    return N
end

# MATLAB requires the domain to be a row vector of length > 1 (Julia
# vectors are accepted as well).
_chebop_isrowdomain(dom::AbstractVector{<:Real}) = length(dom) > 1
_chebop_isrowdomain(dom::AbstractMatrix{<:Real}) = size(dom, 1) == 1 && size(dom, 2) > 1
_chebop_isrowdomain(dom) = false

# String operators (CHEBOP('u'' + u')) are converted with the stringParser
# (group ad): MATLAB evaluates the string returned by
# stringParser.str2anon(op, 'bvp', 'de'); stringParser_anon2fun is the Julia
# counterpart of that EVAL.
function _chebop_str2op(str::AbstractString)
    anF = stringParser_str2anon(str, "bvp", "de")
    return stringParser_anon2fun(anF)
end

Base.copy(N::ChebOp) = shallowcopy(N)

# ------------------------------------------------------------ set methods --
Base.@nospecializeinfer function Base.setproperty!(N::ChebOp, s::Symbol, @nospecialize(val))
    # A saved callback can be assigned to another operator with its own domain.
    if s in _CHEBOP_CALLBACK_FIELDS && val isa _ChebopCallback
        val = val.callback
    end
    if s === :domain
        _chebop_setDomain!(N, val)
    elseif s === :lbc
        _chebop_setLbc!(N, val)
    elseif s === :rbc
        _chebop_setRbc!(N, val)
    elseif s === :bc
        _chebop_setBc!(N, val)
    elseif s === :op
        _chebop_setOp!(N, val)
    elseif s === :init
        _chebop_setInit!(N, val)
    elseif s === :vectorize
        setfield!(N, :vectorize, Bool(val))
    elseif s === :numVars
        setfield!(N, :numVars, _isemptyval(val) ? nothing : Int(val))
    else
        setfield!(N, s, _chebop_empty2nothing(val))
    end
    return val
end

# MATLAB [] -> nothing.
_chebop_empty2nothing(v) = v
_chebop_empty2nothing(v::AbstractArray) = isempty(v) ? nothing : v
_chebop_empty2nothing(v::AbstractString) = isempty(v) ? nothing : String(v)
_chebop_empty2nothing(v::Symbol) = String(v)

"""CHEBOP.SET.DOMAIN: ensure that N.DOMAIN is a row vector."""
function _chebop_setDomain!(N::ChebOp, val)
    if !_chebop_isrowdomain(val)
        cheb_error("CHEBOP:SET:domain",
                   "The vector specifying the domain of a CHEBOP\n" *
                   "should be a row vector of length greater than 1.")
    end
    setfield!(N, :domain, Float64.(vec(collect(val))))
    return N
end

# strcmp(N.bc, 'periodic') (false for non-strings).
_chebop_isperiodic(bc) = bc isa AbstractString && bc == "periodic"
# strcmpi(bc, 'periodic')
_chebop_isperiodici(bc) = (bc isa AbstractString || bc isa Symbol) &&
                          lowercase(String(bc)) == "periodic"

"""CHEBOP.SET.LBC: set the left boundary condition (parsed with parseBC)."""
Base.@nospecializeinfer function _chebop_setLbc!(N::ChebOp, @nospecialize(val))
    val = _chebop_empty2nothing(val)
    setfield!(N, :lbc, parseBC(N, val, "lrbc"))
    setfield!(N, :lbcShow, val)
    # Clear periodic boundary conditions if they were present
    if _chebop_isperiodic(N.bc)
        N.bc = nothing
    end
    return N
end

"""CHEBOP.SET.RBC: set the right boundary condition (parsed with parseBC)."""
Base.@nospecializeinfer function _chebop_setRbc!(N::ChebOp, @nospecialize(val))
    val = _chebop_empty2nothing(val)
    setfield!(N, :rbc, parseBC(N, val, "lrbc"))
    setfield!(N, :rbcShow, val)
    # Clear periodic boundary conditions if they were present
    if _chebop_isperiodic(N.bc)
        N.bc = nothing
    end
    return N
end

"""
CHEBOP.SET.BC: set the constraints.  A number / vector or the keywords
'dirichlet' / 'neumann' set N.LBC and N.RBC (and clear N.BC); 'periodic'
clears N.LBC and N.RBC; a struct may have fields left, right, other.
"""
Base.@nospecializeinfer function _chebop_setBc!(N::ChebOp, @nospecialize(val))
    val = _chebop_empty2nothing(val)
    if val isa MStruct
        if isfield(val, :left)
            setfield!(N, :lbc, parseBC(N, val.left, "lrbc"))
        end
        if isfield(val, :right)
            setfield!(N, :rbc, parseBC(N, val.right, "lrbc"))
        end
        if isfield(val, :other)
            setfield!(N, :bc, parseBC(N, val.other, "bc"))
            setfield!(N, :bcShow, val)
        end
    elseif _chebop_isperiodici(val)
        N.lbc = nothing
        N.rbc = nothing
        setfield!(N, :bc, "periodic")
        setfield!(N, :bcShow, val)
    elseif val === nothing || val isa AbstractString || val isa Symbol || isnumeric_op(val)
        # V4 style keywords and numeric settings are understood to apply to
        # both ends.
        setfield!(N, :bc, nothing)
        setfield!(N, :bcShow, nothing)
        if !_isemptyval(val)
            result = parseBC(N, val, "bc")
            N.lbc = result
            setfield!(N, :lbcShow, val)
            N.rbc = result
            setfield!(N, :rbcShow, val)
        end
    else
        # A proper function was supplied.
        setfield!(N, :bc, parseBC(N, val, "bc"))
        setfield!(N, :bcShow, val)
    end
    return N
end

"""CHEBOP.SET.OP: set the differential equation part of a CHEBOP."""
Base.@nospecializeinfer function _chebop_setOp!(N::ChebOp, @nospecialize(val))
    val = _chebop_empty2nothing(val)
    if val === nothing
        # We can always assign an empty operator
        setfield!(N, :op, nothing)
    elseif val isa Function
        # If the function is not identical to its vectorized form, we
        # vectorize it (assuming that property is turned on):
        if N.vectorize
            val = chebop_vectorizeOp(val)
        end
        # Assign the operator
        setfield!(N, :op, val)
    elseif val isa AbstractVector || val isa Tuple
        cheb_error("CHEBFUN:CHEBOP:setOp:type",
                   "Specifying differential equation as a cell of anonymous \n" *
                   "functions is no longer supported. Please use the syntax \n" *
                   "   N.op = (x,u,v) -> [diff(u,2) + v; ...]\ninstead of \n" *
                   "   N.op = [(x,u,v) -> diff(u) + v; (x,u,v) -> ...]")
    else
        cheb_error("CHEBFUN:CHEBOP:setOp:type",
                   "Unknown type of argument for .op field of a chebop.")
    end
    return N
end

"""CHEBOP.SET.INIT: set the initial guess for a nonlinear CHEBOP."""
function _chebop_setInit!(N::ChebOp, val)
    val = _chebop_empty2nothing(val)
    # Did we get a horizontally concatenated initial guess?
    if (val isa ChebFun || val isa Quasimatrix) && numColumns(val) > 1
        val = chebmatrix(reshape(collect(Any, vec(mat2cell(val))), :, 1))
        cheb_warn("CHEBFUN:CHEBOP:setInit:vertcat",
                  "Passing a horizontally concatenated initial guess is " *
                  "deprecated, and might not be supported in future " *
                  "versions of Chebfun. Please use vertical concatenation " *
                  "for initial guesses.")
    end
    setfield!(N, :init, val)
    return N
end

"""
    isempty(N::ChebOp)

TRUE if the DOMAIN, OP, LBC, RBC, BC and INIT fields are all empty.
"""
Base.isempty(N::ChebOp) = isempty(N.domain) && _isemptyval(N.op) && _isemptyval(N.lbc) &&
    _isemptyval(N.rbc) && _isemptyval(N.bc) && _isemptyval(N.init)

"""
    hasbc(N::ChebOp)

TRUE if N has a non-empty RBC, BC or INIT field (sic, as in MATLAB).
"""
hasbc(N::ChebOp) = !_isemptyval(N.rbc) || !_isemptyval(N.bc) || !_isemptyval(N.init)

# Port of the private method getFunArgs: the input argument list of N.op.
# Julia closures have no source string; the argument names are taken from
# the lowered code where available (used for display only).
function _chebop_getFunArgs(N::ChebOp)
    _isemptyval(N.op) && return ""
    return _chebop_argnames(N.op)
end

Base.@nospecializeinfer function _chebop_argnames(@nospecialize(f))
    try
        ms = methods(f)
        length(ms) == 1 || return ""
        m = first(ms)
        names = Base.method_argnames(m)[2:end]
        return join(String.(names), ",")
    catch
        return ""
    end
end

# ------------------------------------------------ function-handle helpers --
"""
    _chebop_nargin(f)

MATLAB `nargin(f)` for a function handle: the number of arguments of a
Julia function (negative, -(number of fixed arguments + 1), for functions
with varargs, as MATLAB gives for `@(x, varargin)`).  For functions with
several methods the largest fixed count is returned.
"""
Base.@nospecializeinfer function _chebop_nargin(@nospecialize(f))
    f === nothing && return 0
    ms = try
        collect(methods(f))
    catch
        return 0
    end
    isempty(ms) && return 0
    counts = Int[]
    for m in ms
        n = m.nargs - 1
        push!(counts, m.isva ? -n : n)
    end
    if all(==(counts[1]), counts)
        return counts[1]
    end
    fixed = filter(>=(0), counts)
    return isempty(fixed) ? minimum(counts) : maximum(fixed)
end

"""
    _chebop_withnargs(n, g)

A closure with exactly `n` arguments that calls `g` (so that `nargin` of the
result is `n`; MATLAB builds such wrappers with `eval`).  `n < 0` gives a
varargs function.
"""
function _chebop_withnargs(n::Integer, g)
    n == 0 && return () -> g()
    n == 1 && return (a) -> g(a)
    n == 2 && return (a, b) -> g(a, b)
    n == 3 && return (a, b, c) -> g(a, b, c)
    n == 4 && return (a, b, c, d) -> g(a, b, c, d)
    n == 5 && return (a, b, c, d, e) -> g(a, b, c, d, e)
    n == 6 && return (a, b, c, d, e, f) -> g(a, b, c, d, e, f)
    n == 7 && return (a, b, c, d, e, f, h) -> g(a, b, c, d, e, f, h)
    n == 8 && return (a, b, c, d, e, f, h, i) -> g(a, b, c, d, e, f, h, i)
    n == 9 && return (a, b, c, d, e, f, h, i, j) -> g(a, b, c, d, e, f, h, i, j)
    n == 10 && return (a, b, c, d, e, f, h, i, j, k) -> g(a, b, c, d, e, f, h, i, j, k)
    n == 11 && return (a, b, c, d, e, f, h, i, j, k, l) -> g(a, b, c, d, e, f, h, i, j, k, l)
    n == 12 && return (a, b, c, d, e, f, h, i, j, k, l, m) -> g(a, b, c, d, e, f, h, i, j, k, l, m)
    n == -1 && return (args...) -> g(args...)
    n == -2 && return (a, args...) -> g(a, args...)
    n == -3 && return (a, b, args...) -> g(a, b, args...)
    n == -4 && return (a, b, c, args...) -> g(a, b, c, args...)
    n < 0 && return (args...) -> g(args...)
    cheb_error("CHEBFUN:CHEBOP:withnargs:tooMany",
               "Operators with more than 12 arguments are not supported.")
end

"""
    _chebop_maxIndexUsed(f, argpos)

Largest constant index `k` in `u[k]` expressions on argument number
`argpos` of the function `f` (0 if none), found in the lowered code of `f`.
This is the Julia counterpart of the regular expression on FUNC2STR(N.OP)
in MATLAB's CHEBOP/NUMVARS (`u{k}` syntax).
"""
Base.@nospecializeinfer function _chebop_maxIndexUsed(@nospecialize(f), argpos::Integer)
    cis = try
        code_lowered(f)
    catch
        return 0
    end
    length(cis) == 1 || return 0
    ci = cis[1]
    slot = argpos + 1
    kmax = 0
    for stmt in ci.code
        kmax = max(kmax, _chebop_scanGetindex(stmt, slot))
    end
    return kmax
end

function _chebop_scanGetindex(ex, slot)
    ex isa Expr || return 0
    k = 0
    if ex.head === :call && length(ex.args) == 3
        fn = ex.args[1]
        isgetindex = (fn isa GlobalRef && fn.name === :getindex) || fn === :getindex
        a = ex.args[2]
        isslot = (a isa Core.SlotNumber && a.id == slot) ||
                 (a isa Core.Argument && a.n == slot)
        idx = ex.args[3]
        if isgetindex && isslot && idx isa Integer
            k = Int(idx)
        end
    end
    for a in ex.args
        k = max(k, _chebop_scanGetindex(a, slot))
    end
    return k
end
