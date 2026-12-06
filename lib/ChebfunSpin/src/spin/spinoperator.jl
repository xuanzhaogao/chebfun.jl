# Port of @spinoperator/spinoperator.m, feval.m and subsref.m.
# Copyright 2017 by The University of Oxford and The Chebfun Developers.

copy(S::SpinOperator) = shallowcopy(S)

function Base.getproperty(S::SpinOperator, name::Symbol)
    if name === :numVars
        return _spinoperator_nargin(S.lin)
    elseif name === :nonlinearPartCoeffs
        return _spinoperator_nonlinearPartCoeffs(S)
    elseif name === :nonlinearPartVals
        return _spinoperator_nonlinearPartVals(S)
    end
    return getfield(S, name)
end

function Base.propertynames(S::SpinOperator, private::Bool = false)
    fields = (fieldnames(typeof(S))..., :numVars)
    return private ? (fields..., :nonlinearPartCoeffs, :nonlinearPartVals) : fields
end

Base.@nospecializeinfer function Base.setproperty!(S::SpinOperator, name::Symbol, @nospecialize(value))
    if name === :domain || name === :tspan
        setfield!(S, name, value === nothing ? Float64[] : _spinop_domainvec(value))
    else
        setfield!(S, name, value)
    end
    return value
end

_spinoperator_nargin(f) = _chebop_nargin(f)
Base.@nospecializeinfer _spinoperator_nargin(@nospecialize(f::VecOp)) = _chebop_nargin(f.f)
_spinoperator_call(f, args...) = f(args...)
_spinoperator_call(f::VecOp, args...) = f.f(args...)

# MATLAB removes diff(...) from the function handle text, preserving the
# nondifferential expression and captures. In Julia, replace the same calls
# in the lowered body while leaving the closure's bindings intact.
_spinoperator_value(u, _) = u
_spinoperator_value(u) = u

# Qualified names lower to getproperty calls, potentially through several
# modules. Resolve module bindings without evaluating other expressions.
function _spinoperator_resolveBinding(target, code)
    target isa Core.SSAValue && return _spinoperator_resolveBinding(code[target.id], code)
    if target isa GlobalRef && isdefined(target.mod, target.name)
        return getglobal(target.mod, target.name)
    elseif target isa Expr && target.head === :call && length(target.args) == 3 &&
            target.args[1] == GlobalRef(Base, :getproperty) && target.args[3] isa QuoteNode
        mod = _spinoperator_resolveBinding(target.args[2], code)
        name = target.args[3].value
        mod isa Module && name isa Symbol && isdefined(mod, name) && return getglobal(mod, name)
    end
    return target
end

Base.@nospecializeinfer function _spinoperator_splitDiff(@nospecialize(N))
    N isa VecOp && return _spinoperator_splitDiff(N.f)
    N === diff && return (1, identity)
    N = chebop_vectorizeOp(N)
    original = N isa _ChebopVectorized ? N.original : N
    ms = methods(original)
    length(ms) == 1 || return (0, N)
    method = only(ms)
    code = N isa _ChebopVectorized ? copy(N.body.code) : Base.uncompressed_ast(method)
    code isa Core.CodeInfo || return (0, N)
    order = nothing
    for k in eachindex(code.code)
        stmt = code.code[k]
        stmt isa Expr && stmt.head === :call || continue
        _spinoperator_resolveBinding(stmt.args[1], code.code) === diff || continue
        m = length(stmt.args) == 2 ? 1 : stmt.args[3]
        m isa Integer && m >= 0 ||
            cheb_error("SPINOP:nonlin:diffOrder", "Use a nonnegative integer literal for the nonlinear differentiation order.")
        order === nothing || order == m ||
            cheb_error("SPINOP:nonlin:diffOrder", "Use a single differentiation order in the nonlinear operator.")
        order = Int(m)
        code.code[k] = Expr(:call, GlobalRef(@__MODULE__, :_spinoperator_value), stmt.args[2:end]...)
    end
    order === nothing && return (0, N)
    body = _ChebopVectorizedBody(method, code, ReentrantLock(), nothing)
    return order, _ChebopVectorized(original, body)
end

function _spinoperator_nonlinearPartCoeffs(S::SpinOperator)
    N = S.nonlin
    _isemptyval(N) && return u -> 0*u
    if S isa SpinOp && _spinoperator_nargin(N) == 1
        order, _ = _spinoperator_splitDiff(N)
        return u -> diff(u, order)
    end
    return 1
end

# Variables occupy contiguous blocks along the first dimension.
function _spinoperator_block(values, n, k)
    rows = (k-1)*n+1:k*n
    return values[rows, ntuple(_ -> Colon(), ndims(values)-1)...]
end

function _spinoperator_transform(transform, values, n, nVars)
    return vcat((transform(_spinoperator_block(values, n, k)) for k in 1:nVars)...)
end

function _spinoperator_nonlinearPartVals(S::SpinOperator)
    N = S.nonlin
    _isemptyval(N) && return u -> 0*u
    if S isa SpinOp && _spinoperator_nargin(N) == 1
        _, op = _spinoperator_splitDiff(N)
        return op
    end
    op = N isa VecOp ? N.f : chebop_vectorizeOp(N)
    nVars = _spinoperator_nargin(N)
    nVars == 1 && return op
    return function (u)
        n = size(u, 1) ÷ nVars
        values = op((_spinoperator_block(u, n, k) for k in 1:nVars)...)
        return values isa Tuple ? vcat(values...) : values
    end
end

# Runtime checks keep the optional spherefun component out of type signatures.
_spinoperator_isSphereFunv(u) = isdefined(@__MODULE__, :SphereFunv) && u isa SphereFunv

function _spinoperator_chebmatrix(u)
    u isa ChebMatrix && return u
    if u isa Union{ChebFun2v,ChebFun3v} || _spinoperator_isSphereFunv(u)
        return chebmatrix(Any[u(k) for k in 1:size(u, 1)], u(1).domain)
    elseif u isa Union{SeparableApprox,ChebFun3}
        return chebmatrix(u, u.domain)
    end
    return chebmatrix(u)
end

"""
    feval(S::SpinOperator, u)
    feval(S::SpinOperator, u, v, ...)

Apply the spatial operator `S.lin + S.nonlin` to a Chebfun, a ChebMatrix
of unknown functions, or the individual unknowns. `S(u, v, ...)` is
equivalent to `feval(S, u, v, ...)`.
"""
function feval(S::SpinOperator, args...)
    params = length(args) == 1 && args[1] isa ChebMatrix ? Tuple(permutedims(args[1].blocks)) : args
    linear = _spinoperator_call(S.lin, params...)
    if _isemptyval(S.nonlin)
        out = linear
    else
        nonlinear = _spinoperator_call(S.nonlin, params...)
        if linear isa Tuple && nonlinear isa Tuple
            length(linear) == length(nonlinear) ||
                throw(DimensionMismatch("The linear and nonlinear operators must return the same number of components."))
            out = chebmatrix(Any[a + b for (a, b) in zip(linear, nonlinear)])
        else
            out = linear + nonlinear
        end
    end
    if out isa Union{ChebFun2v,ChebFun3v} || _spinoperator_isSphereFunv(out)
        out = _spinoperator_chebmatrix(out)
    end
    return out
end

(S::SpinOperator)(args...) = feval(S, args...)

"""
    subsref(S::SpinOperator, "()", args...)
    subsref(S::SpinOperator, ".", property)
    subsref(S::SpinOperator, index)

Evaluate `S` or access one of its properties. An `MStruct` or vector of
`MStruct` index specifications also supports chained property indexing.
"""
function subsref(S::SpinOperator, typ::AbstractString, args...)
    typ == "()" && return feval(S, args...)
    typ == "." && return getproperty(S, Symbol(first(args)))
    cheb_error("SPINOPERATOR:subsref:indexType", "Unexpected index type encountered: $typ")
end

subsref(S::SpinOperator, index::MStruct) = subsref(S, [index])

function subsref(S::SpinOperator, index::AbstractVector)
    isempty(index) && return S
    ind = first(index)
    args = ind.type == "." ? (ind.subs,) : _subsref_subs(ind.subs)
    out = subsref(S, ind.type, args...)
    if ind.type == "." && out isa Function && length(index) > 1 && index[2].type == "()"
        out = _spinoperator_call(out, _subsref_subs(index[2].subs)...)
        return _subsref_chain(out, index[3:end])
    end
    return _subsref_chain(out, index[2:end])
end
