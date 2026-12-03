const _CHEBOP_CALLBACK_FIELDS = (:lbc, :rbc, :bc, :op, :init)

# Julia uses the same property access for N.op(U) and op = N.op. The
# returned handle expands ChebMatrix inputs and otherwise calls the callback.
struct _ChebopCallback{F<:Function} <: Function
    callback::F
    domain::Vector{Float64}
end

function (f::_ChebopCallback)(args...; kwargs...)
    if isempty(kwargs) && any(arg -> arg isa AbstractChebMatrix, args)
        return _chebop_evalOp(f.callback, f.domain, args...)
    end
    return f.callback(args...; kwargs...)
end

function Base.getproperty(N::ChebOp, property::Symbol)
    value = getfield(N, property)
    if property in _CHEBOP_CALLBACK_FIELDS && value isa Function
        return _ChebopCallback(value, getfield(N, :domain))
    end
    return value
end

_chebop_nargin(f::_ChebopCallback) = _chebop_nargin(f.callback)
_treeVar_nargin(f::_ChebopCallback) = _treeVar_nargin(f.callback)
_chebop_argnames(f::_ChebopCallback) = _chebop_argnames(f.callback)
_chebop_maxIndexUsed(f::_ChebopCallback, argpos::Integer) =
    _chebop_maxIndexUsed(f.callback, argpos)

"""
    subsref(N::ChebOp, index)

Evaluate an operator or reference its fields using an MStruct with `type`
and `subs` fields, or a vector of such structs. A property-only reference
returns the stored value. A field reference followed by `"()"` in the
same index chain calls `feval` for operator and boundary-condition fields,
including expansion of ChebMatrix arguments.
"""
subsref(N::ChebOp, index::MStruct) = subsref(N, [index])

function subsref(N::ChebOp, index::AbstractVector)
    isempty(index) && return N
    firstIndex = index[1]
    if firstIndex.type == "."
        property = Symbol(firstIndex.subs)
        value = getfield(N, property)
        length(index) == 1 && return value
        nextIndex = index[2]
        if nextIndex.type == "()" && property in _CHEBOP_CALLBACK_FIELDS
            N = copy(N)
            N.op = value
            return feval(N, _subsref_subs(nextIndex.subs)...)
        elseif nextIndex.type == "()" && property === :domain
            subs = map(s -> _subsref_iscolon(s) ? Colon() : s, _subsref_subs(nextIndex.subs))
            # The stored vector represents a MATLAB row. Use its row shape
            # for Cartesian subscripts and ordinary linear indexing otherwise.
            domain = length(subs) > 1 ? reshape(value, 1, :) : value
            return _subsref_chain(getindex(domain, subs...), index[3:end])
        end
        return _subsref_chain(value, index[2:end])
    elseif firstIndex.type == "()"
        return feval(N, _subsref_subs(firstIndex.subs)...)
    else
        cheb_error("CHEBFUN:CHEBOP:subsref:indexType",
                   "Unexpected index type encountered: $(firstIndex.type)")
    end
end
