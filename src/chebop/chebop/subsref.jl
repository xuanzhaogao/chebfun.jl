const _CHEBOP_CALLBACK_FIELDS = (:lbc, :rbc, :bc, :op, :init)

# Bind the callback to its operator so property calls can supply the
# independent variable and expand ChebMatrix blocks through feval.
struct _ChebOpCallback{F<:Function} <: Function
    owner::ChebOp
    callback::F
end

function Base.getproperty(N::ChebOp, property::Symbol)
    value = getfield(N, property)
    if property in _CHEBOP_CALLBACK_FIELDS && value isa Function
        return _ChebOpCallback(N, value)
    end
    return value
end

function (property::_ChebOpCallback)(args...)
    N = property.owner
    if getfield(N, :op) === property.callback
        return feval(N, args...)
    end
    N = copy(N)
    N.op = property.callback
    return feval(N, args...)
end

_chebop_empty2nothing(f::_ChebOpCallback) = f.callback
chebop_vectorizeOp(f::_ChebOpCallback) = chebop_vectorizeOp(f.callback)
_chebop_nargin(f::_ChebOpCallback) = _chebop_nargin(f.callback)
_treeVar_nargin(f::_ChebOpCallback) = _treeVar_nargin(f.callback)
_chebop_argnames(f::_ChebOpCallback) = _chebop_argnames(f.callback)
_chebop_maxIndexUsed(f::_ChebOpCallback, argpos::Integer) =
    _chebop_maxIndexUsed(f.callback, argpos)

"""
    subsref(N::ChebOp, index)

Evaluate an operator or reference its fields using an MStruct with `type`
and `subs` fields, or a vector of such structs. An operator or boundary
condition referenced by a field and immediately called expands ChebMatrix
inputs through `feval`, as in `N.op(args...)` or `N.bc(args...)`.
"""
subsref(N::ChebOp, index::MStruct) = subsref(N, [index])

function subsref(N::ChebOp, index::AbstractVector)
    isempty(index) && return N
    firstIndex = index[1]
    if firstIndex.type == "."
        property = Symbol(firstIndex.subs)
        value = getproperty(N, property)
        length(index) == 1 && return value
        nextIndex = index[2]
        if nextIndex.type == "()" && property in _CHEBOP_CALLBACK_FIELDS
            if value isa _ChebOpCallback
                return value(_subsref_subs(nextIndex.subs)...)
            end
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
