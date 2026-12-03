const _CHEBOP_CALLBACK_FIELDS = (:lbc, :rbc, :bc, :op, :init)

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
        value = getproperty(N, property)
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
