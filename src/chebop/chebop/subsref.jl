"""
    subsref(N::ChebOp, index)

Evaluate an operator or reference its fields using an MStruct with `type`
and `subs` fields, or a vector of such structs. An operator or boundary
condition referenced by a field and immediately called expands ChebMatrix
inputs through `feval`, as in `N(args...)`.
"""
subsref(N::ChebOp, index::MStruct) = subsref(N, [index])

function subsref(N::ChebOp, index::AbstractVector)
    isempty(index) && return N
    firstIndex = index[1]
    if firstIndex.type == "."
        property = Symbol(firstIndex.subs)
        value = getproperty(N, property)
        if length(index) > 1 && property in (:lbc, :rbc, :bc, :op, :init)
            N = copy(N)
            N.op = value
            return feval(N, _subsref_subs(index[2].subs)...)
        end
        return _subsref_chain(value, index[2:end])
    elseif firstIndex.type == "()"
        return feval(N, _subsref_subs(firstIndex.subs)...)
    else
        cheb_error("CHEBFUN:CHEBOP:subsref:indexType",
                   "Unexpected index type encountered: $(firstIndex.type)")
    end
end
