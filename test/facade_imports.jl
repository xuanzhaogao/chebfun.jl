using Chebfun
using Chebfun: ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate,
    ChebfunGeometries, ChebfunSpin

# The same ported files also run in their owning packages. Route their imports
# and qualified references through the umbrella wherever it owns a binding
# to the same object. Package-specific test helpers stay with their owners.
function facade_binding(owner, name)
    package = getfield(Chebfun, owner)
    return isdefined(Chebfun, name) && isdefined(package, name) &&
        Base.binding_module(Chebfun, name) === Base.binding_module(package, name)
end

function facade_import_name(expr)
    name = expr.head === :as ? first(expr.args) : expr
    return only(name.args)
end

function facade_test_expr(expr)
    expr isa Expr || return expr
    if expr.head === :using || expr.head === :import
        clauses = []
        for clause in expr.args
            if expr.head === :using && clause.head === :. && first(clause.args) in SUBPACKAGES
                push!(clauses, Expr(:., :Chebfun))
            elseif clause.head === :(:) && first(clause.args).head === :. &&
                    first(first(clause.args).args) in SUBPACKAGES
                source = first(clause.args)
                owner = first(source.args)
                facade, internal = [], []
                for name in clause.args[2:end]
                    dest = facade_binding(owner, facade_import_name(name)) ? facade : internal
                    push!(dest, name)
                end
                isempty(facade) || push!(clauses, Expr(:(:), Expr(:., :Chebfun), facade...))
                isempty(internal) || push!(clauses, Expr(:(:), source, internal...))
            else
                push!(clauses, clause)
            end
        end
        return Expr(:toplevel, (Expr(expr.head, clause) for clause in unique(clauses))...)
    elseif expr.head === :. && length(expr.args) == 2
        owner, member = expr.args
        if owner in SUBPACKAGES && member isa QuoteNode && facade_binding(owner, member.value)
            return Expr(:., :Chebfun, member)
        end
    elseif expr.head === :quote
        return expr
    end
    return Expr(expr.head, map(facade_test_expr, expr.args)...)
end
