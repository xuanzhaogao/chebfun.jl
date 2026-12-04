# Port of @chebop/disp.m, and display.m.

"""
    disp(N::ChebOp)  /  show(io, N)

Port of CHEBOP/DISP: print a description of the CHEBOP (linearity, domain,
boundary conditions).  Julia closures have no source text, so the operator
and function boundary conditions are described by their arguments only.
"""
function Base.show(io::IO, A::ChebOp)
    if isempty(A)
        print(io, "   (empty chebop)")
        return
    end
    if _isemptyval(A.op)
        print(io, "   Empty operator")
    else
        lin = try
            all(islinear(A))
        catch
            nothing
        end
        if lin === true
            print(io, "   Linear operator")
        elseif lin === false
            print(io, "   Nonlinear operator")
        else
            print(io, "   Operator")
        end
    end
    args = ""
    if !_isemptyval(A.op)
        print(io, ":\n")
        args = _chebop_getFunArgs(A)
        str = A.opShow isa AbstractString ? A.opShow : "($args) -> ..."
        print(io, "      ", str, "\n")
        print(io, "  ")
    end
    print(io, " operating on chebfun objects defined on:\n")
    Adom = A.domain
    if all(floor.(Adom) .== ceil.(Adom))
        dom = join([@sprintf("%g", d) for d in Adom], ",")
    else
        dom = join([@sprintf("%g", d) for d in Adom], ", ")
    end
    print(io, "      [", dom, "]")
    if !_isemptyval(A.lbc) || !_isemptyval(A.rbc) || !_isemptyval(A.bc)
        print(io, "\n   with")
    end
    if !_isemptyval(A.lbc)
        print(io, "\n    left boundary condition(s):\n")
        _chebop_printLRbc(io, A.lbc, A.lbcShow)
    end
    if !_isemptyval(A.rbc)
        print(io, "\n    right boundary condition(s):\n")
        _chebop_printLRbc(io, A.rbc, A.rbcShow)
    end
    if !_isemptyval(A.bc)
        if _chebop_isperiodici(A.bc)
            print(io, "\n    periodic boundary conditions.")
        else
            print(io, "\n    constraints:\n")
            print(io, "      (", _chebop_argnames(A.bc), ") -> ... = 0")
        end
    end
    if !_isemptyval(A.maxnorm)
        mn = vec(collect(A.maxnorm))
        s = length(mn) > 1 ? "[" * join(string.(mn), " ") * "]" : string(mn[1])
        print(io, "\n   enforcing a maximum norm of solution: ", s)
    end
end

function _chebop_printLRbc(io, bc, bcShow)
    if bcShow isa AbstractString
        print(io, "      ", bcShow)
    elseif isnumeric_op(bcShow)
        v = vec(collect(bcShow))
        names = ["u", "u'", "u''"]
        for k in 1:length(v)
            nm = k <= 3 ? names[k] : "u^($(k-1))"
            print(io, "      ", nm, " = ", v[k], k < length(v) ? "\n" : "")
        end
    else
        print(io, "      (", _chebop_argnames(bc), ") -> ... = 0")
    end
end

"""Port of CHEBOP/DISP."""
disp(N::ChebOp) = (show(stdout, N); println())

Base.show(io::IO, ::MIME"text/plain", N::ChebOp) = show(io, N)
